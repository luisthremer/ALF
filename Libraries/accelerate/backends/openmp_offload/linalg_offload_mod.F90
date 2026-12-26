!  Copyright (C) 2026 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.


!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Vendor-free device variants of the la_* routines (GPU=offload): OpenMP offload directives only, no library, no C++.
!>
!> @details
!> Offload_table returns the complete device table of linalg_mod. A single call is a group of one: every operation has one
!> implementation (the *_core routines) for `count` matrices at a fixed distance.
!>  - A routine runs here when its operands are mapped on the offload device. It returns .false. when none is mapped (the
!>    host call follows) and stops the run when some are and others are not (a missing map).
!>  - Kernels are flat loops on a combined construct. Each thread sums in a fixed order, so a repeated run gives the same
!>    bits. Complex arithmetic is written out in real numbers: no merge on complex values and no complex division
!>    (KNOWN_ISSUES G5, CDSELECT note in linalg_cuda_mod), no reduction inside a kernel (gfortran amdgcn).
!>  - The largest of some magnitudes is found on their bit patterns: for numbers >= 0 the 64-bit integers have the same order,
!>    and a NaN is above every number. So a NaN is never compared (no trap with -ffpe-trap=invalid) and never lost.
!>  - Every target region is synchronous, so la_device_sync has nothing to wait for.
!>  - QR has the LAPACK storage (R and the reflectors in A, tau), because the callers read R and tau. Only qr_factor_core and
!>    qr_apply_core know how the factorisation is done: panels of QR_BLOCK columns, then a compact WY update with the matrix
!>    product of this module. Another factorisation, stored T factors or a fused "factor and apply Q^H to a right-hand
!>    side" replace these two and leave the callers as they are.
!>  - LU has partial pivoting with the pivot rule of LAPACK (largest |re|+|im|), column by column.
!>  - Work space (the reflector block and two products per member) belongs to this module, grows on demand and is freed by
!>    la_device_finalize. Not thread-safe (one set per process), as the other backends.
!> Column pivoting (la_zgeqp3 of the STAB3 and LOG builds) is not in the device table and stays on the host.
!--------------------------------------------------------------------
#include "../../omp_capabilities.inc"
module linalg_offload_mod
  use iso_c_binding, only: c_ptr, c_loc
  use iso_fortran_env, only: int64, error_unit
#if defined(ALF_OMP_OFFLOAD)
  use omp_lib, only: omp_target_is_present, omp_get_default_device, omp_get_num_devices
#endif
  use linalg_mod, only: la_device_t, LA_BATCH_UNAVAILABLE, LA_BATCH_SINGLE, LA_BATCH_GROUP
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use device_memory_mod, only: Sync_to_host_i
  implicit none
  private

  !> A product of a vendor library, C_i = alpha op(A_i) op(B_i) + beta C_i for mapped operands. It returns when C is there.
  abstract interface
    subroutine product_if(ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, count)
      import :: int64
      character(len=1), intent(in) :: ta, tb
      integer, intent(in) :: m, n, k, lda, ldb, ldc, count
      integer(int64), intent(in) :: sa, sb, sc
      complex(kind=kind(0.d0)), intent(in) :: alpha, beta
      complex(kind=kind(0.d0)), intent(in), target :: a(*), b(*)
      complex(kind=kind(0.d0)), intent(inout), target :: c(*)
    end subroutine product_if
  end interface
  procedure(product_if), pointer, save :: vendor_product => null()
  real(kind=kind(0.d0)), parameter :: VENDOR_MIN = 32.d0**3     ! products m n k of one member from which the library is asked
  public :: Offload_use_product
  public :: Offload_table, Offload_on_host, Offload_norm_order

  integer, parameter :: dp = kind(0.d0), i8 = int64
  integer(i8), parameter :: INFBITS = int(z'7FF0000000000000', i8)      !< bits of +Inf; |x| is NaN or Inf from here on
  integer(i8), parameter :: NANBITS = int(z'7FF8000000000000', i8)
  integer, parameter :: QR_BLOCK = 64        !< columns of one block of the QR and of the LU: rank of the trailing update
  integer, parameter :: mb = 4, nb = 4       !< elements of C per iteration of gemm_core: 16 products share 8 loads
  integer, parameter :: PANEL = 8            !< columns one kernel factorises, QR and LU
  integer, parameter :: ONE_LAUNCH = 640     !< up to this many rows one kernel factorises all QR_BLOCK columns: above it the
                                             !< products off the panel gain more from the whole device than the launches cost
  integer, parameter :: TEAM = TEAM_ROWS     !< threads of a team that share the rows of a panel; more stay idle
  integer, parameter :: FAN = 16             !< a team adds its partial sums in groups of FAN
  integer, parameter :: SLOTS = TEAM + TEAM/FAN + 1   !< partial sums, sums of the groups, total
  integer, parameter :: TRSM_BLOCK = QR_BLOCK      !< order of one diagonal block of the triangular solve
  logical, save :: host_run = .false.
  ! device work space
  type :: work_t
    complex(dp), allocatable :: v(:), w(:), t(:), g(:), copy(:)
    real(dp), allocatable :: norm(:), sums(:)
    integer, allocatable :: stat(:), perm(:)
  end type work_t
  type(work_t), save :: wrk(0:255)           !< one per host thread: walker groups call this module at the same time
contains

  !> @brief The device table with every la_* variant of this module.
  !> @details decompose_unmqr stays empty: the resident group forms Q with its compact reflector (la_decompose_q_members).
  function Offload_table() result(t)
    type(la_device_t) :: t
    t%gemm => of_zgemm
    t%gemm_cr => of_zgemm_cr
    t%trsm => of_ztrsm
    t%getrf => of_zgetrf
    t%getri => of_zgetri
    t%geqrf => of_zgeqrf
    t%unmqr => of_zunmqr
    t%qrpp => of_zqrpp
    t%batch_gemm => of_gemm_batch
    t%gemm_grid => of_gemm_grid            ! grid_min stays huge: a loop nest over lines is faster than gemm_core
    t%batch_trsm => of_trsm_batch
    t%batch_geqrf => of_geqrf_batch
    t%batch_ungqr => of_ungqr_batch
    t%batch_getrf => of_getrf_batch
    t%batch_getri => of_getri_batch
    t%batch_getrs => of_getrs_batch
    t%batch_workspace => of_batch_workspace
    t%batch_reserve => of_batch_reserve
    t%sync => of_sync
    t%finalize => of_finalize
#ifdef OMP_FLAT_TEAMS
    call check_teams()
#endif
  end function Offload_table

#ifdef OMP_FLAT_TEAMS
  !> The kernels with one iteration per thread give wrong numbers if a thread gets two: stop if a team is smaller than TEAM.
  subroutine check_teams()
    use omp_lib, only: omp_get_num_threads
    integer :: n(4), w, id
    character(len=96) :: msg
    if (.not. has_device()) return
    n = 0
    !$omp target teams distribute parallel do collapse(2) OMP_FLAT_TEAMS(4) map(tofrom: n)
    do w = 1, 4
      do id = 0, TEAM-1
        if (id == 0) n(w) = omp_get_num_threads()
      enddo
    enddo
    if (all(n == TEAM)) return
    write(msg,'(A,I0,A,I0,A)') 'a team on the device has ', minval(n), ' threads, the kernels need ', TEAM, &
         & ' (is OMP_TEAMS_THREAD_LIMIT or OMP_THREAD_LIMIT set?)'
    call of_fail(trim(msg))
  end subroutine check_teams
#endif

  !> @brief Tests only: run the kernels on the host too when there is no offload device.
  !> @details Without it, on a machine without a device, a single call returns to the host BLAS/LAPACK and a grouped call stops.
  subroutine Offload_on_host(on)
    logical, intent(in) :: on
    host_run = on
  end subroutine Offload_on_host

  ! ---------------------------------------------------------------- operands, work space

  subroutine of_fail(msg)
    character(len=*), intent(in) :: msg
    write(error_unit,'(2A)') 'linalg_mod OpenMP offload backend: ', msg
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine of_fail

  logical function present_at(p)
    type(c_ptr), intent(in) :: p
#if defined(ALF_OMP_OFFLOAD)
    present_at = omp_target_is_present(p, omp_get_default_device()) /= 0
#else
    present_at = .false.
#endif
  end function present_at

  !> .false. if the target regions run on the host: no device, or a build without offload flags
  logical function has_device()
#if defined(ALF_OMP_OFFLOAD)
    has_device = omp_get_default_device() < omp_get_num_devices()
#else
    has_device = .false.
#endif
  end function has_device

  !> The grouped calls of linalg_mod have no host route once a backend is installed: without a device they stop here
  subroutine need_device(rname)
    character(len=*), intent(in) :: rname
    if (.not. (has_device() .or. host_run)) call of_fail(rname//': grouped call, but there is no offload device (issue #495)')
  end subroutine need_device

  !> .true. if all operands are on the device, .false. if none is; stops on a mix.
  !> Not named on_device: nvfortran has an intrinsic of that name, which silently replaces the module function (always .false.)
  logical function all_mapped(rname, p)
    character(len=*), intent(in) :: rname
    type(c_ptr), intent(in) :: p(:)
    integer :: i, np
    if (.not. has_device()) then
      all_mapped = host_run
      return
    endif
    np = 0
    do i = 1, size(p)
      if (present_at(p(i))) np = np + 1
    enddo
    if (np > 0 .and. np < size(p)) &
         & call of_fail(rname//': some operands are mapped on the device, others are not (missing map)')
    all_mapped = np > 0
  end function all_mapped

  !> last element used by count matrices of rows x cols
  integer(i8) pure function last(rows, cols, ld, stride, count)
    integer, intent(in) :: rows, cols, ld, count
    integer(i8), intent(in) :: stride
    last = (count-1)*stride + int(cols-1,i8)*ld + rows
  end function last

  subroutine grow_c(x, n)
    complex(dp), allocatable, intent(inout) :: x(:)
    integer(i8), intent(in) :: n
    if (allocated(x)) then
      if (size(x,kind=i8) >= n) return
      call free_c(x)
    endif
    allocate(x(max(n,1_i8)))
    !$omp target enter data map(alloc: x)
  end subroutine grow_c

  subroutine free_c(x)
    complex(dp), allocatable, intent(inout) :: x(:)
    if (.not. allocated(x)) return
    !$omp target exit data map(delete: x)
    deallocate(x)
  end subroutine free_c

  !> index of the work space of this host thread
  integer function me()
    !$ use omp_lib, only: omp_get_thread_num
    me = 0
    !$ me = omp_get_thread_num()
    if (me > ubound(wrk,1)) call of_fail('more host threads than work spaces')
  end function me

  subroutine grow_r(x, n)
    real(dp), allocatable, intent(inout) :: x(:)
    integer(i8), intent(in) :: n
    if (allocated(x)) then
      if (size(x,kind=i8) >= n) return
      call free_r(x)
    endif
    allocate(x(max(n,1_i8)))
    !$omp target enter data map(alloc: x)
  end subroutine grow_r

  subroutine free_r(x)
    real(dp), allocatable, intent(inout) :: x(:)
    if (.not. allocated(x)) return
    !$omp target exit data map(delete: x)
    deallocate(x)
  end subroutine free_r

  subroutine grow_i(x, n)
    integer, allocatable, intent(inout) :: x(:)
    integer(i8), intent(in) :: n
    if (allocated(x)) then
      if (size(x,kind=i8) >= n) return
      call free_i(x)
    endif
    allocate(x(max(n,1_i8)))
    !$omp target enter data map(alloc: x)
  end subroutine grow_i

  subroutine free_i(x)
    integer, allocatable, intent(inout) :: x(:)
    if (.not. allocated(x)) return
    !$omp target exit data map(delete: x)
    deallocate(x)
  end subroutine free_i

  !> work space of the block reflector: order m of Q, nc other dimension of the matrix it is applied to
  subroutine reserve_reflector(m, nc, count)
    integer, intent(in) :: m, nc, count
    call grow_c(wrk(me())%v, int(m,i8)*QR_BLOCK*count)
    call grow_c(wrk(me())%w, int(nc,i8)*QR_BLOCK*count)
    call grow_c(wrk(me())%t, int(QR_BLOCK,i8)*QR_BLOCK*count)
    call grow_c(wrk(me())%g, int(QR_BLOCK,i8)*QR_BLOCK*count)
  end subroutine reserve_reflector

  !> @brief Device bytes of the grouped calls for matrices of order n (2n with doubled_qr).
  integer(int64) function of_batch_workspace(count, n, doubled_qr) result(bytes)
    integer, intent(in) :: count
    integer, optional, intent(in) :: n
    logical, optional, intent(in) :: doubled_qr
    integer(i8) :: nn
    nn = batch_order(n, doubled_qr)
    bytes = count*(16*(2*nn*QR_BLOCK + 2*int(QR_BLOCK,i8)*QR_BLOCK) + 4*nn + 4)
  end function of_batch_workspace

  integer(i8) function batch_order(n, doubled_qr)
    integer, optional, intent(in) :: n
    logical, optional, intent(in) :: doubled_qr
    batch_order = 1
    if (present(n)) batch_order = n
    if (present(doubled_qr)) then
      if (doubled_qr) batch_order = 2*batch_order
    endif
  end function batch_order

  !> @brief Allocates the work space of_batch_workspace counts, before the first grouped call.
  subroutine of_batch_reserve(count, n, doubled_qr)
    integer, intent(in) :: count
    integer, optional, intent(in) :: n
    logical, optional, intent(in) :: doubled_qr
    integer :: nn
    nn = int(batch_order(n, doubled_qr))
    call reserve_reflector(nn, nn, count)
    call grow_i(wrk(me())%perm, int(nn,i8)*count)
    call grow_i(wrk(me())%stat, int(count,i8))
  end subroutine of_batch_reserve

  !> Every target region of this module is synchronous
  subroutine of_sync()
  end subroutine of_sync

  subroutine of_finalize()
    integer :: i
    do i = 0, ubound(wrk,1)
      call free_c(wrk(i)%v); call free_c(wrk(i)%w)
      call free_c(wrk(i)%t); call free_c(wrk(i)%g); call free_c(wrk(i)%copy)
      call free_i(wrk(i)%stat); call free_i(wrk(i)%perm); call free_r(wrk(i)%norm); call free_r(wrk(i)%sums)
    enddo
  end subroutine of_finalize

  !> sign of the imaginary part and the element steps (row, column) of op(A)
  subroutine op_steps(op, ld, sgn, row, col)
    character(len=1), intent(in) :: op
    integer, intent(in) :: ld
    real(dp), intent(out) :: sgn
    integer(i8), intent(out) :: row, col
    sgn = 1.d0
    row = 1
    col = ld
    select case (op)
    case ('N', 'n')
    case ('T', 't', 'C', 'c')
      row = ld
      col = 1
      if (op == 'C' .or. op == 'c') sgn = -1.d0
    case default
      call of_fail('unknown op '//op)
    end select
  end subroutine op_steps

  ! ---------------------------------------------------------------- matrix product

  !> C(i,j) = alpha sum_l A(i,l) B(l,j) + beta C(i,j) for count members. Element (i,l), counted from 0, of member w of A is
  !> a(oa + w*sa + i*ra + l*ca), its imaginary part has the sign sga; B and C likewise. la, lb, lc: extents of the arrays.
  !> beta = 0: C is not read.
  subroutine gemm_core(count, m, n, k, alpha, a, la, oa, sa, ra, ca, sga, b, lb, ob, sb, rb, cb, sgb, beta, &
       &               c, lc, oc, sc, rc, cc)
    integer, intent(in) :: count, m, n, k
    integer(i8), intent(in) :: la, oa, sa, ra, ca, lb, ob, sb, rb, cb, lc, oc, sc, rc, cc
    complex(dp), intent(in) :: alpha, beta, a(la), b(lb)
    real(dp), intent(in) :: sga, sgb
    complex(dp), intent(inout) :: c(lc)
    integer :: w, i0, j0
    real(dp) :: alr, ali, ber, bei
    logical :: keep
    character(len=1) :: ta, tb
    if (min(count, m, n) <= 0) return
    if (associated(vendor_product) .and. dble(m)*n*k >= VENDOR_MIN .and. rc == 1 .and. cc >= m) then
      ta = op_name(ra, ca, sga, m, k)
      tb = op_name(cb, rb, sgb, n, k)
      if (tb == 'N') then            ! op(B) is k x n: rows and columns change their part
        tb = 'T'
      elseif (tb == 'T') then
        tb = 'N'
      elseif (tb == 'c') then
        tb = 'C'
      else
        tb = ' '
      endif
      if (index('NTC', ta) > 0 .and. tb /= ' ') then
        call vendor_product(ta, tb, m, n, k, alpha, a(oa), int(max(ra,ca)), sa, b(ob), int(max(rb,cb)), sb, beta, c(oc), int(cc), sc, count)
        return
      endif
    endif
    alr = dble(alpha); ali = aimag(alpha)
    ber = dble(beta); bei = aimag(beta)
    keep = ber /= 0.d0 .or. bei /= 0.d0
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, b, c)
    do w = 0, count-1
      do j0 = 0, n-1, nb
        do i0 = 0, m-1, mb
          call gemm_block(w, i0, j0, m, n, k, alr, ali, ber, bei, keep, a, la, oa, sa, ra, ca, sga, b, lb, ob, sb, rb, cb, sgb, &
               &          c, lc, oc, sc, rc, cc)
        enddo
      enddo
    enddo
  end subroutine gemm_core

  !> One iteration of gemm_core; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  subroutine gemm_block(w, i0, j0, m, n, k, alr, ali, ber, bei, keep, a, la, oa, sa, ra, ca, sga, b, lb, ob, sb, rb, cb, sgb, c, lc, oc, sc, rc, cc)
    !$omp declare target
    integer, intent(in) :: w, i0, j0, m, n, k
    integer(i8), intent(in) :: la, oa, sa, ra, ca, lb, ob, sb, rb, cb, lc, oc, sc, rc, cc
    real(dp), intent(in) :: alr, ali, ber, bei, sga, sgb
    logical, intent(in) :: keep
    complex(dp), intent(in) :: a(la), b(lb)
    complex(dp), intent(inout) :: c(lc)
    integer :: i, j, l
    integer(i8) :: ia(mb), ib(nb), ic
    real(dp) :: sr(mb,nb), si(mb,nb), ar(mb), ai(mb), br, bi, cr, ci
    ! a block at the border repeats its last row or column and does not write it twice
    do i = 1, mb
      ia(i) = oa + w*sa + min(i0+i-1, m-1)*ra
    enddo
    do j = 1, nb
      ib(j) = ob + w*sb + min(j0+j-1, n-1)*cb
      do i = 1, mb
        sr(i,j) = 0.d0
        si(i,j) = 0.d0
      enddo
    enddo
    do l = 0, k-1
      do i = 1, mb
        ar(i) = dble(a(ia(i) + l*ca))
        ai(i) = sga*aimag(a(ia(i) + l*ca))
      enddo
      do j = 1, nb
        br = dble(b(ib(j) + l*rb))
        bi = sgb*aimag(b(ib(j) + l*rb))
        do i = 1, mb
          sr(i,j) = sr(i,j) + ar(i)*br - ai(i)*bi
          si(i,j) = si(i,j) + ar(i)*bi + ai(i)*br
        enddo
      enddo
    enddo
    do j = 1, min(nb, n-j0)
      do i = 1, min(mb, m-i0)
        ic = oc + w*sc + (i0+i-1)*rc + (j0+j-1)*cc
        cr = alr*sr(i,j) - ali*si(i,j)
        ci = alr*si(i,j) + ali*sr(i,j)
        if (keep) then
          br = dble(c(ic))
          bi = aimag(c(ic))
          cr = cr + ber*br - bei*bi
          ci = ci + ber*bi + bei*br
        endif
        c(ic) = cmplx(cr, ci, dp)
      enddo
    enddo
  end subroutine gemm_block

  !> op(A) op(B) with the arguments of the BLAS and a distance per operand
  !> The library name of op(X) with x rows and k columns from its two strides: 'N' plain, 'T' transposed, 'C' adjoint,
  !> 'c' conjugated only, ' ' none of them.
  pure character(len=1) function op_name(row, col, sg, x, k)
    integer(i8), intent(in) :: row, col
    real(dp), intent(in) :: sg
    integer, intent(in) :: x, k
    op_name = ' '
    if (row == 1 .and. col >= x) then
      op_name = merge('N', 'c', sg > 0.d0)
    elseif (col == 1 .and. row >= k) then
      op_name = merge('T', 'C', sg > 0.d0)
    endif
  end function op_name

  !> @brief Large products go to this routine of a vendor library.
  subroutine Offload_use_product(p)
    procedure(product_if) :: p
    vendor_product => p
  end subroutine Offload_use_product

  subroutine gemm_op(count, ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc)
    integer, intent(in) :: count, m, n, k, lda, ldb, ldc
    character(len=1), intent(in) :: ta, tb
    integer(i8), intent(in) :: sa, sb, sc
    complex(dp), intent(in) :: alpha, beta, a(*), b(*)
    complex(dp), intent(inout) :: c(*)
    real(dp) :: sga, sgb
    integer(i8) :: ra, ca, rb, cb, la, lb
    call op_steps(ta, lda, sga, ra, ca)
    call op_steps(tb, ldb, sgb, rb, cb)
    la = (count-1)*sa + (m-1)*ra + max(k-1,0)*ca + 1
    lb = (count-1)*sb + (n-1)*cb + max(k-1,0)*rb + 1
    call gemm_core(count, m, n, k, alpha, a, la, 1_i8, sa, ra, ca, sga, b, lb, 1_i8, sb, rb, cb, sgb, beta, &
         &         c, last(m, n, ldc, sc, count), 1_i8, sc, 1_i8, int(ldc,i8))
  end subroutine gemm_op

  !> @brief la_zgemm on the device.
  logical function of_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(dp), intent(in) :: alpha, beta
    complex(dp), intent(in) :: a(lda,*), b(ldb,*)
    complex(dp), intent(inout) :: c(ldc,*)
    integer :: method
    of_zgemm = .false.
    if (min(m, n) <= 0) return
    call of_gemm_batch(transa, transb, m, n, k, alpha, a, lda, 0_i8, b, ldb, 0_i8, beta, c, ldc, 0_i8, 1, method)
    of_zgemm = method /= LA_BATCH_UNAVAILABLE
  end function of_zgemm

  !> @brief la_zgemm_batch on the device; also the single call (count = 1).
  subroutine of_gemm_batch(ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, count, method)
    character, intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count
    integer(i8), intent(in) :: sa, sb, sc
    complex(dp), target, intent(in) :: alpha, beta, a(*), b(*)
    complex(dp), target, intent(inout) :: c(*)
    integer, intent(out) :: method
    integer(i8) :: la, lb, lc
    method = LA_BATCH_UNAVAILABLE
    if (count > 1) call need_device('matrix product')
    if (.not. all_mapped('matrix product', [c_loc(a(1)), c_loc(b(1)), c_loc(c(1))])) return
    if (index('Nn', ta) > 0) then
      la = last(m, max(k,1), lda, sa, count)
    else
      la = last(max(k,1), m, lda, sa, count)
    endif
    if (index('Nn', tb) > 0) then
      lb = last(max(k,1), n, ldb, sb, count)
    else
      lb = last(n, max(k,1), ldb, sb, count)
    endif
    lc = last(m, n, ldc, sc, count)
    if (.not. span('matrix product', count, [c_loc(a(la)), c_loc(b(lb)), c_loc(c(lc))])) return
    call gemm_op(count, ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc)
    method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_gemm_batch

  !> @brief la_zgemm_grid on the device.
  subroutine of_gemm_grid(ta, tb, m, n, k, a, lda, sa, sa2, b, ldb, sb, sb2, c, ldc, sc, sc2, count, count2)
    character, intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count, count2
    integer(i8), intent(in) :: sa, sa2, sb, sb2, sc, sc2
    complex(dp), intent(in), target :: a(*), b(*)
    complex(dp), intent(inout), target :: c(*)
    integer :: j
    do j = 0, count2-1
      call gemm_op(count, ta, tb, m, n, k, (1.d0,0.d0), a(1+j*sa2), lda, sa, b(1+j*sb2), ldb, sb, (0.d0,0.d0), c(1+j*sc2), ldc, sc)
    enddo
  end subroutine of_gemm_grid

  !> The last used elements are mapped too. A single call with a short map stops, a group is reported as unavailable.
  logical function span(rname, count, p)
    character(len=*), intent(in) :: rname
    integer, intent(in) :: count
    type(c_ptr), intent(in) :: p(:)
    integer :: i
    span = .true.
    if (.not. has_device()) return
    do i = 1, size(p)
      if (.not. present_at(p(i))) span = .false.
    enddo
    if (.not. span .and. count == 1) call of_fail(rname//': an operand is mapped in part only')
  end function span

  !> @brief la_zgemm_cr on the device: C = A B with a real B.
  logical function of_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(dp), intent(in) :: a(lda,*)
    real(dp), intent(in) :: b(ldb,*)
    complex(dp), intent(inout) :: c(ldc,*)
    of_zgemm_cr = .false.
    if (min(m, n) <= 0) return
    call gemm_cr_checked(m, n, k, a, lda, b, ldb, c, ldc, of_zgemm_cr)
  end function of_zgemm_cr

  subroutine gemm_cr_checked(m, n, k, a, lda, b, ldb, c, ldc, done)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(dp), target, intent(in) :: a(lda,*)
    real(dp), target, intent(in) :: b(ldb,*)
    complex(dp), target, intent(inout) :: c(ldc,*)
    logical, intent(out) :: done
    done = all_mapped('la_zgemm_cr', [c_loc(a(1,1)), c_loc(b(1,1)), c_loc(c(1,1))])
    if (.not. done) return
    done = span('la_zgemm_cr', 1, [c_loc(a(m,max(k,1))), c_loc(b(max(k,1),n)), c_loc(c(m,n))])
    call gemm_cr_core(m, n, k, a, lda, last(m, max(k,1), lda, 0_i8, 1), b, ldb, last(max(k,1), n, ldb, 0_i8, 1), &
         &            c, ldc, last(m, n, ldc, 0_i8, 1))
  end subroutine gemm_cr_checked

  subroutine gemm_cr_core(m, n, k, a, lda, la, b, ldb, lb, c, ldc, lc)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    integer(i8), intent(in) :: la, lb, lc
    complex(dp), intent(in) :: a(la)
    real(dp), intent(in) :: b(lb)
    complex(dp), intent(inout) :: c(lc)
    integer :: i, j, l
    integer(i8) :: da, db, dc
    real(dp) :: sr, si, br
    da = lda; db = ldb; dc = ldc
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, b, c) private(sr, si, br, l)
    do j = 1, n
      do i = 1, m
        sr = 0.d0
        si = 0.d0
        do l = 1, k
          br = b(l + (j-1)*db)
          sr = sr + dble(a(i + (l-1)*da))*br
          si = si + aimag(a(i + (l-1)*da))*br
        enddo
        c(i + (j-1)*dc) = cmplx(sr, si, dp)
      enddo
    enddo
  end subroutine gemm_cr_core

  ! ---------------------------------------------------------------- triangular solve

  !> Solves T X = B in place for count members: T(p,q) = a(1 + w*sa + p*tp + q*tq) with the sign sg of the imaginary part, order
  !> nt, upper or lower; X(p,r) = b(1 + w*sb + p*bp + r*br), nr right-hand sides. Diagonal blocks of TRSM_BLOCK rows with
  !> one thread per right-hand side, then the product that removes the block from the other rows.
  subroutine trsm_core(count, nt, nr, upper, unit, a, la, sa, tp, tq, sg, b, lb, sb, bp, br)
    integer, intent(in) :: count, nt, nr
    logical, intent(in) :: upper, unit
    integer(i8), intent(in) :: la, sa, tp, tq, lb, sb, bp, br
    complex(dp), intent(in) :: a(la)
    real(dp), intent(in) :: sg
    complex(dp), intent(inout) :: b(lb)
    integer :: w, r, lo, hi, r1, r2, done, nblk
    done = 0
    do while (done < nt)
      nblk = min(TRSM_BLOCK, nt - done)
      if (upper) then                          ! last rows first; rows 0..lo-1 are left
        hi = nt - 1 - done
        lo = hi - nblk + 1
        r1 = 0
        r2 = lo - 1
      else
        lo = done
        hi = lo + nblk - 1
        r1 = hi + 1
        r2 = nt - 1
      endif
      !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, b)
      do w = 0, count-1
        do r = 0, nr-1
          call trsm_one(nblk, upper, unit, merge(hi, lo, upper), a, la, 1 + w*sa, tp, tq, sg, b, lb, 1 + w*sb + r*br, bp)
        enddo
      enddo
      ! the block off the other rows
      if (r2 >= r1) call gemm_core(count, r2-r1+1, nr, nblk, (-1.d0,0.d0), a, la, 1+r1*tp+lo*tq, sa, tp, tq, sg, &
           &                       b, lb, 1+lo*bp, sb, bp, br, 1.d0, (1.d0,0.d0), b, lb, 1+r1*bp, sb, bp, br)
      done = done + nblk
    enddo
  end subroutine trsm_core

  !> One right-hand side of a diagonal block of trsm_core, rows p0, p0+1, ... (upper: p0, p0-1, ...)
  subroutine trsm_one(n, upper, unit, p0, a, la, oa, tp, tq, sg, b, lb, ob, bp)
    !$omp declare target
    integer, intent(in) :: n, p0
    logical, intent(in) :: upper, unit
    integer(i8), intent(in) :: la, oa, tp, tq, lb, ob, bp
    complex(dp), intent(in) :: a(la)
    real(dp), intent(in) :: sg
    complex(dp), intent(inout) :: b(lb)
    integer :: i, k
    integer(i8) :: up, bits, ox, od
    real(dp) :: yr(0:7), yi(0:7), dr(0:7), di(0:7), tr, ti, big, den
    up = merge(-1, 1, upper)
    ox = ob + p0*bp
    od = oa + p0*(tp + tq)
    do k = 0, n-1, 8
      do i = 0, 7
        yr(i) = dble(b(ox + min(k+i, n-1)*up*bp))
        yi(i) = aimag(b(ox + min(k+i, n-1)*up*bp))
        tr = 1.d0
        ti = 0.d0
        if (.not. unit) then
          tr = dble(a(od + min(k+i, n-1)*up*(tp + tq)))
          ti = sg*aimag(a(od + min(k+i, n-1)*up*(tp + tq)))
        endif
        bits = max(transfer(abs(tr), 0_i8), transfer(abs(ti), 0_i8))
        if (bits > 0) then
          big = transfer(bits, 0.d0)
          tr = tr/big
          ti = ti/big
          den = (tr*tr + ti*ti)*big
          dr(i) = tr/den
          di(i) = -ti/den
        else                                   ! zero diagonal: NaN, as 0/0, without the division (no trap)
          dr(i) = transfer(NANBITS, 0.d0)
          di(i) = dr(i)
        endif
      enddo
      call solve_eight(k, n, a, la, od, up*tp, up*tq, sg, dr, di, b, lb, ox, up*bp, yr, yi)
      do i = 0, 7
        if (k+i < n) b(ox + (k+i)*up*bp) = cmplx(yr(i), yi(i), dp)
      enddo
    enddo
  end subroutine trsm_one

  !> op(A) X = B (left) or X op(A) = B (right, solved as op(A)^T X^T = B^T), B is m x n
  subroutine trsm_op(count, side, uplo, trans, diag, m, n, a, lda, sa, b, ldb, sb)
    integer, intent(in) :: count, m, n, lda, ldb
    character(len=1), intent(in) :: side, uplo, trans, diag
    integer(i8), intent(in) :: sa, sb
    complex(dp), intent(in) :: a(*)
    complex(dp), intent(inout) :: b(*)
    real(dp) :: sg
    integer(i8) :: row, col, lb
    logical :: upper, unit, plain
    call op_steps(trans, lda, sg, row, col)
    plain = index('Nn', trans) > 0
    upper = index('Uu', uplo) > 0
    unit = index('Uu', diag) > 0
    lb = last(m, n, ldb, sb, count)
    if (index('Ll', side) > 0) then
      call trsm_core(count, m, n, upper .eqv. plain, unit, a, last(m, m, lda, sa, count), sa, row, col, sg, &
           &         b, lb, sb, 1_i8, int(ldb,i8))
    else
      call trsm_core(count, n, m, upper .neqv. plain, unit, a, last(n, n, lda, sa, count), sa, col, row, sg, &
           &         b, lb, sb, int(ldb,i8), 1_i8)
    endif
  end subroutine trsm_op

  !> @brief la_ztrsm on the device: every side, triangle, op and diagonal.
  logical function of_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    character(len=1), intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(dp), intent(in) :: alpha
    complex(dp), intent(in) :: a(lda,*)
    complex(dp), intent(inout) :: b(ldb,*)
    of_ztrsm = .false.
    if (min(m, n) <= 0) return
    call trsm_checked(side, uplo, transa, diag, m, n, alpha, a, lda, 0_i8, b, ldb, 0_i8, 1, of_ztrsm)
  end function of_ztrsm

  subroutine trsm_checked(side, uplo, trans, diag, m, n, alpha, a, lda, sa, b, ldb, sb, count, done)
    character(len=1), intent(in) :: side, uplo, trans, diag
    integer, intent(in) :: m, n, lda, ldb, count
    integer(i8), intent(in) :: sa, sb
    complex(dp), intent(in) :: alpha
    complex(dp), target, intent(in) :: a(*)
    complex(dp), target, intent(inout) :: b(*)
    logical, intent(out) :: done
    integer :: nt
    done = all_mapped('triangular solve', [c_loc(a(1)), c_loc(b(1))])
    if (.not. done) return
    nt = n
    if (index('Ll', side) > 0) nt = m
    done = span('triangular solve', count, [c_loc(a(last(nt, nt, lda, sa, count))), c_loc(b(last(m, n, ldb, sb, count)))])
    if (.not. done) return
    if (alpha /= (1.d0,0.d0)) call scale_core(count, m, n, dble(alpha), aimag(alpha), b, last(m, n, ldb, sb, count), ldb, sb)
    call trsm_op(count, side, uplo, trans, diag, m, n, a, lda, sa, b, ldb, sb)
  end subroutine trsm_checked

  subroutine scale_core(count, m, n, alr, ali, b, lb, ldb, sb)
    integer, intent(in) :: count, m, n, ldb
    real(dp), intent(in) :: alr, ali
    integer(i8), intent(in) :: lb, sb
    complex(dp), intent(inout) :: b(lb)
    integer :: w, i, j
    integer(i8) :: ib, db
    real(dp) :: xr, xi
    db = ldb
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: b) private(ib, xr, xi)
    do w = 0, count-1
      do j = 0, n-1
        do i = 1, m
          ib = i + w*sb + j*db
          xr = dble(b(ib))
          xi = aimag(b(ib))
          b(ib) = cmplx(alr*xr - ali*xi, alr*xi + ali*xr, dp)
        enddo
      enddo
    enddo
  end subroutine scale_core

  !> @brief la_ztrsm_batch on the device: square, upper, non-unit.
  subroutine of_trsm_batch(side, trans, n, a, lda, sa, b, ldb, sb, count, method)
    character, intent(in) :: side, trans
    integer, intent(in) :: n, lda, ldb, count
    integer(i8), intent(in) :: sa, sb
    complex(dp), target, intent(in) :: a(*)
    complex(dp), target, intent(inout) :: b(*)
    integer, intent(out) :: method
    logical :: done
    call need_device('triangular solve')
    call trsm_checked(side, 'U', trans, 'N', n, n, (1.d0,0.d0), a, lda, sa, b, ldb, sb, count, done)
    method = LA_BATCH_UNAVAILABLE
    if (done) method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_trsm_batch

  ! ---------------------------------------------------------------- QR

  !> A = Q R for count m x n matrices: reflectors below the diagonal, R above, tau(1 + w*st + j), as ZGEQRF.
  !> Blocks of QR_BLOCK columns, one kernel each; three products and the products of its reflectors take a block off the rest.
  subroutine qr_factor_core(count, m, n, a, la, lda, sa, tau, lt, st)
    integer, intent(in) :: count, m, n, lda
    integer(i8), intent(in) :: la, sa, lt, st
    complex(dp), intent(inout) :: a(la), tau(lt)
    integer :: j0, jb, i0, nb, k
    integer(i8) :: d, nv
    k = min(m, n)
    d = lda
    call reserve_reflector(m, n, count)
    call grow_r(wrk(me())%norm, int(n,i8)*count)
    call scale_columns(count, m, n, a, la, d, sa, .true., wrk(me())%norm)
    do j0 = 0, k-1, QR_BLOCK
      jb = min(QR_BLOCK, k - j0)
      nv = m - j0
      nb = merge(jb, PANEL, nv <= ONE_LAUNCH)
      do i0 = j0, j0+jb-1, nb
        call qr_columns(count, m, j0, i0, min(nb, j0+jb-i0), a, la, d, sa, tau, lt, st, wrk(me())%v, size(wrk(me())%v,kind=i8), &
             &          nv, nv*jb, wrk(me())%t, size(wrk(me())%t,kind=i8))
        if (i0+nb < j0+jb) call apply_block(count, .true., .true., m-i0, j0+jb-i0-nb, nb, 1 + (i0-j0)*(nv+1), nv, nv*jb, &
             &                              wrk(me())%t, tau, lt, st, i0, a, la, 1 + i0 + (i0+nb)*d, d, sa)
      enddo
      if (j0 + jb >= n) cycle
      call reflector_products(count, m-j0, jb)
      call apply_block(count, .true., .true., m-j0, n-j0-jb, jb, 1_i8, nv, nv*jb, wrk(me())%g, tau, lt, st, j0, &
           &           a, la, 1 + j0 + (j0+jb)*d, d, sa)
    enddo
    call scale_columns(count, m, n, a, la, d, sa, .false., wrk(me())%norm)
  end subroutine qr_factor_core

  !> The squares in qr_thread need entries far from the ends of the number range. first: a column whose largest entry is
  !> outside 1E-100 ... 1E100 is multiplied with a power of two; otherwise: its part of R gets the inverse factor. The
  !> reflectors do not depend on it. The factors stay in f between the two calls.
  subroutine scale_columns(count, m, n, a, la, lda, sa, first, f)
    integer, intent(in) :: count, m, n
    integer(i8), intent(in) :: la, lda, sa
    logical, intent(in) :: first
    complex(dp), intent(inout) :: a(la)
    real(dp), intent(inout) :: f(int(n,i8)*count)
    integer :: w, j, i
    integer(i8) :: o, bits, e
    real(dp) :: x
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, f) private(i, o, bits, e, x)
    do w = 0, count-1
      do j = 0, n-1
        o = 1 + w*sa + j*lda
        if (first) then
          bits = 0
          do i = 0, m-1
            bits = max(bits, transfer(abs(dble(a(o + i))), 0_i8), transfer(abs(aimag(a(o + i))), 0_i8))
          enddo
          e = 1023
          if (bits > 0 .and. bits < INFBITS) then
            x = transfer(bits, 0.d0)
            if (x < 1.d-100 .or. x > 1.d100) e = min(max(2046 - ishft(bits, -52), 1_i8), 2045_i8)
          endif
          x = transfer(ishft(e, 52), 0.d0)
          f(1 + j + w*int(n,i8)) = x
          if (e /= 1023) then
            do i = 0, m-1
              a(o + i) = cmplx(dble(a(o + i))*x, aimag(a(o + i))*x, dp)
            enddo
          endif
        else
          x = f(1 + j + w*int(n,i8))
          if (x < 1.d0 .or. x > 1.d0) then
            do i = 0, min(j, m-1)
              a(o + i) = cmplx(dble(a(o + i))/x, aimag(a(o + i))/x, dp)
            enddo
          endif
        endif
      enddo
    enddo
  end subroutine scale_columns

  !> Householder QR of the nb columns from i0 on in one launch, part of the block that starts at j0, one team per member: PANEL
  !> columns at a time (qr_thread), each panel then taken off the other ones of the nb columns (qr_rest).
  !> A panel is the columns i0..i0+ib-1 from row i0 on, the threads of the team share its rows.
  !> H_j = I - tau v v^H with H_j^H a_j = (beta, 0, ...), beta real (ZLARFG). The loop over the rows that applies H_j also adds
  !> up what column j+1 needs: a_(j+1)^H a_l to its right, v_l^H a_(j+1) to its left. Written out besides A and tau: the
  !> reflectors with unit diagonal and zeros in v (row and column 0 are j0, leading dimension nv, distance sv) and the
  !> products v_r^H v_j, r < j, in g(1 + r + QR_BLOCK*j + w*QR_BLOCK**2).
  subroutine qr_columns(count, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg)
    integer, intent(in) :: count, m, j0, i0, nb
    integer(i8), intent(in) :: la, lda, sa, lt, st, lv, nv, sv, lg
    complex(dp), intent(inout) :: a(la), tau(lt), v(lv), g(lg)
#ifndef OMP_FLAT_TEAMS
    integer :: w
    real(dp) :: tp(0:2*SLOTS*PANEL-1)          ! of the team: partial sums
#endif
#ifdef OMP_FLAT_TEAMS
    call grow_r(wrk(me())%sums, int(count,i8)*2*SLOTS*PANEL)
    call qr_flat(count, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, size(wrk(me())%sums,kind=i8), &
         &       wrk(me())%sums)
#else
    !$omp target teams distribute OMP_TEAM_LIMIT map(OMP_DEV_ALLOC: a, tau, v, g) private(tp)
    do w = 0, count-1
      !$omp parallel OMP_TEAM_THREADS
      call qr_team(w, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
      !$omp end parallel
    enddo
#endif
  end subroutine qr_columns

#ifdef OMP_FLAT_TEAMS
  !> qr_columns with one iteration per thread, see OMP_FLAT_TEAMS
  subroutine qr_flat(count, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, ls, sums)
    integer, intent(in) :: count, m, j0, i0, nb
    integer(i8), intent(in) :: la, lda, sa, lt, st, lv, nv, sv, lg, ls
    complex(dp), intent(inout) :: a(la), tau(lt), v(lv), g(lg)
    real(dp), intent(inout) :: sums(ls)
    integer :: w, id
    !$omp target teams distribute parallel do collapse(2) OMP_FLAT_TEAMS(count) map(OMP_DEV_ALLOC: a, tau, v, g, sums)
    do w = 0, count-1
      do id = 0, TEAM-1
        call qr_team(w, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, sums(1 + w*int(2*SLOTS*PANEL,i8)))
      enddo
    enddo
  end subroutine qr_flat
#endif

  !> What one thread of a team does in qr_columns for member w.
  subroutine qr_team(w, m, j0, i0, nb, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
    !$omp declare target
    integer, intent(in) :: w, m, j0, i0, nb
    integer(i8), intent(in) :: la, lda, sa, lt, st, lv, nv, sv, lg
    complex(dp), intent(inout) :: a(la), tau(lt), v(lv), g(lg)
    real(dp), intent(inout) :: tp(0:2*SLOTS*PANEL-1)
    integer :: p
    do p = i0, i0+nb-1, PANEL
      call qr_thread(w, m, j0, p, min(PANEL, i0+nb-p), a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
      if (p+PANEL < i0+nb) call qr_rest(w, m, j0, p, i0+nb-p-PANEL, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
    enddo
  end subroutine qr_team

  !> C <- (I - V T^H V^H) C for the nc < TEAM columns behind the panel of PANEL columns at i0, T given as in apply_block. A
  !> thread has a piece of a column: with more threads than columns the rows are cut into parts. The totals of a column are added
  !> up by all its threads. The loops over the reflectors have constant bounds for the registers, see qr_step.inc.
  subroutine qr_rest(w, m, j0, i0, nc, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    !$omp declare target
    integer, intent(in) :: w, m, j0, i0, nc
    integer(i8), intent(in) :: la, lda, sa, lt, st, lv, nv, sv, lg
    complex(dp), intent(inout) :: a(la)
    complex(dp), intent(in) :: tau(lt), v(lv), g(lg)
    real(dp), intent(inout) :: tp(0:2*SLOTS*PANEL-1)
    integer :: id, nt, parts, length, it, c, i, l, q, first, end_
    integer(i8) :: oc, og, ov
    real(dp) :: zr(0:PANEL-1), zi(0:PANEL-1), dr(0:PANEL-1), di(0:PANEL-1)
    real(dp) :: xr, xi, yr, yi
    nt = min(omp_get_num_threads(), TEAM)
    id = omp_get_thread_num()
    parts = max(1, nt/nc)
    length = (m-i0+parts-1)/parts
    og = 1 + w*int(QR_BLOCK*QR_BLOCK,i8)
    ov = 1 + w*sv + (i0-j0)*nv - j0
    OMP_FLUSH
    !$omp barrier
    if (id < nt) then
      do it = id, nc*parts-1, nt                 ! V^H C, part by part
        c = mod(it, nc)
        oc = 1 + w*sa + (i0+PANEL+c)*lda
        first = i0 + (it/nc)*length
        end_ = min(first+length, m) - 1
        do l = 0, PANEL-1
          zr(l) = 0.d0
          zi(l) = 0.d0
        enddo
        do i = first, end_
          yr = dble(a(oc + i))
          yi = aimag(a(oc + i))
          do l = 0, PANEL-1
            xr = dble(v(ov + i + l*nv))
            xi = aimag(v(ov + i + l*nv))
            zr(l) = zr(l) + xr*yr + xi*yi
            zi(l) = zi(l) + xr*yi - xi*yr
          enddo
        enddo
        do l = 0, PANEL-1
          tp(2*(l + PANEL*it)) = zr(l)
          tp(2*(l + PANEL*it)+1) = zi(l)
        enddo
      enddo
    endif
    OMP_FLUSH
    !$omp barrier
    if (id < nt) then
      do it = id, nc*parts-1, nt
        c = mod(it, nc)
        oc = 1 + w*sa + (i0+PANEL+c)*lda
        first = i0 + (it/nc)*length
        end_ = min(first+length, m) - 1
        do l = 0, PANEL-1
          zr(l) = 0.d0
          zi(l) = 0.d0
        enddo
        do q = 0, parts-1
          do l = 0, PANEL-1
            zr(l) = zr(l) + tp(2*(l + PANEL*(c + q*nc)))
            zi(l) = zi(l) + tp(2*(l + PANEL*(c + q*nc))+1)
          enddo
        enddo
        do l = 0, PANEL-1
          dr(l) = dble(tau(1 + w*st + i0+l))
          di(l) = -aimag(tau(1 + w*st + i0+l))
        enddo
        ! T^H by substitution with its inverse
        call solve_eight(0, PANEL, g, lg, og, int(QR_BLOCK,i8), 1_i8, -1.d0, dr, di, g, lg, 1_i8, 0_i8, zr, zi)
        do i = first, end_
          yr = dble(a(oc + i))
          yi = aimag(a(oc + i))
          do l = 0, PANEL-1
            xr = dble(v(ov + i + l*nv))
            xi = aimag(v(ov + i + l*nv))
            yr = yr - (xr*zr(l) - xi*zi(l))
            yi = yi - (xr*zi(l) + xi*zr(l))
          enddo
          a(oc + i) = cmplx(yr, yi, dp)
        enddo
      enddo
    endif
    OMP_FLUSH
    !$omp barrier
  end subroutine qr_rest

  !> What one thread of a team does for the panel at i0. A routine of its own: amdflang gives wrong values for private arrays
  !> of a parallel region (tested with 23.0), local arrays of a routine are right.
  subroutine qr_thread(w, m, j0, i0, ib, a, la, lda, sa, tau, lt, st, v, lv, nv, sv, g, lg, tp)
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    !$omp declare target
    integer, intent(in) :: w, m, j0, i0, ib
    integer(i8), intent(in) :: la, lda, sa, lt, st, lv, nv, sv, lg
    complex(dp), intent(inout) :: a(la), tau(lt), v(lv), g(lg)
    real(dp), intent(inout) :: tp(0:2*SLOTS*PANEL-1)
    integer :: i, l, k, d, id, nt, q
    integer(i8) :: o, og, ov
    real(dp) :: zr(0:PANEL-1), zi(0:PANEL-1), fr(0:PANEL-1), fi(0:PANEL-1), rr(0:PANEL-1), ri(0:PANEL-1)
    real(dp) :: ar, ai, beta, tr, ti, er, den, pr, pi, xr, xi, yr, yi
    nt = min(omp_get_num_threads(), TEAM)
    id = omp_get_thread_num()
    o = 1 + w*sa + i0*lda
    og = 1 + w*int(QR_BLOCK*QR_BLOCK,i8)
    ov = 1 + w*sv + (i0-j0)*nv - j0
    do l = 0, PANEL-1
      zr(l) = 0.d0
      zi(l) = 0.d0
    enddo
    if (id < nt) then
      do i = i0+1+id, m-1, nt
        yr = dble(a(o + i))
        yi = aimag(a(o + i))
        do l = 0, PANEL-1
          if (l < ib) then
            xr = dble(a(o + i + l*lda))
            xi = aimag(a(o + i + l*lda))
            zr(l) = zr(l) + yr*xr + yi*xi
            zi(l) = zi(l) + yr*xi - yi*xr
          endif
        enddo
      enddo
    endif
#define J_ 0
#include "qr_step.inc"
#define J_ 1
#include "qr_step.inc"
#define J_ 2
#include "qr_step.inc"
#define J_ 3
#include "qr_step.inc"
#define J_ 4
#include "qr_step.inc"
#define J_ 5
#include "qr_step.inc"
#define J_ 6
#include "qr_step.inc"
#define J_ 7
#include "qr_step.inc"
    OMP_FLUSH
    !$omp barrier
    if (id < nt) then
      do i = j0+id, m-1, nt
        do l = 0, ib-1
          if (i > i0+l) then
            v(ov + i + l*nv) = a(o + i + l*lda)
          elseif (i == i0+l) then
            v(ov + i + l*nv) = cmplx(1.d0, 0.d0, dp)
          else
            v(ov + i + l*nv) = cmplx(0.d0, 0.d0, dp)
          endif
        enddo
      enddo
    endif
  end subroutine qr_thread

  !> The reflectors j0..j0+jb-1 of A with unit diagonal and zeros ((m-j0) x jb) in wrk(me())%v, their products in wrk(me())%g
  subroutine block_reflector(count, m, j0, jb, a, la, lda, sa)
    integer, intent(in) :: count, m, j0, jb
    integer(i8), intent(in) :: la, lda, sa
    complex(dp), intent(in) :: a(la)
    call copy_reflectors(count, m-j0, jb, a, la, 1 + j0 + j0*lda, lda, sa, wrk(me())%v, size(wrk(me())%v,kind=i8), int(m-j0,i8)*jb)
    call reflector_products(count, m-j0, jb)
  end subroutine block_reflector

  !> G = V^H V of the nv x jb reflectors in wrk(me())%v
  subroutine reflector_products(count, nv, jb)
    integer, intent(in) :: count, nv, jb
    integer(i8) :: d
    d = nv
    call gemm_core(count, jb, jb, nv, (1.d0,0.d0), wrk(me())%v, size(wrk(me())%v,kind=i8), 1_i8, d*jb, d, 1_i8, -1.d0, &
         &         wrk(me())%v, size(wrk(me())%v,kind=i8), 1_i8, d*jb, 1_i8, d, 1.d0, (0.d0,0.d0), &
         &         wrk(me())%g, size(wrk(me())%g,kind=i8), 1_i8, int(QR_BLOCK*QR_BLOCK,i8), 1_i8, int(QR_BLOCK,i8))
  end subroutine reflector_products

  subroutine copy_reflectors(count, nv, jb, a, la, oa, lda, sa, v, lv, sv)
    integer, intent(in) :: count, nv, jb
    integer(i8), intent(in) :: la, oa, lda, sa, lv, sv
    complex(dp), intent(in) :: a(la)
    complex(dp), intent(inout) :: v(lv)
    integer :: w, p, i
    integer(i8) :: iv
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, v) private(iv)
    do w = 0, count-1
      do p = 0, jb-1
        do i = 0, nv-1
          iv = 1 + w*sv + p*int(nv,i8) + i
          if (i > p) then
            v(iv) = a(oa + w*sa + p*lda + i)
          else if (i == p) then
            v(iv) = cmplx(1.d0, 0.d0, dp)
          else
            v(iv) = cmplx(0.d0, 0.d0, dp)
          endif
        enddo
      enddo
    enddo
  end subroutine copy_reflectors

  !> C <- (I - V op(T) V^H) C (left; C is nv x nc) or C (I - V op(T) V^H) (right; C is nc x nv), op(T) = T^H if adj.
  !> H_j0 ... H_(j0+jb-1) = I - V T V^H; V starts at element ov of wrk(me())%v (leading dimension dv, distance sv), T is given by
  !> its inverse: 1/tau on the diagonal, the products g = V^H V above it. C starts at element oc.
  subroutine apply_block(count, left, adj, nv, nc, jb, ov, dv, sv, g, tau, lt, st, j0, c, lc, oc, ldc, sc)
    integer, intent(in) :: count, nv, nc, jb, j0
    logical, intent(in) :: left, adj
    integer(i8), intent(in) :: ov, dv, sv, lt, st, lc, oc, ldc, sc
    complex(dp), intent(in) :: g(int(count,i8)*QR_BLOCK*QR_BLOCK), tau(lt)
    complex(dp), intent(inout) :: c(lc)
    complex(dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)
    integer(i8), parameter :: u = 1
    integer(i8) :: lv, lw, sw, k
    if (nc <= 0) return
    lv = size(wrk(me())%v,kind=i8)
    lw = size(wrk(me())%w,kind=i8)
    sw = int(nc,i8)*jb
    if (left) then                             ! W (jb x nc) = V^H C, W = op(T) W, C = C - V W
      k = jb
      call gemm_core(count, jb, nc, nv, one, wrk(me())%v, lv, ov, sv, dv, u, -1.d0, c, lc, oc, sc, u, ldc, 1.d0, zero, &
           &         wrk(me())%w, lw, u, sw, u, k)
      call apply_t(count, nc, jb, adj, adj, g, size(g,kind=i8), tau, lt, st, j0, wrk(me())%w, lw, sw, u, k)
      call gemm_core(count, nv, nc, jb, -one, wrk(me())%v, lv, ov, sv, u, dv, 1.d0, wrk(me())%w, lw, u, sw, u, k, 1.d0, &
           &         one, c, lc, oc, sc, u, ldc)
    else                                       ! W (nc x jb) = C V, W = W op(T), C = C - W V^H
      k = nc
      call gemm_core(count, nc, jb, nv, one, c, lc, oc, sc, u, ldc, 1.d0, wrk(me())%v, lv, ov, sv, u, dv, 1.d0, zero, &
           &         wrk(me())%w, lw, u, sw, u, k)
      call apply_t(count, nc, jb, .not. adj, adj, g, size(g,kind=i8), tau, lt, st, j0, wrk(me())%w, lw, sw, k, u)
      call gemm_core(count, nc, nv, jb, -one, wrk(me())%w, lw, u, sw, u, k, 1.d0, wrk(me())%v, lv, ov, sv, dv, u, -1.d0, &
           &         one, c, lc, oc, sc, u, ldc)
    endif
  end subroutine apply_block

  !> Each of the nc vectors x(p) = w(1 + .. + c*dc + p*dp) of jb elements becomes op(T) x or x T by substitution with T^-1; one
  !> thread per vector. forward: from the first element on; conjugate: with conjugated numbers.
  subroutine apply_t(count, nc, jb, forward, conjugate, g, lg, tau, lt, st, j0, w, lw, sw, dq, dc)
    integer, intent(in) :: count, nc, jb, j0
    logical, intent(in) :: forward, conjugate
    integer(i8), intent(in) :: lg, lt, st, lw, sw, dq, dc
    complex(dp), intent(in) :: g(lg), tau(lt)
    complex(dp), intent(inout) :: w(lw)
    integer :: iw, c
    real(dp) :: sg
    sg = merge(-1.d0, 1.d0, conjugate)
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: g, tau, w)
    do iw = 0, count-1
      do c = 0, nc-1
        call apply_t_one(iw, c, jb, forward, sg, g, lg, tau, lt, st, j0, w, lw, sw, dq, dc)
      enddo
    enddo
  end subroutine apply_t

  !> Rows b..b+7 of L x = y for a lower triangular L of order n: element (s,q) is a(o + s*sp + q*sq), sg the sign of its imaginary
  !> part, d the inverses of its diagonal. The rows before b are done, x(ox + s*dx); y goes in and x comes out in yr, yi.
  !> Eight rows at a time with constant loop bounds: the loads overlap, where a loop over single elements waits for each, and
  !> no array of a thread is longer than eight. (A thread with more than 600 bytes of its own memory costs 0.2 ms per launch on
  !> the MI210: its runtime then allocates that memory for every launch.)
  subroutine solve_eight(b, n, a, la, o, sp, sq, sg, dr, di, x, lx, ox, dx, yr, yi)
    !$omp declare target
    integer, intent(in) :: b, n
    integer(i8), intent(in) :: la, o, sp, sq, lx, ox, dx
    complex(dp), intent(in) :: a(la), x(lx)
    real(dp), intent(in) :: sg, dr(0:7), di(0:7)
    real(dp), intent(inout) :: yr(0:7), yi(0:7)
    integer :: c, i, j
    integer(i8) :: r(0:7)
    real(dp) :: tr(0:7), ti(0:7), ur, ui
    do i = 0, 7                                ! rows behind the last one repeat it and are not used
      r(i) = o + min(b+i, n-1)*sp
    enddo
    do c = 0, b-1, 4
      do j = 0, 3
        ur = dble(x(ox + (c+j)*dx))
        ui = aimag(x(ox + (c+j)*dx))
        do i = 0, 7
          tr(i) = dble(a(r(i) + (c+j)*sq))
          ti(i) = sg*aimag(a(r(i) + (c+j)*sq))
        enddo
        do i = 0, 7
          yr(i) = yr(i) - (tr(i)*ur - ti(i)*ui)
          yi(i) = yi(i) - (tr(i)*ui + ti(i)*ur)
        enddo
      enddo
    enddo
#define J_ 0
#include "solve_step.inc"
#define J_ 1
#include "solve_step.inc"
#define J_ 2
#include "solve_step.inc"
#define J_ 3
#include "solve_step.inc"
#define J_ 4
#include "solve_step.inc"
#define J_ 5
#include "solve_step.inc"
#define J_ 6
#include "solve_step.inc"
#define J_ 7
#include "solve_step.inc"
  end subroutine solve_eight

  !> One iteration of apply_t; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  subroutine apply_t_one(iw, c, jb, forward, sg, g, lg, tau, lt, st, j0, w, lw, sw, dq, dc)
    !$omp declare target
    integer, intent(in) :: iw, c, jb, j0
    logical, intent(in) :: forward
    real(dp), intent(in) :: sg
    integer(i8), intent(in) :: lg, lt, st, lw, sw, dq, dc
    complex(dp), intent(in) :: g(lg), tau(lt)
    complex(dp), intent(inout) :: w(lw)
    integer :: b, i, p0, up
    integer(i8) :: ow, og, sp, sq, k
    real(dp) :: yr(0:7), yi(0:7), dr(0:7), di(0:7)
    up = merge(1, -1, forward)                 ! backward: the rows in reversed order
    p0 = merge(0, jb-1, forward)
    ow = 1 + iw*sw + c*dc + p0*dq
    og = 1 + iw*int(QR_BLOCK*QR_BLOCK,i8) + p0*int(QR_BLOCK+1,i8)
    sp = merge(QR_BLOCK, -1, forward)
    sq = merge(1, -QR_BLOCK, forward)
    k = 1 + iw*st + j0 + p0
    do b = 0, jb-1, 8
      do i = 0, 7
        yr(i) = dble(w(ow + min(b+i, jb-1)*up*dq))
        yi(i) = aimag(w(ow + min(b+i, jb-1)*up*dq))
        dr(i) = dble(tau(k + min(b+i, jb-1)*up))
        di(i) = sg*aimag(tau(k + min(b+i, jb-1)*up))
      enddo
      call solve_eight(b, jb, g, lg, og, sp, sq, sg, dr, di, w, lw, ow, up*dq, yr, yi)
      do i = 0, 7
        if (b+i < jb) w(ow + (b+i)*up*dq) = cmplx(yr(i), yi(i), dp)
      enddo
    enddo
  end subroutine apply_t_one

  !> The first n columns of Q = H_1 ... H_k of qr_factor_core (m x n, k = n) in q: blocks from the last to the first, each on
  !> the rows and columns that are not yet unit.
  subroutine qr_form_core(count, m, n, a, la, lda, sa, tau, lt, st, q, lq, ldq, sq)
    integer, intent(in) :: count, m, n, lda, ldq
    integer(i8), intent(in) :: la, sa, lt, st, lq, sq
    complex(dp), intent(in) :: a(la), tau(lt)
    complex(dp), intent(inout) :: q(lq)
    integer :: w, i, j, j0, jb
    integer(i8) :: d, nv
    d = ldq
    call reserve_reflector(m, n, count)
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: q)
    do w = 0, count-1
      do j = 0, n-1
        do i = 0, m-1
          q(1 + w*sq + j*d + i) = cmplx(merge(1.d0, 0.d0, i == j), 0.d0, dp)
        enddo
      enddo
    enddo
    do j0 = ((n-1)/QR_BLOCK)*QR_BLOCK, 0, -QR_BLOCK
      jb = min(QR_BLOCK, n - j0)
      nv = m - j0
      call block_reflector(count, m, j0, jb, a, la, int(lda,i8), sa)
      call apply_block(count, .true., .false., m-j0, n-j0, jb, 1_i8, nv, nv*jb, wrk(me())%g, tau, lt, st, j0, &
           &           q, lq, 1 + j0*(d+1), d, sq)
    enddo
  end subroutine qr_form_core

  !> C <- op(Q) C (left) or C op(Q) (right), Q = H_1 ... H_k from qr_factor_core, C is m x n
  subroutine qr_apply_core(count, left, adj, m, n, k, a, la, lda, sa, tau, lt, st, c, lc, ldc, sc)
    integer, intent(in) :: count, m, n, k, lda, ldc
    logical, intent(in) :: left, adj
    integer(i8), intent(in) :: la, sa, lt, st, lc, sc
    complex(dp), intent(in) :: a(la), tau(lt)
    complex(dp), intent(inout) :: c(lc)
    integer :: nq, nc, b, nblk, j0, jb
    integer(i8) :: oc
    nq = merge(m, n, left)
    nc = merge(n, m, left)
    call reserve_reflector(nq, nc, count)
    nblk = (k + QR_BLOCK - 1)/QR_BLOCK
    do b = 0, nblk-1
      j0 = b*QR_BLOCK                          ! Q^H C and C Q: first block first
      if (left .neqv. adj) j0 = (nblk-1-b)*QR_BLOCK
      jb = min(QR_BLOCK, k - j0)
      call block_reflector(count, nq, j0, jb, a, la, int(lda,i8), sa)
      if (left) then
        oc = 1 + j0
      else
        oc = 1 + int(j0,i8)*ldc
      endif
      call apply_block(count, left, adj, nq-j0, nc, jb, 1_i8, int(nq-j0,i8), int(nq-j0,i8)*jb, wrk(me())%g, tau, lt, st, j0, &
           &           c, lc, oc, int(ldc,i8), sc)
    enddo
  end subroutine qr_apply_core

  !> @brief la_zgeqrf on the device.
  logical function of_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(dp), intent(inout) :: a(lda,*)
    complex(dp), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    of_zgeqrf = .false.
    if (lwork == -1 .or. min(m, n) <= 0) return
    call geqrf_checked(m, n, a, lda, 0_i8, tau, 0_i8, 1, of_zgeqrf)
    if (of_zgeqrf) info = 0
  end function of_zgeqrf

  subroutine geqrf_checked(m, n, a, lda, sa, tau, st, count, done)
    integer, intent(in) :: m, n, lda, count
    integer(i8), intent(in) :: sa, st
    complex(dp), target, intent(inout) :: a(*), tau(*)
    logical, intent(out) :: done
    integer(i8) :: la, lt
    done = all_mapped('QR', [c_loc(a(1)), c_loc(tau(1))])
    if (.not. done) return
    la = last(m, n, lda, sa, count)
    lt = (count-1)*st + min(m, n)
    done = span('QR', count, [c_loc(a(la)), c_loc(tau(lt))])
    if (done) call qr_factor_core(count, m, n, a, la, lda, sa, tau, lt, st)
  end subroutine geqrf_checked

  !> @brief la_zgeqrf_batch on the device. A zero column gives tau = 0 and a zero diagonal, as in LAPACK.
  subroutine of_geqrf_batch(n, a, lda, sa, tau, st, count, info, method, columns)
    integer, intent(in) :: n, lda, count
    integer(i8), intent(in) :: sa, st
    complex(dp), target, intent(inout) :: a(*), tau(*)
    integer, intent(out) :: info(*), method
    integer, optional, intent(in) :: columns
    integer :: nc
    logical :: done
    nc = n
    if (present(columns)) nc = columns
    call need_device('QR')
    call geqrf_checked(n, nc, a, lda, sa, tau, st, count, done)
    method = LA_BATCH_UNAVAILABLE
    if (.not. done) return
    info(1:count) = 0
    method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_geqrf_batch

  !> @brief la_zungqr_batch on the device: the first n columns of Q, out of place.
  subroutine of_ungqr_batch(m, n, a, lda, sa, tau, st, q, ldq, sq, count, method)
    integer, intent(in) :: m, n, lda, ldq, count
    integer(i8), intent(in) :: sa, st, sq
    complex(dp), target, intent(in) :: a(*), tau(*)
    complex(dp), target, intent(inout) :: q(*)
    integer, intent(out) :: method
    integer(i8) :: la, lt, lq
    method = LA_BATCH_UNAVAILABLE
    call need_device('Q')
    if (.not. all_mapped('Q', [c_loc(a(1)), c_loc(tau(1)), c_loc(q(1))])) return
    la = last(m, n, lda, sa, count)
    lt = (count-1)*st + n
    lq = last(m, n, ldq, sq, count)
    if (.not. span('Q', count, [c_loc(a(la)), c_loc(tau(lt)), c_loc(q(lq))])) return
    call qr_form_core(count, m, n, a, la, lda, sa, tau, lt, st, q, lq, ldq, sq)
    method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_ungqr_batch

  !> @brief la_zunmqr on the device: both sides, op N or C.
  logical function of_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    character(len=1), intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc, lwork
    complex(dp), intent(in) :: a(lda,*), tau(*)
    complex(dp), intent(inout) :: c(ldc,*), work(*)
    integer, intent(out) :: info
    of_zunmqr = .false.
    if (lwork == -1 .or. min(m, n, k) <= 0) return
    call unmqr_checked(side, trans, m, n, k, a, lda, tau, c, ldc, of_zunmqr)
    if (of_zunmqr) info = 0
  end function of_zunmqr

  subroutine unmqr_checked(side, trans, m, n, k, a, lda, tau, c, ldc, done)
    character(len=1), intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc
    complex(dp), target, intent(in) :: a(*), tau(*)
    complex(dp), target, intent(inout) :: c(*)
    logical, intent(out) :: done
    logical :: left
    integer(i8) :: la, lc
    done = all_mapped('la_zunmqr', [c_loc(a(1)), c_loc(tau(1)), c_loc(c(1))])
    if (.not. done) return
    if (index('NnCc', trans) == 0) call of_fail('la_zunmqr: op must be N or C')
    left = index('Ll', side) > 0
    la = last(merge(m, n, left), k, lda, 0_i8, 1)
    lc = last(m, n, ldc, 0_i8, 1)
    done = span('la_zunmqr', 1, [c_loc(a(la)), c_loc(tau(k)), c_loc(c(lc))])
    call qr_apply_core(1, left, index('Cc', trans) > 0, m, n, k, a, la, lda, 0_i8, tau, int(k,i8), 0_i8, c, lc, ldc, 0_i8)
  end subroutine unmqr_checked

  ! ---------------------------------------------------------------- pre-pivoted QR

  !> @brief la_zqrpp on the device: column norms, order by counting, permutation and QR.
  !> @details One download: the n pivots, which are valid on the device and on the host afterwards. info = -101 (A unchanged)
  !> for a NaN or Inf entry, as the host variant.
  logical function of_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(dp), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipvt(*)
    complex(dp), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    of_zqrpp = .false.
    if (min(m, n) <= 0 .or. m < n) return
    call qrpp_checked(m, n, a, lda, ipvt, tau, info, of_zqrpp)
  end function of_zqrpp

  subroutine qrpp_checked(m, n, a, lda, ipvt, tau, info, done)
    integer, intent(in) :: m, n, lda
    complex(dp), target, intent(inout) :: a(*), tau(*)
    integer, target, intent(inout) :: ipvt(*)
    integer, intent(inout) :: info
    logical, intent(out) :: done
    integer(i8) :: la
    done = all_mapped('la_zqrpp', [c_loc(a(1)), c_loc(tau(1)), c_loc(ipvt(1))])
    if (.not. done) return
    la = last(m, n, lda, 0_i8, 1)
    done = span('la_zqrpp', 1, [c_loc(a(la)), c_loc(tau(n)), c_loc(ipvt(n))])
    call grow_r(wrk(me())%norm, int(n,i8))
    call column_norms(1, m, n, a, la, lda, 0_i8, wrk(me())%norm)
    call Offload_norm_order(1, n, wrk(me())%norm, ipvt)
    call Sync_to_host_i(n, ipvt)
    if (ipvt(1) == 0) then
      info = -101
      return
    endif
    call grow_c(wrk(me())%copy, int(m,i8)*n)
    call permute_columns(m, n, a, la, lda, ipvt, wrk(me())%copy, size(wrk(me())%copy,kind=i8))
    call qr_factor_core(1, m, n, a, la, lda, 0_i8, tau, int(n,i8), 0_i8)
    info = 0
  end subroutine qrpp_checked

  !> nrm(j,w) = 2-norm of column j, scaled with its largest entry; NaN if the column has a NaN or Inf entry (bit test)
  subroutine column_norms(count, m, n, a, la, lda, sa, nrm)
    integer, intent(in) :: count, m, n, lda
    integer(i8), intent(in) :: la, sa
    complex(dp), intent(in) :: a(la)
    real(dp), intent(inout) :: nrm(n,count)
    integer :: w, j, i
    integer(i8) :: o, bits, da
    real(dp) :: big, s, x
    da = lda
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, nrm) &
    !$omp& private(i, o, bits, big, s, x)
    do w = 1, count
      do j = 1, n
        o = (w-1)*sa + (j-1)*da
        bits = 0
        do i = 1, m
          bits = max(bits, transfer(abs(dble(a(o + i))), 0_i8), transfer(abs(aimag(a(o + i))), 0_i8))
        enddo
        if (bits >= INFBITS) then
          nrm(j,w) = transfer(NANBITS, 0.d0)
        else if (bits > 0) then
          big = transfer(bits, 0.d0)
          s = 0.d0
          do i = 1, m
            x = dble(a(o + i))/big
            s = s + x*x
            x = aimag(a(o + i))/big
            s = s + x*x
          enddo
          nrm(j,w) = big*sqrt(s)
        else
          nrm(j,w) = 0.d0
        endif
      enddo
    enddo
  end subroutine column_norms

  !> @brief Order of the columns by descending norm, equal norms in column order: the integers of la_qrpp_order.
  !> @details Each column counts the columns that come before it, so no sort and no host round trip is needed. A member with
  !> a NaN or Inf norm gets ipvt = 0 in every entry. Arrays of the device (mapped by the caller).
  subroutine Offload_norm_order(count, n, nrm, ipvt)
    integer, intent(in) :: count, n
    real(dp), intent(in) :: nrm(n,count)
    integer, intent(inout) :: ipvt(n,count)
    integer :: w, j, i, before, nf
    integer(i8) :: x, y
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: nrm, ipvt) &
    !$omp& private(i, before, nf, x, y)
    do w = 1, count
      do j = 1, n
        x = transfer(abs(nrm(j,w)), 0_i8)
        before = 0
        nf = 0
        do i = 1, n
          y = transfer(abs(nrm(i,w)), 0_i8)
          if (y >= INFBITS) nf = nf + 1
          if (y > x) before = before + 1
          if (i < j) then
            if (y == x) before = before + 1
          endif
        enddo
        if (nf > 0) then
          ipvt(j,w) = 0
        else
          ipvt(before+1,w) = j
        endif
      enddo
    enddo
  end subroutine Offload_norm_order

  !> A(:,j) <- A(:,ipvt(j))
  subroutine permute_columns(m, n, a, la, lda, ipvt, x, lx)
    integer, intent(in) :: m, n, lda, ipvt(n)
    integer(i8), intent(in) :: la, lx
    complex(dp), intent(inout) :: a(la), x(lx)
    integer :: i, j
    integer(i8) :: da
    da = lda
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, x, ipvt)
    do j = 1, n
      do i = 1, m
        x(i + (j-1)*int(m,i8)) = a(i + (ipvt(j)-1)*da)
      enddo
    enddo
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, x)
    do j = 1, n
      do i = 1, m
        a(i + (j-1)*da) = x(i + (j-1)*int(m,i8))
      enddo
    enddo
  end subroutine permute_columns

  ! ---------------------------------------------------------------- LU and inverse

  !> P A = L U for count m x n matrices; ipiv(k,w) and stat(w) as IPIV and INFO of ZGETRF. Blocks as in the QR.
  subroutine lu_core(count, m, n, a, la, lda, sa, ipiv, np, stat)
    integer, intent(in) :: count, m, n, lda, np
    integer(i8), intent(in) :: la, sa
    complex(dp), intent(inout) :: a(la)
    integer, intent(inout) :: ipiv(np,count), stat(count)
    integer :: j0, jb, i0, ib, w
    integer(i8) :: d
    d = lda
    !$omp target teams distribute parallel do OMP_TARGET_TL map(OMP_DEV_ALLOC: stat)
    do w = 1, count
      stat(w) = 0
    enddo
    do j0 = 0, np-1, QR_BLOCK
      jb = min(QR_BLOCK, np - j0)
      do i0 = j0, j0+jb-1, PANEL
        ib = min(PANEL, j0+jb - i0)
        call lu_panel(count, m, i0, ib, a, la, d, sa, ipiv, np, stat)
        call lu_rows(count, i0, ib, j0, i0+ib, j0+jb, a, la, d, sa, ipiv, np)
        call eliminate(i0, ib, j0+jb)
      enddo
      call lu_rows(count, j0, jb, 0, j0+jb, n, a, la, d, sa, ipiv, np)
      call eliminate(j0, jb, n)
    enddo
  contains
    !> A22 <- A22 - L21 U12 for the columns k+kb..nend-1
    subroutine eliminate(k, kb, nend)
      integer, intent(in) :: k, kb, nend
      if (min(m, nend) <= k+kb) return
      call gemm_core(count, m-k-kb, nend-k-kb, kb, (-1.d0,0.d0), a, la, 1+k+kb+k*d, sa, 1_i8, d, 1.d0, &
           &         a, la, 1+k+(k+kb)*d, sa, 1_i8, d, 1.d0, (1.d0,0.d0), a, la, 1+k+kb+(k+kb)*d, sa, 1_i8, d)
    end subroutine eliminate
  end subroutine lu_core

  !> LU of the columns i0..i0+ib-1 from row i0 on, ib <= PANEL, with row exchange inside the panel; one team per member, its
  !> threads share the rows. The loop over the rows that eliminates column j also looks for the pivot of column j+1: the largest
  !> |re| + |im|, of equal ones the first.
  subroutine lu_panel(count, m, i0, ib, a, la, lda, sa, ipiv, np, stat)
    integer, intent(in) :: count, m, i0, ib, np
    integer(i8), intent(in) :: la, lda, sa
    complex(dp), intent(inout) :: a(la)
    integer, intent(inout) :: ipiv(np,count), stat(count)
#ifdef OMP_FLAT_TEAMS
    call grow_r(wrk(me())%sums, int(count,i8)*2*(TEAM+TEAM/FAN))
    call lu_flat(count, m, i0, ib, a, la, lda, sa, ipiv, np, stat, size(wrk(me())%sums,kind=i8), wrk(me())%sums)
#else
    integer :: w
    ! of the team: largest entry found by a thread, by a group; behind them the rows
    real(dp) :: tp(0:2*(TEAM+TEAM/FAN)-1)
    !$omp target teams distribute OMP_TEAM_LIMIT map(OMP_DEV_ALLOC: a, ipiv, stat) private(tp)
    do w = 0, count-1
      !$omp parallel OMP_TEAM_THREADS
      call lu_thread(w, m, i0, ib, a, la, lda, sa, ipiv(1,w+1), np, stat(w+1), tp)
      !$omp end parallel
    enddo
#endif
  end subroutine lu_panel

#ifdef OMP_FLAT_TEAMS
  !> lu_panel with one iteration per thread, see OMP_FLAT_TEAMS
  subroutine lu_flat(count, m, i0, ib, a, la, lda, sa, ipiv, np, stat, ls, sums)
    integer, intent(in) :: count, m, i0, ib, np
    integer(i8), intent(in) :: la, lda, sa, ls
    complex(dp), intent(inout) :: a(la)
    integer, intent(inout) :: ipiv(np,count), stat(count)
    real(dp), intent(inout) :: sums(ls)
    integer :: w, id
    !$omp target teams distribute parallel do collapse(2) OMP_FLAT_TEAMS(count) map(OMP_DEV_ALLOC: a, ipiv, stat, sums)
    do w = 0, count-1
      do id = 0, TEAM-1
        call lu_thread(w, m, i0, ib, a, la, lda, sa, ipiv(1,w+1), np, stat(w+1), sums(1 + w*int(2*(TEAM+TEAM/FAN),i8)))
      enddo
    enddo
  end subroutine lu_flat
#endif

  !> What one thread of a team does in lu_panel for member w; see qr_thread.
  subroutine lu_thread(w, m, i0, ib, a, la, lda, sa, ipiv, np, stat, tp)
    use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    !$omp declare target
    integer, intent(in) :: w, m, i0, ib, np
    integer(i8), intent(in) :: la, lda, sa
    complex(dp), intent(inout) :: a(la)
    integer, intent(inout) :: ipiv(np), stat
    real(dp), intent(inout) :: tp(0:2*(TEAM+TEAM/FAN)-1)
    integer, parameter :: ROW = TEAM + TEAM/FAN     ! offset of the rows in tp
    integer :: i, l, k, d, id, nt, p, at
    integer(i8) :: o
    real(dp) :: ur(0:PANEL-1), ui(0:PANEL-1), rr(0:PANEL-1), ri(0:PANEL-1), xr(0:PANEL-1), xi(0:PANEL-1)
    real(dp) :: big, s, yr, yi, den, tr, ti
    logical :: more
    nt = min(omp_get_num_threads(), TEAM)
    id = omp_get_thread_num()
    o = 1 + w*sa + i0*lda
    big = -1.d0
    at = 0
    if (id < nt) then
      do i = i0+id, m-1, nt
        s = abs(dble(a(o + i))) + abs(aimag(a(o + i)))
        if (transfer(s, 0_i8) >= INFBITS) s = huge(s)      ! NaN and Inf are pivots before every number
        if (s > big) then
          big = s
          at = i
        endif
      enddo
    endif
#define J_ 0
#include "lu_step.inc"
#define J_ 1
#include "lu_step.inc"
#define J_ 2
#include "lu_step.inc"
#define J_ 3
#include "lu_step.inc"
#define J_ 4
#include "lu_step.inc"
#define J_ 5
#include "lu_step.inc"
#define J_ 6
#include "lu_step.inc"
#define J_ 7
#include "lu_step.inc"
  end subroutine lu_thread

  !> The row exchanges k..k+kb-1 in the columns c1..k-1 and c2..c3-1; of the latter also U12 = L11^-1 A12. One thread per column.
  subroutine lu_rows(count, k, kb, c1, c2, c3, a, la, lda, sa, ipiv, np)
    integer, intent(in) :: count, k, kb, c1, c2, c3, np
    integer(i8), intent(in) :: la, lda, sa
    complex(dp), intent(inout) :: a(la)
    integer, intent(in) :: ipiv(np,count)
    integer :: w, c, nl, nc
    nl = k - c1
    nc = nl + max(c3-c2, 0)
    if (nc <= 0) return
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, ipiv)
    do w = 0, count-1
      do c = 0, nc-1
        call lu_rows_one(w, c, nl, k, kb, c1, c2, a, la, lda, sa, ipiv, np)
      enddo
    enddo
  end subroutine lu_rows

  !> One iteration of lu_rows; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  subroutine lu_rows_one(w, c, nl, k, kb, c1, c2, a, la, lda, sa, ipiv, np)
    !$omp declare target
    integer, intent(in) :: w, c, nl, k, kb, c1, c2, np
    integer(i8), intent(in) :: la, lda, sa
    complex(dp), intent(inout) :: a(la)
    integer, intent(in) :: ipiv(np,*)
    integer :: b, i, j, p
    integer(i8) :: o
    real(dp) :: yr(0:7), yi(0:7), dr(0:7), di(0:7), tr, ti
    o = 1 + w*sa + merge(c1 + c, c2 + c - nl, c < nl)*lda + k
    do i = 0, 7
      dr(i) = 1.d0
      di(i) = 0.d0
    enddo
    do b = 0, kb-1, 8
      do i = 0, 7
        yr(i) = dble(a(o + min(b+i, kb-1)))
        yi(i) = aimag(a(o + min(b+i, kb-1)))
      enddo
      do j = 0, 7                              ! the exchanges of these rows; no variable index into yr, yi: they are registers
        if (b+j < kb) then
          p = ipiv(k+b+j+1,w+1) - 1 - k - b
          if (p > 7 .or. p > kb-1-b) then
            tr = dble(a(o + b + p))
            ti = aimag(a(o + b + p))
            a(o + b + p) = cmplx(yr(j), yi(j), dp)
            yr(j) = tr
            yi(j) = ti
          else
            do i = j+1, 7
              if (i == p) then
                tr = yr(i)
                ti = yi(i)
                yr(i) = yr(j)
                yi(i) = yi(j)
                yr(j) = tr
                yi(j) = ti
              endif
            enddo
          endif
        endif
      enddo
      if (c >= nl) call solve_eight(b, kb, a, la, 1 + w*sa + k + k*lda, 1_i8, lda, 1.d0, dr, di, a, la, o, 1_i8, yr, yi)
      do i = 0, 7
        if (b+i < kb) a(o + b + i) = cmplx(yr(i), yi(i), dp)
      enddo
    enddo
  end subroutine lu_rows_one

  !> The order perm of the rows after the exchanges ipiv of an LU; stat = the first zero diagonal element of U, else 0.
  subroutine lu_row_order(count, n, a, la, lda, sa, ipiv, perm, stat)
    integer, intent(in) :: count, n, lda
    integer(i8), intent(in) :: la, sa
    complex(dp), intent(in) :: a(la)
    integer, intent(in) :: ipiv(n,count)
    integer, intent(inout) :: perm(n,count), stat(count)
    integer :: w, i, j, p
    integer(i8) :: o, d
    d = lda
    !$omp target teams distribute parallel do OMP_TARGET_TL map(OMP_DEV_ALLOC: a, ipiv, perm, stat) private(i, j, p, o)
    do w = 1, count
      stat(w) = 0
      do i = 1, n
        perm(i,w) = i
        o = (w-1)*sa + (i-1)*d + i
        if (stat(w) == 0) then
          if (dble(a(o)) == 0.d0 .and. aimag(a(o)) == 0.d0) stat(w) = i
        endif
      enddo
      do i = 1, n
        p = ipiv(i,w)
        j = perm(i,w)
        perm(i,w) = perm(p,w)
        perm(p,w) = j
      enddo
    enddo
  end subroutine lu_row_order

  !> C = inverse of A from its LU
  subroutine inverse_core(count, n, a, la, lda, sa, ipiv, c, lc, ldc, sc, perm, stat)
    integer, intent(in) :: count, n, lda, ldc
    integer(i8), intent(in) :: la, sa, lc, sc
    complex(dp), intent(in) :: a(la)
    integer, intent(in) :: ipiv(n,count)
    complex(dp), intent(inout) :: c(lc)
    integer, intent(inout) :: perm(n,count), stat(count)
    integer :: w, i, j
    integer(i8) :: o, dc
    dc = ldc
    call lu_row_order(count, n, a, la, lda, sa, ipiv, perm, stat)
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: c, perm) private(o)
    do w = 1, count
      do j = 1, n
        do i = 1, n
          o = (w-1)*sc + (j-1)*dc + i
          if (perm(i,w) == j) then
            c(o) = cmplx(1.d0, 0.d0, dp)
          else
            c(o) = cmplx(0.d0, 0.d0, dp)
          endif
        enddo
      enddo
    enddo
    call trsm_op(count, 'L', 'L', 'N', 'U', n, n, a, lda, sa, c, ldc, sc)
    call trsm_op(count, 'L', 'U', 'N', 'N', n, n, a, lda, sa, c, ldc, sc)
  end subroutine inverse_core

  !> C = A^-1 B for nr right-hand sides from the LU of A
  subroutine solve_core(count, n, nr, a, la, lda, sa, ipiv, b, lb, ldb, sb, c, lc, ldc, sc, perm, stat)
    integer, intent(in) :: count, n, nr, lda, ldb, ldc
    integer(i8), intent(in) :: la, sa, lb, sb, lc, sc
    complex(dp), intent(in) :: a(la), b(lb)
    integer, intent(in) :: ipiv(n,count)
    complex(dp), intent(inout) :: c(lc)
    integer, intent(inout) :: perm(n,count), stat(count)
    integer :: w, i, j
    integer(i8) :: db, dc
    db = ldb
    dc = ldc
    call lu_row_order(count, n, a, la, lda, sa, ipiv, perm, stat)
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: b, c, perm)
    do w = 1, count
      do j = 1, nr
        do i = 1, n
          c((w-1)*sc + (j-1)*dc + i) = b((w-1)*sb + (j-1)*db + perm(i,w))
        enddo
      enddo
    enddo
    call trsm_op(count, 'L', 'L', 'N', 'U', n, nr, a, lda, sa, c, ldc, sc)
    call trsm_op(count, 'L', 'U', 'N', 'N', n, nr, a, lda, sa, c, ldc, sc)
  end subroutine solve_core

  !> @brief la_zgetrf on the device; info as ZGETRF (one integer comes back).
  logical function of_zgetrf(m, n, a, lda, ipiv, info)
    integer, intent(in) :: m, n, lda
    complex(dp), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*), info
    integer :: status(1)
    of_zgetrf = .false.
    if (min(m, n) <= 0) return
    call getrf_checked(m, n, a, lda, 0_i8, ipiv, 1, status, of_zgetrf)
    if (of_zgetrf) info = status(1)
  end function of_zgetrf

  subroutine getrf_checked(m, n, a, lda, sa, ipiv, count, info, done)
    integer, intent(in) :: m, n, lda, count
    integer(i8), intent(in) :: sa
    complex(dp), target, intent(inout) :: a(*)
    integer, target, intent(inout) :: ipiv(*)
    integer, intent(inout) :: info(*)
    logical, intent(out) :: done
    integer(i8) :: la
    integer :: np
    done = all_mapped('LU', [c_loc(a(1)), c_loc(ipiv(1))])
    if (.not. done) return
    la = last(m, n, lda, sa, count)
    np = min(m, n)
    done = span('LU', count, [c_loc(a(la)), c_loc(ipiv(np*count))])
    if (.not. done) return
    call grow_i(wrk(me())%stat, int(count,i8))
    call lu_core(count, m, n, a, la, lda, sa, ipiv, np, wrk(me())%stat)
    call Sync_to_host_i(count, wrk(me())%stat)
    info(1:count) = wrk(me())%stat(1:count)
  end subroutine getrf_checked

  !> @brief la_zgetri on the device (solve with the unit matrix, then copied into A).
  logical function of_zgetri(n, a, lda, ipiv, work, lwork, info)
    integer, intent(in) :: n, lda, lwork
    complex(dp), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(dp), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer :: status(1)
    of_zgetri = .false.
    if (lwork == -1 .or. n <= 0) return
    call getri_checked(n, a, lda, ipiv, status, of_zgetri)
    if (of_zgetri) info = status(1)
  end function of_zgetri

  subroutine getri_checked(n, a, lda, ipiv, info, done)
    integer, intent(in) :: n, lda
    complex(dp), target, intent(inout) :: a(*)
    integer, target, intent(in) :: ipiv(*)
    integer, intent(inout) :: info(1)
    logical, intent(out) :: done
    integer(i8) :: la
    done = all_mapped('la_zgetri', [c_loc(a(1)), c_loc(ipiv(1))])
    if (.not. done) return
    la = last(n, n, lda, 0_i8, 1)
    done = span('la_zgetri', 1, [c_loc(a(la)), c_loc(ipiv(n))])
    call grow_c(wrk(me())%copy, int(n,i8)*n)
    call grow_i(wrk(me())%perm, int(n,i8))
    call grow_i(wrk(me())%stat, 1_i8)
    call inverse_core(1, n, a, la, lda, 0_i8, ipiv, wrk(me())%copy, int(n,i8)*n, n, 0_i8, wrk(me())%perm, wrk(me())%stat)
    call Sync_to_host_i(1, wrk(me())%stat)
    info(1) = wrk(me())%stat(1)
    if (info(1) == 0) call copy_square(n, wrk(me())%copy, a, la, lda)
  end subroutine getri_checked

  subroutine copy_square(n, x, a, la, lda)
    integer, intent(in) :: n, lda
    integer(i8), intent(in) :: la
    complex(dp), intent(in) :: x(n,n)
    complex(dp), intent(inout) :: a(la)
    integer :: i, j
    integer(i8) :: d
    d = lda
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL map(OMP_DEV_ALLOC: a, x)
    do j = 1, n
      do i = 1, n
        a(i + (j-1)*d) = x(i,j)
      enddo
    enddo
  end subroutine copy_square

  !> @brief la_zgetrf_batch on the device: a singular member keeps its own positive info.
  subroutine of_getrf_batch(n, a, lda, sa, ipiv, count, info, method)
    integer, intent(in) :: n, lda, count
    integer(i8), intent(in) :: sa
    complex(dp), target, intent(inout) :: a(*)
    integer, target, intent(out) :: ipiv(*)
    integer, intent(out) :: info(*), method
    logical :: done
    call need_device('LU')
    call getrf_checked(n, n, a, lda, sa, ipiv, count, info, done)
    method = LA_BATCH_UNAVAILABLE
    if (done) method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_getrf_batch

  !> @brief la_zgetrs_batch on the device, out of place.
  subroutine of_getrs_batch(n, nr, a, lda, sa, ipiv, b, ldb, sb, c, ldc, sc, count, info, method)
    integer, intent(in) :: n, nr, lda, ldb, ldc, count
    integer, target, intent(in) :: ipiv(*)
    integer(i8), intent(in) :: sa, sb, sc
    complex(dp), target, intent(in) :: a(*), b(*)
    complex(dp), target, intent(inout) :: c(*)
    integer, intent(out) :: info(*), method
    integer(i8) :: la, lb, lc
    method = LA_BATCH_UNAVAILABLE
    call need_device('solve')
    if (.not. all_mapped('solve', [c_loc(a(1)), c_loc(ipiv(1)), c_loc(b(1)), c_loc(c(1))])) return
    la = last(n, n, lda, sa, count)
    lb = last(n, nr, ldb, sb, count)
    lc = last(n, nr, ldc, sc, count)
    if (.not. span('solve', count, [c_loc(a(la)), c_loc(ipiv(n*count)), c_loc(b(lb)), c_loc(c(lc))])) return
    call grow_i(wrk(me())%perm, int(n,i8)*count)
    call grow_i(wrk(me())%stat, int(count,i8))
    call solve_core(count, n, nr, a, la, lda, sa, ipiv, b, lb, ldb, sb, c, lc, ldc, sc, wrk(me())%perm, wrk(me())%stat)
    call Sync_to_host_i(count, wrk(me())%stat)
    info(1:count) = wrk(me())%stat(1:count)
    method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_getrs_batch

  !> @brief la_zgetri_batch on the device, out of place.
  subroutine of_getri_batch(n, a, lda, sa, ipiv, c, ldc, sc, count, info, method)
    integer, intent(in) :: n, lda, ldc, count
    integer, target, intent(in) :: ipiv(*)
    integer(i8), intent(in) :: sa, sc
    complex(dp), target, intent(in) :: a(*)
    complex(dp), target, intent(inout) :: c(*)
    integer, intent(out) :: info(*), method
    integer(i8) :: la, lc
    method = LA_BATCH_UNAVAILABLE
    call need_device('inverse')
    if (.not. all_mapped('inverse', [c_loc(a(1)), c_loc(ipiv(1)), c_loc(c(1))])) return
    la = last(n, n, lda, sa, count)
    lc = last(n, n, ldc, sc, count)
    if (.not. span('inverse', count, [c_loc(a(la)), c_loc(ipiv(n*count)), c_loc(c(lc))])) return
    call grow_i(wrk(me())%perm, int(n,i8)*count)
    call grow_i(wrk(me())%stat, int(count,i8))
    call inverse_core(count, n, a, la, lda, sa, ipiv, c, lc, ldc, sc, wrk(me())%perm, wrk(me())%stat)
    call Sync_to_host_i(count, wrk(me())%stat)
    info(1:count) = wrk(me())%stat(1:count)
    method = merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, count == 1)
  end subroutine of_getri_batch
end module linalg_offload_mod
