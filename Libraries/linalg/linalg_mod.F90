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
!> Thin wrappers around the BLAS and LAPACK routines used by the QMC core.
!>
!> @details
!> Each la_<name> has exactly the argument list of the reference routine
!> <name> and does nothing but call it, so results are identical to a direct
!> call. The QMC code calls these wrappers instead of the vendor library.
!> The module has no vendor code: a GPU backend of Libraries/accelerate/backends/ installs its device variants in
!> the device table (la_set_device, called by Accel_init of accelerate_mod). A la_* routine with a device variant
!> first asks it; the variant runs on the device and returns .true. when the operands are there, else .false. and the
!> host call below runs. Without an installed table (GPU=none, GPU=host, the analysis programs) every call is the
!> host call. In a GPU build a routine of the table without an installed variant stops on mapped operands
!> (la_set_mapped_probe). Expected placement in a device backend:
!>  - device: the BLAS routines, zgetrf/zgetrs/zgetri;
!>  - host only (no GPU version in oneMKL): zgeqp3, zungqr, zgesvd, zheev, zgeev;
!>  - auxiliary (zlaset, zlapmr, zlapmt): simple loops, to be offloaded as kernels.
!> Unlike the implicit interface of an external routine, the interfaces
!> here are checked by the compiler (types, ranks, intents).
!--------------------------------------------------------------------
module linalg_mod
  use iso_c_binding, only: c_loc, c_f_pointer, c_ptr
  use iso_fortran_env, only: int64, error_unit
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  implicit none
  private
  public :: la_dznrm2, la_zqrpp, la_zgemm, la_zgemm_cr, la_zhemm, la_ztrsm, la_ztrmm, la_zgemv, la_zgeru, la_zscal, la_zcopy, &
       &    la_zlacpy, la_zgetrf, la_zgetrs, la_zpotrf, la_zgetri, la_zgeqrf, la_zgeqp3, la_zungqr, la_zunmqr, &
       &    la_zlaset, la_zlapmr, la_zlapmt, la_zgesvd, la_zheev, la_zgeev, &
       &    la_device_sync, la_device_finalize
  public :: la_set_mapped_probe, la_mapped_if
  public :: la_concurrent, la_device_t, la_set_device, la_not_finite, la_qrpp_order
  public :: la_dev_zgemm_if, la_dev_zgemm_cr_if, la_dev_ztrsm_if, la_dev_zgetrf_if, la_dev_zgetri_if, la_dev_zgeqrf_if, &
       &    la_dev_zunmqr_if, la_dev_zqrpp_if, la_dev_call_if

  public :: la_zgemm_batch, la_ztrsm_batch, la_zgeqrf_batch, la_zungqr_batch, la_zgetrf_batch, la_zgetri_batch, la_zgetrs_batch
  public :: la_zgemm_grid, la_grid_min
  public :: la_batch_workspace, la_batch_reserve, la_batch_available, la_decompose_q_members
  integer, parameter, public :: LA_BATCH_INVALID=-2, LA_BATCH_UNAVAILABLE=-1, LA_BATCH_EMPTY=0
  integer, parameter, public :: LA_BATCH_SINGLE=1, LA_BATCH_HOST=2, LA_BATCH_GROUP=3

  abstract interface
    integer(int64) function batch_workspace_if(count,n,doubled_qr)
      import :: int64
      integer, intent(in) :: count
      integer, optional, intent(in) :: n
      logical, optional, intent(in) :: doubled_qr
    end function
    subroutine batch_reserve_if(count,n,doubled_qr)
      integer, intent(in) :: count
      integer, optional, intent(in) :: n
      logical, optional, intent(in) :: doubled_qr
    end subroutine
    subroutine batch_gemm_if(ta,tb,m,n,k,alpha,a,lda,sa,b,ldb,sb,beta,c,ldc,sc,count,method)
      import :: int64
      character, intent(in) :: ta,tb
      integer, intent(in) :: m,n,k,lda,ldb,ldc,count
      integer(int64), intent(in) :: sa,sb,sc
      complex(kind=kind(0.d0)), target, intent(in) :: alpha,beta,a(*),b(*)
      complex(kind=kind(0.d0)), target, intent(inout) :: c(*)
      integer, intent(out) :: method
    end subroutine
    subroutine batch_trsm_if(side,trans,n,a,lda,sa,b,ldb,sb,count,method)
      import :: int64
      character, intent(in) :: side,trans
      integer, intent(in) :: n,lda,ldb,count
      integer(int64), intent(in) :: sa,sb
      complex(kind=kind(0.d0)), target, intent(in) :: a(*)
      complex(kind=kind(0.d0)), target, intent(inout) :: b(*)
      integer, intent(out) :: method
    end subroutine
    subroutine batch_geqrf_if(n,a,lda,sa,tau,st,count,info,method,columns)
      import :: int64
      integer, intent(in) :: n,lda,count
      integer(int64), intent(in) :: sa,st
      complex(kind=kind(0.d0)), target, intent(inout) :: a(*),tau(*)
      integer, intent(out) :: info(*),method
      integer, optional, intent(in) :: columns
    end subroutine
    subroutine batch_ungqr_if(m,n,a,lda,sa,tau,st,q,ldq,sq,count,method)
      import :: int64
      integer, intent(in) :: m,n,lda,ldq,count
      integer(int64), intent(in) :: sa,st,sq
      complex(kind=kind(0.d0)), target, intent(in) :: a(*),tau(*)
      complex(kind=kind(0.d0)), target, intent(inout) :: q(*)
      integer, intent(out) :: method
    end subroutine
    subroutine batch_getrf_if(n,a,lda,sa,ipiv,count,info,method)
      import :: int64
      integer, intent(in) :: n,lda,count
      integer(int64), intent(in) :: sa
      complex(kind=kind(0.d0)), target, intent(inout) :: a(*)
      integer, target, intent(out) :: ipiv(*)
      integer, intent(out) :: info(*),method
    end subroutine
    subroutine batch_getri_if(n,a,lda,sa,ipiv,c,ldc,sc,count,info,method)
      import :: int64
      integer, intent(in) :: n,lda,ldc,count
      integer, target, intent(in) :: ipiv(*)
      integer(int64), intent(in) :: sa,sc
      complex(kind=kind(0.d0)), target, intent(in) :: a(*)
      complex(kind=kind(0.d0)), target, intent(inout) :: c(*)
      integer, intent(out) :: info(*),method
    end subroutine
    subroutine batch_getrs_if(n,nr,a,lda,sa,ipiv,b,ldb,sb,c,ldc,sc,count,info,method)
      import :: int64
      integer, intent(in) :: n,nr,lda,ldb,ldc,count
      integer, target, intent(in) :: ipiv(*)
      integer(int64), intent(in) :: sa,sb,sc
      complex(kind=kind(0.d0)), target, intent(in) :: a(*),b(*)
      complex(kind=kind(0.d0)), target, intent(inout) :: c(*)
      integer, intent(out) :: info(*),method
    end subroutine
  end interface
  logical :: partial_batch=.false.

  !> Interfaces of the device variants: the argument list of the la_* routine; .true. = done on the device.
  abstract interface
    logical function la_dev_zgemm_if(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
      character(len=1), intent(in) :: transa, transb
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      complex(kind=kind(0.d0)), intent(in) :: alpha, beta
      complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
      complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    end function la_dev_zgemm_if
    logical function la_dev_zgemm_cr_if(m, n, k, a, lda, b, ldb, c, ldc)
      integer, intent(in) :: m, n, k, lda, ldb, ldc
      complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
      real(kind=kind(0.d0)), intent(in) :: b(ldb,*)
      complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    end function la_dev_zgemm_cr_if
    logical function la_dev_ztrsm_if(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
      character(len=1), intent(in) :: side, uplo, transa, diag
      integer, intent(in) :: m, n, lda, ldb
      complex(kind=kind(0.d0)), intent(in) :: alpha
      complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
      complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    end function la_dev_ztrsm_if
    logical function la_dev_zgetrf_if(m, n, a, lda, ipiv, info)
      integer, intent(in) :: m, n, lda
      complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
      integer, intent(out) :: ipiv(*), info
    end function la_dev_zgetrf_if
    logical function la_dev_zgetri_if(n, a, lda, ipiv, work, lwork, info)
      integer, intent(in) :: n, lda, lwork
      complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
      integer, intent(in) :: ipiv(*)
      complex(kind=kind(0.d0)), intent(inout) :: work(*)
      integer, intent(out) :: info
    end function la_dev_zgetri_if
    logical function la_dev_zgeqrf_if(m, n, a, lda, tau, work, lwork, info)
      integer, intent(in) :: m, n, lda, lwork
      complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
      complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
      integer, intent(out) :: info
    end function la_dev_zgeqrf_if
    logical function la_dev_zunmqr_if(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
      character(len=1), intent(in) :: side, trans
      integer, intent(in) :: m, n, k, lda, ldc, lwork
      complex(kind=kind(0.d0)), intent(in) :: a(lda,*), tau(*)
      complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*), work(*)
      integer, intent(out) :: info
    end function la_dev_zunmqr_if
    logical function la_dev_zqrpp_if(m, n, a, lda, ipvt, tau, work, lwork, info)
      integer, intent(in) :: m, n, lda, lwork
      complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
      integer, intent(out) :: ipvt(*)
      complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
      integer, intent(out) :: info
    end function la_dev_zqrpp_if
    subroutine la_dev_call_if()
    end subroutine la_dev_call_if
    !> Products of la_zgemm_grid on the device
    subroutine la_dev_grid_if(ta, tb, m, n, k, a, lda, sa, sa2, b, ldb, sb, sb2, c, ldc, sc, sc2, count, count2)
      import :: int64
      character, intent(in) :: ta, tb
      integer, intent(in) :: m, n, k, lda, ldb, ldc, count, count2
      integer(int64), intent(in) :: sa, sa2, sb, sb2, sc, sc2
      complex(kind=kind(0.d0)), intent(in), target :: a(*), b(*)
      complex(kind=kind(0.d0)), intent(inout), target :: c(*)
    end subroutine la_dev_grid_if
    !> .true. if the address belongs to data mapped on an offload device (never for the host as default device)
    logical function la_mapped_if(p)
      import :: c_ptr
      type(c_ptr), intent(in) :: p
    end function la_mapped_if
  end interface

  !> The device table: one optional variant per la_* routine (component = routine name without la_z: nvfortran 26.11
  !> confuses a component named zgemm with `external :: zgemm`), plus the synchronisation point and the end of run.
  logical, save :: dev_concurrent = .true.
  type :: la_device_t
    logical :: concurrent = .false.                        !< several host threads may call the table at the same time
    procedure(la_dev_zgemm_if),    pointer, nopass :: gemm => null()
    procedure(la_dev_zgemm_cr_if), pointer, nopass :: gemm_cr => null()
    procedure(la_dev_ztrsm_if),    pointer, nopass :: trsm => null()
    procedure(la_dev_zgetrf_if),   pointer, nopass :: getrf => null()
    procedure(la_dev_zgetri_if),   pointer, nopass :: getri => null()
    procedure(la_dev_zgeqrf_if),   pointer, nopass :: geqrf => null()
    procedure(la_dev_zunmqr_if),   pointer, nopass :: unmqr => null()
    ! Optional width-one operation for forming the new U of each resident member.
    procedure(la_dev_zunmqr_if),   pointer, nopass :: decompose_unmqr => null()
    procedure(la_dev_zqrpp_if),    pointer, nopass :: qrpp => null()
    procedure(la_dev_call_if),     pointer, nopass :: sync => null()
    procedure(la_dev_call_if),     pointer, nopass :: finalize => null()
    procedure(batch_gemm_if), pointer, nopass :: batch_gemm => null()
    procedure(batch_trsm_if), pointer, nopass :: batch_trsm => null()
    procedure(batch_geqrf_if), pointer, nopass :: batch_geqrf => null()
    procedure(batch_ungqr_if), pointer, nopass :: batch_ungqr => null()     ! optional
    procedure(batch_getrf_if), pointer, nopass :: batch_getrf => null()
    procedure(batch_getri_if), pointer, nopass :: batch_getri => null()
    procedure(batch_getrs_if), pointer, nopass :: batch_getrs => null()     ! optional
    procedure(batch_workspace_if), pointer, nopass :: batch_workspace => null()
    procedure(batch_reserve_if), pointer, nopass :: batch_reserve => null()
    procedure(la_dev_grid_if), pointer, nopass :: gemm_grid => null()        ! optional, with grid_min
    real(kind=kind(0.d0)) :: grid_min = huge(1.d0)        !< products m n k of one member from which gemm_grid beats a loop nest
  end type la_device_t

  ! the installed table, as plain procedure pointers (gfortran 16 rejects a function reference through a pointer
  ! component with an assumed-size actual argument)
  procedure(batch_gemm_if), pointer :: dev_batch_gemm => null()
  procedure(batch_trsm_if), pointer :: dev_batch_trsm => null()
  procedure(batch_geqrf_if), pointer :: dev_batch_geqrf => null()
  procedure(batch_ungqr_if), pointer :: dev_batch_ungqr => null()
  procedure(batch_getrf_if), pointer :: dev_batch_getrf => null()
  procedure(batch_getri_if), pointer :: dev_batch_getri => null()
  procedure(batch_getrs_if), pointer :: dev_batch_getrs => null()
  procedure(la_dev_grid_if), pointer :: dev_gemm_grid => null()
  real(kind=kind(0.d0)), save :: dev_grid_min = huge(1.d0)
  procedure(batch_workspace_if), pointer :: dev_batch_workspace => null()
  procedure(batch_reserve_if), pointer :: dev_batch_reserve => null()
  procedure(la_dev_zgemm_if), pointer :: dev_zgemm => null()
  procedure(la_dev_zgemm_cr_if), pointer :: dev_zgemm_cr => null()
  procedure(la_dev_ztrsm_if), pointer :: dev_ztrsm => null()
  procedure(la_dev_zgetrf_if), pointer :: dev_zgetrf => null()
  procedure(la_dev_zgetri_if), pointer :: dev_zgetri => null()
  procedure(la_dev_zgeqrf_if), pointer :: dev_zgeqrf => null()
  procedure(la_dev_zunmqr_if), pointer :: dev_zunmqr => null()
  procedure(la_dev_zunmqr_if), pointer :: dev_decompose_unmqr => null()
  procedure(la_dev_zqrpp_if), pointer :: dev_zqrpp => null()
  procedure(la_dev_call_if), pointer :: dev_sync => null()
  procedure(la_dev_call_if), pointer :: dev_finalize => null()
  procedure(la_mapped_if), pointer :: mapped_probe => null()   ! GPU builds only (Accel_init)
contains
  !> @brief Installs the test "is this address mapped on the device" (Accel_init of a GPU build).
  !> @details With it, a la_* routine that has a slot in the device table but no installed variant stops when an operand
  !> is mapped: the host call would read the host copy, which may be stale, and leave the device copy unchanged.
  !> Without a probe (GPU=none, analysis) nothing is tested.
  subroutine la_set_mapped_probe(probe)
    procedure(la_mapped_if) :: probe
    mapped_probe => probe
  end subroutine la_set_mapped_probe

  !> Stops if the operand x of a routine without a device variant is mapped on the device
  subroutine refuse_mapped(rname, x)
    character(len=*), intent(in) :: rname
    complex(kind=kind(0.d0)), target, intent(in) :: x(*)
    if (mapped_probe(c_loc(x(1)))) call refuse(rname)
  end subroutine refuse_mapped

  subroutine refuse_mapped_r(rname, x)
    character(len=*), intent(in) :: rname
    real(kind=kind(0.d0)), target, intent(in) :: x(*)
    if (mapped_probe(c_loc(x(1)))) call refuse(rname)
  end subroutine refuse_mapped_r

  !> The address only: x may be an output that is not defined yet
  subroutine refuse_mapped_i(rname, x)
    character(len=*), intent(in) :: rname
    integer, target, intent(in) :: x(*)
    if (mapped_probe(c_loc(x(1)))) call refuse(rname)
  end subroutine refuse_mapped_i

  subroutine refuse(rname)
    character(len=*), intent(in) :: rname
    write(error_unit,'(3A)') 'linalg_mod ', rname, ': an operand is mapped on the device, but the backend of this '// &
         & 'build has no device variant of the routine and the host copy may be stale (issue #453)'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine refuse

  !> Installs the device variants of a backend (Accel_init); an empty la_device_t() restores the host calls.
  subroutine la_set_device(table)
    type(la_device_t), intent(in) :: table
    dev_concurrent = table%concurrent
    dev_batch_gemm => table%batch_gemm
    dev_batch_trsm => table%batch_trsm
    dev_batch_geqrf => table%batch_geqrf
    dev_batch_ungqr => table%batch_ungqr
    dev_batch_getrf => table%batch_getrf
    dev_batch_getri => table%batch_getri
    dev_batch_getrs => table%batch_getrs
    dev_batch_workspace => table%batch_workspace
    dev_batch_reserve => table%batch_reserve
    dev_gemm_grid => table%gemm_grid
    dev_grid_min = huge(1.d0)
    if (associated(dev_gemm_grid)) dev_grid_min = table%grid_min
    dev_zgemm => table%gemm
    dev_zgemm_cr => table%gemm_cr
    dev_ztrsm => table%trsm
    dev_zgetrf => table%getrf
    dev_zgetri => table%getri
    dev_zgeqrf => table%geqrf
    dev_zunmqr => table%unmqr
    dev_decompose_unmqr => table%decompose_unmqr
    dev_zqrpp => table%qrpp
    dev_sync => table%sync
    dev_finalize => table%finalize
    partial_batch=.not.la_batch_available() .and. (associated(dev_zgemm) .or. associated(dev_batch_workspace) .or. &
         & associated(dev_batch_reserve) .or. associated(dev_batch_gemm) .or. associated(dev_batch_trsm) .or. &
         & associated(dev_batch_geqrf) .or. associated(dev_batch_getrf) .or. associated(dev_batch_getri))
  end subroutine la_set_device

  !> Vendor-neutral synchronisation point of the device backend: waits for the queued device work and checks deferred error
  !> slots (the backend's sync variant, e.g. CUDA: stream wait + cuSOLVER info slots).  No-op without one (GPU=none/host,
  !> and backends that need no explicit wait: HIP synchronises in its wrappers unless hip_async; oneMKL drains its queue).
  subroutine la_device_sync()
    if (associated(dev_sync)) call dev_sync()
  end subroutine la_device_sync

  !> Vendor-neutral end of run for the backend: last sync, frees library handles and device scratch.  No-op without a backend.
  subroutine la_device_finalize()
    if (associated(dev_finalize)) call dev_finalize()
  end subroutine la_device_finalize

  !> .true. if several host threads may use the device routines at the same time (always without a backend)
  logical function la_concurrent()
    la_concurrent = dev_concurrent
  end function la_concurrent

  !> Euclidean norm of a complex vector (BLAS 1); used by the GPU path (pre-pivot of the stabilisation)
  real(kind=kind(0.d0)) function la_dznrm2(n, x, incx)
    integer, intent(in) :: n, incx
    complex(kind=kind(0.d0)), intent(in) :: x(*)
    real(kind=kind(0.d0)), external :: dznrm2
    la_dznrm2 = dznrm2(n, x, incx)
  end function la_dznrm2

  !> True if x is NaN or +-Inf (bit test on the exponent: not folded away under -ffast-math)
  logical function la_not_finite(x)
    real(kind=kind(0.d0)), intent(in) :: x
    integer(int64), parameter :: expmask = int(z'7FF0000000000000', int64)
    integer(int64) :: b
    b = transfer(x, b)
    la_not_finite = (iand(b, expmask) == expmask)
  end function la_not_finite

  !> QR with a column-norm pre-pivot, A(:,ipvt) = Q R (m >= n). The columns of A (m x n) are ordered by descending
  !> 2-norm (DZNRM2; stable: equal norms keep their order), then ZGEQRF without further pivoting. On return A and tau
  !> hold the ZGEQRF factors and ipvt(1:n) has ZGEQP3 semantics (column j of the permuted matrix is column ipvt(j) of
  !> the input). lwork = -1: workspace query, work(1) = optimal size of ZGEQRF, nothing else is done.
  !> info = -101: A (or a column norm) is NaN or Inf, A is not changed; otherwise the info of ZGEQRF.
  !> Used by the GPU path; also the host reference of the device pre-pivoted decomposition.
  subroutine la_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipvt(*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    real(kind=kind(0.d0)) :: nrm(max(n,1))
    complex(kind=kind(0.d0)) :: col(max(m,1))
    integer :: i, j, k
    logical :: done(max(n,1))
    external :: zgeqrf
    info = 0
    if (lwork == -1) then
       call zgeqrf(m, n, a, lda, tau, work, lwork, info)
       return
    endif
    if (associated(dev_zqrpp)) then
       if (dev_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)) return
    else if (associated(mapped_probe) .and. min(m, n) > 0) then
       call refuse_mapped('la_zqrpp', a)
       call refuse_mapped('la_zqrpp', tau)
       call refuse_mapped_i('la_zqrpp', ipvt)
    endif
    if (m <= 0 .or. n <= 0) return
    if (m < n) then
       info = -1
       return
    endif
    do j = 1, n
       do i = 1, m
          if (la_not_finite(dble(a(i,j))) .or. la_not_finite(aimag(a(i,j)))) then
             info = -101
             return
          endif
       enddo
       nrm(j) = la_dznrm2(m, a(1,j), 1)
       if (la_not_finite(nrm(j))) then
          info = -101
          return
       endif
    enddo
    call la_qrpp_order(n, nrm, ipvt)
    ! A(:,j) <- A(:,ipvt(j)) in place, following the cycles of the permutation
    done = .false.
    do i = 1, n
       if (done(i)) cycle
       col(1:m) = a(1:m,i)
       j = i
       do
          done(j) = .true.
          k = ipvt(j)
          if (k == i) exit
          a(1:m,j) = a(1:m,k)
          j = k
       enddo
       a(1:m,j) = col(1:m)
    enddo
    call zgeqrf(m, n, a, lda, tau, work, lwork, info)
  end subroutine la_zqrpp

  !> Orders finite column norms descending, keeping the original column order for ties.
  !> The stable merge sort uses insertion sort for small ranges.
  subroutine la_qrpp_order(n, nrm, ipvt)
    integer, intent(in) :: n
    real(kind=kind(0.d0)), intent(in) :: nrm(*)
    integer, intent(out) :: ipvt(*)
    integer, parameter :: insertion_limit = 32
    integer :: j
    do j = 1, n
       ipvt(j) = j
    enddo
    if (n <= insertion_limit) then
       call insert_range(1, n)
    else if (.not. all(nrm(1:n-1) >= nrm(2:n))) then
       block
         integer, allocatable :: left_run(:)
         allocate(left_run(n/2 + mod(n, 2)))
         call merge_sort(1, n, left_run)
       end block
    endif

  contains

    subroutine insert_range(first, last)
      integer, intent(in) :: first, last
      integer :: i, j, pivot
      do i = first + 1, last
         pivot = ipvt(i)
         j = i - 1
         do while (j >= first)
            if (nrm(ipvt(j)) >= nrm(pivot)) exit
            ipvt(j+1) = ipvt(j)
            j = j - 1
         enddo
         ipvt(j+1) = pivot
       enddo
    end subroutine insert_range

    recursive subroutine merge_sort(first, last, left_run)
      integer, intent(in) :: first, last
      integer, intent(inout) :: left_run(:)
      integer :: middle, left_size, left, right, dest
      if (last - first < insertion_limit) then
         call insert_range(first, last)
         return
      endif
      middle = first + (last - first)/2
      call merge_sort(first, middle, left_run)
      call merge_sort(middle+1, last, left_run)
      if (nrm(ipvt(middle)) >= nrm(ipvt(middle+1))) return

      ! Copy the left run only. The destination precedes every unread entry of the right run.
      left_size = middle - first + 1
      left_run(1:left_size) = ipvt(first:middle)
      left = 1
      right = middle + 1
      dest = first
      do while (left <= left_size .and. right <= last)
         if (nrm(left_run(left)) >= nrm(ipvt(right))) then
            ipvt(dest) = left_run(left)
            left = left + 1
         else
            ipvt(dest) = ipvt(right)
            right = right + 1
         endif
         dest = dest + 1
      enddo
      ipvt(dest:dest+(left_size-left)) = left_run(left:left_size)
    end subroutine merge_sort
  end subroutine la_qrpp_order

  !> @brief Apply Q to mapped identity matrices using the individual device operation.
  !> @details Unless the backend requests this, leave C untouched for the compact group
  !> reflector. Once selected, a missing mapping or a solver error fails that member.
  subroutine la_decompose_q_members(n,count,a,tau,c,work,selected,failed)
    integer, intent(in) :: n,count
    complex(kind=kind(0.d0)), intent(in) :: a(n,n,count),tau(n,count)
    complex(kind=kind(0.d0)), intent(inout) :: c(n,n,count),work(*)
    logical, intent(out) :: selected
    integer, intent(out) :: failed
    integer :: w,info
    selected=associated(dev_decompose_unmqr)
    failed=0
    if (.not.selected) return
    do w=1,count
       failed=w
       if (.not.dev_decompose_unmqr('L','N',n,n,n,a(1,1,w),n,tau(1,w),c(1,1,w),n,work,n*n,info)) return
       if (info/=0) return
    enddo
    failed=0
  end subroutine la_decompose_q_members

  !> @brief Backend work required by the batched calls, in device bytes.
  !> @details Supply the matrix order and whether QR also factors blocks of order 2*n.
  !> Backends with only address lists and status words need just the count.
  !> Exclude caller-owned numerical arrays.
  integer(int64) function la_batch_workspace(count,n,doubled_qr) result(bytes)
    integer, intent(in) :: count
    integer, optional, intent(in) :: n
    logical, optional, intent(in) :: doubled_qr
    bytes=0
    if (count<0 .or. count>huge(0)/2) then
       bytes=-1
       return
    endif
    if (count==0) return
    if (present(n)) then
       if (n<1) then
          bytes=-1
          return
       endif
    endif
    if (associated(dev_batch_workspace)) then
       bytes=dev_batch_workspace(count,n,doubled_qr)
    endif
  end function

  !> @brief Prepare the backend for up to count simultaneous matrices.
  !> @details The context owns the work until la_device_finalize.
  subroutine la_batch_reserve(count,n,doubled_qr)
    integer, intent(in) :: count
    integer, optional, intent(in) :: n
    logical, optional, intent(in) :: doubled_qr
    if (count>0 .and. associated(dev_batch_reserve)) call dev_batch_reserve(count,n,doubled_qr)
  end subroutine

  !> @brief The installed device backend implements the whole batch interface.
  !> @details A host loop can exercise the arithmetic but cannot establish offload.
  logical function la_batch_available()
    la_batch_available=associated(dev_batch_gemm) .and. associated(dev_batch_trsm) .and. &
         & associated(dev_batch_geqrf) .and. associated(dev_batch_getrf) .and. associated(dev_batch_getri) .and. &
         & associated(dev_batch_reserve) .and. associated(dev_batch_workspace) .and. associated(dev_sync)
  end function

  ! Strides in elements. Check the last element without evaluating a
  ! potentially overflowing subtotal. The common kernels index with LP64 ints.
  logical function fits(rows,cols,ld,stride,count,capacity)
    integer, intent(in) :: rows,cols,ld,count
    integer(int64), intent(in) :: stride,capacity
    integer(int64) :: used,limit
    fits=.false.
    if (min(rows,cols,count)<1 .or. ld<rows) return
    used=int(cols-1,int64)*ld+rows
    limit=min(capacity,int(huge(0),int64))
    if (used>limit .or. stride<used) return
    fits=count-1<=(limit-used)/stride
  end function

  !> @brief Strided complex matrix products over independent physical ranges.
  !> @details Each stride is in elements. Return the actual method. A zero
  !> matrix count or empty output does no work. The inner size must be positive.
  subroutine la_zgemm_batch(ta,tb,m,n,k,alpha,a,lda,sa,b,ldb,sb,beta,c,ldc,sc,count,method)
    character, intent(in) :: ta,tb
    integer, intent(in) :: m,n,k,lda,ldb,ldc,count
    integer(int64), intent(in) :: sa,sb,sc
    complex(kind=kind(0.d0)), intent(in) :: alpha,beta,a(:,:,:),b(:,:,:)
    complex(kind=kind(0.d0)), intent(inout) :: c(:,:,:)
    integer, intent(out) :: method
    logical :: na,nb
    method=LA_BATCH_INVALID
    if (min(m,n,k,count)<0 .or. index('NnTtCc',ta)==0 .or. index('NnTtCc',tb)==0) return
    if (min(m,n,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    na=index('Nn',ta)>0
    nb=index('Nn',tb)>0
    if (.not.fits(merge(m,k,na),merge(k,m,na),lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(merge(k,n,nb),merge(n,k,nb),ldb,sb,count,size(b,kind=int64))) return
    if (.not.fits(m,n,ldc,sc,count,size(c,kind=int64))) return
    if (.not.is_contiguous(a) .or. .not.is_contiguous(b) .or. .not.is_contiguous(c)) return
    if (partial_batch .and. count>1) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call gemm_flat(ta,tb,m,n,k,alpha,a,lda,sa,b,ldb,sb,beta,c,ldc,sc,count,method)
  end subroutine

  subroutine gemm_flat(ta,tb,m,n,k,alpha,a,lda,sa,b,ldb,sb,beta,c,ldc,sc,count,method)
    character, intent(in) :: ta,tb
    integer, intent(in) :: m,n,k,lda,ldb,ldc,count
    integer(int64), intent(in) :: sa,sb,sc
    complex(kind=kind(0.d0)), intent(in) :: alpha,beta,a(*),b(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(*)
    integer, intent(out) :: method
    integer :: i
    if (count==1) then
       call la_zgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
       method=LA_BATCH_SINGLE
    else if (associated(dev_batch_gemm)) then
       call dev_batch_gemm(ta,tb,m,n,k,alpha,a(1),lda,sa,b(1),ldb,sb,beta,c(1),ldc,sc,count,method)
    else
       do i=0,count-1
          call la_zgemm(ta,tb,m,n,k,alpha,a(1+i*sa),lda,b(1+i*sb),ldb,beta,c(1+i*sc),ldc)
       enddo
       method=LA_BATCH_HOST
    endif
  end subroutine

  !> @brief The smallest m n k of a member for which the backend wants la_zgemm_grid instead of a loop nest; huge: never.
  real(kind=kind(0.d0)) function la_grid_min()
    la_grid_min=dev_grid_min
  end function la_grid_min

  !> @brief C = op(A) op(B) for many small members whose operands may lie interleaved, as the lines of a lattice do.
  !> @details Member (i,j), i < count, j < count2, begins at i*sa+j*sa2 (sb, sc alike). No two members write the same element.
  !> Meant for m n k >= la_grid_min(); without a variant of the backend a loop over la_zgemm.
  subroutine la_zgemm_grid(ta,tb,m,n,k,a,lda,sa,sa2,b,ldb,sb,sb2,c,ldc,sc,sc2,count,count2)
    character, intent(in) :: ta,tb
    integer, intent(in) :: m,n,k,lda,ldb,ldc,count,count2
    integer(int64), intent(in) :: sa,sa2,sb,sb2,sc,sc2
    complex(kind=kind(0.d0)), intent(in) :: a(*),b(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(*)
    integer(int64) :: i,j
    if (associated(dev_gemm_grid)) then
       call dev_gemm_grid(ta,tb,m,n,k,a,lda,sa,sa2,b,ldb,sb,sb2,c,ldc,sc,sc2,count,count2)
       return
    endif
    do j=0,count2-1
       do i=0,count-1
          call la_zgemm(ta,tb,m,n,k,(1.d0,0.d0),a(1+i*sa+j*sa2),lda,b(1+i*sb+j*sb2),ldb,(0.d0,0.d0),c(1+i*sc+j*sc2),ldc)
       enddo
    enddo
  end subroutine la_zgemm_grid

  !> @brief Solve against independent square, upper, non-unit triangles.
  !> @details The right hand sides are square. The multiplier is one.
  subroutine la_ztrsm_batch(side,trans,n,a,lda,sa,b,ldb,sb,count,method)
    character, intent(in) :: side,trans
    integer, intent(in) :: n,lda,ldb,count
    integer(int64), intent(in) :: sa,sb
    complex(kind=kind(0.d0)), intent(in) :: a(:,:,:)
    complex(kind=kind(0.d0)), intent(inout) :: b(:,:,:)
    integer, intent(out) :: method
    method=LA_BATCH_INVALID
    if (min(n,count)<0 .or. index('LlRr',side)==0 .or. index('NnTtCc',trans)==0) return
    if (min(n,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(n,n,lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(n,n,ldb,sb,count,size(b,kind=int64))) return
    if (.not.is_contiguous(a) .or. .not.is_contiguous(b)) return
    if (partial_batch .and. count>1) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call trsm_flat(side,trans,n,a,lda,sa,b,ldb,sb,count,method)
  end subroutine

  subroutine trsm_flat(side,trans,n,a,lda,sa,b,ldb,sb,count,method)
    character, intent(in) :: side,trans
    integer, intent(in) :: n,lda,ldb,count
    integer(int64), intent(in) :: sa,sb
    complex(kind=kind(0.d0)), intent(in) :: a(*)
    complex(kind=kind(0.d0)), intent(inout) :: b(*)
    integer, intent(out) :: method
    integer :: i
    if (count==1) then
       call la_ztrsm(side,'U',trans,'N',n,n,(1.d0,0.d0),a,lda,b,ldb)
       method=LA_BATCH_SINGLE
    else if (associated(dev_batch_trsm)) then
       call dev_batch_trsm(side,trans,n,a(1),lda,sa,b(1),ldb,sb,count,method)
    else
       do i=0,count-1
          call la_ztrsm(side,'U',trans,'N',n,n,(1.d0,0.d0),a(1+i*sa),lda,b(1+i*sb),ldb)
       enddo
       method=LA_BATCH_HOST
    endif
  end subroutine

  !> @brief Householder QR of independent square matrices.
  !> @details A already has the desired column order. TAU contains n values per
  !> member. As in GEQRF, a zero diagonal is checked by the consumer of R.
  !> @param columns  factorise only so many columns of A (<= n); the others are not touched
  subroutine la_zgeqrf_batch(n,a,lda,sa,tau,st,count,info,method,columns)
    integer, intent(in) :: n,lda,count
    integer(int64), intent(in) :: sa,st
    complex(kind=kind(0.d0)), intent(inout) :: a(:,:,:),tau(:,:)
    integer, intent(out) :: info(:),method
    integer, optional, intent(in) :: columns
    integer :: nc
    method=LA_BATCH_INVALID
    if (min(n,count)<0) return
    nc=n
    if (present(columns)) nc=columns
    if (nc<0 .or. nc>n) return
    if (min(nc,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(n,nc,lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(nc,1,nc,st,count,size(tau,kind=int64))) return
    if (size(info,kind=int64)<count) return
    if (.not.is_contiguous(tau) .or. .not.is_contiguous(info) .or. .not.is_contiguous(a)) return
    if (partial_batch) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call geqrf_flat(n,nc,a,lda,sa,tau,st,count,info,method)
  end subroutine

  subroutine geqrf_flat(n,nc,a,lda,sa,tau,st,count,info,method)
    integer, intent(in) :: n,nc,lda,count
    integer(int64), intent(in) :: sa,st
    complex(kind=kind(0.d0)), intent(inout) :: a(*),tau(*)
    integer, intent(out) :: info(*),method
    integer :: i
    if (associated(dev_batch_geqrf)) then
       call dev_batch_geqrf(n,a(1),lda,sa,tau(1),st,count,info(1),method,nc)
    else
       block
         complex(kind=kind(0.d0)) :: work(nc)
         do i=0,count-1
            call la_zgeqrf(n,nc,a(1+i*sa),lda,tau(1+i*st),work,nc,info(i+1))
         enddo
       end block
       method=merge(LA_BATCH_SINGLE,LA_BATCH_HOST,count==1)
    endif
  end subroutine

  !> @brief The first n columns of Q (m x n) from the reflectors of la_zgeqrf_batch, out of place.
  subroutine la_zungqr_batch(m,n,a,lda,sa,tau,st,q,ldq,sq,count,method)
    integer, intent(in) :: m,n,lda,ldq,count
    integer(int64), intent(in) :: sa,st,sq
    complex(kind=kind(0.d0)), intent(in) :: a(:,:,:),tau(:,:)
    complex(kind=kind(0.d0)), intent(inout) :: q(:,:,:)
    integer, intent(out) :: method
    method=LA_BATCH_INVALID
    if (min(n,count)<0 .or. m<n) return
    if (min(n,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(m,n,lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(m,n,ldq,sq,count,size(q,kind=int64))) return
    if (.not.fits(n,1,n,st,count,size(tau,kind=int64))) return
    if (.not.is_contiguous(tau) .or. .not.is_contiguous(a) .or. .not.is_contiguous(q)) return
    if (partial_batch) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call ungqr_flat(m,n,a,lda,sa,tau,st,q,ldq,sq,count,method)
  end subroutine

  subroutine ungqr_flat(m,n,a,lda,sa,tau,st,q,ldq,sq,count,method)
    integer, intent(in) :: m,n,lda,ldq,count
    integer(int64), intent(in) :: sa,st,sq
    complex(kind=kind(0.d0)), intent(in) :: a(*),tau(*)
    complex(kind=kind(0.d0)), intent(inout) :: q(*)
    integer, intent(out) :: method
    complex(kind=kind(0.d0)), allocatable :: work(:)
    integer :: i,j,info
    external :: zungqr
    if (associated(dev_batch_ungqr)) then
       call dev_batch_ungqr(m,n,a(1),lda,sa,tau(1),st,q(1),ldq,sq,count,method)
       return
    endif
    method=LA_BATCH_UNAVAILABLE
    if (associated(dev_batch_geqrf)) return        ! the reflectors are on the device
    allocate(work(64*n))
    do i=0,count-1
       do j=0,n-1
          q(1+i*sq+j*int(ldq,int64):m+i*sq+j*int(ldq,int64))=a(1+i*sa+j*int(lda,int64):m+i*sa+j*int(lda,int64))
       enddo
       call zungqr(m,n,n,q(1+i*sq),ldq,tau(1+i*st),work,64*n,info)
    enddo
    method=merge(LA_BATCH_SINGLE,LA_BATCH_HOST,count==1)
  end subroutine

  !> @brief Pivoted LU with one completed INFO per matrix.
  !> @details The pivot vector has n contiguous entries per member, in batch order.
  subroutine la_zgetrf_batch(n,a,lda,sa,ipiv,count,info,method)
    integer, intent(in) :: n,lda,count
    integer(int64), intent(in) :: sa
    complex(kind=kind(0.d0)), intent(inout) :: a(:,:,:)
    integer, intent(out) :: ipiv(:,:),info(:),method
    method=LA_BATCH_INVALID
    if (min(n,count)<0) return
    if (min(n,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(n,n,lda,sa,count,size(a,kind=int64))) return
    if (size(info,kind=int64)<count) return
    if (size(ipiv,kind=int64)<int(n,int64)*count) return
    if (.not.is_contiguous(ipiv) .or. .not.is_contiguous(info) .or. .not.is_contiguous(a)) return
    if (partial_batch) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call getrf_flat(n,a,lda,sa,ipiv,count,info,method)
  end subroutine

  subroutine getrf_flat(n,a,lda,sa,ipiv,count,info,method)
    integer, intent(in) :: n,lda,count
    integer(int64), intent(in) :: sa
    complex(kind=kind(0.d0)), intent(inout) :: a(*)
    integer, intent(out) :: ipiv(*),info(*),method
    integer :: i
    if (associated(dev_batch_getrf)) then
       call dev_batch_getrf(n,a(1),lda,sa,ipiv(1),count,info(1),method)
    else
       do i=0,count-1
          call la_zgetrf(n,n,a(1+i*sa),lda,ipiv(1+i*n),info(i+1))
       enddo
       method=merge(LA_BATCH_SINGLE,LA_BATCH_HOST,count==1)
    endif
  end subroutine

  !> @brief C = A^-1 B for nr right-hand sides from the LU factors of A; B is kept.
  !> @details The caller checks every LU status before; info /= 0: a zero on the diagonal of U.
  subroutine la_zgetrs_batch(n,nr,a,lda,sa,ipiv,b,ldb,sb,c,ldc,sc,count,info,method)
    integer, intent(in) :: n,nr,lda,ldb,ldc,ipiv(:,:),count
    integer(int64), intent(in) :: sa,sb,sc
    complex(kind=kind(0.d0)), intent(in) :: a(:,:,:),b(:,:,:)
    complex(kind=kind(0.d0)), intent(inout) :: c(:,:,:)
    integer, intent(out) :: info(:),method
    method=LA_BATCH_INVALID
    if (min(n,nr,count)<0) return
    if (min(n,nr,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(n,n,lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(n,nr,ldb,sb,count,size(b,kind=int64))) return
    if (.not.fits(n,nr,ldc,sc,count,size(c,kind=int64))) return
    if (size(info,kind=int64)<count) return
    if (size(ipiv,kind=int64)<int(n,int64)*count) return
    if (.not.is_contiguous(ipiv) .or. .not.is_contiguous(info) .or. .not.is_contiguous(a)) return
    if (.not.is_contiguous(b) .or. .not.is_contiguous(c)) return
    if (partial_batch) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call getrs_flat(n,nr,a,lda,sa,ipiv,b,ldb,sb,c,ldc,sc,count,info,method)
  end subroutine

  subroutine getrs_flat(n,nr,a,lda,sa,ipiv,b,ldb,sb,c,ldc,sc,count,info,method)
    integer, intent(in) :: n,nr,lda,ldb,ldc,ipiv(*),count
    integer(int64), intent(in) :: sa,sb,sc
    complex(kind=kind(0.d0)), intent(in) :: a(*),b(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(*)
    integer, intent(out) :: info(*),method
    integer :: i,j
    if (associated(dev_batch_getrs)) then
       call dev_batch_getrs(n,nr,a(1),lda,sa,ipiv(1),b(1),ldb,sb,c(1),ldc,sc,count,info(1),method)
       return
    endif
    if (associated(dev_batch_gemm)) then        ! a device without this routine: the caller must not get host data
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    do i=0,count-1
       do j=0,nr-1
          c(1+i*sc+j*ldc:n+i*sc+j*ldc)=b(1+i*sb+j*ldb:n+i*sb+j*ldb)
       enddo
       call la_zgetrs('N',n,nr,a(1+i*sa),lda,ipiv(1+i*n),c(1+i*sc),ldc,info(i+1))
    enddo
    method=merge(LA_BATCH_SINGLE,LA_BATCH_HOST,count==1)
  end subroutine

  !> @brief Invert LU factors into independent output matrices.
  !> @details The caller checks every LU status before requesting an inverse.
  subroutine la_zgetri_batch(n,a,lda,sa,ipiv,c,ldc,sc,count,info,method)
    integer, intent(in) :: n,lda,ldc,ipiv(:,:),count
    integer(int64), intent(in) :: sa,sc
    complex(kind=kind(0.d0)), intent(in) :: a(:,:,:)
    complex(kind=kind(0.d0)), intent(inout) :: c(:,:,:)
    integer, intent(out) :: info(:),method
    method=LA_BATCH_INVALID
    if (min(n,count)<0) return
    if (min(n,count)==0) then
       method=LA_BATCH_EMPTY
       return
    endif
    if (.not.fits(n,n,lda,sa,count,size(a,kind=int64))) return
    if (.not.fits(n,n,ldc,sc,count,size(c,kind=int64))) return
    if (size(info,kind=int64)<count) return
    if (size(ipiv,kind=int64)<int(n,int64)*count) return
    if (.not.is_contiguous(ipiv) .or. .not.is_contiguous(info) .or. .not.is_contiguous(a)) return
    if (.not.is_contiguous(c)) return
    if (partial_batch) then
       method=LA_BATCH_UNAVAILABLE
       return
    endif
    call getri_flat(n,a,lda,sa,ipiv,c,ldc,sc,count,info,method)
  end subroutine

  subroutine getri_flat(n,a,lda,sa,ipiv,c,ldc,sc,count,info,method)
    integer, intent(in) :: n,lda,ldc,ipiv(*),count
    integer(int64), intent(in) :: sa,sc
    complex(kind=kind(0.d0)), intent(in) :: a(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(*)
    integer, intent(out) :: info(*),method
    integer :: i,j
    if (associated(dev_batch_getri)) then
       call dev_batch_getri(n,a(1),lda,sa,ipiv(1),c(1),ldc,sc,count,info(1),method)
    else
       block
         complex(kind=kind(0.d0)) :: work(n)
         do i=0,count-1
            do j=0,n-1
               c(1+i*sc+j*ldc:n+i*sc+j*ldc)=a(1+i*sa+j*lda:n+i*sa+j*lda)
            enddo
            call la_zgetri(n,c(1+i*sc),ldc,ipiv(1+i*n),work,n,info(i+1))
         enddo
       end block
       method=merge(LA_BATCH_SINGLE,LA_BATCH_HOST,count==1)
    endif
  end subroutine

  !> C = alpha op(A) op(B) + beta C (BLAS 3)
  subroutine la_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    external :: zgemm
    if (associated(dev_zgemm)) then
       if (dev_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)) return
    else if (associated(mapped_probe) .and. min(m, n) > 0) then
       call refuse_mapped('la_zgemm', a)
       call refuse_mapped('la_zgemm', b)
       call refuse_mapped('la_zgemm', c)
    endif
    call zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  end subroutine la_zgemm

  !> C(complex m x n) = A(complex m x k) * B(REAL k x n): one DGEMM on the interleaved real view of A and C
  !> (real 2m x k and 2m x n). lda, ldc in complex elements, ldb in real elements. Used by the GPU path (dense B_T).
  subroutine la_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), target, intent(in) :: a(lda,*)
    real(kind=kind(0.d0)), intent(in) :: b(ldb,*)
    complex(kind=kind(0.d0)), target, intent(inout) :: c(ldc,*)
    real(kind=kind(0.d0)), pointer, contiguous :: ar(:,:), cr(:,:)
    real(kind=kind(0.d0)), parameter :: one = 1.d0, zero = 0.d0
    external :: dgemm
    if (m <= 0 .or. n <= 0) return
    if (associated(dev_zgemm_cr)) then
       if (dev_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)) return
    else if (associated(mapped_probe) .and. k > 0) then
       call refuse_mapped('la_zgemm_cr', a)
       call refuse_mapped('la_zgemm_cr', c)
       call refuse_mapped_r('la_zgemm_cr', b)
    endif
    ! real views of the complex arrays (contiguous pointers: no copy-in/out when passed on)
    call c_f_pointer(c_loc(a(1,1)), ar, [2*lda, k])
    call c_f_pointer(c_loc(c(1,1)), cr, [2*ldc, n])
    call dgemm('N', 'N', 2*m, n, k, one, ar, 2*lda, b, ldb, zero, cr, 2*ldc)
  end subroutine la_zgemm_cr

  !> C = alpha A B + beta C or alpha B A + beta C, A Hermitian (BLAS 3)
  subroutine la_zhemm(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: side, uplo
    integer, intent(in) :: m, n, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    external :: zhemm
    call zhemm(side, uplo, m, n, alpha, a, lda, b, ldb, beta, c, ldc)
  end subroutine la_zhemm

  !> Triangular solve with several right-hand sides (BLAS 3)
  subroutine la_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    character(len=1), intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    external :: ztrsm
    if (associated(dev_ztrsm)) then
       if (dev_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)) return
    else if (associated(mapped_probe) .and. min(m, n) > 0) then
       call refuse_mapped('la_ztrsm', a)
       call refuse_mapped('la_ztrsm', b)
    endif
    call ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
  end subroutine la_ztrsm

  !> Triangular matrix product (BLAS 3)
  subroutine la_ztrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    character(len=1), intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    external :: ztrmm
    call ztrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
  end subroutine la_ztrmm

  !> y = alpha op(A) x + beta y (BLAS 2)
  subroutine la_zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
    character(len=1), intent(in) :: trans
    integer, intent(in) :: m, n, lda, incx, incy
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), x(*)
    complex(kind=kind(0.d0)), intent(inout) :: y(*)
    external :: zgemv
    call zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
  end subroutine la_zgemv

  !> A = alpha x y^T + A (BLAS 2)
  subroutine la_zgeru(m, n, alpha, x, incx, y, incy, a, lda)
    integer, intent(in) :: m, n, incx, incy, lda
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(in) :: x(*), y(*)
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    external :: zgeru
    call zgeru(m, n, alpha, x, incx, y, incy, a, lda)
  end subroutine la_zgeru

  !> x = alpha x (BLAS 1)
  subroutine la_zscal(n, alpha, x, incx)
    integer, intent(in) :: n, incx
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(inout) :: x(*)
    external :: zscal
    call zscal(n, alpha, x, incx)
  end subroutine la_zscal

  !> y = x (BLAS 1)
  subroutine la_zcopy(n, x, incx, y, incy)
    integer, intent(in) :: n, incx, incy
    complex(kind=kind(0.d0)), intent(in) :: x(*)
    complex(kind=kind(0.d0)), intent(inout) :: y(*)
    external :: zcopy
    call zcopy(n, x, incx, y, incy)
  end subroutine la_zcopy

  !> B = A, all or a triangle (LAPACK auxiliary)
  subroutine la_zlacpy(uplo, m, n, a, lda, b, ldb)
    character(len=1), intent(in) :: uplo
    integer, intent(in) :: m, n, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    external :: zlacpy
    call zlacpy(uplo, m, n, a, lda, b, ldb)
  end subroutine la_zlacpy

  !> LU factorisation with partial pivoting
  subroutine la_zgetrf(m, n, a, lda, ipiv, info)
    integer, intent(in) :: m, n, lda
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*), info
    external :: zgetrf
    if (associated(dev_zgetrf)) then
       if (dev_zgetrf(m, n, a, lda, ipiv, info)) return
    else if (associated(mapped_probe) .and. min(m, n) > 0) then
       call refuse_mapped('la_zgetrf', a)
       call refuse_mapped_i('la_zgetrf', ipiv)
    endif
    call zgetrf(m, n, a, lda, ipiv, info)
  end subroutine la_zgetrf

  !> Cholesky factorisation of a Hermitian positive definite matrix (host only: no device variant; used by the
  !> experimental decompose gpu_stab_bgs on a host copy of a small Gram matrix)
  subroutine la_zpotrf(uplo, n, a, lda, info)
    character(len=1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    external :: zpotrf
    call zpotrf(uplo, n, a, lda, info)
  end subroutine la_zpotrf

  !> Solve with the LU factors of zgetrf
  subroutine la_zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    character(len=1), intent(in) :: trans
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    external :: zgetrs
    call zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
  end subroutine la_zgetrs

  !> Inverse from the LU factors of zgetrf
  subroutine la_zgetri(n, a, lda, ipiv, work, lwork, info)
    integer, intent(in) :: n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(kind=kind(0.d0)), intent(inout) :: work(*)
    integer, intent(out) :: info
    external :: zgetri
    if (associated(dev_zgetri)) then
       if (dev_zgetri(n, a, lda, ipiv, work, lwork, info)) return
    else if (associated(mapped_probe) .and. n > 0 .and. lwork /= -1) then
       call refuse_mapped('la_zgetri', a)
       call refuse_mapped_i('la_zgetri', ipiv)
    endif
    call zgetri(n, a, lda, ipiv, work, lwork, info)
  end subroutine la_zgetri

  !> QR factorisation
  subroutine la_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    external :: zgeqrf
    if (associated(dev_zgeqrf)) then
       if (dev_zgeqrf(m, n, a, lda, tau, work, lwork, info)) return
    else if (associated(mapped_probe) .and. min(m, n) > 0 .and. lwork /= -1) then
       call refuse_mapped('la_zgeqrf', a)
       call refuse_mapped('la_zgeqrf', tau)
    endif
    call zgeqrf(m, n, a, lda, tau, work, lwork, info)
  end subroutine la_zgeqrf

  !> QR factorisation with column pivoting (host only: no GPU version in oneMKL)
  subroutine la_zgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(inout) :: jpvt(*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    real(kind=kind(0.d0)), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    external :: zgeqp3
    call zgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
  end subroutine la_zgeqp3

  !> Q of a QR factorisation (host only in oneMKL)
  subroutine la_zungqr(m, n, k, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, k, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(in) :: tau(*)
    complex(kind=kind(0.d0)), intent(inout) :: work(*)
    integer, intent(out) :: info
    external :: zungqr
    call zungqr(m, n, k, a, lda, tau, work, lwork, info)
  end subroutine la_zungqr

  !> C = op(Q) C or C op(Q), Q from a QR factorisation
  subroutine la_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    character(len=1), intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc, lwork
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), tau(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*), work(*)
    integer, intent(out) :: info
    external :: zunmqr
    if (associated(dev_zunmqr)) then
       if (dev_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)) return
    else if (associated(mapped_probe) .and. min(m, n, k) > 0 .and. lwork /= -1) then
       call refuse_mapped('la_zunmqr', a)
       call refuse_mapped('la_zunmqr', tau)
       call refuse_mapped('la_zunmqr', c)
    endif
    call zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
  end subroutine la_zunmqr

  !> A = beta on the diagonal and alpha off the diagonal (LAPACK auxiliary)
  subroutine la_zlaset(uplo, m, n, alpha, beta, a, lda)
    character(len=1), intent(in) :: uplo
    integer, intent(in) :: m, n, lda
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    external :: zlaset
    call zlaset(uplo, m, n, alpha, beta, a, lda)
  end subroutine la_zlaset

  !> Permute the rows of X by K (LAPACK auxiliary; K is restored on exit)
  subroutine la_zlapmr(forwrd, m, n, x, ldx, k)
    logical, intent(in) :: forwrd
    integer, intent(in) :: m, n, ldx
    complex(kind=kind(0.d0)), intent(inout) :: x(ldx,*)
    integer, intent(inout) :: k(*)
    external :: zlapmr
    call zlapmr(forwrd, m, n, x, ldx, k)
  end subroutine la_zlapmr

  !> Permute the columns of X by K (LAPACK auxiliary; K is restored on exit)
  subroutine la_zlapmt(forwrd, m, n, x, ldx, k)
    logical, intent(in) :: forwrd
    integer, intent(in) :: m, n, ldx
    complex(kind=kind(0.d0)), intent(inout) :: x(ldx,*)
    integer, intent(inout) :: k(*)
    external :: zlapmt
    call zlapmt(forwrd, m, n, x, ldx, k)
  end subroutine la_zlapmt

  !> Singular value decomposition A = U S V^H (host only in oneMKL)
  subroutine la_zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)
    character(len=1), intent(in) :: jobu, jobvt
    integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*), u(ldu,*), vt(ldvt,*), work(*)
    real(kind=kind(0.d0)), intent(inout) :: s(*), rwork(*)
    integer, intent(out) :: info
    external :: zgesvd
    call zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)
  end subroutine la_zgesvd

  !> Eigenvalues and eigenvectors of a Hermitian matrix (host only in oneMKL)
  subroutine la_zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    character(len=1), intent(in) :: jobz, uplo
    integer, intent(in) :: n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*), work(*)
    real(kind=kind(0.d0)), intent(inout) :: w(*), rwork(*)
    integer, intent(out) :: info
    external :: zheev
    call zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
  end subroutine la_zheev

  !> Eigenvalues and eigenvectors of a general matrix (host only in oneMKL)
  subroutine la_zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    character(len=1), intent(in) :: jobvl, jobvr
    integer, intent(in) :: n, lda, ldvl, ldvr, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*), w(*), vl(ldvl,*), vr(ldvr,*), work(*)
    real(kind=kind(0.d0)), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    external :: zgeev
    call zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
  end subroutine la_zgeev

end module linalg_mod
