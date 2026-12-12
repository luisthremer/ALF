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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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
!> host call. Expected placement in a device backend:
!>  - device: the BLAS routines, zgetrf/zgetrs/zgetri;
!>  - host only (no GPU version in oneMKL): zgeqp3, zungqr, zgesvd, zheev, zgeev;
!>  - auxiliary (zlaset, zlapmr, zlapmt): simple loops, to be offloaded as kernels.
!> Unlike the implicit interface of an external routine, the interfaces
!> here are checked by the compiler (types, ranks, intents).
!--------------------------------------------------------------------
module linalg_mod
  use iso_c_binding, only: c_loc, c_f_pointer
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: la_dznrm2, la_zqrpp, la_zgemm, la_zgemm_cr, la_zhemm, la_ztrsm, la_ztrmm, la_zgemv, la_zgeru, la_zscal, la_zcopy, &
       &    la_zlacpy, la_zgetrf, la_zgetrs, la_zpotrf, la_zgetri, la_zgeqrf, la_zgeqp3, la_zungqr, la_zunmqr, &
       &    la_zlaset, la_zlapmr, la_zlapmt, la_zgesvd, la_zheev, la_zgeev, &
       &    la_device_sync, la_device_finalize
  public :: la_device_t, la_set_device, la_not_finite, la_qrpp_order
  public :: la_dev_zgemm_if, la_dev_zgemm_cr_if, la_dev_ztrsm_if, la_dev_zgetrf_if, la_dev_zgetri_if, la_dev_zgeqrf_if, &
       &    la_dev_zunmqr_if, la_dev_zqrpp_if, la_dev_call_if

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
  end interface

  !> The device table: one optional variant per la_* routine (component = routine name without la_z: nvfortran 26.11
  !> confuses a component named zgemm with `external :: zgemm`), plus the synchronisation point and the end of run.
  type :: la_device_t
    procedure(la_dev_zgemm_if),    pointer, nopass :: gemm => null()
    procedure(la_dev_zgemm_cr_if), pointer, nopass :: gemm_cr => null()
    procedure(la_dev_ztrsm_if),    pointer, nopass :: trsm => null()
    procedure(la_dev_zgetrf_if),   pointer, nopass :: getrf => null()
    procedure(la_dev_zgetri_if),   pointer, nopass :: getri => null()
    procedure(la_dev_zgeqrf_if),   pointer, nopass :: geqrf => null()
    procedure(la_dev_zunmqr_if),   pointer, nopass :: unmqr => null()
    procedure(la_dev_zqrpp_if),    pointer, nopass :: qrpp => null()
    procedure(la_dev_call_if),     pointer, nopass :: sync => null()
    procedure(la_dev_call_if),     pointer, nopass :: finalize => null()
  end type la_device_t

  ! the installed table, as plain procedure pointers (gfortran 16 rejects a function reference through a pointer
  ! component with an assumed-size actual argument)
  procedure(la_dev_zgemm_if), pointer :: dev_zgemm => null()
  procedure(la_dev_zgemm_cr_if), pointer :: dev_zgemm_cr => null()
  procedure(la_dev_ztrsm_if), pointer :: dev_ztrsm => null()
  procedure(la_dev_zgetrf_if), pointer :: dev_zgetrf => null()
  procedure(la_dev_zgetri_if), pointer :: dev_zgetri => null()
  procedure(la_dev_zgeqrf_if), pointer :: dev_zgeqrf => null()
  procedure(la_dev_zunmqr_if), pointer :: dev_zunmqr => null()
  procedure(la_dev_zqrpp_if), pointer :: dev_zqrpp => null()
  procedure(la_dev_call_if), pointer :: dev_sync => null()
  procedure(la_dev_call_if), pointer :: dev_finalize => null()
contains
  !> Installs the device variants of a backend (Accel_init); an empty la_device_t() restores the host calls.
  subroutine la_set_device(table)
    type(la_device_t), intent(in) :: table
    dev_zgemm => table%gemm
    dev_zgemm_cr => table%gemm_cr
    dev_ztrsm => table%trsm
    dev_zgetrf => table%getrf
    dev_zgetri => table%getri
    dev_zgeqrf => table%geqrf
    dev_zunmqr => table%unmqr
    dev_zqrpp => table%qrpp
    dev_sync => table%sync
    dev_finalize => table%finalize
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
