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
!> call. The QMC code calls these wrappers instead of the vendor library, so
!> that a GPU backend (e.g. OpenMP `dispatch` to oneMKL) changes only this
!> module. Expected placement in such a backend:
!>  - device: the BLAS routines, zgetrf/zgetrs/zgetri;
!>  - host only (no GPU version in oneMKL): zgeqp3, zungqr, zgesvd, zheev, zgeev;
!>  - auxiliary (zlaset, zlapmr, zlapmt): simple loops, to be offloaded as kernels.
!> Unlike the implicit interface of an external routine, the interfaces
!> here are checked by the compiler (types, ranks, intents).
!--------------------------------------------------------------------
module linalg_mod
  use iso_c_binding, only: c_loc, c_f_pointer
  use iso_fortran_env, only: int64
#if defined(ALF_LA_ONEMKL)
  use linalg_onemkl_mod, only: om_zpotrf
  use linalg_onemkl_mod, only: om_zgemm, om_zgemm_cr, om_ztrsm, om_zgeqrf, om_zunmqr, om_zgetrf, om_zgetri, om_zqrpp, om_finalize
#endif
#if defined(ALF_LA_CUDA)
  use linalg_cuda_mod, only: cu_zgemm, cu_zgemm_cr, cu_ztrsm, cu_zgeqrf, cu_zunmqr, cu_zgetrf, cu_zgetri, &
       &                     cu_qrpp_on_device, cu_colnorms, cu_permute_cols, la_cuda_sync, la_cuda_finalize
#endif
#if defined(ALF_LA_HIP)
  use linalg_hip_mod, only: lh_pz, lh_pd, lh_pi, lh_dev, lh_zgemm, lh_zgemm_cr, lh_ztrsm, lh_zgeqrf, lh_zunmqr, lh_zqrpp, &
       &    lh_zgetrf, lh_zgetri
#endif
  implicit none
  private
  public :: la_zpotrf
  public :: la_dznrm2, la_zqrpp, la_zgemm, la_zgemm_cr, la_zhemm, la_ztrsm, la_ztrmm, la_zgemv, la_zgeru, la_zscal, la_zcopy, &
       &    la_zlacpy, la_zgetrf, la_zgetrs, la_zgetri, la_zgeqrf, la_zgeqp3, la_zungqr, la_zunmqr, &
       &    la_zlaset, la_zlapmr, la_zlapmt, la_zgesvd, la_zheev, la_zgeev, &
       &    la_device_sync, la_device_finalize
contains
  !> Vendor-neutral synchronisation point of the device backend: waits for the queued device work and checks deferred error
  !> slots (CUDA: stream wait + cuSOLVER info slots).  No-op for GPU=none/host and for backends that need no explicit wait
  !> (HIP: the wrappers synchronise themselves, ALF_HIP_ASYNC; oneMKL: queue drained inside its own calls).
  subroutine la_device_sync()
#if defined(ALF_LA_CUDA)
    call la_cuda_sync()
#endif
  end subroutine la_device_sync

  !> Vendor-neutral end of run for the backend: last sync, frees library handles and device scratch.  No-op without a backend.
  subroutine la_device_finalize()
#if defined(ALF_LA_ONEMKL)
    call om_finalize()
#endif
#if defined(ALF_LA_CUDA)
    call la_cuda_finalize()
#endif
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
    integer :: i, j, k, kk
    logical :: done(max(n,1))
#if defined(ALF_LA_CUDA)
    logical :: dev
#endif
    external :: zgeqrf
    info = 0
    if (lwork == -1) then
       call zgeqrf(m, n, a, lda, tau, work, lwork, info)
       return
    endif
#if defined(ALF_LA_HIP)
    if (lh_dev([lh_pz(a), lh_pz(tau), lh_pi(ipvt)], 'la_zqrpp')) then
       call lh_zqrpp(m, n, a, lda, ipvt, tau, info)
       return
    endif
#endif
    if (m <= 0 .or. n <= 0) return
    if (m < n) then
       info = -1
       return
    endif
#if defined(ALF_LA_ONEMKL)
    if (om_zqrpp(m, n, a, lda, ipvt, tau, info)) return
#endif
#if defined(ALF_LA_CUDA)
    ! device matrix: norms on the device (NaN for a NaN or Inf column), sort and test on the host, permutation on the device
    dev = cu_qrpp_on_device(a, tau, ipvt)
    if (dev) then
       call cu_colnorms(m, n, a, lda, nrm)
       do j = 1, n
          if (la_not_finite(nrm(j))) then
             info = -101
             return
          endif
       enddo
    else
#endif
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
#if defined(ALF_LA_CUDA)
    endif
#endif
    ! stable descending insertion sort of the column norms
    do j = 1, n
       ipvt(j) = j
    enddo
    do i = 2, n
       kk = ipvt(i)
       j = i - 1
       do while (j >= 1)
          if (nrm(ipvt(j)) >= nrm(kk)) exit
          ipvt(j+1) = ipvt(j)
          j = j - 1
       enddo
       ipvt(j+1) = kk
    enddo
#if defined(ALF_LA_CUDA)
    if (dev) then
       call cu_permute_cols(m, n, a, lda, ipvt)
       call la_zgeqrf(m, n, a, lda, tau, work, lwork, info)
       return
    endif
#endif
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

  !> C = alpha op(A) op(B) + beta C (BLAS 3)
  subroutine la_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: zgemm
#if defined(ALF_LA_ONEMKL)
    if (om_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)) return
#endif
#if defined(ALF_LA_CUDA)
    call cu_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc, done)
    if (done) return
#endif
#if defined(ALF_LA_HIP)
    if (lh_dev([lh_pz(a), lh_pz(b), lh_pz(c)], 'la_zgemm')) then
       call lh_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
       return
    endif
#endif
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
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: dgemm
    if (m <= 0 .or. n <= 0) return
#if defined(ALF_LA_ONEMKL)
    if (om_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)) return
#endif
#if defined(ALF_LA_CUDA)
    call cu_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc, done)
    if (done) return
#endif
#if defined(ALF_LA_HIP)
    if (lh_dev([lh_pz(a), lh_pd(b), lh_pz(c)], 'la_zgemm_cr')) then
       call lh_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
       return
    endif
#endif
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
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: ztrsm
#if defined(ALF_LA_ONEMKL)
    if (om_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)) return
#endif
#if defined(ALF_LA_CUDA)
    call cu_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb, done)
    if (done) return
#endif
#if defined(ALF_LA_HIP)
    if (lh_dev([lh_pz(a), lh_pz(b)], 'la_ztrsm')) then
       call lh_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
       return
    endif
#endif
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
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: zgetrf
#if defined(ALF_LA_ONEMKL)
    if (om_zgetrf(m, n, a, lda, ipiv, info)) return
#endif
#if defined(ALF_LA_CUDA)
    call cu_zgetrf(m, n, a, lda, ipiv, done)
    if (done) then
       info = 0                    ! cuSOLVER info is checked asynchronously (linalg_cuda_mod)
       return
    endif
#endif
#if defined(ALF_LA_HIP)
    if (lh_dev([lh_pz(a), lh_pi(ipiv)], 'la_zgetrf')) then
       call lh_zgetrf(m, n, a, lda, ipiv, info)
       return
    endif
#endif
    call zgetrf(m, n, a, lda, ipiv, info)
  end subroutine la_zgetrf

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
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: zgetri
#if defined(ALF_LA_ONEMKL)
    if (om_zgetri(n, a, lda, ipiv, lwork, info)) return
#endif
#if defined(ALF_LA_CUDA)
    if (lwork /= -1) then
       call cu_zgetri(n, a, lda, ipiv, done)
       if (done) then
          info = 0
          return
       endif
    endif
#endif
#if defined(ALF_LA_HIP)
    if (lwork /= -1) then
       if (lh_dev([lh_pz(a), lh_pi(ipiv)], 'la_zgetri')) then
          call lh_zgetri(n, a, lda, ipiv, info)
          return
       endif
    endif
#endif
    call zgetri(n, a, lda, ipiv, work, lwork, info)
  end subroutine la_zgetri

  !> QR factorisation
  !> RD (cholqr): Cholesky A = R^H R (uplo 'U'), on the device with oneMKL, else host LAPACK (GPU=host / CPU)
  subroutine la_zpotrf(n, a, lda, info)
    integer, intent(in) :: n, lda
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    external :: zpotrf
#if defined(ALF_LA_ONEMKL)
    if (om_zpotrf(n, a, lda, info)) return
#endif
    call zpotrf('U', n, a, lda, info)
  end subroutine la_zpotrf

  subroutine la_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: zgeqrf
#if defined(ALF_LA_ONEMKL)
    if (om_zgeqrf(m, n, a, lda, tau, lwork, info)) return
#endif
#if defined(ALF_LA_CUDA)
    if (lwork /= -1) then
       call cu_zgeqrf(m, n, a, lda, tau, done)
       if (done) then
          info = 0
          return
       endif
    endif
#endif
#if defined(ALF_LA_HIP)
    if (lwork /= -1) then
       if (lh_dev([lh_pz(a), lh_pz(tau)], 'la_zgeqrf')) then
          call lh_zgeqrf(m, n, a, lda, tau, info)
          return
       endif
    endif
#endif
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
#if defined(ALF_LA_CUDA)
    logical :: done
#endif
    external :: zunmqr
#if defined(ALF_LA_ONEMKL)
    if (om_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, lwork, info)) return
#endif
#if defined(ALF_LA_CUDA)
    if (lwork /= -1) then
       call cu_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, done)
       if (done) then
          info = 0
          return
       endif
    endif
#endif
#if defined(ALF_LA_HIP)
    if (lwork /= -1) then
       if (lh_dev([lh_pz(a), lh_pz(tau), lh_pz(c)], 'la_zunmqr')) then
          call lh_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, info)
          return
       endif
    endif
#endif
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
