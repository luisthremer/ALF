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
!> SYCL/oneMKL backend (GPU=intel): installs the oneMKL variants of the la_* building blocks (linalg_onemkl_mod).
!>
!> @details
!> One of the files that provide accel_backend_mod; a build compiles exactly one (Libraries/Modules/Makefile). The
!> variants are the former ALF_LA_ONEMKL blocks of linalg_mod, moved here unchanged (ticket #19): each runs on the
!> device when its operands are mapped there and returns .true., else .false. and linalg_mod makes the host call.
!> No sync variant: the oneMKL calls drain their queue themselves.
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_device_t, la_set_device
  use linalg_onemkl_mod, only: om_zgemm, om_zgemm_cr, om_ztrsm, om_zgeqrf, om_zunmqr, om_zgetrf, om_zgetri, om_zqrpp, &
       &                       om_finalize
  implicit none
  private
  public :: Backend_install, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'sycl_onemkl'
contains

  !> @brief Installs the oneMKL variants and the end of run (finalize).
  subroutine Backend_install()
    type(la_device_t) :: t
    t%zgemm => d_zgemm
    t%zgemm_cr => d_zgemm_cr
    t%ztrsm => d_ztrsm
    t%zgetrf => d_zgetrf
    t%zgetri => d_zgetri
    t%zgeqrf => d_zgeqrf
    t%zunmqr => d_zunmqr
    t%zqrpp => d_zqrpp
    t%finalize => om_finalize
    call la_set_device(t)
  end subroutine Backend_install

  logical function d_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    d_zgemm = om_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  end function d_zgemm

  logical function d_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    real(kind=kind(0.d0)), intent(in) :: b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    d_zgemm_cr = om_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
  end function d_zgemm_cr

  logical function d_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    character(len=1), intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    d_ztrsm = om_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
  end function d_ztrsm

  logical function d_zgetrf(m, n, a, lda, ipiv, info)
    integer, intent(in) :: m, n, lda
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*), info
    d_zgetrf = om_zgetrf(m, n, a, lda, ipiv, info)
  end function d_zgetrf

  logical function d_zgetri(n, a, lda, ipiv, work, lwork, info)
    integer, intent(in) :: n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(kind=kind(0.d0)), intent(inout) :: work(*)
    integer, intent(out) :: info
    d_zgetri = om_zgetri(n, a, lda, ipiv, lwork, info)
  end function d_zgetri

  logical function d_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    d_zgeqrf = om_zgeqrf(m, n, a, lda, tau, lwork, info)
  end function d_zgeqrf

  logical function d_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    character(len=1), intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc, lwork
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), tau(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*), work(*)
    integer, intent(out) :: info
    d_zunmqr = om_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, lwork, info)
  end function d_zunmqr

  !> Sizes the host path rejects (m, n <= 0, m < n) stay with the host path, as before the move.
  logical function d_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipvt(*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    d_zqrpp = .false.
    if (m <= 0 .or. n <= 0 .or. m < n) return
    d_zqrpp = om_zqrpp(m, n, a, lda, ipvt, tau, info)
  end function d_zqrpp

end module accel_backend_mod
