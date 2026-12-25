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
!> SYCL/oneMKL backend (GPU=intel): installs the oneMKL variants of the la_* building blocks (linalg_onemkl_mod).
!>
!> @details
!> One of the files that provide accel_backend_mod; a build compiles exactly one (Libraries/Modules/Makefile). The
!> variants are the former ALF_LA_ONEMKL blocks of linalg_mod, moved here unchanged (ticket #19): each runs on the
!> device when its operands are mapped there and returns .true., else .false. and linalg_mod makes the host call.
!> Batched calls wait for completion on the shared queue. Also declares the backend's settings, limits and moved
!> environment variables, and installs its own kernels (sycl_kernels_mod) in the kernel table.
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_device_t, la_set_device
  use linalg_onemkl_mod, only: om_zgemm, om_zgemm_cr, om_ztrsm, om_zgeqrf, om_zunmqr, om_zgetrf, om_zgetri, om_zqrpp, &
       &                       om_finalize, om_sync, om_free_bytes, om_batch_workspace, om_batch_reserve, &
       &                       om_batch_gemm, om_batch_trsm, om_batch_geqrf, om_batch_getrf, om_batch_getri
  use accel_config_mod, only: Accel_set_backend_label, Accel_declare_limit
  use accel_coverage_mod, only: Coverage_declare_assisted
  use debug_config_mod, only: Debug_declare_env
  use accel_kernels_mod, only: accel_kernels_t, Kernels_install, Kernels_get
  use sycl_kernels_mod, only: Sycl_declare_settings, Sycl_start, sb_vxb_init
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'sycl_onemkl'
contains

  !> @brief Installs the oneMKL variants and the end of run (finalize).
  subroutine Backend_install()
    type(la_device_t) :: t
    type(accel_kernels_t) :: k
    t%gemm => d_zgemm
    t%gemm_cr => d_zgemm_cr
    t%trsm => d_ztrsm
    t%getrf => d_zgetrf
    t%getri => d_zgetri
    t%geqrf => d_zgeqrf
    t%unmqr => d_zunmqr
    t%decompose_unmqr => d_zunmqr
    t%qrpp => d_zqrpp
    t%batch_gemm => om_batch_gemm
    t%batch_trsm => om_batch_trsm
    t%batch_geqrf => om_batch_geqrf
    t%batch_getrf => om_batch_getrf
    t%batch_getri => om_batch_getri
    t%batch_workspace => om_batch_workspace
    t%batch_reserve => om_batch_reserve
    t%sync => om_sync
    t%finalize => om_finalize
    call la_set_device(t)
    call Accel_set_backend_label('SYCL/oneMKL (OpenMP offload)', 'ONEMKL')
    call Accel_declare_limit('device_required', 'no OpenMP offload device found (issue #536)')
    call Coverage_declare_assisted('stab_scheme', 'la_zqrpp', 'pre-pivot: column norms on the device, norm test and ordering on the host (norms D->H, ipvt H->D), QR on the device')
    ! public runs with rng = "philox" (#421): single walkers are checked on the device in serial and MPI builds with
    ! plain files and the default stabilisation; every other build keeps the refusal. The reasons fit 256 characters.
    call Accel_declare_limit('philox_builds', 'Philox is not tested with this GPU backend in this build: '// &
         & 'only without Tempering, parallel parameters, HDF5, STAB1/2/3 and LOG (issue #421)')
    ! several walkers (#402): resident groups, and individual walkers with the same plain sweeps, are checked on the
    ! device in serial builds with plain files and the default stabilisation; everything else keeps the refusal
    call Accel_declare_limit('walkers_builds', &
         & 'Error: N_walkers > 1 is not supported (yet) in GPU=amd/intel builds with MPI, HDF5, STAB1/2/3 or LOG.'// &
         & ' (issue #402)')
    call Accel_declare_limit('walkers_plain', 'Error: N_walkers > 1 is not supported (yet) in GPU=amd/intel builds '// &
         & 'with these updates, Sequential_scheme or fields. (issue #402)')
    ! environment variables of this backend that moved to the acceleration file (stop the run, debug_config_mod)
    call Debug_declare_env('ALFSH_ASYNCBLK', 'a', 'sycl_asyncblk', ' ')
    call Debug_declare_env('ALFSH_BLKFUSE', 'a', 'sycl_blkfuse', ' ')
    call Debug_declare_env('ALFSH_BLKPF', 'a', 'sycl_blkpf', ' ')
    call Debug_declare_env('ALFSH_OBSCORR', 'a', 'sycl_obscorr', ' ')
    call Sycl_declare_settings()
    k = Kernels_get()
    k%free_bytes => om_free_bytes
    k%vxb_init => sb_vxb_init          ! the native vertex-block kernel runs on the interop queue
    call Kernels_install(k)
  end subroutine Backend_install

  !> @brief The backend's own kernels in the kernel table (accel_kernels_mod), after the settings are read: the SYCL
  !> correlation sums (sycl_obscorr) and the asynchronous block path of the submatrix update (sycl_kernels_mod).
  subroutine Backend_start()
    type(accel_kernels_t) :: k
    k = Kernels_get()
    call Sycl_start(k)
    call Kernels_install(k)
  end subroutine Backend_start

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
