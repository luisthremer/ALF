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
!> HIP backend (GPU=amd, experimental, KNOWN_ISSUES R2): installs the hipBLAS/hipSOLVER variants of the la_* building
!> blocks (linalg_hip_mod).
!>
!> @details
!> One of the files that provide accel_backend_mod; a build compiles exactly one (Libraries/Modules/Makefile). The
!> variants are the former ALF_LA_HIP blocks of linalg_mod, moved here unchanged (ticket #19): each runs on the device
!> when all its operands are mapped there and returns .true.; when none is, .false. and linalg_mod makes the host call;
!> a mix stops the run (lh_dev). No sync variant: the wrappers synchronise themselves. Backend_install also declares
!> the HIP settings (hip_qr, hip_async), so Accel_init must come before Accel_check, and the backend's limits; Backend_start
!> installs the HIP kernels in the kernel table (accel_kernels_mod).
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_device_t, la_set_device
  use linalg_hip_mod, only: lh_pz, lh_pd, lh_pi, lh_dev, lh_zgemm, lh_zgemm_cr, lh_ztrsm, lh_zgeqrf, lh_zunmqr, lh_zqrpp, &
       &                    lh_zgetrf, lh_zgetri, Hip_declare_settings
  use accel_config_mod, only: Accel_set_backend_label, Accel_declare_limit
  use accel_coverage_mod, only: Coverage_declare_assisted
  use debug_config_mod, only: Debug_declare_env
  use accel_kernels_mod, only: accel_kernels_t, Kernels_install, Kernels_get
  use hip_omp_kernels_mod, only: hp_tcorr, hp_lu_rhs
  use alf_hipk_mod, only: hk_copyz, hk_ident, hk_setd, hk_setl, hk_scale_cols, hk_diagabs, hk_divrows, hk_phase, &
       &                  hk_scale_row1, hk_scale_col1, hk_triu, hk_perm, hk_perm_vec, hk_ct, hk_rowdiv, hk_colinv, &
       &                  hk_tpup, hk_det_phase, hk_cgr_phase, hk_testscale, hk_prec, hk_scatter_rows, hk_vslice_r, &
       &                  hk_blk_gather, hk_blk_scale, hk_sub_flush_gather, hk_corr, hk_cb_left, hk_cb_right, &
       &                  hk_dly_gpp, hk_dly_wrap, hk_nd, hk_rk_gpp, hk_rk_accept
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'hip'
contains

  !> @brief Declares the HIP settings and installs the hipBLAS/hipSOLVER variants.
  subroutine Backend_install()
    type(la_device_t) :: t
    type(accel_kernels_t) :: k
    call Hip_declare_settings()
    t%gemm => d_zgemm
    t%gemm_cr => d_zgemm_cr
    t%trsm => d_ztrsm
    t%getrf => d_zgetrf
    t%getri => d_zgetri
    t%geqrf => d_zgeqrf
    t%unmqr => d_zunmqr
    t%qrpp => d_zqrpp
    call la_set_device(t)
    call Accel_set_backend_label('HIP (OpenMP offload)', 'HIP')
    call Accel_declare_limit('device_required', 'no OpenMP offload device found (issue #536)')
    call Coverage_declare_assisted('stab_scheme', 'la_zqrpp', 'pre-pivot: column norms on the device, norm test and ordering on the host (norms D->H, ipvt H->D), QR on the device')
    ! T12 B1: device state per walker (gpu_walker_store/load) is checked on GPU=host and nvidia only
    ! public runs with rng = "philox" (#373): tested on GPU=host; the device code on nvidia (#374)
    call Accel_declare_limit('philox', 'Philox is not tested with this GPU backend: only GPU=host and GPU=nvidia'// &
         & ' (issue #421)')
    call Accel_declare_limit('walkers', &
         & 'Error: N_walkers > 1 is not supported (yet) in GPU=amd/intel builds: only GPU=host and nvidia are checked.'// &
         & ' (issue #451)')
    call Accel_declare_limit('stab3', 'STAB3 is not supported on GPU=amd (KNOWN_ISSUES R2, R5: NaN in the tau observables)'// &
         & ' (issue #536)')
    ! global tau moves on GPU=amd: Mz Hubbard runs abort with "Unstable matrix" (KNOWN_ISSUES R6); Propose_S0 is fine
    call Accel_declare_limit('global_tau', 'global tau moves are not supported on GPU=amd (KNOWN_ISSUES R6) (issue #536)')
    ! gfortran amdgcn: the device dimer step aborts (HSA memory aperture violation) and hangs; host variant
    call Accel_declare_limit('dimer_corr', 'dimer correlation on GPU=amd (KNOWN_ISSUES T28-1) (issue #536)')
    ! environment variables of this backend that moved (stop the run, debug_config_mod)
    call Debug_declare_env('ALF_HIP_KERNELS', 'd', 'generic_kernels', '0')
    call Debug_declare_env('ALF_HIP_QR', 'a', 'hip_qr', ' ')
    call Debug_declare_env('ALF_HIP_ASYNC', 'a', 'hip_async', ' ')
    ! OpenMP forms this build must use (also with generic_kernels = .true.): tau correlations, LU of the CGR right-hand side
    k = Kernels_get()
    k%tcorr => hp_tcorr
    k%lu_rhs => hp_lu_rhs
    call Kernels_install(k)
  end subroutine Backend_install

  !> @brief The backend's own kernels in the kernel table (accel_kernels_mod): the HIP kernels of alf_hipk_mod
  !> (alf_hip_kernels.hip.cpp), which replace the OpenMP kernels of the device variants. The OpenMP kernels are not
  !> reliable on gfortran-14 amdgcn (KNOWN_ISSUES R2): generic_kernels = .true. (debug build) is for A/B checks only.
  subroutine Backend_start()
    type(accel_kernels_t) :: k
    k = Kernels_get()
    k%copyz => hk_copyz
    k%ident => hk_ident
    k%setd => hk_setd
    k%setl => hk_setl
    k%scale_cols => hk_scale_cols
    k%diagabs => hk_diagabs
    k%divrows => hk_divrows
    k%phase => hk_phase
    k%scale_row1 => hk_scale_row1
    k%scale_col1 => hk_scale_col1
    k%triu => hk_triu
    k%perm => hk_perm
    k%perm_vec => hk_perm_vec
    k%ct => hk_ct
    k%rowdiv => hk_rowdiv
    k%colinv => hk_colinv
    k%tpup => hk_tpup
    k%det_phase => hk_det_phase
    k%cgr_phase => hk_cgr_phase
    k%testscale => hk_testscale
    k%prec => hk_prec
    k%scatter_rows => hk_scatter_rows
    k%vslice_r => hk_vslice_r
    k%blk_gather => hk_blk_gather
    k%blk_scale => hk_blk_scale
    k%sub_flush_gather => hk_sub_flush_gather
    k%corr => hk_corr
    k%cb_left => hk_cb_left
    k%cb_right => hk_cb_right
    k%dly_gpp => hk_dly_gpp
    k%dly_wrap => hk_dly_wrap
    k%nd => hk_nd
    k%rk_gpp => hk_rk_gpp
    k%rk_accept => hk_rk_accept
    call Kernels_install(k)
  end subroutine Backend_start

  logical function d_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    d_zgemm = lh_dev([lh_pz(a), lh_pz(b), lh_pz(c)], 'la_zgemm')
    if (d_zgemm) call lh_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  end function d_zgemm

  logical function d_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    real(kind=kind(0.d0)), intent(in) :: b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    d_zgemm_cr = lh_dev([lh_pz(a), lh_pd(b), lh_pz(c)], 'la_zgemm_cr')
    if (d_zgemm_cr) call lh_zgemm_cr(m, n, k, a, lda, b, ldb, c, ldc)
  end function d_zgemm_cr

  logical function d_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    character(len=1), intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(kind=kind(0.d0)), intent(in) :: alpha
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: b(ldb,*)
    d_ztrsm = lh_dev([lh_pz(a), lh_pz(b)], 'la_ztrsm')
    if (d_ztrsm) call lh_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
  end function d_ztrsm

  logical function d_zgetrf(m, n, a, lda, ipiv, info)
    integer, intent(in) :: m, n, lda
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*), info
    d_zgetrf = lh_dev([lh_pz(a), lh_pi(ipiv)], 'la_zgetrf')
    if (d_zgetrf) call lh_zgetrf(m, n, a, lda, ipiv, info)
  end function d_zgetrf

  logical function d_zgetri(n, a, lda, ipiv, work, lwork, info)
    integer, intent(in) :: n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(kind=kind(0.d0)), intent(inout) :: work(*)
    integer, intent(out) :: info
    d_zgetri = .false.
    if (lwork == -1) return
    d_zgetri = lh_dev([lh_pz(a), lh_pi(ipiv)], 'la_zgetri')
    if (d_zgetri) call lh_zgetri(n, a, lda, ipiv, info)
  end function d_zgetri

  logical function d_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    d_zgeqrf = .false.
    if (lwork == -1) return
    d_zgeqrf = lh_dev([lh_pz(a), lh_pz(tau)], 'la_zgeqrf')
    if (d_zgeqrf) call lh_zgeqrf(m, n, a, lda, tau, info)
  end function d_zgeqrf

  logical function d_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    character(len=1), intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc, lwork
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), tau(*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*), work(*)
    integer, intent(out) :: info
    d_zunmqr = .false.
    if (lwork == -1) return
    d_zunmqr = lh_dev([lh_pz(a), lh_pz(tau), lh_pz(c)], 'la_zunmqr')
    if (d_zunmqr) call lh_zunmqr(side, trans, m, n, k, a, lda, tau, c, ldc, info)
  end function d_zunmqr

  !> Runs before the size checks of the host path, as before the move.
  logical function d_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipvt(*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    d_zqrpp = lh_dev([lh_pz(a), lh_pz(tau), lh_pi(ipvt)], 'la_zqrpp')
    if (d_zqrpp) call lh_zqrpp(m, n, a, lda, ipvt, tau, info)
  end function d_zqrpp

end module accel_backend_mod
