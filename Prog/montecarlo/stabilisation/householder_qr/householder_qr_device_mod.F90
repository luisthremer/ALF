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
!> Device variant 'openmp_offload' of the stabilisation scheme householder_qr (GPU builds only): the sweep's UDV states
!> and G stay on the device, the decomposition and CGR are the device kernels of gpu_stab_mod.
!>
!> @details
!> The variant is offered in Setup_accel for the storage layouts the device path supports (default, STAB3, LOG; STAB3 not
!> on HIP) and is then the default variant of the scheme. Whether the device path is active is only known after
!> Setup_gpu. Use the host variant when device stabilisation is off or
!> walker%device%host_sweep is set for a MALA sweep.
!> Step contract as the host variant (stab_step_if): exchange with the storage, CGR of every computed flavour, the
!> determinant phase to walker%Phase_array(nf) and the guard numbers to chk(nf); Op_phase, the guard and the phase
!> product are done by Stabilise (stabilisation_mod) after either variant. G stays on the device (G_d): host readers of
!> walker%GR call gpu_g_host (the measurement, Tau_m and Tau_p points of the sweep).
!--------------------------------------------------------------------
module householder_qr_device_mod
  Use stabilisation_mod, only: g_check_t, stab_op_t, Stab_variant_add, Stab_group_add, Stab_apply_add, Stab_whole_steps
  Use qmc_group_mod, only: walker_group_t
  Use device_memory_mod, only: residence
  Use UDV_State_mod, only: UDV_LAYOUT
  Use iso_fortran_env, only: int64
  Use gpu_stab_group_mod, only: gpu_stab_group_apply, gpu_stab_group_tau_reset, gpu_stab_group_tau_wrap
  Use accel_config_mod, only: Accel_limit, Accel_declare_flag, Accel_declare_number, ACCEL_EXPERIMENTAL
  Use qmc_walker_mod, only: qmc_walker_t, Reset_udv
  Use Hamiltonian_main, only: N_FL_eff, Calc_Fl_map, Ltrot
  Use householder_qr_mod, only: Householder_qr_begin_host, Householder_qr_step_host
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_require, gpu_stab_wrapur, gpu_stab_wrapul, gpu_stab_exchange, gpu_stab_cgr, &
       &                  gpu_stab_reset_l, gpu_stab_reset_r, gpu_stab_reset_st
  Implicit none
  private

  Integer(int64), protected, public :: gpu_individual_steps=0
  public :: Householder_qr_device_declare_settings, Householder_qr_begin_device, Householder_qr_step_device

contains

  !> @brief Offers the device variant to the stabilisation dispatcher (Setup_accel), only for the layouts and backends
  !> of this build that have a device stabilisation (the others keep the host variant, see gpu_supported).
  !> @details Also declares the experimental decompose of gpu_stab_mod: gpu_stab_bgs (BCGS2 with CholeskyQR2 panels and
  !> Householder retry; default off; ignored in STABLOG / STAB3 builds and for the projector) and its panel width
  !> gpu_stab_bgs_nb (default 128); gpu_stab_bgs_cgr (default off, independent of gpu_stab_bgs): the same QR for the matrix T of
  !> the CGR, Q applied by ZGEMM.
  subroutine Householder_qr_device_declare_settings()
#if !(defined(STAB1) || defined(STAB2))
    call Accel_declare_flag('gpu_stab_bgs', .false., ACCEL_EXPERIMENTAL)
    call Accel_declare_number('gpu_stab_bgs_nb', 128, 1, 4096, ACCEL_EXPERIMENTAL)
    call Accel_declare_flag('gpu_stab_bgs_cgr', .false., ACCEL_EXPERIMENTAL)
#if defined(STAB3)
    if (Accel_limit('stab3')) return          ! a backend that cannot run the STAB3 layout on the device
#endif
    call Stab_variant_add('householder_qr', 'openmp_offload', Householder_qr_begin_device, Householder_qr_step_device, .true.)
    Call Stab_apply_add('householder_qr', 'openmp_offload', Householder_qr_apply_device)
    If (UDV_LAYOUT=='default') Call Stab_group_add('householder_qr','openmp_offload', &
         & gpu_stab_group_tau_reset,gpu_stab_group_tau_wrap)
#endif
  end subroutine Householder_qr_device_declare_settings

  !> @brief Device variant, slot procedure (stab_apply_if): a resident group at once, the one-walker mirror in whole steps.
  subroutine Householder_qr_apply_device(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    If (residence%shape%with_stab) then
       call gpu_stab_group_apply(group, ops, chk)
    else
       call Stab_whole_steps(group, ops, chk)
    endif
  end subroutine Householder_qr_apply_device

  !> @brief Device variant, start of a sweep (stab_begin_if): the host state and, if the device path is on, the device state.
  subroutine Householder_qr_begin_device(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    Integer :: nf_eff
    if (gpu_stab_on .and. .not.walker%device%host_sweep) call gpu_stab_require(walker%device)
    call Householder_qr_begin_host(walker, dir)
    If (.not. gpu_stab_on .or. walker%device%host_sweep) return
    Do nf_eff = 1, N_FL_eff
       If (dir > 0) then
          call gpu_stab_reset_r(walker%device, nf_eff)
       else
          call gpu_stab_reset_l(walker%device, nf_eff)
       endif
    Enddo
  end subroutine Householder_qr_begin_device

  !> @brief Device variant, stabilisation slice Stab_nt(nst) (stab_step_if). CGR variant NVAR = 2 above Ltrot/2.
  subroutine Householder_qr_step_device(walker, nst, dir, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t), intent(inout) :: chk(:)
    Integer :: nt, nf, nf_eff, nvar
    Logical :: sweep_end

    If (.not. gpu_stab_on .or. walker%device%host_sweep) then
       call Householder_qr_step_host(walker, nst, dir, chk)
       return
    endif
    call gpu_stab_require(walker%device)
    nt = walker%Stab_nt(nst)
    sweep_end = (dir < 0 .and. nst == 0)
    If (dir > 0) then
       call gpu_stab_wrapur(walker%device, walker%Stab_nt(nst-1), nt)
       Do nf_eff = 1, N_FL_eff
          call gpu_stab_exchange(walker%device, nst, nf_eff, .true., walker%udvst(nst, nf_eff))
       Enddo
    elseif (.not. sweep_end) then
       call gpu_stab_wrapul(walker%device, walker%Stab_nt(nst+1), nt)
       Do nf_eff = 1, N_FL_eff
          ! with Ltau = 1 the new udvst(nst) is also copied to the host object (read by TAU_M)
          call gpu_stab_exchange(walker%device, nst, nf_eff, .false., walker%udvst(nst, nf_eff))
       Enddo
    else
       ! end of the downward sweep: udvl down to slice 0, udvr = 1 (device and host)
       call gpu_stab_wrapul(walker%device, walker%Stab_nt(1), nt)
       Do nf_eff = 1, N_FL_eff
          call gpu_stab_reset_r(walker%device, nf_eff)
       Enddo
       call Reset_udv(walker%udvr, 'r')
    endif
    nvar = 1
    If (nt > Ltrot/2) nvar = 2
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       call gpu_stab_cgr(walker%device, nf_eff, nf, nvar, walker%GR, walker%Phase_array(nf), .true., .true., chk(nf))
    Enddo
    If (sweep_end) then
       ! udvst(NSTM) = 1 for the next upward sweep (after the CGR, as the host variant)
       Do nf_eff = 1, N_FL_eff
          call gpu_stab_reset_st(walker%device, walker%NSTM, nf_eff)
       Enddo
       call Reset_udv(walker%udvst(walker%NSTM,:), 'l')
    endif
    gpu_individual_steps=gpu_individual_steps+1
  end subroutine Householder_qr_step_device

end module householder_qr_device_mod
