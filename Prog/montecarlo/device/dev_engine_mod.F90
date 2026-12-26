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
!> @brief
!> Start and end of the device engine, and the variants it offers to the slots of the sweep.
!> @details
!> A GPU build offers these variants and no host ones: the shell is the same as in a CPU build, its slots point here. Every
!> walker group has its own state on the device (dev_group_mod). There is one local update (dev_tile_mod), so the
!> names standard, delayed, submatrix and auto of Sequential_scheme all stand for it.
#ifdef ALF_GPU
Module dev_engine_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use Hamiltonian_main, only: Group_Comm, N_FL
  Use QMC_runtime_var, only: get_Ltau, get_Sequential_MALA
  Use comm_mod, only: is_root
  Use accel_config_mod, only: ACCEL_STABLE, Accel_declare_int, Accel_declare_flag, Accel_get_log
  Use accel_coverage_mod, only: Coverage_set_path, Coverage_enforce, Coverage_report, Coverage_add, COV_ASSISTED, COV_DEVICE
  Use accelerate_mod, only: Local_update_add, Local_update_declare, Propagate_slice_add, Measure_add
  Use stabilisation_mod, only: g_check_t, stab_op_t, Stab_scheme_add, Stab_variant_add, STAB_RESET, STAB_RESET_STORED, STAB_ADVANCE, &
       &                       STAB_STORE, STAB_GREEN
  Use slot_forces_mod, only: Forces_add
  Use time_displaced_mod, only: Tau_step_add
  Use qmc_group_mod, only: walker_group_t
  Use dev_group_mod, only: dev_group_t, model, groups, n_groups, most_in_flight, Dev_group_setup, Dev_group_free, Dev_model_free, Dev_find, Dev_begin, Dev_end, Dev_find_id, &
       &                   Dev_error, Dev_stage, SL, SR, STAGE_NAME, N_STAGE, AT_NONE, AT_OTHER
  Use dev_stack_mod, only: Dev_reset, Dev_reset_stored, Dev_advance, Dev_exchange, Dev_green
  Use dev_update_mod, only: Dev_wrap, Dev_ratio, Dev_accept, Dev_flush, Dev_force, Dev_store, Dev_recall, Dev_place, Dev_propagate, &
       &                    Dev_stack_fill, Dev_stack_rebuild, Dev_stack_start, Dev_stack_refresh, Dev_stack_det, Dev_force_slice
  Use dev_tile_mod, only: Dev_block, Dev_block_ready, Dev_tile_setup, Dev_tile_free, Dev_tile_group_free, Dev_tile_host_why
  Use dev_hop_mod, only: Hop_plan_text
  Use dev_tau_mod, only: Dev_tau_begin, Dev_tau_open, Dev_tau_slice, Dev_tau_stab, Dev_tau_end
  Use dev_measure_mod, only: Dev_measure_eq, Dev_measure_tau, Dev_measure_setup, Dev_measure_flush, Dev_measure_free
  Use dev_obs_plan_mod, only: plan
  Use debug_config_mod, only: Debug_is
  Implicit none
  Private
  Public :: Engine_declare, Engine_start, Engine_bin, Engine_finish, Engine_launches

  Integer, parameter :: dp = kind(0.d0)
  Character (len=*), parameter :: NAME = 'openmp_offload'

Contains

  !> @brief Offers the device variant of every slot (Setup_accel, before the settings are checked).
  Subroutine Engine_declare()
    Character (len=16), parameter :: scheme(4) = [character(len=16) :: 'standard', 'delayed', 'submatrix', 'auto']
    Integer :: i
    Do i = 1, size(scheme)
       Call Local_update_add(trim(scheme(i)), Dev_wrap, Dev_ratio, Dev_accept, Dev_flush, Dev_force, Dev_store, Dev_recall, &
            & ACCEL_STABLE, .true., block=Dev_block, ready=Dev_block_ready, place=Dev_place)
    Enddo
    Call Local_update_declare()
    Do i = 2, size(scheme)
       Call Accel_declare_int('Sequential_scheme', scheme(i), 'N_delay', 0, -1, huge(0))
    Enddo
    Call Propagate_slice_add(NAME, Dev_propagate, ACCEL_STABLE, .true.)
    Call Measure_add(NAME, Dev_measure_eq, Dev_measure_tau, ACCEL_STABLE, .true.)
    Call Stab_scheme_add('householder_qr', ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')
    Call Stab_variant_add('householder_qr', NAME, Engine_stabilise, .true.)
    Call Tau_step_add(NAME, Dev_tau_begin, Dev_tau_open, Dev_tau_slice, Dev_tau_stab, Dev_tau_end, ACCEL_STABLE, .true.)
    Call Forces_add(NAME, Dev_stack_rebuild, Dev_stack_start, Dev_stack_refresh, Dev_stack_det, Dev_force_slice, ACCEL_STABLE, .true.)
    Call Accel_declare_flag('coverage_strict', .false., ACCEL_STABLE)
  End Subroutine Engine_declare

  !> @brief The state of every walker group on the device; the walkers get their Green functions afterwards (Walker_init_GR).
  Subroutine Engine_start(host_groups, file_info)
    Type (walker_group_t), intent(inout) :: host_groups(:)
    Character (len=*), intent(in) :: file_info
    Integer :: ig
    If (Debug_is('cgr_phase_check', '.true.') .or. Debug_is('cgr_fault', 'det')) &
         & Call Dev_error('cgr_phase_check and cgr_fault test the Green function of the host variant: use a CPU build')
    Do ig = 1, size(host_groups)
       Associate (g => host_groups(ig))
         Call Dev_group_setup(g%ctx%lanes(:)%logical_id, g%walkers(1)%Stab_nt, g%ctx%G, get_Ltau() == 1)
       End associate
    Enddo
    Call Dev_tile_setup(host_groups(1)%walkers(1)%sigma)
    Call Dev_measure_setup(host_groups(1)%walkers(1)%sigma)
    Do ig = 1, size(host_groups)
       Call Dev_stack_fill(host_groups(ig)%ctx%lanes)
    Enddo
    If (get_Sequential_MALA()) then
       Call Coverage_add('Sequential_scheme', 'accept decision, per vertex', COV_ASSISTED, 'sequential MALA: proposal and decision on the host')
    elseif (len_trim(Dev_tile_host_why()) > 0) then
       Call Coverage_add('Sequential_scheme', 'accept decision, per vertex', COV_ASSISTED, trim(Dev_tile_host_why()))
    Endif
    Call observables_where(1, 'equal-time observables of the model')
    If (get_Ltau() == 1) Call observables_where(2, 'time-displaced observables of the model')
    Call Coverage_set_path(.true.)
    Call Coverage_enforce(Accel_get_log('coverage_strict'), .true., file_info, is_root(Group_Comm))
    Call Coverage_report(file_info, is_root(Group_Comm), .true.)
  End Subroutine Engine_start

  Subroutine observables_where(p, what)
    Integer, intent(in) :: p
    Character (len=*), intent(in) :: what
    If (plan%ok(p)) then
       Call Coverage_add('measure', what, COV_DEVICE, '')
    else
       Call Coverage_add('measure', what, COV_ASSISTED, 'Green functions copied to the host once per measured slice: '//trim(plan%why(p)))
    Endif
  End Subroutine observables_where

  !> @brief End of a bin: the observables that were summed on the device.
  Subroutine Engine_bin()
    Call Dev_measure_flush()
  End Subroutine Engine_bin

  !> @brief Counters to the info file, device memory free.
  Subroutine Engine_finish(host_groups, file_info)
    Type (walker_group_t), intent(inout) :: host_groups(:)
    Character (len=*), intent(in) :: file_info
    Type (dev_group_t), pointer :: d
    Integer :: ig, lane, unit, i
    If (is_root(Group_Comm)) then
       Open (newunit=unit, file=file_info, status='unknown', position='append')
       Associate (g => groups(1:n_groups))
         Write (unit,'(12(A,I0))') ' Device engine: slices=', sum(g%slices), ' groups=', n_groups, ' stabs=', sum(g%stabs), &
              & ' visits=', sum(g%visits), ' blocks=', sum(g%blocks), ' pivots=', sum(g%pivots), ' taus=', sum(g%taus), ' measures=', sum(g%measures), &
              & ' rebuilds=', sum(g%rebuilds), ' launches=', sum(g%launches), &
              & ' at_once=', most_in_flight, ' shared=', sum(g%shared)
         Write (unit,'(2A)') ' Device engine: hopping passes, largest block (r real, c complex):', Hop_plan_text(model%hops)
         Write (unit,'(A,16(1X,A,A,F0.3))') ' Device engine: seconds', (trim(STAGE_NAME(i)), '=', sum(g%sec(i)), i = 1, N_STAGE)
       End associate
       Close (unit)
    Endif
    Call Dev_measure_free()
    Do ig = 1, size(host_groups)
       Call Dev_find_id(host_groups(ig)%ctx%lanes(1)%logical_id, d, lane)
       Call Dev_tile_group_free(d)
       Call Dev_group_free(d, host_groups(ig)%ctx%G)
    Enddo
    Call Dev_tile_free()
    Call Dev_model_free()
  End Subroutine Engine_finish

  Integer (int64) Function Engine_launches()
    Engine_launches = sum(groups(1:n_groups)%launches)
  End Function Engine_launches

  !> @brief The operations of the stabilisation for the whole group (slot stab_scheme), in the order of the list.
  Subroutine Engine_stabilise(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    Type (dev_group_t), pointer :: d
    Complex (dp) :: phase(model%nfe,size(group%walkers))
    Real (dp) :: logdet(model%nfe,size(group%walkers)), check(4,model%nfe,size(group%walkers))
    Integer :: i, w0, nw, side, w, fe, nf
    Call Dev_find(group%ctx%lanes, d, w0)
    Call Dev_begin(d)
    Call Dev_stage(d, AT_OTHER)
    nw = size(group%walkers)
    Do i = 1, size(ops)
       side = merge(SR, SL, ops(i)%side == 'r')
       Select case (ops(i)%what)
       case (STAB_RESET)
          Call Dev_reset(d, w0, nw, side)
       case (STAB_RESET_STORED)
          Call Dev_reset_stored(d, w0, nw)
       case (STAB_ADVANCE)
          Call Dev_advance(d, w0, group%ctx%lanes, side, d%stab_nt(min(ops(i)%from,ops(i)%to)), d%stab_nt(max(ops(i)%from,ops(i)%to)))
       case (STAB_STORE)
          Call Dev_exchange(d, w0, nw, side, ops(i)%to)
       case (STAB_GREEN)
          Call Dev_green(d, w0, nw, SR, 0, .true., group%ctx%G, phase, logdet, check)
          Do w = 1, nw
             Do fe = 1, model%nfe
                nf = model%fl(fe)
                group%walkers(w)%Phase_array(nf) = phase(fe,w)
                chk(nf,w) = g_check_t(check(1,fe,w), check(2,fe,w), nint(check(3,fe,w)), nint(check(4,fe,w)))
             Enddo
          Enddo
       case default
          Call Dev_error('unknown operation of the stabilisation')
       End select
    Enddo
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Engine_stabilise

End Module dev_engine_mod
#endif
