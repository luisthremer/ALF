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

Module qmc_sweep_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Sequential sweeps of a walker group: local updates slice by slice
  !> (WRAPGRUP/WRAPGRDO), stabilisation at the slices Stab_nt (slot of
  !> stabilisation_mod: Stab_begin, Stabilise), and the equal-time (and, for
  !> Ltau = 1, time-displaced) measurements.
  !>
  !> @details
  !> Walker groups (ticket #31): the sweep runs over the time slices once for the whole group; each algorithm step
  !> of a slice (Wrap_slice, Stabilise_group, Measure_slice, Tau_p_group, Tau_m_group) takes the group and is the one
  !> place of its walker loop, so that a batched variant replaces that loop by one slot call with nw = size(group).
  !> Inside the loop the step activates each walker of a larger group (Walker_select / Walker_release); a group of one
  !> is active for the whole sweep, and the calls are then those of the single-walker sweep.
  !> The measurement calls (slot Measure_eq, Tau_m, Tau_p) are the points where a
  !> device variant may hold the Green function on the device: before each host reader of walker%GR the sweep
  !> calls the synchronisation point Walker_sync_g of the slot walker_sync (the host variant does nothing).
  !> One slot call per group (luisthremer/ALF#327): for a group of several walkers Wrap_slice hands the whole group to
  !> the slots propagate_slice and local_update in one call each (Wrapgr_group), if the chosen variants of both slots
  !> take a group and the update settings are the plain case (Sweep_group_plan gives the decision and, if it is the
  !> loop, the reason; the info file prints it for walker_group_size > 1). Measure_slice does the same for the slot
  !> measure (Sweep_group_measure_plan). Every other case, and every group of one walker, runs the loop over the
  !> walkers below, unchanged.
  !--------------------------------------------------------------------

  Use qmc_walker_mod, only: qmc_walker_t, Walker_select, Walker_release, Walker_group_lend, Walker_group_return
  Use stabilisation_mod, only: Stab_begin, Stabilise
  Use Hamiltonian_main, only: ham, Ltrot, Thtrot, Projector, Ndim, N_FL
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO, Wrapgr_group, Wrapgr_group_supported
  Use Tau_m_mod, only: Tau_m
  Use Tau_p_mod, only: Tau_p
  Use accelerate_mod, only: Measure_eq, Propagate_slice_takes_group, Local_update_takes_group, Measure_takes_group
  Use accel_config_mod, only: Accel_get_str
  Use replay_mod, only: Replay_on
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_MEASURE, SYNC_G_TAU_P_STAB, SYNC_G_TAU_P_END, SYNC_G_TAU_M, &
       &                          Walker_sync_on_device
  Use device_memory_mod, only: G_d
  Use device_path_mod, only: Device_group_enter, Device_group_leave
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, &
       &                     ST_TAUM, ST_TAUP
  Use QMC_runtime_var, only: get_Propose_S0, get_Nt_sequential_start, get_Nt_sequential_end, &
       &                     get_N_Global_tau, get_Sequential_MALA, get_Delta_t_MALA_sequential, &
       &                     get_Max_Force_MALA_sequential, get_N_Global_tau_MALA, &
       &                     get_delta_t_MALA_global_tau, get_Max_Force_MALA_global_tau, &
       &                     get_LOBS_ST, get_LOBS_EN, get_Ltau, get_Nwrap

  Implicit none
  private

  public :: Sweep_up, Sweep_down, Sweep_group_plan, Sweep_group_measure_plan, Sweep_group_write_info, &
       &    Sweep_group_slices, Sweep_group_measurements

  ! Work arrays of a step that hands a group to a slot in one call: G and the phases of the group in one array each
  Complex (Kind=Kind(0.d0)), allocatable, save :: G_group(:,:,:,:), Phase_group(:)
  ! The decision of Sweep_group_plan for the wrap step (0: not taken yet, 1: one slot call per group, 2: the loop)
  Integer, save :: wrap_plan = 0, meas_plan = 0   ! the same for the equal-time measurement (Sweep_group_measure_plan)
  ! Slices of walker groups done in one slot call per group (wrap step; equal-time measurement), for the info file
  ! and the tests
  Integer (Kind=Kind(0_8)), save :: n_wrap_group = 0, n_meas_group = 0

  contains

    !--------------------------------------------------------------------
    !> @brief
    !> Whether the wrap step (hopping and local updates of a slice) of a group of several walkers is one slot call per
    !> group (\p one_call) or the loop over the walkers, and in the second case why (\p reason).
    !> @details
    !> One call needs: the chosen variants of the slots propagate_slice and local_update take a group (declared where
    !> the variants are offered), the plain vertex loop (Wrapgr_group_supported) and, for replay, a variant that consumes
    !> decisions in group order. Valid after Setup_accel and the set-up of the update schemes.
    !--------------------------------------------------------------------
    Subroutine Sweep_group_plan(one_call, reason)
      Logical,           intent(out) :: one_call
      Character (len=*), intent(out) :: reason
      reason = ''
      If (.not. Propagate_slice_takes_group()) then
         reason = 'propagate_slice = '//trim(Accel_get_str('propagate_slice'))//' serves one walker per call'
      elseif (.not. Local_update_takes_group()) then
         reason = 'Sequential_scheme = '//trim(Accel_get_str('Sequential_scheme'))//' serves one walker per call'
      elseif (Replay_on() .and. Accel_get_str('Sequential_scheme') /= 'group_device') then
         reason = 'record or replay of decisions'
      elseif (.not. Wrapgr_group_supported(get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
           &   get_N_Global_tau(), get_Sequential_MALA(), get_N_Global_tau_MALA(), reason)) then
         continue
      endif
      one_call = (len_trim(reason) == 0)
    end Subroutine Sweep_group_plan

    !--------------------------------------------------------------------
    !> @brief
    !> The same decision for the equal-time measurement of a slice (slot measure): one call per group needs a chosen
    !> variant of measure that takes a group and a variant of walker_sync that keeps G on the host (the synchronisation
    !> point serves one walker).
    !--------------------------------------------------------------------
    Subroutine Sweep_group_measure_plan(one_call, reason)
      Logical,           intent(out) :: one_call
      Character (len=*), intent(out) :: reason
      reason = ''
      If (.not. Measure_takes_group()) then
         reason = 'measure = '//trim(Accel_get_str('measure'))//' serves one walker per call'
      elseif (Walker_sync_on_device()) then
         reason = 'walker_sync = '//trim(Accel_get_str('walker_sync'))//' serves one walker per call'
      endif
      one_call = (len_trim(reason) == 0)
    end Subroutine Sweep_group_measure_plan

    !> @brief The lines of the info file that say how the wrap step and the equal-time measurement treat a walker group
    !> (written for walker_group_size > 1 only, by the caller).
    Subroutine Sweep_group_write_info(unit)
      Integer, intent(in) :: unit
      Logical :: one_call
      Character (len=128) :: reason
      Call Sweep_group_plan(one_call, reason)
      If (one_call) then
         Write(unit,'(A)') ' Walker groups, wrap and local update: one slot call per group'
      else
         Write(unit,'(A)') ' Walker groups, wrap and local update: loop over the walkers ('//trim(reason)//')'
      endif
      Call Sweep_group_measure_plan(one_call, reason)
      If (one_call) then
         Write(unit,'(A)') ' Walker groups, equal-time measurement: one slot call per group'
      else
         Write(unit,'(A)') ' Walker groups, equal-time measurement: loop over the walkers ('//trim(reason)//')'
      endif
    end Subroutine Sweep_group_write_info

    !> @brief Number of slices of walker groups this process did in one slot call per group (wrap step) so far.
    Integer (Kind=Kind(0_8)) function Sweep_group_slices()
      Sweep_group_slices = n_wrap_group
    end function Sweep_group_slices

    !> @brief Number of equal-time measurements of walker groups this process did in one slot call per group so far.
    Integer (Kind=Kind(0_8)) function Sweep_group_measurements()
      Sweep_group_measurements = n_meas_group
    end function Sweep_group_measurements

    !--------------------------------------------------------------------
    !> @brief
    !> Sweep of a walker group from time slice 0 up to Ltrot: local updates and
    !> equal-time measurements; at each stabilisation slice the right
    !> propagation is stored and G is recomputed.
    !--------------------------------------------------------------------
    Subroutine Sweep_up(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1

      Call Slot_timer_start(ST_SWEEP)
      ! Propagation from 1 to Ltrot
      ! Set the right storage to 1
      Call Stab_begin_group(group, +1)

      NST = 1
      DO NTAU = 0, LTROT-1
         NTAU1 = NTAU + 1
         Call Wrap_slice(group, NTAU, +1)

         If (NTAU1 == group(1)%Stab_nt(NST) ) then
            Call Stabilise_group(group, NST, +1)
            NST = NST + 1
         ENDIF

         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1)
      ENDDO
      Call Slot_timer_stop(ST_SWEEP)
    end Subroutine Sweep_up

    !--------------------------------------------------------------------
    !> @brief
    !> Sweep of a walker group from Ltrot down to time slice 0: local updates
    !> and equal-time measurements; at each stabilisation slice the left
    !> propagation is stored and G is recomputed (projector: time-displaced
    !> measurement around Thtrot). Ends with G on slice 0 and, for Ltau = 1, the
    !> time-displaced measurements (Tau_m, or Tau_p in the projector code).
    !--------------------------------------------------------------------
    Subroutine Sweep_down(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1

      Call Slot_timer_start(ST_SWEEP)
      Call Stab_begin_group(group, -1)

      NST = group(1)%NSTM-1
      DO NTAU = LTROT,1,-1
         NTAU1 = NTAU - 1
         Call Wrap_slice(group, NTAU, -1)
         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1)
         IF ( group(1)%Stab_nt(NST) == NTAU1 .AND. NTAU1.NE.0 ) THEN
            Call Stabilise_group(group, NST, -1)
            IF( get_Ltau() == 1 .and. Projector .and. group(1)%Stab_nt(NST)<=THTROT+1 .and. THTROT+1<group(1)%Stab_nt(NST+1) ) &
                 & Call Tau_p_group(group, NST, SYNC_G_TAU_P_STAB)
            NST = NST -1
         ENDIF
      ENDDO

      !Calculate and compare green functions on time slice 0.
      Call Stabilise_group(group, 0, -1)

      IF ( get_Ltau() == 1 .and. .not. Projector ) Call Tau_m_group(group)
      ! When Nwrap > Thtrot+1, the smallest Stab_nt(1)=Nwrap already exceeds
      ! THTROT+1, so the backward-loop condition Stab_nt(NST)<=THTROT+1 was
      ! never met and tau_p was not called above.  At this point GR has just
      ! been recomputed at time 0 = Stab_nt(0) via CGR (line ~991), and
      ! udvl/udvr are set up such that CGRP reproduces GR.  The storage
      ! udvst(1..Nstm) contains fresh left propagations from the backward
      ! sweep, so calling tau_p with NST_IN=0 is correct here.
      IF ( get_LTAU() == 1 .and. Projector .and. group(1)%Stab_nt(1) > THTROT+1 ) Call Tau_p_group(group, 0, SYNC_G_TAU_P_END)
      Call Slot_timer_stop(ST_SWEEP)
    end Subroutine Sweep_down

    !> @brief Start of a sweep (slot stabilisation, Stab_begin) for every walker of the group.
    Subroutine Stab_begin_group(group, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: dir
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         If (size(group) > 1) Call Device_group_enter(group(iw), with_stack=.true.)
         Call Slot_timer_start(ST_BEGIN)
         Call Stab_begin(group(iw), dir)
         Call Slot_timer_stop(ST_BEGIN)
         If (size(group) > 1) Call Device_group_leave(group(iw))
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Stab_begin_group

    !> @brief One time slice of the group, dir = +1 up from slice ntau (WRAPGRUP) or -1 down from slice ntau
    !> (WRAPGRDO): propagation of G and the local updates. A group of several walkers: one slot call per group
    !> (Wrap_slice_group) if Sweep_group_plan says so, else the loop over the walkers.
    Subroutine Wrap_slice(group, ntau, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: iw
      Logical :: one_call
      Character (len=128) :: reason
      If (size(group) > 1) then
         If (wrap_plan == 0) then
            Call Sweep_group_plan(one_call, reason)
            wrap_plan = merge(1, 2, one_call)
         endif
         If (wrap_plan == 1) then
            Call Wrap_slice_group(group, ntau, dir)
            return
         endif
      endif
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         Call Slot_timer_start(ST_WRAP)
         If (dir == +1) then
            CALL WRAPGRUP(group(iw)%GR,NTAU,group(iw)%PHASE,get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         else
            CALL WRAPGRDO(group(iw)%GR,NTAU, group(iw)%PHASE,get_Propose_S0(),get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         endif
         Call Slot_timer_stop(ST_WRAP)
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Wrap_slice

    !> @brief The slice of Wrap_slice for a group of several walkers in one slot call per group: G and the phases of the
    !> group are gathered into one array each, the walkers lend their fields and random number states to the step
    !> (Walker_group_lend), Wrapgr_group does the slice, and everything goes back to the walkers.
    Subroutine Wrap_slice_group(group, ntau, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: iw, nw
      nw = size(group)
      Call Slot_timer_start(ST_WRAP)
      Call Group_gather(group)
      Call Walker_group_lend(group)
      Call Wrapgr_group(G_group, nw, ntau, Phase_group, dir)
      Call Walker_group_return(group)
      Do iw = 1, nw
         group(iw)%GR    = G_group(:,:,:,iw)
         group(iw)%PHASE = Phase_group(iw)
      Enddo
      n_wrap_group = n_wrap_group + 1
      Call Slot_timer_stop(ST_WRAP)
    end Subroutine Wrap_slice_group

    !> @brief G and the phases of the walkers of the group into the work arrays G_group, Phase_group (one array each: the
    !> form a slot call with nw > 1 takes).
    Subroutine Group_gather(group)
      Type (qmc_walker_t), intent(in) :: group(:)
      Integer :: iw, nw
      nw = size(group)
      If (allocated(G_group)) then
         If (size(G_group,4) /= nw) deallocate(G_group, Phase_group)
      endif
      If (.not. allocated(G_group)) allocate(G_group(Ndim,Ndim,N_FL,nw), Phase_group(nw))
      Do iw = 1, nw
         G_group(:,:,:,iw) = group(iw)%GR
         Phase_group(iw)   = group(iw)%PHASE
      Enddo
    end Subroutine Group_gather

    !> @brief Stabilisation at slice Stab_nt(nst) (Stabilise: slot, precision guard, phase) for every walker of the group.
    Subroutine Stabilise_group(group, nst, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         If (size(group) > 1) Call Device_group_enter(group(iw), with_stack=.true.)
         Call Slot_timer_start(ST_STAB)
         Call Stabilise(group(iw), nst, dir)
         Call Slot_timer_stop(ST_STAB)
         If (size(group) > 1) Call Device_group_leave(group(iw))
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Stabilise_group

    !> @brief Equal-time measurement on slice ntau1 (slot measure: Symm, reconstruction, ham%Obser) of every walker of
    !> the group. A group of several walkers: one slot call for the group (the walkers lend their fields, which the
    !> observables read, to the step; the variant makes each walker the active one around its measurement) if
    !> Sweep_group_measure_plan says so; else, and for a group of one, each walker is passed as a group of one.
    Subroutine Measure_slice(group, ntau1)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau1
      Integer :: iw, nw
      Real (Kind=Kind(0.d0)) :: Mc_step_weight
      Logical :: on_dev, one_call
      Character (len=128) :: reason
      Mc_step_weight = 1.d0
      nw = size(group)
      If (nw > 1) then
         If (meas_plan == 0) then
            Call Sweep_group_measure_plan(one_call, reason)
            meas_plan = merge(1, 2, one_call)
         endif
         If (meas_plan == 1) then
            Call Slot_timer_start(ST_MEAS)
            Call Group_gather(group)
            Call Walker_group_lend(group)
            Call Measure_eq(G_group, Ndim, N_FL, nw, Phase_group, Ntau1, Mc_step_weight)
            Call Walker_group_return(group)
            Do iw = 1, nw                 ! the variant may reconstruct flavours in G (as with one walker)
               group(iw)%GR = G_group(:,:,:,iw)
            Enddo
            n_meas_group = n_meas_group + 1
            Call Slot_timer_stop(ST_MEAS)
            return
         endif
      endif
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         If (size(group) > 1) Call Device_group_enter(group(iw), with_stack=.false.)
         ! synchronisation point (slot walker_sync): G current where the measurement reads it
         Call Slot_timer_start(ST_SYNCG)
         Call Walker_sync_g(group(iw), SYNC_G_MEASURE, on_dev)
         Call Slot_timer_stop(ST_SYNCG)
         Call Slot_timer_start(ST_MEAS)
         If (on_dev) then
            Call Measure_eq(G_d, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         else
            Call Measure_eq(group(iw)%GR, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         Endif
         Call Slot_timer_stop(ST_MEAS)
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Measure_slice

    !> @brief Projector, Ltau = 1: time-displaced measurement around Thtrot (Tau_p) of every walker of the group, after
    !> the synchronisation point sync (SYNC_G_TAU_P_STAB: the host Tau_p reads udvr and GR, udvst came over at the
    !> exchange; SYNC_G_TAU_P_END: it reads GR, udvr was reset on the host).
    Subroutine Tau_p_group(group, nst, sync)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, sync
      Integer :: iw
      Logical :: on_dev
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         Call Slot_timer_start(ST_TAUP)
         Call Walker_sync_g(group(iw), sync, on_dev)
         Call tau_p ( group(iw)%udvl, group(iw)%udvr, group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, &
              &       group(iw)%STAB_NT, NST,  get_LOBS_ST(), get_LOBS_EN() )
         Call Slot_timer_stop(ST_TAUP)
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Tau_p_group

    !> @brief Finite temperature, Ltau = 1: time-displaced measurements (Tau_m) of every walker of the group, after the
    !> synchronisation point (the host variant of time_displaced reads GR and udvst, exported at the exchange).
    Subroutine Tau_m_group(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Logical :: on_dev
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         Call Slot_timer_start(ST_TAUM)
         Call Walker_sync_g(group(iw), SYNC_G_TAU_M, on_dev)
         Call TAU_M( group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, get_Nwrap(), group(iw)%STAB_NT, &
              &      get_LOBS_ST(), get_LOBS_EN() )
         Call Slot_timer_stop(ST_TAUM)
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Tau_m_group

end Module qmc_sweep_mod
