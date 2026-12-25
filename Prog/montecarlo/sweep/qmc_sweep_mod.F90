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
  !> Scalar steps use the walker argument directly. Batched steps bind views
  !> for one slot call and discard them before another step uses the group.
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

  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_assert_ready, Walker_gather, Walker_scatter
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use stabilisation_mod, only: Stab_begin, Stabilise, Stab_resident_begin, Stabilise_resident
  Use Hamiltonian_main, only: ham, Ltrot, Thtrot, Projector, Ndim, N_FL
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO, Wrapgr_group, Wrapgr_group_supported
  Use Tau_m_mod, only: Tau_m
  Use Tau_p_mod, only: Tau_p
  Use accelerate_mod, only: Measure_eq, Propagate_slice_takes_group, Local_update_takes_group, Local_update_on_device, &
       & Measure_takes_group
  Use accel_config_mod, only: Accel_get_str
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_WRAP, SYNC_G_MEASURE, SYNC_G_TAU_P_STAB, SYNC_G_TAU_P_END, SYNC_G_TAU_M, &
       &                          Walker_sync_on_device, Walker_sync_group
  Use device_memory_mod, only: G_d, residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, &
       &                     ST_TAUM, ST_TAUP, Device_group_tau
  Use QMC_runtime_var, only: get_Propose_S0, get_Nt_sequential_start, get_Nt_sequential_end, &
       &                     get_N_Global_tau, get_Sequential_MALA, get_Delta_t_MALA_sequential, &
       &                     get_Max_Force_MALA_sequential, get_N_Global_tau_MALA, &
       &                     get_delta_t_MALA_global_tau, get_Max_Force_MALA_global_tau, &
       &                     get_LOBS_ST, get_LOBS_EN, get_Ltau, get_Nwrap

  Implicit none
  private

  public :: Sweep_up, Sweep_down, Sweep_group_plan, Sweep_group_measure_plan, Sweep_group_write_info, Sweep_parallel_setup

  Logical, save :: probe_told = .false.   ! PROBE #450
  Integer :: host_workers = 0  ! immutable after setup, zero when walker_parallel is off

  contains

    !> @brief Check the opt-in host group after all model and update defaults have been applied.
    !> @details No device variant, collective or legacy RNG access may run in a worker region.
    !> A model must explicitly certify concurrent measurement hooks.
    Subroutine Sweep_parallel_setup()
      Use qmc_walker_mod, only: Walker_group_size
      Use accel_config_mod, only: Accel_get_log
      Use comm_mod, only: mpi_enabled
      Use Hamiltonian_main, only: host_parallel_safe, Op_V
      Use QMC_runtime_var, only: get_N_walkers, get_sequential, get_Global_moves, get_Global_tau_moves, &
           & get_Global_MALA_moves, get_Global_tau_MALA_moves, get_Langevin, get_HMC
      !$ Use omp_lib, only: omp_get_max_threads
      Logical :: one_call
      Character(len=128) :: reason

      host_workers = 0
      If (get_N_walkers() == 1) return
      If (.not. Accel_get_log('walker_parallel')) return
      If (Walker_group_size() == 1) Call Refuse('walker_group_size > 1')
      If (mpi_enabled) Call Refuse('a noMPI build')
      If (Local_update_on_device() .or. Accel_get_str('Sequential_scheme') /= 'standard' .or. &
           & Accel_get_str('measure') /= 'host' .or. Accel_get_str('propagate_slice') /= 'host' .or. &
           & Accel_get_str('stab_scheme') /= 'householder_qr') Call Refuse('the standard host variants')
      If (Projector .or. .not. get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. &
           & get_Global_MALA_moves() .or. get_Global_tau_MALA_moves() .or. get_Langevin() .or. get_HMC()) &
           & Call Refuse('finite temperature with sequential updates only')
      If (.not. host_parallel_safe) Call Refuse('a model with concurrent host measurements')
      If (any(Op_V%N /= 1)) Call Refuse('rank-one operators')
      Call Sweep_group_plan(one_call,reason)
      If (.not. one_call) Call Refuse('a grouped wrap ('//trim(reason)//')')
      Call Sweep_group_measure_plan(one_call,reason)
      If (.not. one_call) Call Refuse('a grouped measurement ('//trim(reason)//')')
      !$ host_workers = min(Walker_group_size(),omp_get_max_threads())
      If (host_workers == 0) Call Refuse('an OpenMP build')

    Contains
      Subroutine Refuse(requirement)
        Use iso_fortran_env, only: error_unit
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Character(*), intent(in) :: requirement
        Write(error_unit,'(2A)') 'Error: walker_parallel requires ', requirement
        Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      End Subroutine Refuse
    End Subroutine Sweep_parallel_setup

    !--------------------------------------------------------------------
    !> @brief
    !> Whether the wrap step (hopping and local updates of a slice) of a group of several walkers is one slot call per
    !> group (\p one_call) or the loop over the walkers, and in the second case why (\p reason).
    !> @details
    !> One call needs: the chosen variants of the slots propagate_slice and local_update take a group (declared where
    !> the variants are offered) and the plain vertex loop (Wrapgr_group_supported). Each walker has
    !> its own decision file, so an interleaved group preserves the replay order for every owner.
    !--------------------------------------------------------------------
    Subroutine Sweep_group_plan(one_call, reason)
      Logical,           intent(out) :: one_call
      Character (len=*), intent(out) :: reason
      reason = ''
      If (.not. Propagate_slice_takes_group()) then
         reason = 'propagate_slice = '//trim(Accel_get_str('propagate_slice'))//' serves one walker per call'
      elseif (.not. Local_update_takes_group() .or. (Local_update_on_device() .and. .not.residence%shape%with_local)) then
         reason = 'Sequential_scheme = '//trim(Accel_get_str('Sequential_scheme'))//' serves one walker per call'
      elseif (.not. Wrapgr_group_supported(get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
           &   get_N_Global_tau(), get_Sequential_MALA(), get_N_Global_tau_MALA(), reason)) then
         continue
      endif
      one_call = (len_trim(reason) == 0)
    end Subroutine Sweep_group_plan

    !--------------------------------------------------------------------
    !> @brief
    !> The same decision for the equal-time measurement of a slice (slot measure): one call per group needs a chosen
    !> variant of measure that takes a group and matching host or resident storage.
    !--------------------------------------------------------------------
    Subroutine Sweep_group_measure_plan(one_call, reason)
      Logical,           intent(out) :: one_call
      Character (len=*), intent(out) :: reason
      reason = ''
      If (.not. Measure_takes_group()) then
         reason = 'measure = '//trim(Accel_get_str('measure'))//' serves one walker per call'
      elseif (Walker_sync_on_device().and..not.residence%shape%with_local) then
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
      If (host_workers > 0) then
         Write(unit,'(A,I0)') ' Walker parallel, worker limit for stabilisation and equal-time measurement: ', host_workers
         Write(unit,'(A)') ' Walker parallel, serial: wrap, updates, RNG, replay, precision, phase, tau, pooling and output'
      Endif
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

    !> PROBE #450: .true. if the environment has ALF_PROBE_W1=1; read once.
    Logical Function Probe_width_one()
      Integer, save :: state = -1
      Character(len=8) :: value
      Integer :: status
      If (state < 0) then
         Call get_environment_variable('ALF_PROBE_W1', value, status=status)
         state = 0
         If (status == 0 .and. value == '1') state = 1
      Endif
      Probe_width_one = state == 1
    End Function Probe_width_one

    !> @brief Decide once per sweep and size scratch before the slice loop.
    Subroutine Prepare_group(group, wrap_batch, measure_batch)
      Type(qmc_walker_t), intent(inout) :: group(:)
      Logical, intent(out) :: wrap_batch, measure_batch
      Character(len=128) :: reason
      wrap_batch = .false.
      measure_batch = .false.
      If (size(group)==1) then
         ! PROBE #450 (never merged): width one takes the group route of the wrap step where the plan allows it.
         If (.not. Probe_width_one()) return
         Call Sweep_group_plan(wrap_batch,reason)
         If (.not. probe_told) Write(*,'(A,L1,2A)') 'PROBE450 group route at width one: ', wrap_batch, ' ', trim(reason)
         probe_told = .true.
         If (wrap_batch) Call group(1)%batch%prepare(Ndim,N_FL,1)
         return
      Endif
      Call Sweep_group_plan(wrap_batch,reason)
      Call Sweep_group_measure_plan(measure_batch,reason)
      If (wrap_batch .or. measure_batch) Call group(1)%batch%prepare(Ndim,N_FL,size(group))
      If (host_workers > 1 .and. measure_batch) Call group(1)%measure%prepare_group(min(host_workers,size(group)))
    end Subroutine Prepare_group

    !> @brief Credit one batched slot call to its smallest logical ID, independent of lane order.
    Subroutine Count_group_call(group, measurement)
      Type(qmc_walker_t), intent(inout) :: group(:)
      Logical, intent(in) :: measurement
      Integer :: owner
      owner = minloc(group%logical_id,dim=1)
      Associate (stat => group(owner)%report%stats)
         If (measurement) then
            stat%group_measurements = stat%group_measurements + 1
         else
            stat%group_slices = stat%group_slices + 1
         endif
      End Associate
    End Subroutine Count_group_call

    !--------------------------------------------------------------------
    !> @brief
    !> Sweep of a walker group from time slice 0 up to Ltrot: local updates and
    !> equal-time measurements; at each stabilisation slice the right
    !> propagation is stored and G is recomputed.
    !--------------------------------------------------------------------
    Subroutine Sweep_up(group)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1, iw
      Logical :: wrap_batch, measure_batch

      Call Slot_timer_start(ST_SWEEP)
      Call Prepare_group(group,wrap_batch,measure_batch)
      Do iw = 1, size(group)
         Call group(iw)%Langevin_HMC%invalidate()
         Call group(iw)%Metropolis_Langevin%invalidate()
      Enddo
      ! Propagation from 1 to Ltrot
      ! Set the right storage to 1
      Call Stab_begin_group(group, +1)

      NST = 1
      DO NTAU = 0, LTROT-1
         NTAU1 = NTAU + 1
         Call Wrap_slice(group, NTAU, +1, wrap_batch)

         If (NTAU1 == group(1)%Stab_nt(NST) ) then
            Call Stabilise_group(group, NST, +1)
            NST = NST + 1
         ENDIF

         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1, measure_batch)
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
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1
      Logical :: wrap_batch, measure_batch

      Call Slot_timer_start(ST_SWEEP)
      Call Prepare_group(group,wrap_batch,measure_batch)
      Call Stab_begin_group(group, -1)

      NST = group(1)%NSTM-1
      DO NTAU = LTROT,1,-1
         NTAU1 = NTAU - 1
         Call Wrap_slice(group, NTAU, -1, wrap_batch)
         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1, measure_batch)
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
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: dir
      Integer :: iw,first
      If (residence%shape%with_local) then
         Call Walker_sync_group(group,SYNC_G_WRAP,first)
         Call Stab_resident_begin(group,first,dir)
         Return
      Endif
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_BEGIN)
         Call Stab_begin(group(iw), dir)
         Call Slot_timer_stop(ST_BEGIN)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Stab_begin_group

    !> @brief One time slice of the group, dir = +1 up from slice ntau (WRAPGRUP) or -1 down from slice ntau
    !> (WRAPGRDO): propagation of G and the local updates. A group of several walkers: one slot call per group
    !> (Wrap_slice_group) if Sweep_group_plan says so, else the loop over the walkers.
    Subroutine Wrap_slice(group, ntau, dir, one_call)
      Logical, intent(in) :: one_call
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: iw
      Logical :: on_dev
      If (one_call) then
         Call Wrap_slice_group(group, ntau, dir)
         return
      endif
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_WRAP)
         Call Walker_sync_g(group(iw), SYNC_G_WRAP, on_dev)
         If (on_dev) then
            Call Wrap_one(G_d)
         Else
            Call Wrap_one(group(iw)%GR)
         Endif
         Call Slot_timer_stop(ST_WRAP)
         Call Walker_assert_ready(group(iw))
      Enddo
    contains
      Subroutine Wrap_one(GR)
         Complex(Kind=Kind(0.d0)), allocatable, intent(inout) :: GR(:,:,:)
         If (dir == +1) then
            CALL WRAPGRUP([Walker_view(group(iw))], GR,NTAU,group(iw)%PHASE,get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         else
            CALL WRAPGRDO([Walker_view(group(iw))], GR,NTAU, group(iw)%PHASE,get_Propose_S0(),get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         endif
      End Subroutine Wrap_one
    end Subroutine Wrap_slice

    !> @brief The slice of Wrap_slice for a group of several walkers in one slot call per group: G and the phases of the
    !> group are gathered into one array each. Wrapgr_group updates each walker's own fields and stream
    !> through views that exist only for this call. Copy G and the phases back afterwards.
    Subroutine Wrap_slice_group(group, ntau, dir)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: first
      Call Slot_timer_start(ST_WRAP)
      Call Lowrank_assert_flushed("before group slot")
      Call Walker_gather(group)
      Associate (work => group(1)%batch)
         If (residence%shape%with_local) then
            Call Walker_sync_group(group,SYNC_G_WRAP,first)
            Call Wrapgr_group(work%views,G_d(1,1,1+(first-1)*N_FL),size(group),ntau,work%phase,dir)
         Else
            Call Wrapgr_group(work%views, work%green, size(group), ntau, work%phase, dir)
         Endif
      End associate
      Call Lowrank_assert_flushed("after group slot")
      Call Walker_scatter(group,.true.)
      Call Count_group_call(group,.false.)
      Call Slot_timer_stop(ST_WRAP)
    end Subroutine Wrap_slice_group

    !> @brief Select host concurrency only for groups with more than one worker.
    !> @details All other groups follow the usual stabilisation schedule.
    Subroutine Stabilise_group(group, nst, dir)
      Use stabilisation_mod, only: Stabilise_parallel
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw
      If (host_workers <= 1 .or. size(group) <= 1) then
         Call Stabilise_default(group, nst, dir)
         return
      Endif
      Call Slot_timer_start(ST_STAB)
      Call Stabilise_parallel(group, nst, dir, min(host_workers,size(group)))
      Call Slot_timer_stop(ST_STAB)
      Do iw = 1, size(group)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Stabilise_group

    !> @brief Stabilisation at slice Stab_nt(nst) (Stabilise: slot, precision guard, phase) for every walker of the group.
    Subroutine Stabilise_default(group, nst, dir)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw,first
      If (residence%shape%with_local) then
         Call Walker_sync_group(group,SYNC_G_WRAP,first)
         Call Stabilise_resident(group,first,nst,dir)
         Return
      Endif
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_STAB)
         Call Stabilise(group(iw), nst, dir)
         Call Slot_timer_stop(ST_STAB)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Stabilise_default

    !> @brief Equal-time measurement on slice ntau1 (slot measure: Symm, reconstruction, ham%Obser) of every walker of
    !> the group. Sweep_group_measure_plan selects either a single call with views in the group order or
    !> one call per walker with a single view.
    Subroutine Measure_slice(group, ntau1, one_call)
      Logical, intent(in) :: one_call
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau1
      Integer :: iw, nw, first
      Real (Kind=Kind(0.d0)) :: Mc_step_weight
      Logical :: on_dev
      Mc_step_weight = 1.d0
      nw = size(group)
      If (one_call) then
         Call Slot_timer_start(ST_MEAS)
         Call Lowrank_assert_flushed("before group slot")
         Call Walker_gather(group)
         Associate (work => group(1)%batch)
            If (residence%shape%with_local) then
               Call Walker_sync_group(group,SYNC_G_MEASURE,first)
               Call Measure_eq(group(1)%measure,work%views,G_d(1,1,1+(first-1)*N_FL),Ndim,N_FL,nw,work%phase,Ntau1,Mc_step_weight)
            Else
               Call Measure_eq(group(1)%measure, work%views, work%green, Ndim, N_FL, nw, work%phase, Ntau1, Mc_step_weight)
            Endif
         End associate
         Call Lowrank_assert_flushed("after group slot")
         Call Walker_scatter(group,.false.)   ! a measurement may reconstruct flavours in G
         Call Count_group_call(group,.true.)
         Call Slot_timer_stop(ST_MEAS)
         return
      endif
      Do iw = 1, size(group)
         ! synchronisation point (slot walker_sync): G current where the measurement reads it
         Call Slot_timer_start(ST_SYNCG)
         Call Walker_sync_g(group(iw), SYNC_G_MEASURE, on_dev)
         Call Slot_timer_stop(ST_SYNCG)
         Call Slot_timer_start(ST_MEAS)
         If (on_dev) then
            Call Measure_eq(group(iw)%measure, [Walker_view(group(iw))], G_d, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         else
            Call Measure_eq(group(iw)%measure, [Walker_view(group(iw))], group(iw)%GR, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         Endif
         Call Slot_timer_stop(ST_MEAS)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Measure_slice

    !> @brief Projector, Ltau = 1: time-displaced measurement around Thtrot (Tau_p) of every walker of the group, after
    !> the synchronisation point sync (SYNC_G_TAU_P_STAB: the host Tau_p reads udvr and GR, udvst came over at the
    !> exchange; SYNC_G_TAU_P_END: it reads GR, udvr was reset on the host).
    Subroutine Tau_p_group(group, nst, sync)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, sync
      Integer :: iw
      Logical :: on_dev
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_TAUP)
         Call Walker_sync_g(group(iw), sync, on_dev)
         Call tau_p (group(iw)%tau, group(iw)%Langevin_HMC, group(iw)%cgr, group(iw)%measure, [Walker_view(group(iw))],  group(iw)%udvl, group(iw)%udvr, group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, &
              &       group(iw)%STAB_NT, NST,  get_LOBS_ST(), get_LOBS_EN() )
         Call Slot_timer_stop(ST_TAUP)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Tau_p_group

    !> @brief Finite temperature, Ltau = 1: time-displaced measurements (Tau_m) of every walker of the group, after the
    !> synchronisation point (the host variant of time_displaced reads GR and udvst, exported at the exchange).
    Subroutine Tau_m_group(group)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer :: iw,first
      Logical :: on_dev
      If (residence%shape%with_local) then
         Call Walker_sync_group(group,SYNC_G_TAU_M,first)
         Call Device_group_tau(group,first)
         Return
      Endif
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_TAUM)
         Call Walker_sync_g(group(iw), SYNC_G_TAU_M, on_dev)
         Call TAU_M(group(iw)%tau, group(iw)%Langevin_HMC, group(iw)%device, group(iw)%measure, [Walker_view(group(iw))],  group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, get_Nwrap(), group(iw)%STAB_NT, &
              &      get_LOBS_ST(), get_LOBS_EN() )
         Call Slot_timer_stop(ST_TAUM)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Tau_m_group

end Module qmc_sweep_mod
