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

Module qmc_driver_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Steps of the Monte Carlo run that main calls in order, each for a walker
  !> group: the tempering exchange, the global moves and the global
  !> continuous-field updates (Langevin, HMC, MALA).
  !>
  !> @details
  !> Each step passes the owner directly to its update and checks for
  !> unfinished work before the next step. Tempering and the
  !> continuous-field updates run with N_walkers = 1 only (QMC_runtime_var),
  !> so their group is a group of one.
  !--------------------------------------------------------------------

  Use field_state_mod, only: field_view_t
  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_assert_ready
  Use Hamiltonian_main, only: Projector
  Use measure_schedule_mod, only: measure_walk_t, Measure_walk, WALK_FORCES, WALK_TAU_P, LANGEVIN_TAU, HMC_BETWEEN, &
       &                         HMC_FORCES, HMC_TAU, MALA_BETWEEN, MALA_FORCES, MALA_TAU
  Use Langevin_HMC_mod, only: Langevin_HMC_Reset_storage, Langevin_HMC_cache_pack
  Use slot_forces_mod, only: Forces_on_device_now
  Use Tau_m_mod, only: Tau_m
  Use Tau_p_mod, only: Tau_p
  Use QMC_runtime_var, only: get_LOBS_ST, get_LOBS_EN, get_Ltau, get_Nwrap, &
       &                     get_N_HMC_sweeps, get_sequential, get_Global_MALA_moves, get_Global_tau_moves, &
       &                     get_N_Global_MALA_sweeps, get_Global_moves, get_HMC, get_Langevin, get_N_Global
  Use tempering_mod, only: Tempering_due, Tempering_exchange
  Use Global_mod, only: Global_Updates
  Use slot_walker_sync_mod, only: Walker_to_host, Walker_to_device

  Implicit none
  private

  public :: Restore_continuous_cache, Tempering_step, Global_step, Langevin_update, HMC_update, MALA_update

  contains

    !> @brief Verify a legacy restart cache against the loaded fields and current Hamiltonian.
    !> @details L4 stores no model identifier. Reproduce the original final force pass once, with
    !> no draws or observations, before Control_init resets the setup diagnostics. Ltau=1 uses a
    !> different pass from an uncached start and requires exact agreement before reuse. Ltau=0
    !> computes the ordinary initial HMC force directly. No saved number enters a proposal.
    Subroutine Restore_continuous_cache(walker)
      Type(qmc_walker_t), target, intent(inout) :: walker
      Real(Kind=Kind(0.d0)), allocatable :: rebuilt(:)
      Type(field_view_t) :: lane(1)

      Logical :: candidate
      Complex(Kind=Kind(0.d0)) :: phase_at_zero, phase_after_force

      If (.not. walker%sigma%from_checkpoint) return
      If (.not. (get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves())) return
      If (get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves()) return
      Associate (w => walker)
        candidate = .false.
        If (allocated(w%sigma%restart_cache) .and. .not. get_Global_MALA_moves()) &
             & candidate = w%Langevin_HMC%restart_candidate(w%sigma%restart_cache, get_Ltau())
        If (candidate) Call w%Langevin_HMC%rebuild_determinant(w%sigma, w%device, w%udvl, w%udvst, w%Stab_nt)
        ! A continuous trajectory resets the stack with its selected forces variant.
        ! Match that route on resume, including Langevin Ltau=0 with no saved force.
        If (Forces_on_device_now(w%device)) Call Langevin_HMC_Reset_storage(w%cgr, w%device, w%sigma, &
             & w%Phase, w%GR, w%udvr, w%udvl, w%Stab_nt, w%udvst)
        If (.not. candidate) return
        lane(1) = Walker_view(w)
        If (get_Ltau() == 0) then
           phase_at_zero = w%Phase
           Call w%Langevin_HMC%calc_Forces(lane, w%Phase, w%GR, w%cgr, w%device, w%measure, w%Test, &
                & w%udvr, w%udvl, w%Stab_nt, w%udvst, get_LOBS_ST(), get_LOBS_EN(), .false.)
           phase_after_force = w%Phase
           Call Langevin_HMC_Reset_storage(w%cgr, w%device, w%sigma, w%Phase, w%GR, w%udvr, w%udvl, w%Stab_nt, w%udvst)
        Else if (Projector) then
           Call Tau_p(w%tau, w%Langevin_HMC, w%cgr, w%measure, lane, w%udvl, w%udvr, w%udvst, w%GR, w%Phase, &
                & w%NSTM, w%Stab_nt, 0, get_LOBS_ST(), get_LOBS_EN(), cache_only=.true.)
        Else
           Call Tau_m(w%tau, w%Langevin_HMC, w%device, w%measure, lane, w%udvst, w%GR, w%Phase, w%NSTM, &
                & get_Nwrap(), w%Stab_nt, get_LOBS_ST(), get_LOBS_EN(), cache_only=.true.)
        Endif
        Call w%Langevin_HMC%remember(w%sigma%f, w%Phase)
        Call Langevin_HMC_cache_pack(w%Langevin_HMC, w%Metropolis_Langevin, w%sigma%f, rebuilt, .true., get_Ltau())
        If (any(rebuilt /= w%sigma%restart_cache)) then
           If (get_Ltau() == 0) then
              ! HMC already computed the ordinary initial force and determinant. On a
              ! cache miss preserve the phase before that pass for the acceptance ratio,
              ! and the phase at its end for the first kick, even for complex weights.
              w%Phase = phase_at_zero
              Call w%Langevin_HMC%remember(w%sigma%f, phase_after_force)
           else
              Call w%Langevin_HMC%invalidate()
           Endif
        Endif
      End associate
    End Subroutine Restore_continuous_cache

    !--------------------------------------------------------------------
    !> @brief
    !> Parallel tempering: every walker of the group exchanges its configuration with the neighbouring parameter set
    !> (host code; the slot walker_sync makes the walker current on the host and hands it back).
    !--------------------------------------------------------------------
    Subroutine Tempering_step(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_to_host(group(iw))
         Call Tempering_exchange(group(iw))
         Call group(iw)%Langevin_HMC%invalidate()
         Call group(iw)%Metropolis_Langevin%invalidate()
         Call Walker_to_device(group(iw))
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Tempering_step

    !--------------------------------------------------------------------
    !> @brief
    !> Global moves on the whole space-time configuration of every walker of the group (host code, bracketed by
    !> walker_sync as Tempering_step).
    !--------------------------------------------------------------------
    Subroutine Global_step(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_to_host(group(iw))
         Call Global_Updates(group(iw)%cgr, group(iw)%sigma, group(iw)%rng, group(iw)%report, group(iw)%Phase, group(iw)%GR, group(iw)%udvr, group(iw)%udvl, group(iw)%Stab_nt, &
              &              group(iw)%udvst, get_N_Global())
         Call group(iw)%Langevin_HMC%invalidate()
         Call group(iw)%Metropolis_Langevin%invalidate()
         Call Walker_to_device(group(iw))
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Global_step

    ! A sequential sweep leaves a device stack with different last bits from
    ! the initial upload. Before the first force pass of a mixed bin, rebuild
    ! from the fields on both uninterrupted and resumed Philox trajectories.
    Subroutine Prepare_mixed_bin(walker, NSW)
      Type(qmc_walker_t), intent(inout) :: walker
      Integer, intent(in) :: NSW

      If (NSW/=1 .or. .not.get_sequential()) return
      If (.not.walker%rng%uses_philox()) return
      If (.not.Forces_on_device_now(walker%device)) return
      Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, &
           & walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
    End Subroutine Prepare_mixed_bin

    !> @brief One Langevin update (Langevin_update_walker) of every walker of the group.
    Subroutine Langevin_update(group, NSW)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: NSW
      Integer :: iw
      Do iw = 1, size(group)
         Call Langevin_update_walker(group(iw), NSW)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Langevin_update

    !> @brief The HMC trajectories (HMC_update_walker) of every walker of the group.
    Subroutine HMC_update(group, NSW)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: NSW
      Integer :: iw
      Do iw = 1, size(group)
         Call Prepare_mixed_bin(group(iw), NSW)
         Call HMC_update_walker(group(iw), NSW)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine HMC_update

    !> @brief The global MALA updates (MALA_update_walker) of every walker of the group.
    Subroutine MALA_update(group, NSW)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: NSW
      Integer :: iw
      Do iw = 1, size(group)
         If (.not.get_HMC()) Call Prepare_mixed_bin(group(iw), NSW)
         Call MALA_update_walker(group(iw), NSW)
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine MALA_update

    !--------------------------------------------------------------------
    !> @brief
    !> One Langevin update of all fields, with the equal-time measurements
    !> done inside the update and, for Ltau = 1, the time-displaced ones.
    !> NSW (the sweep index) is needed only with tempering.
    !--------------------------------------------------------------------
    Subroutine Langevin_update_walker(walker, NSW)
      Type (qmc_walker_t), target, intent(inout) :: walker
      Integer,             intent(in)    :: NSW
      Integer :: NST
      Type (measure_walk_t) :: tau

      ! The forces stored by the Ltau = 1 measurement of the previous sweep are only valid if no other update
      ! (sequential sweep, global moves, tempering exchange) has changed the configuration since.
      if ( get_sequential() .or. get_Global_moves() ) call walker%Langevin_HMC%invalidate()
      IF (Tempering_due(NSW)) call walker%Langevin_HMC%invalidate()

      !  Carry out a Langevin update and calculate equal time observables.
      Call walker%Langevin_HMC%update([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst, &
           &                   get_LOBS_ST(), get_LOBS_EN(), get_Ltau())

      tau = Measure_walk(LANGEVIN_TAU)
      IF ( tau%displaced() ) then
         If (tau%kind == WALK_TAU_P) then 
            NST = 0 
            Call Tau_p (walker%tau, walker%Langevin_HMC, walker%cgr, walker%measure, [Walker_view(walker)],  walker%udvl, walker%udvr, walker%udvst, walker%GR, walker%PHASE, walker%NSTM, walker%STAB_NT, NST, tau%first, tau%last)
            call walker%Langevin_HMC%remember(walker%sigma%f, walker%Phase)
         else
            Call Tau_m(walker%tau, walker%Langevin_HMC, walker%device, walker%measure, [Walker_view(walker)],  walker%udvst, walker%GR, walker%PHASE, walker%NSTM, get_Nwrap(), walker%STAB_NT, tau%first, tau%last )
            call walker%Langevin_HMC%remember(walker%sigma%f, walker%Phase)
         endif
      endif
    end Subroutine Langevin_update_walker

    !--------------------------------------------------------------------
    !> @brief
    !> get_N_HMC_sweeps() HMC trajectories, then the measurements (time-displaced
    !> for Ltau = 1) unless the sequential sweep follows. NSW (the sweep index)
    !> is needed only with tempering.
    !--------------------------------------------------------------------
    Subroutine HMC_update_walker(walker, NSW)
      Type (qmc_walker_t), target, intent(inout) :: walker
      Integer,             intent(in)    :: NSW
      Integer :: NST, n
      Type (measure_walk_t) :: between, forces, tau

      ! The stored forces and determinants are only valid if no other update (sequential sweep, global MALA,
      ! global moves, tempering exchange) has changed the configuration since they were computed.
      if ( get_sequential() .or. get_Global_MALA_moves() .or. get_Global_moves() ) call walker%Langevin_HMC%invalidate()
      IF (Tempering_due(NSW)) call walker%Langevin_HMC%invalidate()
      Call walker%Metropolis_Langevin%invalidate()
      between = Measure_walk(HMC_BETWEEN)
      forces  = Measure_walk(HMC_FORCES)
      tau     = Measure_walk(HMC_TAU)
      Do n=1, get_N_HMC_sweeps()
          !  Carry out a Langevin update and calculate equal time observables.
          Call walker%Langevin_HMC%update([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst, &
               &                   get_LOBS_ST(), get_LOBS_EN(), get_Ltau())
          if (n /= get_N_HMC_sweeps()) then
             Call walker%Langevin_HMC%calc_Forces([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst,&
                  &  between%first, between%last, .True. )
             Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
             call walker%Langevin_HMC%remember(walker%sigma%f, walker%Phase)
          endif
      enddo

      !Do time-displaced measurements if needed, else set Calc_Obser_eq=.True. for the very first leapfrog ONLY
      If ( .not. get_sequential() ) then
         IF ( tau%displaced() ) then
            If (tau%kind == WALK_TAU_P) then 
               NST = 0 
               Call Tau_p (walker%tau, walker%Langevin_HMC, walker%cgr, walker%measure, [Walker_view(walker)],  walker%udvl, walker%udvr, walker%udvst, walker%GR, walker%PHASE, walker%NSTM, walker%STAB_NT, NST, tau%first, tau%last)
            else
               Call Tau_m(walker%tau, walker%Langevin_HMC, walker%device, walker%measure, [Walker_view(walker)],  walker%udvst, walker%GR, walker%PHASE, walker%NSTM, get_Nwrap(), walker%STAB_NT, tau%first, tau%last )
            endif
         else
            Call walker%Langevin_HMC%calc_Forces([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst,&
            &  forces%first, forces%last, .True. )
            Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
         endif
         call walker%Langevin_HMC%remember(walker%sigma%f, walker%Phase)
      endif
    end Subroutine HMC_update_walker

    !--------------------------------------------------------------------
    !> @brief
    !> get_N_Global_MALA_sweeps() global MALA updates, then the measurements
    !> unless the sequential sweep follows. NSW (the sweep index) is needed
    !> only with tempering.
    !--------------------------------------------------------------------
    Subroutine MALA_update_walker(walker, NSW)
      Type (qmc_walker_t), target, intent(inout) :: walker
      Integer,             intent(in)    :: NSW
      Integer :: NST, n
      Type (measure_walk_t) :: between, forces, tau

      ! The stored forces and determinants are only valid if no other update
      ! has changed the configuration since they were computed.
      if ( get_sequential() .or. get_Global_moves() .or. get_HMC() .or. get_Langevin() ) then
         call walker%Metropolis_Langevin%invalidate()
      endif
      IF (Tempering_due(NSW)) call walker%Metropolis_Langevin%invalidate()
      Call walker%Langevin_HMC%invalidate()
      between = Measure_walk(MALA_BETWEEN)
      forces  = Measure_walk(MALA_FORCES)
      tau     = Measure_walk(MALA_TAU)
      Do n=1, get_N_Global_MALA_sweeps()
          Call walker%Metropolis_Langevin%update([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst, &
               &                   get_LOBS_ST(), get_LOBS_EN(), get_Ltau())
          if (n /= get_N_Global_MALA_sweeps()) then
             Call walker%Metropolis_Langevin%calc_Forces([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst,&
                  &  between%first, between%last, .True. )
             Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
             call walker%Metropolis_Langevin%remember(walker%sigma%f, walker%Phase)
          endif
      enddo

      ! Measure only after the MALA acceptance/rejection decision and storage reset.
      If ( .not. get_sequential() ) then
         IF ( tau%displaced() ) then
            ! Tau_m/Tau_p measure equal-time observables only for Langevin/HMC.
            ! Without HMC, measure the retained MALA configuration here, including
            ! the restored old configuration after a rejected proposal.
            if ( forces%kind == WALK_FORCES ) then
               Call walker%Metropolis_Langevin%calc_Forces([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst,&
                    &  forces%first, forces%last, .True. )
               Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
            endif
            If (tau%kind == WALK_TAU_P) then
               NST = 0
               Call Tau_p (walker%tau, walker%Langevin_HMC, walker%cgr, walker%measure, [Walker_view(walker)],  walker%udvl, walker%udvr, walker%udvst, walker%GR, walker%PHASE, walker%NSTM, walker%STAB_NT, NST, tau%first, tau%last)
            else
               Call Tau_m(walker%tau, walker%Langevin_HMC, walker%device, walker%measure, [Walker_view(walker)],  walker%udvst, walker%GR, walker%PHASE, walker%NSTM, get_Nwrap(), walker%STAB_NT, tau%first, tau%last )
            endif
         else
            Call walker%Metropolis_Langevin%calc_Forces([Walker_view(walker)], walker%Phase, walker%GR, walker%cgr, walker%device, walker%measure, walker%Test, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst,&
            &  forces%first, forces%last, .True. )
            Call Langevin_HMC_Reset_storage(walker%cgr, walker%device, walker%sigma, walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst)
         endif
         call walker%Metropolis_Langevin%remember(walker%sigma%f, walker%Phase)
      endif
    end Subroutine MALA_update_walker

end Module qmc_driver_mod
