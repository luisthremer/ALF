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
  !> unfinished work before the next step. In an exchange a walker meets
  !> the one with its own number in the neighbouring parameter set.
  !--------------------------------------------------------------------

  Use field_state_mod, only: field_view_t
  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_stack, Walker_assert_ready
  Use qmc_group_mod, only: walker_group_t
  Use measure_schedule_mod, only: measure_walk_t, Measure_walk, WALK_FORCES, LANGEVIN_TAU, HMC_BETWEEN, &
       &                         HMC_FORCES, HMC_TAU, MALA_BETWEEN, MALA_FORCES, MALA_TAU
  Use Langevin_HMC_mod, only: langevin_ref_t, Langevin_HMC_update, Langevin_HMC_Forces, Langevin_HMC_Reset_storage, &
       &                      Langevin_HMC_cache_pack
  Use slot_forces_mod, only: stack_t, Forces_on_device
  Use Tau_m_mod, only: tau_pass_t, Tau_bind, Tau_run
  Use tau_walk_mod, only: Tau_forces_group
  Use QMC_runtime_var, only: get_LOBS_ST, get_LOBS_EN, get_Ltau, &
       &                     get_N_HMC_sweeps, get_sequential, get_Global_MALA_moves, get_Global_tau_moves, &
       &                     get_N_Global_MALA_sweeps, get_Global_moves, get_HMC, get_Langevin, get_N_Global
  Use tempering_mod, only: Tempering_due, Tempering_exchange
  Use Global_mod, only: Global_Updates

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
      Type(stack_t) :: stack(1)
      Type(tau_pass_t) :: pass(1)
      Type(qmc_walker_t), pointer :: bound             ! nvfortran resolves the generic Tau_bind only with a pointer
      Logical :: candidate
      Complex(Kind=Kind(0.d0)) :: phase_at_zero, phase_after_force, phase(1)

      If (.not. walker%sigma%from_checkpoint) return
      If (.not. (get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves())) return
      If (get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves()) return
      Associate (w => walker)
        candidate = .false.
        lane(1) = Walker_view(walker)
        stack(1) = Walker_stack(walker)
        If (allocated(w%sigma%restart_cache) .and. .not. get_Global_MALA_moves()) &
             & candidate = w%Langevin_HMC%restart_candidate(w%sigma%restart_cache, get_Ltau())
        If (candidate) Call w%Langevin_HMC%rebuild_determinant(lane, stack)
        If (.not. candidate) return
        If (get_Ltau() == 0) then
           phase_at_zero = w%Phase
           phase = w%Phase
           Call Langevin_HMC_Forces([langevin_ref_t(walker%Langevin_HMC)], lane, phase, w%GR, stack, w%measure, &
                & get_LOBS_ST(), get_LOBS_EN(), .false.)
           phase_after_force = phase(1)
           Call Langevin_HMC_Reset_storage(lane, stack, phase, w%GR)
           w%Phase = phase(1)
        Else
           bound => walker
           Call Tau_bind(pass(1), bound)
           Call Tau_run(pass, w%Stab_nt, 0, get_LOBS_ST(), get_LOBS_EN(), cache_only=.true.)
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
    !> Parallel tempering: every walker of the group exchanges its configuration with the neighbouring parameter set.
    !--------------------------------------------------------------------
    Subroutine Tempering_step(group)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer :: iw
      Do iw = 1, size(group)
         Call Tempering_exchange(group(iw))
         Call group(iw)%Langevin_HMC%invalidate()
         Call group(iw)%Metropolis_Langevin%invalidate()
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Tempering_step

    !--------------------------------------------------------------------
    !> @brief
    !> Global moves on the whole space-time configuration of every walker of the group.
    !--------------------------------------------------------------------
    Subroutine Global_step(group)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Type (stack_t) :: stack(1)
      Integer :: iw
      Do iw = 1, size(group)
         stack(1) = Walker_stack(group(iw))
         Call Global_Updates([Walker_view(group(iw))], stack, group(iw)%Phase, group(iw)%GR, get_N_Global())
         Call group(iw)%Langevin_HMC%invalidate()
         Call group(iw)%Metropolis_Langevin%invalidate()
         Call Walker_assert_ready(group(iw))
      Enddo
    end Subroutine Global_step

    ! A sequential sweep leaves a device stack with different last bits from
    ! the initial upload. Before the first force pass of a mixed bin, rebuild
    ! from the fields on both uninterrupted and resumed Philox trajectories.
    Subroutine Prepare_mixed_bin(group, stack, NSW)
      Type (walker_group_t), intent(inout) :: group
      Type (stack_t), intent(inout) :: stack(:)
      Integer, intent(in) :: NSW

      If (NSW/=1 .or. .not.get_sequential()) return
      If (.not.group%walkers(1)%rng%uses_philox()) return
      If (.not.Forces_on_device()) return
      Call Langevin_HMC_Reset_storage(group%ctx%lanes, stack, group%walkers(:)%Phase, group%ctx%G)
    End Subroutine Prepare_mixed_bin

    !> @brief Checks the walkers of a group for unfinished work; points stack to their storage, main and mala to their solvers.
    Subroutine Bind_walkers(group, stack, main, mala)
      Type (walker_group_t), intent(in) :: group
      Type (stack_t), allocatable, intent(out) :: stack(:)
      Type (langevin_ref_t), allocatable, intent(out) :: main(:), mala(:)
      Type (qmc_walker_t), pointer :: walker
      Integer :: iw
      Allocate (stack(size(group%walkers)), main(size(group%walkers)), mala(size(group%walkers)))
      Do iw = 1, size(group%walkers)
         walker => group%walkers(iw)
         Call Walker_assert_ready(walker)
         stack(iw) = Walker_stack(walker)
         main(iw)%p => walker%Langevin_HMC
         mala(iw)%p => walker%Metropolis_Langevin
      Enddo
    End Subroutine Bind_walkers

    !> @brief The forces in solver belong to the present fields of the walkers.
    Subroutine Remember(solver, walkers)
      Type (langevin_ref_t), intent(in) :: solver(:)
      Type (qmc_walker_t), intent(in) :: walkers(:)
      Integer :: iw
      Do iw = 1, size(walkers)
         Call solver(iw)%p%remember(walkers(iw)%sigma%f, walkers(iw)%Phase)
      Enddo
    End Subroutine Remember

    !> @brief The stored forces and determinants are not those of the present fields.
    Subroutine Invalidate(solver)
      Type (langevin_ref_t), intent(in) :: solver(:)
      Integer :: iw
      Do iw = 1, size(solver)
         Call solver(iw)%p%invalidate()
      Enddo
    End Subroutine Invalidate

    !> @brief One update of the fields of every walker by its solver (Langevin step, HMC trajectory or global MALA move).
    Subroutine Move(group, solver, stack)
      Type (walker_group_t), intent(inout) :: group
      Type (langevin_ref_t), intent(in) :: solver(:)
      Type (stack_t), intent(inout) :: stack(:)
      Call Langevin_HMC_update(solver, group%ctx%lanes, group%walkers(:)%Phase, group%ctx%G, stack, group%walkers(1)%measure, &
           &                   get_LOBS_ST(), get_LOBS_EN(), get_Ltau())
    End Subroutine Move

    !> @brief The forces of the present fields, with the equal-time measurements of the slices of range; then the storage
    !> and G are those of slice 0 again.
    Subroutine Force_pass(group, solver, stack, range)
      Type (walker_group_t), intent(inout) :: group
      Type (langevin_ref_t), intent(in) :: solver(:)
      Type (stack_t), intent(inout) :: stack(:)
      Type (measure_walk_t), intent(in) :: range
      Call Langevin_HMC_Forces(solver, group%ctx%lanes, group%walkers(:)%Phase, group%ctx%G, stack, group%walkers(1)%measure, &
           &                   range%first, range%last, .True.)
      Call Langevin_HMC_Reset_storage(group%ctx%lanes, stack, group%walkers(:)%Phase, group%ctx%G)
    End Subroutine Force_pass

    Subroutine Assert_ready(walkers)
      Type (qmc_walker_t), intent(in) :: walkers(:)
      Integer :: iw
      Do iw = 1, size(walkers)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    End Subroutine Assert_ready

    !--------------------------------------------------------------------
    !> @brief
    !> One Langevin update of all fields of every walker of the group, with the
    !> equal-time measurements done inside the update and, for Ltau = 1, the
    !> time-displaced ones. NSW (the sweep index) is needed only with tempering.
    !--------------------------------------------------------------------
    Subroutine Langevin_update(group, NSW)
      Type (walker_group_t), intent(inout) :: group
      Integer,             intent(in)    :: NSW
      Type (stack_t), allocatable :: stack(:)
      Type (langevin_ref_t), allocatable :: main(:), mala(:)
      Type (measure_walk_t) :: tau

      Call Bind_walkers(group, stack, main, mala)
      ! The forces stored by the Ltau = 1 measurement of the previous sweep are only valid if no other update
      ! (sequential sweep, global moves, tempering exchange) has changed the configuration since.
      if ( get_sequential() .or. get_Global_moves() .or. Tempering_due(NSW) ) call Invalidate(main)

      !  Carry out a Langevin update and calculate equal time observables.
      Call Move(group, main, stack)

      tau = Measure_walk(LANGEVIN_TAU)
      IF ( tau%displaced() ) then
         Call Tau_forces_group(group, tau%first, tau%last)
         call Remember(main, group%walkers)
      endif
      Call Assert_ready(group%walkers)
    end Subroutine Langevin_update

    !--------------------------------------------------------------------
    !> @brief
    !> get_N_HMC_sweeps() HMC trajectories of every walker of the group, then the measurements (time-displaced
    !> for Ltau = 1) unless the sequential sweep follows. NSW (the sweep index)
    !> is needed only with tempering.
    !--------------------------------------------------------------------
    Subroutine HMC_update(group, NSW)
      Type (walker_group_t), intent(inout) :: group
      Integer,             intent(in)    :: NSW
      Type (stack_t), allocatable :: stack(:)
      Type (langevin_ref_t), allocatable :: main(:), mala(:)
      Integer :: n
      Type (measure_walk_t) :: tau

      Call Bind_walkers(group, stack, main, mala)
      Call Prepare_mixed_bin(group, stack, NSW)
      ! The stored forces and determinants are only valid if no other update (sequential sweep, global MALA,
      ! global moves, tempering exchange) has changed the configuration since they were computed.
      if ( get_sequential() .or. get_Global_MALA_moves() .or. get_Global_moves() .or. Tempering_due(NSW) ) &
           & call Invalidate(main)
      Call Invalidate(mala)
      tau     = Measure_walk(HMC_TAU)
      Do n=1, get_N_HMC_sweeps()
          !  Carry out a trajectory and calculate equal time observables.
          Call Move(group, main, stack)
          if (n /= get_N_HMC_sweeps()) then
             Call Force_pass(group, main, stack, Measure_walk(HMC_BETWEEN))
             call Remember(main, group%walkers)
          endif
      enddo

      !Do time-displaced measurements if needed, else set Calc_Obser_eq=.True. for the very first leapfrog ONLY
      If ( .not. get_sequential() ) then
         IF ( tau%displaced() ) then
            Call Tau_forces_group(group, tau%first, tau%last)
         else
            Call Force_pass(group, main, stack, Measure_walk(HMC_FORCES))
         endif
         call Remember(main, group%walkers)
      endif
      Call Assert_ready(group%walkers)
    end Subroutine HMC_update

    !--------------------------------------------------------------------
    !> @brief
    !> get_N_Global_MALA_sweeps() global MALA updates of every walker of the group, then the measurements
    !> unless the sequential sweep follows. NSW (the sweep index) is needed
    !> only with tempering.
    !--------------------------------------------------------------------
    Subroutine MALA_update(group, NSW)
      Type (walker_group_t), intent(inout) :: group
      Integer,             intent(in)    :: NSW
      Type (stack_t), allocatable :: stack(:)
      Type (langevin_ref_t), allocatable :: main(:), mala(:)
      Integer :: n
      Type (measure_walk_t) :: forces, tau

      Call Bind_walkers(group, stack, main, mala)
      If (.not.get_HMC()) Call Prepare_mixed_bin(group, stack, NSW)
      ! The stored forces and determinants are only valid if no other update
      ! has changed the configuration since they were computed.
      if ( get_sequential() .or. get_Global_moves() .or. get_HMC() .or. get_Langevin() .or. Tempering_due(NSW) ) &
           & call Invalidate(mala)
      Call Invalidate(main)
      forces  = Measure_walk(MALA_FORCES)
      tau     = Measure_walk(MALA_TAU)
      Do n=1, get_N_Global_MALA_sweeps()
          Call Move(group, mala, stack)
          if (n /= get_N_Global_MALA_sweeps()) then
             Call Force_pass(group, mala, stack, Measure_walk(MALA_BETWEEN))
             call Remember(mala, group%walkers)
          endif
      enddo

      ! Measure only after the MALA acceptance/rejection decision and storage reset.
      If ( .not. get_sequential() ) then
         ! The time-displaced walk measures equal-time observables only for Langevin/HMC.
         ! Without HMC, measure the retained MALA configuration here, including
         ! the restored old configuration after a rejected proposal.
         if ( .not. tau%displaced() .or. forces%kind == WALK_FORCES ) &
              & Call Force_pass(group, mala, stack, forces)
         IF ( tau%displaced() ) Call Tau_forces_group(group, tau%first, tau%last)
         call Remember(mala, group%walkers)
      endif
      Call Assert_ready(group%walkers)
    end Subroutine MALA_update

end Module qmc_driver_mod
