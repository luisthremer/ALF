!  Copyright (C) 2016 - 2026 The ALF project
!  (GPL v3 header as in Prog/main.F90)
!
!  PROTOTYPE B (ticket luisthremer/ALF#8), throwaway: not merged. See prototypes/main/COMPARE.md.

!--------------------------------------------------------------------
!> @brief
!> One routine per physics step of the bin and sweep loop of main.F90.
!>
!> @details
!> Each step carries its own condition (is the update switched on?), its tempering and GPU brackets, so that
!> main.F90 reads as the list of steps. In the final form the TEMPERING blocks belong to Global_mod and the
!> ALF_GPU blocks to the GPU adapter (ADR 0007); here they are collected in one place.
!--------------------------------------------------------------------
module qmc_step_mod

  Use QMC_runtime_var, only: get_CPU_MAX, get_global_mala_moves, get_global_moves, get_global_tau_moves, get_ltau, &
       &                     get_n_global, get_sequential
#if defined(TEMPERING)
  Use QMC_runtime_var, only: get_N_exchange_steps, get_N_Tempering_frequency, get_Tempering_calc_det
  Use Global_mod, only: Exchange_Step, Global_Tempering_init_obs, Global_Tempering_Pr
#endif
#ifdef ALF_GPU
  Use QMC_runtime_var, only: get_Sequential_MALA, get_Global_tau_MALA_moves, get_N_Global_tau_MALA
  Use gpu_obs_mod, only: gpu_obs_flush
  Use gpu_stab_mod, only: gpu_temper_pre, gpu_temper_post, gpu_walker_store, gpu_walker_load
  Use gpu_tau_mod, only: gpu_host_sweep
#endif
  Use Hamiltonian_main, only: ham, nsigma, Group_Comm
  Use files_mod, only: str_to_upper
  Use Natural_Constants, only: Eps_small
  Use Control, only: make_truncation
  Use Global_mod, only: Global_Updates
  Use Langevin_HMC_mod, only: Langevin_HMC, Metropolis_Langevin, Langevin_HMC_cache_pack
  Use qmc_driver_mod, only: Langevin_update, HMC_update, MALA_update
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_activate, Walker_deactivate

  Implicit none
  private
  public :: Bin_open, Bin_close, Walker_enter, Walker_leave, Tempering_exchange, Global_update, &
       &    Continuous_update, Sequential_sweep, Write_configurations, Time_is_up

contains

  !> @brief Sets the bin observables (and the tempering acceptance) to zero.
  Subroutine Bin_open()
    Call ham%Init_obs(get_Ltau())
#if defined(TEMPERING)
    Call Global_Tempering_init_obs
#endif
  end Subroutine Bin_open

  !> @brief Normalises and writes the bin observables (and the tempering acceptance).
  Subroutine Bin_close()
#ifdef ALF_GPU
    ! device observables: add the accumulators to the host Obs_* before Pr_obs normalises them
    Call gpu_obs_flush()
#endif
    Call ham%Pr_obs(get_Ltau())
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    Call Global_Tempering_Pr
#endif
  end Subroutine Bin_close

  !> @brief Makes walker iw the current chain (fields, RNG, device state).
  Subroutine Walker_enter(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
    Call Walker_activate(walkers(iw))
#ifdef ALF_GPU
    Call gpu_walker_load(iw, size(walkers))
#endif
  end Subroutine Walker_enter

  !> @brief Stores the current chain back into walker iw.
  Subroutine Walker_leave(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
#ifdef ALF_GPU
    Call gpu_walker_store(iw, size(walkers))
#endif
    Call Walker_deactivate(walkers(iw))
  end Subroutine Walker_leave

  !> @brief Parallel tempering: every N_Tempering_frequency sweeps, exchange configurations between parameter sets.
  !> No-op without TEMPERING and with PARALLEL_PARAMS.
  Subroutine Tempering_exchange(walker, NSW)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: NSW
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    IF (MOD(NSW,get_N_Tempering_frequency()) == 0) then
#ifdef ALF_GPU
       Call gpu_temper_pre(walker)
#endif
       CALL Exchange_Step(walker%Phase,walker%GR,walker%udvr, walker%udvl,walker%Stab_nt, walker%udvst, &
            &             get_N_exchange_steps(), get_Tempering_calc_det())
#ifdef ALF_GPU
       Call gpu_temper_post(walker)
#endif
    endif
#endif
  end Subroutine Tempering_exchange

  !> @brief Global moves on the whole space-time configuration (if Global_moves).
  Subroutine Global_update(walker)
    Type (qmc_walker_t), intent(inout) :: walker
    If (.not. get_Global_moves()) return
#ifdef ALF_GPU
    Call gpu_temper_pre(walker)   ! Global_Updates is host code
#endif
    Call Global_Updates(walker%Phase, walker%GR, walker%udvr, walker%udvl, walker%Stab_nt, walker%udvst, get_N_Global())
#ifdef ALF_GPU
    Call gpu_temper_post(walker)
#endif
  end Subroutine Global_update

  !> @brief Continuous-field update chosen by Update_scheme: Langevin, HMC or MALA (or none).
  Subroutine Continuous_update(walker, NSW)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: NSW
    If (str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN") Call Langevin_update(walker, NSW)
    If (str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC")      Call HMC_update(walker, NSW)
    If (str_to_upper(Metropolis_Langevin%get_Update_scheme()) == "MALA") Call MALA_update(walker, NSW)
  end Subroutine Continuous_update

  !> @brief Sequential local updates: sweep up from 0 to Ltrot, then down (if Sequential).
  Subroutine Sequential_sweep(walker)
    Type (qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    Logical :: host
#endif
    If (.not. get_sequential()) return
#ifdef ALF_GPU
    ! sequential and global tau MALA act inside the sweep on the host G
    host = get_Sequential_MALA() .or. get_Global_tau_MALA_moves() .or. get_N_Global_tau_MALA() > 0
    If (host) Call gpu_host_sweep(walker, .true.)
#endif
    Call Sweep_up(walker)
    Call Sweep_down(walker)
#ifdef ALF_GPU
    If (host) Call gpu_host_sweep(walker, .false.)
#endif
  end Subroutine Sequential_sweep

  !> @brief Writes every walker's field configuration (confout), with the Langevin/HMC force cache for a single walker.
  Subroutine Write_configurations(walkers)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer :: iw
    Do iw = 1, size(walkers)
       Call Walker_activate(walkers(iw))
       ! Langevin/HMC forces for an exactly reproducing restart (single walker only, KNOWN_ISSUES L4)
       If (size(walkers) == 1) Call Langevin_HMC_cache_pack(nsigma%restart_cache, &
            &   .not. (get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. get_Global_MALA_moves()), get_Ltau())
       Call nsigma%out(Group_Comm, walkers(iw)%chain)
       Call Walker_deactivate(walkers(iw))
    Enddo
  end Subroutine Write_configurations

  !> @brief True if CPU_MAX is set and the next bin would not finish in time.
  Logical Function Time_is_up(count_bin_start)
    Integer (kind=kind(0.d0)), intent(in) :: count_bin_start
    Integer (kind=kind(0.d0)) :: count_bin_end
    call system_clock(count_bin_end)
    Time_is_up = .false.
    if ( abs(get_CPU_MAX()) > Eps_small ) then
       Call make_truncation(Time_is_up, get_CPU_MAX(), count_bin_start, count_bin_end, Group_Comm)
    endif
  end Function Time_is_up

end module qmc_step_mod
