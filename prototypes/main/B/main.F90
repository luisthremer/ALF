!  Copyright (C) 2016 - 2026 The ALF project contributors
!  (GPL v3 header and the VAR_QMC parameter documentation as in Prog/main.F90)
!
!  PROTOTYPE B (ticket luisthremer/ALF#8), throwaway: not merged. See prototypes/main/COMPARE.md.

!--------------------------------------------------------------------
!> @brief
!> Determinant QMC: set-up, the bin and sweep loop, clean-up.
!>
!> @details
!> One bin = Nsweep sweeps, then the bin averages are written. One sweep of one walker = tempering exchange,
!> global moves, a continuous-field update and a sequential sweep up and down in imaginary time; each step is
!> skipped when it is switched off in the parameters. Set-up and clean-up are in qmc_init_mod, the steps in
!> qmc_step_mod.
!--------------------------------------------------------------------
Program Main

  Use QMC_runtime_var, only: get_nbin, get_nsweep
  Use qmc_walker_mod, only: qmc_walker_t
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Use qmc_step_mod, only: Bin_open, Bin_close, Walker_enter, Walker_leave, Tempering_exchange, Global_update, &
       &                  Continuous_update, Sequential_sweep, Write_configurations, Time_is_up

  Implicit none

  ! N_walkers independent Markov chains per process (one by default); they run one after another
  Type (qmc_walker_t), allocatable :: walkers(:)
  Integer :: NBC, NSW, iw, NBin_eff
  Integer (kind=kind(0.d0)) :: count_bin_start

  ! Parameters, model, fields, and the Green function on time slice 0 of every walker
  Call QMC_init(walkers, NBin_eff)

  DO NBC = 1, get_NBin()
     ! New bin: observables to zero
     call system_clock(count_bin_start)
     Call Bin_open()

     DO NSW = 1, get_NSweep()
        DO iw = 1, size(walkers)
           Call Walker_enter(walkers, iw)

           ! Parallel tempering: exchange configurations with the neighbouring parameter set
           Call Tempering_exchange(walkers(iw), NSW)
           ! Global moves on the whole space-time configuration
           Call Global_update(walkers(iw))
           ! Continuous fields: Langevin, HMC or MALA step
           Call Continuous_update(walkers(iw), NSW)
           ! Local updates, sweeping up and down in imaginary time; measurements happen inside the sweep
           Call Sequential_sweep(walkers(iw))

           Call Walker_leave(walkers, iw)
        ENDDO
     ENDDO

     ! End of bin: write the bin averages and the configurations (restart point)
     Call Bin_close()
     Call Write_configurations(walkers)

     ! CPU_MAX: stop before a bin that would not finish in time
     If (Time_is_up(count_bin_start)) then
        NBin_eff = NBC
        exit
     Endif
  ENDDO

  ! Free everything, close the info file, remove RUNNING
  Call QMC_finalize(walkers, NBin_eff)

end Program Main
