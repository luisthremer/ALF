!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
!  LICENSES/LicenseRef-ALF-additional-terms.txt.

!--------------------------------------------------------------------
!> @brief The measurement schedule of a run as data (ADR 0018 clause 3, luisthremer/ALF#458).
!> @details One sweep of main is a fixed sequence of walks over the time slices that can measure. The table has one
!> entry per walk, in the order of the sweep: what kind of walk it is, how often it runs per sweep and which slices it
!> measures at equal time. Measure_schedule_build fills it once per run from the settings, after the update schemes
!> have adjusted them. The sweep, the driver of the continuous updates and the check of the progress counters
!> (restart_set_mod) read it.
!>
!> Some places still decide themselves. They agree with the table today; a change of the table does not reach them.
!> They go to the table in the follow-up of luisthremer/ALF#458:
!> - LANGEVIN_FORCES is read only by the counter check (Measure_per_sweep). The Langevin update decides with its argument
!>   LTAU, and the driver passes it get_Ltau, get_LOBS_ST and get_LOBS_EN.
!> - The HMC and MALA steps of qmc_driver_mod test get_sequential() for the measurements after the last update.
!> - Tau_m and Tau_p test the name of the update scheme for the equal-time measurements and their weight.
!> - Restore_continuous_cache (qmc_driver_mod) takes Ltau, the projector and the window from the settings.
!> - The device audit in gpu_execution_mod counts the slices from the window itself.
!>
!> | Walk            | Runs                                                              | Equal time                |
!> |-----------------|-------------------------------------------------------------------|---------------------------|
!> | LANGEVIN_FORCES | Langevin, Ltau = 0: the forces pass inside the update             | window                    |
!> | LANGEVIN_TAU    | Langevin, Ltau = 1                                                | window                    |
!> | HMC_BETWEEN     | HMC: after every trajectory of a sweep but the last               | window                    |
!> | HMC_FORCES      | HMC without the sequential sweep, Ltau = 0                        | window                    |
!> | HMC_TAU         | HMC without the sequential sweep, Ltau = 1                        | window                    |
!> | MALA_BETWEEN    | global MALA: after every update of a sweep but the last           | window                    |
!> | MALA_FORCES     | global MALA without the sequential sweep; with Ltau = 1 only without HMC | window              |
!> | MALA_TAU        | global MALA without the sequential sweep, Ltau = 1                | window if Langevin or HMC |
!> | LOCAL_UP        | sequential sweep, slices 1..Ltrot                                 | window                    |
!> | LOCAL_DOWN      | sequential sweep, slices Ltrot-1..0                               | window                    |
!> | LOCAL_TAU       | sequential sweep, Ltau = 1                                        | window if Langevin or HMC |
!>
!> The window is LOBS_ST..LOBS_EN, cut to the slices the walk visits. A time-displaced walk also measures at equal time
!> if the run has Langevin or HMC updates, because it then computes the forces on the way.
!--------------------------------------------------------------------
Module measure_schedule_mod
  Use iso_fortran_env, only: int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use QMC_runtime_var, only: get_Langevin, get_HMC, get_sequential, get_Global_MALA_moves, get_N_HMC_sweeps, &
       &                     get_N_Global_MALA_sweeps, get_Ltau, get_LOBS_ST, get_LOBS_EN
  Implicit none
  Private
  Public :: measure_walk_t, Measure_schedule_build, Measure_walk, Measure_per_sweep

  !> Kinds of a walk. WALK_NONE: the walk does not run with these settings.
  Integer, parameter, public :: WALK_NONE = 0, WALK_FORCES = 1, WALK_UP = 2, WALK_DOWN = 3, WALK_TAU_M = 4, WALK_TAU_P = 5

  !> The walks of a sweep, in the order of main
  Integer, parameter, public :: LANGEVIN_FORCES = 1, LANGEVIN_TAU = 2, HMC_BETWEEN = 3, HMC_FORCES = 4, HMC_TAU = 5, &
       &                        MALA_BETWEEN = 6, MALA_FORCES = 7, MALA_TAU = 8, LOCAL_UP = 9, LOCAL_DOWN = 10, LOCAL_TAU = 11
  Integer, parameter :: N_WALKS = 11

  Type :: measure_walk_t
     Integer :: kind  = WALK_NONE
     Integer :: times = 0            !< runs per sweep
     Integer :: first = 1, last = 0  !< slices measured at equal time; none if last < first
   Contains
     Procedure :: at => Walk_at
     Procedure :: displaced => Walk_displaced
  End Type measure_walk_t

  ! Immutable between two calls of Measure_schedule_build
  Type(measure_walk_t), save :: walks(N_WALKS)
  Logical, save :: built = .false.

Contains

  !> @brief Fill the schedule from the settings. Once per run, when no update scheme changes a setting any more.
  !> @param [IN] Ltrot      number of time slices
  !> @param [IN] projector  projective algorithm: Tau_p instead of Tau_m
  Subroutine Measure_schedule_build(Ltrot, projector)
    Integer, intent(in) :: Ltrot
    Logical, intent(in) :: projector
    Logical :: tau, continuous
    Integer :: tau_kind

    tau = get_Ltau() == 1
    tau_kind = merge(WALK_TAU_P, WALK_TAU_M, projector)
    continuous = get_Langevin() .or. get_HMC()
    walks = measure_walk_t()

    If (get_Langevin()) then
       If (tau) then
          walks(LANGEVIN_TAU) = Walk(tau_kind, 1, 1, Ltrot)
       else
          walks(LANGEVIN_FORCES) = Walk(WALK_FORCES, 1, 1, Ltrot)
       endif
    endif
    If (get_HMC()) then
       walks(HMC_BETWEEN) = Walk(WALK_FORCES, get_N_HMC_sweeps()-1, 1, Ltrot)
       If (.not. get_sequential()) then
          If (tau) then
             walks(HMC_TAU) = Walk(tau_kind, 1, 1, Ltrot)
          else
             walks(HMC_FORCES) = Walk(WALK_FORCES, 1, 1, Ltrot)
          endif
       endif
    endif
    If (get_Global_MALA_moves()) then
       walks(MALA_BETWEEN) = Walk(WALK_FORCES, get_N_Global_MALA_sweeps()-1, 1, Ltrot)
       If (.not. get_sequential()) then
          If (.not. tau .or. .not. get_HMC()) walks(MALA_FORCES) = Walk(WALK_FORCES, 1, 1, Ltrot)
          If (tau) walks(MALA_TAU) = Walk(tau_kind, 1, 1, merge(Ltrot, 0, continuous))
       endif
    endif
    If (get_sequential()) then
       walks(LOCAL_UP)   = Walk(WALK_UP,   1, 1, Ltrot)
       walks(LOCAL_DOWN) = Walk(WALK_DOWN, 1, 0, Ltrot-1)
       If (tau) walks(LOCAL_TAU) = Walk(tau_kind, 1, 1, merge(Ltrot, 0, continuous))
    endif
    built = .true.
  End Subroutine Measure_schedule_build

  !> @brief A walk that visits the slices from..to (none if to < from) and runs times per sweep.
  Function Walk(kind, times, from, to) result(w)
    Integer, intent(in) :: kind, times, from, to
    Type(measure_walk_t) :: w
    If (times < 1) return
    w%kind  = kind
    w%times = times
    w%first = max(from, get_LOBS_ST())
    w%last  = min(to, get_LOBS_EN())
  End Function Walk

  !> @brief One entry of the schedule: which = LANGEVIN_FORCES ... LOCAL_TAU.
  Function Measure_walk(which) result(w)
    Integer, intent(in) :: which
    Type(measure_walk_t) :: w
    If (.not. built) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    w = walks(which)
  End Function Measure_walk

  !> @brief Equal-time measurements and time-displaced passes of one walker in one sweep.
  Subroutine Measure_per_sweep(equal, tau)
    Integer(int64), intent(out) :: equal, tau
    Type(measure_walk_t) :: w
    Integer :: i

    equal = 0
    tau = 0
    Do i = 1, N_WALKS
       w = Measure_walk(i)
       equal = equal + int(w%times,int64)*max(0, w%last-w%first+1)
       If (w%displaced()) tau = tau + w%times
    Enddo
  End Subroutine Measure_per_sweep

  !> @brief Whether the walk measures at equal time on slice nt.
  Pure Logical Function Walk_at(this, nt)
    Class(measure_walk_t), intent(in) :: this
    Integer, intent(in) :: nt
    Walk_at = nt >= this%first .and. nt <= this%last
  End Function Walk_at

  !> @brief Whether the walk runs and is time displaced (Tau_m at finite temperature, Tau_p with the projector).
  Pure Logical Function Walk_displaced(this)
    Class(measure_walk_t), intent(in) :: this
    Walk_displaced = this%kind == WALK_TAU_M .or. this%kind == WALK_TAU_P
  End Function Walk_displaced

End Module measure_schedule_mod
