! The measurement schedule of a run (measure_schedule_mod, luisthremer/ALF#458). The sweep, the driver and the check of
! the progress counters read this one table, so none of them can notice that it is wrong. The numbers here are worked
! out by hand from the order of the sweep in main and are literals on purpose.
Program measure_schedule_test
  Use iso_fortran_env, only: int64
  Use QMC_runtime_var, only: set_Langevin, set_HMC, set_sequential, set_Global_MALA_moves, set_N_HMC_sweeps, &
       &                     set_N_Global_MALA_sweeps, set_Ltau, set_LOBS_ST, set_LOBS_EN
  Use measure_schedule_mod
  Implicit none
  Integer, parameter :: none(2) = [1, 0]
  Integer :: nfail, Ltrot
  Logical :: projector

  nfail = 0
  projector = .false.
  Ltrot = 20

  ! Local updates: up visits 1..20, down 19..0
  Call settings(ltau=0, first=1, last=20, local=.true.)
  Call counts('local', 39, 0)
  Call slices('local, up', LOCAL_UP, WALK_UP, [1, 20])
  Call slices('local, down', LOCAL_DOWN, WALK_DOWN, [1, 19])
  Call slices('local, no tau', LOCAL_TAU, WALK_NONE, none)
  Call settings(ltau=0, first=0, last=20, local=.true.)
  Call counts('local from slice 0', 40, 0)
  Call settings(ltau=1, first=5, last=12, local=.true.)
  Call counts('local, window', 16, 1)
  Call slices('local, window, down', LOCAL_DOWN, WALK_DOWN, [5, 12])
  Call slices('local, tau', LOCAL_TAU, WALK_TAU_M, none)
  Call settings(ltau=0, first=20, last=20, local=.true.)
  Call counts('local, last slice only', 1, 0)
  Call slices('local, last slice only, down', LOCAL_DOWN, WALK_DOWN, none)

  ! Langevin: once per sweep, inside the update or in the time-displaced walk
  Call settings(ltau=0, first=1, last=20, langevin=.true.)
  Call counts('Langevin', 20, 0)
  Call slices('Langevin, forces', LANGEVIN_FORCES, WALK_FORCES, [1, 20])
  Call settings(ltau=1, first=3, last=20, langevin=.true.)
  Call counts('Langevin, tau', 18, 1)
  Call slices('Langevin, tau', LANGEVIN_TAU, WALK_TAU_M, [3, 20])

  ! HMC: after each of the three trajectories; with local updates the last one is not measured
  Call settings(ltau=0, first=1, last=20, n_hmc=3)
  Call counts('HMC', 60, 0)
  Call settings(ltau=1, first=1, last=20, n_hmc=3)
  Call counts('HMC, tau', 60, 1)
  Call slices('HMC, no forces walk at the end', HMC_FORCES, WALK_NONE, none)
  Call settings(ltau=1, first=1, last=20, n_hmc=3, local=.true.)
  Call counts('HMC and local, tau', 99, 1)
  Call slices('HMC and local, tau measures equal time', LOCAL_TAU, WALK_TAU_M, [1, 20])
  Call settings(ltau=0, first=1, last=20, n_hmc=1, local=.true.)
  Call counts('HMC and local', 39, 0)

  ! Global MALA: without HMC the time-displaced walk does not measure equal time, the forces walk does
  Call settings(ltau=0, first=1, last=20, n_mala=2)
  Call counts('MALA', 40, 0)
  Call settings(ltau=1, first=1, last=20, n_mala=2)
  Call counts('MALA, tau', 40, 1)
  Call slices('MALA, tau', MALA_TAU, WALK_TAU_M, none)
  Call settings(ltau=1, first=1, last=20, n_mala=2, n_hmc=1)
  Call counts('MALA and HMC, tau', 60, 2)
  Call slices('MALA and HMC, no forces walk at the end', MALA_FORCES, WALK_NONE, none)
  Call settings(ltau=0, first=1, last=20, n_mala=2, n_hmc=1)
  Call counts('MALA and HMC', 60, 0)
  Call settings(ltau=1, first=1, last=20, n_mala=1, local=.true.)
  Call counts('MALA and local, tau', 39, 1)

  ! Projector: Theta = 2, Beta = 2, Dtau = 0.1
  projector = .true.
  Ltrot = 60
  Call settings(ltau=1, first=21, last=40, local=.true.)
  Call counts('projector', 40, 1)
  Call slices('projector, tau', LOCAL_TAU, WALK_TAU_P, none)

  If (nfail == 0) Write(*,*) 'PASS: measurement schedule'

Contains

  !> @brief Build the schedule of one run. An update scheme that is not named is off.
  Subroutine settings(ltau, first, last, local, langevin, n_hmc, n_mala)
    Integer, intent(in) :: ltau, first, last
    Logical, intent(in), optional :: local, langevin
    Integer, intent(in), optional :: n_hmc, n_mala
    Call set_Ltau(ltau)
    Call set_LOBS_ST(first)
    Call set_LOBS_EN(last)
    Call set_sequential(present(local))
    Call set_Langevin(present(langevin))
    Call set_HMC(present(n_hmc))
    Call set_Global_MALA_moves(present(n_mala))
    Call set_N_HMC_sweeps(1)
    Call set_N_Global_MALA_sweeps(1)
    If (present(n_hmc)) Call set_N_HMC_sweeps(n_hmc)
    If (present(n_mala)) Call set_N_Global_MALA_sweeps(n_mala)
    Call Measure_schedule_build(Ltrot, projector)
  End Subroutine settings

  Subroutine counts(name, equal, tau)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: equal, tau
    Integer (int64) :: e, t
    Call Measure_per_sweep(e, t)
    If (e == equal .and. t == tau) return
    nfail = nfail + 1
    Write(*,*) 'FAIL: ', name, ': equal, tau', e, t, 'expected', equal, tau
  End Subroutine counts

  Subroutine slices(name, which, kind, range)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: which, kind, range(2)
    Type (measure_walk_t) :: w
    Integer :: nt
    w = Measure_walk(which)
    If (w%kind == kind .and. all([(w%at(nt) .eqv. (nt >= range(1) .and. nt <= range(2)), nt=0,Ltrot)])) return
    nfail = nfail + 1
    Write(*,*) 'FAIL: ', name, ': kind, first, last', w%kind, w%first, w%last, 'expected', kind, range
  End Subroutine slices
End Program measure_schedule_test
