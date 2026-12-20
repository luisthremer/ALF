! Guards of the host variants that serve one walker only (luisthremer/ALF#320, KNOWN_ISSUES RA1): a call through the
! slot with a walker group of two (nw = 2) must stop the run in the variant itself, before it leaves ratio(2) undefined,
! drops an accepted move of walker 2 or keeps one rollback buffer for two walkers.
! Usage: 82-slot-group-guards <case>, one ctest per case. The ctest passes only on the file name of the guard in the
! message of Terminate_on_error and fails on the line "NOT STOPPED" (the call came back).
!   lowrank-wrap | lowrank-ratio | lowrank-accept | lowrank-flush   the variant delayed of the slot local_update
!   gstore                                                          LOCAL_G_SAVE of the variant standard (rollback buffer)
!   measure-eq | measure-tau                                        the host variant of the slot measure (the model's
!                                                                   measurement reads the fields of the active walker)
! The variant standard has had its own guards since ticket #31 (Upgrade_wrap_host, ...): with explicit_g = .true. the
! low-rank operations hand over to them, so before the guards of #320 these cases stopped in upgrade_mod.F90 (or not
! at all: lowrank-flush, gstore), never in lowrank_update_mod.F90. The measure cases came back (a model that reads no
! field, as here, was measured correctly; one that reads nsigma got the fields of the active walker for every walker).
Module slot_group_guards_fixture
  Use field_state_mod, only: field_view_t, local_update_t
  Use Hamiltonian_main
  Implicit none
  Type, extends(ham_base) :: guard_ham
   contains
     procedure, nopass :: Obser => no_eq
     procedure, nopass :: ObserT => no_tau
  end type guard_ham
contains
  Subroutine no_eq(nsigma, dest_scal, dest_local, dest_eq, GR, Phase, Ntau, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
    Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
    Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    Integer, intent(in) :: Ntau
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
  End Subroutine no_eq
  Subroutine no_tau(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    Integer, intent(in) :: NT
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), &
         &                                   GTT(Ndim,Ndim,N_FL), PHASE
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
  End Subroutine no_tau
End Module slot_group_guards_fixture

Program Test_slot_group_guards
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields
  Use slot_group_guards_fixture
  Use Operator_mod, only: Operator
  Use measure_mod, only: Measure_declare_settings
  Use slot_measure_mod, only: Measure_workspace
  Use accelerate_mod, only: Measure_eq, Measure_tau, Measure_pick
  Use lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Local_update_pick, Local_wrap, Local_ratio, Local_accept, Local_flush, LOCAL_SLICE_ENTER, &
       &                    LOCAL_G_SAVE
  Implicit none
  Type(Measure_workspace) :: measure
  Type(Fields), allocatable, target :: trial(:)
  Integer, parameter :: dp = kind(0.d0), N = 2, NFL = 1, NW = 2
  Type(local_update_t), target :: updates(NW)
  Type(field_view_t) :: views(NW)
  Character (len=32) :: mode
  Complex (dp) :: G(N,N,NFL,NW), G2(N,N,NFL,NW), G3(N,N,NFL,NW), G4(N,N,NFL,NW), hs(NW), prev(NW), ratio(NW)
  Logical :: acc(NW)
  Type (Operator), allocatable :: opt(:,:), opv(:,:)
  Logical, allocatable :: calc(:)

  allocate(trial(NW))
  views = [field_view_t(trial(1),updates=updates(1)),field_view_t(trial(2),updates=updates(2))]
  Call get_command_argument(1, mode)
  G = cmplx(0.5d0, 0.d0, dp)
  hs = cmplx(1.d0, 0.d0, dp)
  prev = cmplx(1.d0, 0.d0, dp)
  acc = .true.
  Call Lowrank_declare_settings()       ! the host variants of the slot local_update (no Setup_accel here)
  Select case (trim(mode))
  case ('lowrank-wrap')
     Call Local_update_pick('delayed')
     Call Local_wrap(views, G, N, NFL, NW, 1, 1, hs, 1, +1, .true.)
  case ('lowrank-ratio')
     Call Local_update_pick('delayed')
     Call Local_ratio(views, G, N, NFL, NW, 1, 1, hs, prev, ratio, .true.)
  case ('lowrank-accept')
     Call Local_update_pick('delayed')
     Call Local_accept(views, G, N, NFL, NW, 1, 1, hs, acc, .true.)
  case ('lowrank-flush')
     Call Local_update_pick('delayed')
     Call Local_flush(views, G, N, NFL, NW, LOCAL_SLICE_ENTER)
  case ('gstore')
     Call Local_update_pick('standard')
     Call Local_flush(views, G, N, NFL, NW, LOCAL_G_SAVE)
  case ('measure-eq', 'measure-tau')
     ! a model without hopping and vertices, Symm = .F., every flavour computed: the measurement is ham%Obser(T) only
     Call Set_Group_Comm(0)
     allocate(guard_ham :: ham)
     allocate(opt(0,NFL), opv(0,NFL), calc(NFL))
     calc = .true.
     Call Set_model_for_testing(N, NFL, 1, 4, 0, .false., .false., opt, opv, calc)
     Call Setup_flavor_map()
     Call Measure_declare_settings()
     Call Measure_pick('host')
     Call measure%alloc(N,NFL,.false.,.true.)
     If (trim(mode) == 'measure-eq') then
        Call Measure_eq(measure, [field_view_t(trial(1))], G, N, NFL, NW, hs, 1, 1.d0)
     else
        G2 = G; G3 = G; G4 = G
        Call Measure_tau(measure, [field_view_t(trial(1))], G, G2, G3, G4, N, NFL, NW, hs, 0, 1, 1, 1.d0, .false.)
     endif
  case default
     Write(*,*) 'usage: 82-slot-group-guards lowrank-wrap|lowrank-ratio|lowrank-accept|lowrank-flush|gstore|measure-eq|measure-tau'
     Stop 2
  end select
  Write(*,'(A)') 'NOT STOPPED: '//trim(mode)
End Program Test_slot_group_guards
