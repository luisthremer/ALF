! Guards of the slot operations against a malformed walker group (luisthremer/ALF#320, KNOWN_ISSUES RA1): the call must
! stop the run in the variant itself, before it leaves ratio(2) undefined, drops an accepted move of walker 2 or mixes
! the state of two walkers.
! Usage: 82-slot-group-guards <case>, one ctest per case. The ctest passes only on the message or file name of the guard
! (Terminate_on_error) and fails on the line "NOT STOPPED" (the call came back).
!   lowrank-wrap | lowrank-ratio | lowrank-accept | lowrank-flush   the variant delayed of the slot local_update
!   gstore                                                          LOCAL_G_SAVE of the variant standard (rollback buffer)
!   measure-eq | measure-tau                                        the host variant of the slot measure requires
!                                                                   one field view per walker
! The low-rank operations take a group since #503. Each of their cases first makes the well-formed call for two walkers
! with different fields and compares with the closed form for one site (a wrong value prints NOT ACCEPTED and ends before
! the malformed call, so the guard message is missing and the ctest fails). Then the malformed call: wrap one view for
! two walkers, ratio and accept a walker without update state, flush one update state for two walkers.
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
#ifdef MPI
  Use mpi
#endif
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields, Fields_init
  Use slot_group_guards_fixture
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use measure_mod, only: Measure_declare_settings
  Use slot_measure_mod, only: Measure_workspace
  Use accelerate_mod, only: Measure_eq, Measure_tau, Measure_pick
  Use lowrank_update_mod, only: Lowrank_declare_settings, Lowrank_init
  Use accelerate_mod, only: Local_update_pick, Local_wrap, Local_ratio, Local_accept, Local_flush, LOCAL_FLUSH_NOW, &
       &                    LOCAL_SLICE_ENTER, LOCAL_G_SAVE
  Implicit none
  Type(Measure_workspace) :: measure
  Type(Fields), allocatable, target :: trial(:)
  Integer, parameter :: dp = kind(0.d0), N = 2, NFL = 1, NW = 2
  Type(local_update_t), allocatable, target :: updates(:)
  Type(field_view_t), allocatable :: views(:)
  Character (len=32) :: mode
  Complex (dp) :: G(N,N,NFL,NW), G2(N,N,NFL,NW), G3(N,N,NFL,NW), G4(N,N,NFL,NW), hs(NW), prev(NW), ratio(NW)
  Logical :: acc(NW)
  Type (Operator), allocatable :: opt(:,:), opv(:,:)
  Logical, allocatable :: calc(:)

  ! Allocate all view targets together (checked nvfortran builds, KNOWN_ISSUES T343-4).
  allocate(trial(NW), updates(NW), views(NW))
  views = [field_view_t(trial(1),updates=updates(1)),field_view_t(trial(2),updates=updates(2))]
  Call get_command_argument(1, mode)
  G = cmplx(0.5d0, 0.d0, dp)
  hs = cmplx(1.d0, 0.d0, dp)
  prev = cmplx(1.d0, 0.d0, dp)
  acc = .true.
  Call Lowrank_declare_settings()       ! the host variants of the slot local_update (no Setup_accel here)
  Select case (trim(mode))
  case ('lowrank-wrap', 'lowrank-ratio', 'lowrank-accept', 'lowrank-flush')
     Call lowrank_case()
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
        Call Measure_eq(measure, [field_view_t(trial(1))], G, N, NFL, NW, hs, 1, spread(1.d0, 1, NW))
     else
        G2 = G; G3 = G; G4 = G
        Call Measure_tau(measure, [field_view_t(trial(1))], G, G2, G3, G4, N, NFL, NW, hs, 0, 1, 1, spread(1.d0, 1, NW), .false.)
     endif
  case default
     Write(*,*) 'usage: 82-slot-group-guards lowrank-wrap|lowrank-ratio|lowrank-accept|lowrank-flush|gstore|measure-eq|measure-tau'
     Stop 2
  end select
  Write(*,'(A)') 'NOT STOPPED: '//trim(mode)
Contains

  ! One Ising vertex exp(g phi n_1) on site 1 of 2, delayed with N_delay = 5 (no capacity flush). Walker 1 has phi = +1,
  ! walker 2 phi = -1; both propose -phi. Closed forms per walker, D = exp(-2 g phi) - 1:
  !   wrap up, type 1: row 1 of G times exp(g phi), column 1 times exp(-g phi) (G(1,1) unchanged)
  !   ratio R = 1 + (1 - G(1,1)) D
  !   accept: G'(i,j) = G(i,j) - G(i,1) D/R (delta(1,j) - G(1,j)), in G after the flush
  Subroutine lowrank_case()
    Real (dp), parameter :: g_op = 0.3d0
    Real (dp) :: phi(NW), D(NW), R(NW)
    Complex (dp) :: Gw(N,N,NFL,NW), Gn(N,N,NFL,NW)
    Integer :: w, i, j
#ifdef MPI
    Integer :: ierr
    Call MPI_Init(ierr)
    Call Set_Group_Comm(MPI_COMM_WORLD)
#else
    Call Set_Group_Comm(0)
#endif
    Call Fields_init(1.d0)
    allocate(opt(0,NFL), opv(1,NFL))
    Call Op_make(opv(1,1), 1)
    opv(1,1)%P(1) = 1
    opv(1,1)%O(1,1) = cmplx(1.d0, 0.d0, dp)
    opv(1,1)%g = cmplx(g_op, 0.d0, dp)
    opv(1,1)%type = 1
    Call Op_set(opv(1,1))
    Call Set_model_for_testing(N, NFL, 1, 1, 0, .false., .false., opt, opv)
    Call Setup_flavor_map()
    phi = [1.d0, -1.d0]
    Do w = 1, NW
       Call trial(w)%make(1, 1)
       trial(w)%local_type(1) = 1
       trial(w)%f(1,1) = cmplx(phi(w), 0.d0, dp)
       D(w) = exp(-2.d0 * g_op * phi(w)) - 1.d0
       G(:,:,1,w) = Reshape([cmplx(0.4d0,0.d0,dp), cmplx(0.1d0,0.2d0,dp), cmplx(-0.3d0,0.1d0,dp), cmplx(0.6d0,0.d0,dp)], [N,N])
       R(w) = 1.d0 + (1.d0 - 0.4d0) * D(w)
    Enddo
    Gw = G
    Do w = 1, NW
       Gw(1,2,1,w) = G(1,2,1,w) * exp( g_op * phi(w))
       Gw(2,1,1,w) = G(2,1,1,w) * exp(-g_op * phi(w))
       Do j = 1, N
          Do i = 1, N
             Gn(i,j,1,w) = G(i,j,1,w) - G(i,1,1,w) * D(w) / R(w) * (Merge(1.d0, 0.d0, j == 1) - G(1,j,1,w))
          Enddo
       Enddo
    Enddo
    Gn(:,:,1,1) = G(:,:,1,1)          ! walker 1 rejects below
    Call Lowrank_init('delayed', 5, file_info='info-'//trim(mode))
    Call Local_update_pick('delayed')
    hs = cmplx(phi, 0.d0, dp)
    If (mode == 'lowrank-wrap') then
       Call Local_wrap(views, G, N, NFL, NW, 1, 1, hs, 1, +1, .false.)
       Call check(all(abs(G - Gw) < 1.d-14), 'wrapped G')
       Call Local_wrap(views(1:1), G, N, NFL, NW, 1, 1, hs, 1, +1, .false.)
       return
    Endif
    G2 = G
    hs = -hs
    acc = [.false., .true.]
    Call Local_flush(views, G, N, NFL, NW, LOCAL_SLICE_ENTER)
    Call Local_ratio(views, G, N, NFL, NW, 1, 1, hs, prev, ratio, .false.)
    Call check(all(abs(ratio - R) < 1.d-14), 'ratio')
    If (mode == 'lowrank-ratio') then
       views(2)%updates => null()
       Call Local_ratio(views, G, N, NFL, NW, 1, 1, hs, prev, ratio, .false.)
       return
    Endif
    Call Local_accept(views, G, N, NFL, NW, 1, 1, hs, acc, .false.)
    Call check(trial(1)%f(1,1) == phi(1) .and. trial(2)%f(1,1) == -phi(2), 'fields after the accept')
    Call check(updates(1)%pending%n_pend == 0 .and. updates(2)%pending%n_pend == 1 .and. all(G == G2), 'pending update of walker 2 only')
    If (mode == 'lowrank-accept') then
       views(2)%updates => null()
       Call Local_accept(views, G, N, NFL, NW, 1, 1, hs, acc, .false.)
       return
    Endif
    Call Local_flush(views, G, N, NFL, NW, LOCAL_FLUSH_NOW)
    Call check(updates(1)%pending%n_pend == 0 .and. updates(2)%pending%n_pend == 0 .and. all(abs(G - Gn) < 1.d-14), 'flushed G')
    views(2)%updates => updates(1)
    Call Local_flush(views, G, N, NFL, NW, LOCAL_SLICE_ENTER)
  End Subroutine lowrank_case

  Subroutine check(good, what)
    Logical, intent(in) :: good
    Character (len=*), intent(in) :: what
    If (good) return
    Write(*,'(A)') 'NOT ACCEPTED: '//trim(mode)//': '//what
    error stop 1
  End Subroutine check
End Program Test_slot_group_guards
