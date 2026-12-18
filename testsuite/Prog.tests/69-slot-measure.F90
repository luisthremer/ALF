! Seam S3 of the slot measure (ticket luisthremer/ALF#27): the host variant, called through the slot, measures exactly
! what the code before the slot measured (the sequence Symm -> reconstruction -> ham%Obser / ham%ObserT that the sweeps,
! TAU_M, TAU_P and the Langevin force pass wrote out), bit for bit.
! Usage: 69-slot-measure <case>, one ctest per case:
!   plain        Symm = .F., every flavour computed
!   symm         Symm = .T. (a static and a time-dependent hopping element: the slices of the half steps matter)
!   recon        Symm = .F., flavour 2 reconstructed from flavour 1 (in place, as before)
!   symm-recon   Symm = .T. and reconstruction
! Equal time: a group of two walkers (own G, phase and fields each) in one slot call, slices 0 and 4. The model's
! measurement reads the fields of the corresponding walker (the fixture logs nsigma%f(1,1)).
! A mixed-up walker changes the logged field. Time displaced: the TAU_M convention
! (reference slice 0, written as Ltrot at the ends of G0T and GT0) and the TAU_P convention (reference slice t0 = 2), nt = 0 and
! 3 (nt = 3 with the equal-time measurement on GTT of the Langevin/HMC pass, with_eq).
! Control (Symm cases): the same reference with the two ends of GT0 swapped must differ (the test sees the slices).
Module slot_measure_fixture
  Use field_state_mod, only: field_view_t
  Use Hamiltonian_main
  Implicit none
  Integer, parameter :: dp = kind(0.d0), MAXLOG = 8
  Complex (dp), allocatable :: logm(:,:,:,:,:)          ! (Ndim, Ndim, N_FL, 4 matrices, call)
  Complex (dp) :: logph(MAXLOG)
  Real (dp)    :: logw(MAXLOG)
  Complex (dp) :: logf(MAXLOG)                           ! the field nsigma%f(1,1) the model saw (the active walker's)
  Integer      :: lognt(MAXLOG), logkind(MAXLOG), nlog = 0
  Type, extends(ham_base) :: fixture_ham
   contains
     procedure, nopass :: Obser => log_eq
     procedure, nopass :: ObserT => log_tau
     procedure, nopass :: GR_reconstruction => rec_eq
     procedure, nopass :: GRT_reconstruction => rec_tau
  end type fixture_ham
contains
  Subroutine add_log(nsigma, kind_, nt, ph, w)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Integer, intent(in) :: kind_, nt
    Complex (dp), intent(in) :: ph
    Real (dp), intent(in) :: w
    nlog = nlog + 1
    logkind(nlog) = kind_; lognt(nlog) = nt; logph(nlog) = ph; logw(nlog) = w
    logf(nlog) = (0.d0, 0.d0)
    If (allocated(nsigma%f)) logf(nlog) = nsigma%f(1,1)
  End Subroutine add_log

  Subroutine log_eq(nsigma, dest_scal, dest_local, dest_eq, GR, Phase, Ntau, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
    Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
    Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
    Complex (dp), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    Integer, intent(in) :: Ntau
    Real (dp), intent(in) :: Mc_step_weight
    Call add_log(nsigma, 1, Ntau, Phase, Mc_step_weight)
    logm(:,:,:,1,nlog) = GR
    logm(:,:,:,2:4,nlog) = (0.d0, 0.d0)
  End Subroutine log_eq

  Subroutine log_tau(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    Integer, intent(in) :: NT
    Complex (dp), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), PHASE
    Real (dp), intent(in) :: Mc_step_weight
    Call add_log(nsigma, 2, NT, PHASE, Mc_step_weight)
    logm(:,:,:,1,nlog) = GT0; logm(:,:,:,2,nlog) = G0T; logm(:,:,:,3,nlog) = G00; logm(:,:,:,4,nlog) = GTT
  End Subroutine log_tau

  ! flavour 2 from flavour 1 (Calc_Fl = [T, F]); reads only flavour 1, as the models do
  Subroutine rec_eq(nsigma, GR)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Complex (dp), intent(inout) :: GR(Ndim,Ndim,N_FL)
    GR(:,:,2) = -conjg(transpose(GR(:,:,1)))
  End Subroutine rec_eq

  Subroutine rec_tau(nsigma, GT0, G0T)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Complex (dp), intent(inout) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL)
    G0T(:,:,2) = -conjg(transpose(GT0(:,:,1)))
    GT0(:,:,2) = -conjg(transpose(G0T(:,:,1)))
  End Subroutine rec_tau
End Module slot_measure_fixture

Program Test_slot_measure
  Use iso_fortran_env, only: int64
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Fields
  Use Random_Wrap, only: legacy_rng_t, Legacy_suspend
  Use slot_measure_fixture
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Hop_mod, only: Hop_mod_init, Hop_mod_Symm
  Use measure_mod, only: Measure_declare_settings
  Use slot_measure_mod, only: Measure_workspace
  Use accelerate_mod, only: Measure_eq, Measure_tau, Measure_pick
  Implicit none
  Integer, parameter :: N = 4, NFL = 2, LT = 6
  Character (len=16) :: mode
  Type(Measure_workspace) :: scratch, held
  Integer(int64), allocatable :: saved(:)
  Logical :: symm_in, recon
  Type (Operator), allocatable :: opt(:,:), opv(:,:)
  Complex (dp), allocatable :: G(:,:,:,:), Gref(:,:,:,:), Gt(:,:,:), T4(:,:,:,:,:), T4ref(:,:,:,:,:), X(:,:,:,:)
  Complex (dp), allocatable :: refm(:,:,:,:,:)
  Complex (dp) :: ph(2), refph(MAXLOG), reff(MAXLOG), fw(1,LT,2)
  Type(Fields), target :: reference
  Type(Fields), allocatable, target :: lanes(:)
  Type(legacy_rng_t), allocatable, target :: streams(:)
  Real (dp) :: refw(MAXLOG), w
  Integer :: refnt(MAXLOG), refkind(MAXLOG), nref, n_fail, nf, i, j, k, it, conv, nts(2), ts(2), t, t0, lab
  Logical, allocatable :: calc(:)

  n_fail = 0
  Call get_command_argument(1, mode)
  If (all(trim(mode) /= [Character(len=12) :: 'plain', 'symm', 'recon', 'symm-recon', 'symm-busy', 'symm-release', 'symm-short'])) then
     Write(*,*) 'usage: 69-slot-measure plain|symm|recon|symm-recon|symm-busy|symm-release|symm-short'
     Stop 2
  Endif
  symm_in = (mode(1:4) == 'symm')
  recon = (index(mode, 'recon') > 0)

  ! model: Ndim = 4, two flavours, Ltrot = 6; per flavour a static real and a time-dependent complex hopping element
  Call Set_Group_Comm(0)
  allocate(fixture_ham :: ham)
  allocate(opt(2,NFL), opv(0,NFL))
  Do nf = 1, NFL
     Call Op_make(opt(1,nf), N)
     Call Op_make(opt(2,nf), N)
     Do i = 1, N
        opt(1,nf)%P(i) = i; opt(2,nf)%P(i) = i
        Do j = 1, N
           opt(1,nf)%O(i,j) = cmplx(0.3d0*cos(real(i+2*j+nf,dp)) + 0.3d0*cos(real(j+2*i+nf,dp)), 0.d0, dp)
           opt(2,nf)%O(i,j) = cmplx(0.2d0*cos(real(i*j+nf,dp)), 0.1d0*sin(real(i-j,dp)*nf), dp)
        Enddo
     Enddo
     opt(1,nf)%g = cmplx(-0.1d0, 0.d0, dp); opt(1,nf)%type = 0
     opt(2,nf)%g = cmplx(-0.1d0, 0.d0, dp); opt(2,nf)%type = 0
     allocate(opt(2,nf)%g_t(LT))
     Do it = 1, LT
        opt(2,nf)%g_t(it) = cmplx(-0.1d0*(1.d0 + 0.4d0*it + 0.1d0*nf), 0.d0, dp)
     Enddo
     Call Op_set(opt(1,nf)); Call Op_set(opt(2,nf))
  Enddo
  allocate(calc(NFL)); calc = .true.
  If (recon) calc(2) = .false.
  Call Set_model_for_testing(N, NFL, 1, LT, 0, .false., symm_in, opt, opv, calc)
  Call Setup_flavor_map()
  If (reconstruction_needed .neqv. recon) Call fail('flavour map')
  Call Hop_mod_init()
  Call Measure_declare_settings()       ! the host variant of the slot measure (no Setup_accel here)
  Call Measure_pick('host')
  ! A live four-matrix reservation must survive equal and displaced calls
  ! on a different workspace, including reused and reconstructed flavours.
  Call held%alloc(N,NFL,.true.,.true.)
  Call held%reset(N,NFL,.true.,.true.)
  held%prepared = (-37.d0,19.d0)
  saved=transfer(held%prepared,[0_int64])
  Call scratch%alloc(N,NFL,Symm,mode/='symm-short')
  If (mode=='symm-release') Call held%dealloc()
  If (mode=='symm-busy') Call scratch%reset(N,NFL,.true.,.true.)

  allocate(logm(N,N,NFL,4,MAXLOG), refm(N,N,NFL,4,MAXLOG))
  allocate(G(N,N,NFL,2), Gref(N,N,NFL,2), Gt(N,N,NFL), T4(N,N,NFL,2,4), T4ref(N,N,NFL,2,4), X(N,N,NFL,4))
  ph = [cmplx(0.8d0, 0.6d0, dp), cmplx(-1.d0, 0.d0, dp)]
  w = 0.37d0
  ! the fields of the two walkers (one vertex-free model: the fields only mark the walker), and a random number state each
  allocate(lanes(2), streams(2))
  Call reference%make(1, LT)
  fw(1,:,1) = (1.5d0, 0.d0); fw(1,:,2) = (-2.5d0, 0.d0)
  Do k = 1, 2
     Call Legacy_suspend(streams(k))
     Call lanes(k)%make(1, LT)
     lanes(k)%f = fw(:,:,k)
  Enddo

  ! ---- equal time: a group of two walkers, slices 0 and 4
  nts = [0, 4]
  Do it = 1, 2
     Call random_G(G(:,:,:,1), 1 + it); Call random_G(G(:,:,:,2), 7 + it)
     Gref = G
     nlog = 0
     Do k = 1, 2                                   ! the code before the slot (qmc_sweep_mod, one walker)
        reference%f = fw(:,:,k)                       ! walker k is the active walker
        If (Symm) then
           Call Hop_mod_Symm(Gt, Gref(:,:,:,k), nts(it))
           If (reconstruction_needed) Call ham%GR_reconstruction(reference, Gt)
           Call ham%Obser(reference, Obs_scal, Obs_local, Obs_eq, Gt, ph(k), nts(it), w)
        else
           If (reconstruction_needed) Call ham%GR_reconstruction(reference, Gref(:,:,:,k))
           Call ham%Obser(reference, Obs_scal, Obs_local, Obs_eq, Gref(:,:,:,k), ph(k), nts(it), w)
        endif
     Enddo
     Call keep_ref()
     Call Measure_eq(scratch, [(field_view_t(lanes(k),streams(k)),k=1,2)], G, N, NFL, 2, ph, nts(it), w)
     Call check_fields()
     Call compare('equal time')
     If (any(G /= Gref)) Call fail('equal time: G after the measurement')
  Enddo

  ! ---- time displaced: conv 1 = TAU_M (reference slice 0), conv 2 = TAU_P (reference slice t0 = 2)
  Do conv = 1, 2
     Do it = 1, 2
        lab = 3*(it - 1)                           ! nt = 0, then 3
        If (conv == 1) then
           t = lab; t0 = 0
        else
           t = lab + 2; t0 = 2
        endif
        Do k = 1, 4
           Call random_G(T4(:,:,:,1,k), 20*conv + 4*it + k); Call random_G(T4(:,:,:,2,k), 50*conv + 4*it + k)
        Enddo
        T4ref = T4
        nlog = 0
        Do k = 1, 2
           reference%f = fw(:,:,k)
           Call tau_reference(T4ref(:,:,:,k,:), conv, lab, t, ph(k), .false., lab > 0)
        Enddo
        Call keep_ref()
        Call Measure_tau(scratch, [(field_view_t(lanes(k),streams(k)),k=1,2)], T4(:,:,:,:,1), T4(:,:,:,:,2), T4(:,:,:,:,3), T4(:,:,:,:,4), N, NFL, 2, ph, lab, t, t0, w, lab > 0)
        Call check_fields()
        Call compare('time displaced')
        If (any(T4 /= T4ref)) Call fail('time displaced: matrices after the measurement')
        ! control: with Symm, the two ends of GT0 swapped give a different measurement
        If (Symm .and. lab > 0) then
           nlog = 0
           X = T4ref(:,:,:,1,:)
           reference%f = fw(:,:,1)
           Call tau_reference(X, conv, lab, t, ph(1), .true., .false.)
           If (all(logm(:,:,:,:,1) == refm(:,:,:,:,1))) Call fail('control: swapped slices not told apart')
        Endif
     Enddo
  Enddo

  If (any(transfer(held%prepared,[0_int64])/=saved)) Call fail('live measurement workspace overwritten')
  Call held%complete()
  Call held%dealloc()
  Call scratch%dealloc()
  If (n_fail == 0) then
     Write(*,'(A)') 'slot-measure test passed: '//trim(mode)
  else
     Write(*,'(A,I0,A)') 'slot-measure test FAILED (', n_fail, ' checks)'
     Stop 1
  Endif

contains

  ! The code before the slot: TAU_M (conv 1) / TAU_P (conv 2) for one walker; swap = control with GT0's ends swapped;
  ! eq = the equal-time measurement on GTT of the Langevin/HMC pass.
  Subroutine tau_reference(M, conv, lab, t, phase, swap, eq)
    Complex (dp), intent(inout) :: M(:,:,:,:)          ! (N, N, NFL, [GT0, G0T, G00, GTT])
    Integer, intent(in) :: conv, lab, t
    Complex (dp), intent(in) :: phase
    Logical, intent(in) :: swap, eq
    Complex (dp) :: S(N,N,NFL,4)
    Integer :: a, b
    If (Symm) then
       If (lab == 0) then
          Do a = 1, 4
             Call Hop_mod_Symm(S(:,:,:,a), M(:,:,:,a), t)
          Enddo
       else
          a = LT; b = 0                               ! TAU_M: G0T/GT0 between Ltrot and t, G00 at 0
          If (conv == 2) then
             a = 2; b = 2                             ! TAU_P: Thtrot + 1 = 2
          Endif
          Call Hop_mod_Symm(S(:,:,:,3), M(:,:,:,3), b)
          Call Hop_mod_Symm(S(:,:,:,4), M(:,:,:,4), t)
          Call Hop_mod_Symm(S(:,:,:,2), M(:,:,:,2), a, t)
          If (swap) then
             Call Hop_mod_Symm(S(:,:,:,1), M(:,:,:,1), a, t)
          else
             Call Hop_mod_Symm(S(:,:,:,1), M(:,:,:,1), t, a)
          endif
       endif
       If (reconstruction_needed) then
          Call ham%GR_reconstruction(reference, S(:,:,:,3))
          Call ham%GR_reconstruction(reference, S(:,:,:,4))
          Call ham%GRT_reconstruction(reference, S(:,:,:,1), S(:,:,:,2))
       endif
       Call ham%ObserT(reference, Obs_tau, lab, S(:,:,:,1), S(:,:,:,2), S(:,:,:,3), S(:,:,:,4), phase, w)
       If (eq) Call ham%Obser(reference, Obs_scal, Obs_local, Obs_eq, S(:,:,:,4), phase, t, w)
    else
       If (reconstruction_needed) then
          Call ham%GR_reconstruction(reference, M(:,:,:,3))
          Call ham%GR_reconstruction(reference, M(:,:,:,4))
          Call ham%GRT_reconstruction(reference, M(:,:,:,1), M(:,:,:,2))
       endif
       Call ham%ObserT(reference, Obs_tau, lab, M(:,:,:,1), M(:,:,:,2), M(:,:,:,3), M(:,:,:,4), phase, w)
       If (eq) Call ham%Obser(reference, Obs_scal, Obs_local, Obs_eq, M(:,:,:,4), phase, t, w)
    endif
  End Subroutine tau_reference

  Subroutine check_fields()
    If (any(lanes(1)%f /= fw(:,:,1)) .or. any(lanes(2)%f /= fw(:,:,2))) Call fail('fields after measurement')
  End Subroutine check_fields

  Subroutine keep_ref()
    nref = nlog
    ! With both ObserT and Obser, each walker contributes two consecutive entries.
    If (nref /= 2 .and. nref /= 4) then
       Call fail('control: unexpected reference count')
    else
       If (fw(1,1,1) == fw(1,1,2) .or. any(logf(1:nref/2) /= fw(1,1,1)) .or. &
            & any(logf(nref/2+1:nref) /= fw(1,1,2))) Call fail('control: fields of the walkers')
    endif
    reff(1:nref) = logf(1:nref)
    refm(:,:,:,:,1:nref) = logm(:,:,:,:,1:nref)
    refph = logph; refw = logw; refnt = lognt; refkind = logkind
    nlog = 0
  End Subroutine keep_ref

  Subroutine compare(what)
    Character (len=*), intent(in) :: what
    If (nlog /= nref) then
       Call fail(what//': number of measurements')
       return
    endif
    If (any(logm(:,:,:,:,1:nlog) /= refm(:,:,:,:,1:nlog))) Call fail(what//': Green functions handed to the model')
    If (any(logph(1:nlog) /= refph(1:nlog)) .or. any(logw(1:nlog) /= refw(1:nlog))) Call fail(what//': phase or weight')
    If (any(lognt(1:nlog) /= refnt(1:nlog)) .or. any(logkind(1:nlog) /= refkind(1:nlog))) Call fail(what//': slice or kind')
    If (any(logf(1:nlog) /= reff(1:nlog))) Call fail(what//': fields of the active walker (walkers mixed up)')
  End Subroutine compare

  Subroutine random_G(A, seed)
    Complex (dp), intent(out) :: A(:,:,:)
    Integer, intent(in) :: seed
    Integer :: i, j, f
    Do f = 1, size(A,3)
       Do j = 1, size(A,2)
          Do i = 1, size(A,1)
             A(i,j,f) = cmplx(sin(1.3d0*i + 0.7d0*j + 0.11d0*seed + f), cos(0.9d0*i*j + 0.13d0*seed - f), dp)
          Enddo
       Enddo
    Enddo
  End Subroutine random_G

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(*,'(A)') 'FAIL: '//msg
    n_fail = n_fail + 1
  End Subroutine fail

End Program Test_slot_measure
