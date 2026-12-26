! A one-orbital model with Gaussian bosonic action and a known Green function.
! Test callbacks reject all observations inside a trial update. After the decision,
! they check the retained fields, Green function and phase, including on rejection.
module measurement_fixture
  Use field_state_mod, only: field_view_t
  use Hamiltonian_main
  use Fields_mod
  implicit none
  integer, parameter :: dp = kind(0.d0)
  logical :: measurements_allowed = .false.
  logical :: force_rejection = .false.
  integer :: measurements = 0
  integer :: tau_measurements = 0
  complex(dp) :: retained(1,2)
  type, extends(ham_base) :: fixture_hamiltonian
  contains
    procedure, nopass :: Ham_Langevin_HMC_S0 => bosonic_force
    procedure, nopass :: Get_Delta_S0_global => delta_action
    procedure, nopass :: Global_MALA_move => select_fields
    procedure, nopass :: Obser => observe
    procedure, nopass :: ObserT => observe_tau
  end type
contains
  subroutine require(condition, message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message
    if (.not. condition) then
      write(*,*) 'FAIL: ', message
      stop 1
    endif
  end subroutine

  subroutine bosonic_force(nsigma, Forces_0)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    real(dp), allocatable, intent(inout) :: Forces_0(:,:)
    Forces_0 = real(nsigma%f,dp)
  end subroutine

  real(dp) function delta_action(nsigma, nsigma_old)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    type(Fields), intent(in) :: nsigma_old
    delta_action = 0.5d0 * sum(real(nsigma_old%f,dp)**2 - real(nsigma%f,dp)**2)
    ! Inject a rejection at the weight boundary, after both configurations
    ! and all proposal noise exist. Leave the acceptance draw in place.
    if (force_rejection) delta_action = delta_action - 100.d0
  end function

  subroutine select_fields(nsigma, rng, Flip_list)
    Use Fields_mod, only: Fields
    Use Random_Wrap, only: legacy_rng_t
    Type(legacy_rng_t), intent(inout) :: rng
    Type(Fields), intent(in) :: nsigma
    integer, intent(out) :: Flip_list(:,:)
    Flip_list = 1
  end subroutine

  subroutine observe(nsigma, dest_scal, dest_local, dest_eq, GR, Phase, Ntau, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
    Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
    Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
    complex(dp), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    integer, intent(in) :: Ntau
    real(dp), intent(in) :: Mc_step_weight
    real(dp) :: expected_green
    call require(measurements_allowed, 'observable called before acceptance/rejection')
    call require(maxval(abs(nsigma%f-retained)) < 1.d-12, 'measuring trial fields')
    expected_green = 1.d0 / (1.d0 + exp(real(Op_V(1,1)%g * sum(retained),dp)))
    call require(abs(GR(1,1,1)-expected_green) < 1.d-10, 'Green function is not for retained fields')
    call require(abs(Phase-1.d0) < 1.d-10, 'incorrect retained phase')
    call require(abs(Mc_step_weight-1.d0) < 1.d-12, 'Metropolis measurement must have unit weight')
    call require(Ntau >= 1 .and. Ntau <= Ltrot, 'unexpected measurement time')
    measurements = measurements + 1
  end subroutine

  subroutine observe_tau(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    integer, intent(in) :: NT
    complex(dp), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL)
    complex(dp), intent(in) :: G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), PHASE
    real(dp), intent(in) :: Mc_step_weight
    real(dp) :: expected_green, propagation
    call require(measurements_allowed, 'time-displaced observable called during trial update')
    call require(maxval(abs(nsigma%f-retained)) < 1.d-12, 'time-displaced observation of trial fields')
    call require(NT >= 0 .and. NT <= Ltrot, 'unexpected time displacement')
    expected_green = 1.d0 / (1.d0 + exp(real(Op_V(1,1)%g * sum(retained),dp)))
    propagation = exp(real(Op_V(1,1)%g * sum(retained(1,1:NT)),dp))
    call require(abs(G00(1,1,1)-expected_green) < 1.d-10, 'incorrect retained G00')
    call require(abs(GTT(1,1,1)-expected_green) < 1.d-10, 'incorrect retained GTT')
    call require(abs(GT0(1,1,1)-expected_green*propagation) < 1.d-10, 'incorrect retained GT0')
    call require(abs(G0T(1,1,1)+(1.d0-expected_green)/propagation) < 1.d-10, 'incorrect retained G0T')
    call require(abs(Phase-1.d0) < 1.d-10, 'incorrect time-displaced phase')
    call require(abs(Mc_step_weight-1.d0) < 1.d-12, 'incorrect time-displaced weight')
    tau_measurements = tau_measurements + 1
  end subroutine
end module

program test_measurement_cache
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Fields
  use measurement_fixture
  use Langevin_HMC_mod
  use Hop_mod
  use Operator_mod, only: Operator, Op_make, Op_set
  use Control
  use Random_wrap
  Use walker_report_mod, only: walker_report_t
  use UDV_State_mod
  use Tau_m_mod
  use cgr1_mod, only: CGR_workspace
  use slot_measure_mod, only: Measure_workspace
  use accelerate_mod, only: Propagate_slice_pick, Measure_pick
  use measure_mod, only: Measure_declare_settings
  use slot_forces_mod, only: Forces_pick, stack_t
  use time_displaced_mod, only: Tau_step_pick, Tau_workspace
  implicit none
  Type(Fields), target :: trial
  Type(legacy_rng_t), target :: rng
  Type(walker_report_t), target :: report
  Type(Tau_workspace), target :: tw
  Type(CGR_workspace), target :: solver
  Type(Measure_workspace), target :: measure
  type(Langevin_HMC_type), target :: cached, fresh, no_forces
  class(UDV_State), allocatable, target :: left(:), right(:), storage(:,:)
  complex(dp), allocatable, target :: gr(:,:,:)
  type(stack_t) :: stack(1)
  type(field_view_t) :: lanes(1)
  type(tau_pass_t) :: pass(1)
  complex(dp) :: phase(1), cached_phase, before(1,2), after(1,2)
  integer, allocatable, target :: stab(:)
  integer, allocatable :: seed_before(:), seed_after(:), seed_fresh(:)
  integer :: i, scheme, k, accepted, rejected, count_before
  integer :: seed(1) = [8752143]
  type(Operator), allocatable :: model_Op_T(:,:), model_Op_V(:,:)

  call Set_Group_Comm(0)
  allocate(fixture_hamiltonian :: ham)
  allocate(model_Op_T(1,1),model_Op_V(1,1))
  call Op_make(model_Op_T(1,1),1)
  model_Op_T(1,1)%P=1; model_Op_T(1,1)%O=0.d0; model_Op_T(1,1)%g=1.d0; model_Op_T(1,1)%type=0
  call Op_set(model_Op_T(1,1))
  call Op_make(model_Op_V(1,1),1)
  model_Op_V(1,1)%P=1; model_Op_V(1,1)%O=1.d0; model_Op_V(1,1)%g=0.7d0
  model_Op_V(1,1)%alpha=-0.5d0; model_Op_V(1,1)%type=3
  call Op_set(model_Op_V(1,1))
  ! Ndim=1, N_FL=1, N_SUN=1, Ltrot=2, Thtrot=0, no projector, no symmetric decomposition
  call Set_model_for_testing(1, 1, 1, 2, 0, .false., .false., model_Op_T, model_Op_V)
  call Setup_flavor_map()   ! Calc_Fl=[T], N_FL_eff=1, Calc_Fl_map=[1], no reconstruction
  call trial%make(1,Ltrot)
  trial%local_type=3
  call Hop_mod_init
  call Hop_declare_settings()          ! the host variant of the slot propagate_slice (no Setup_accel here)
  call Propagate_slice_pick('host')
  call Measure_declare_settings()      ! the host variant of the slot measure
  call Measure_pick('host')
  call Langevin_declare_settings()     ! the host variant of the slot langevin_forces
  call Forces_pick('host')
  call Tau_m_declare_settings()        ! the host variant of the slot time_displaced
  call Tau_step_pick('host')
  call Control_init(Group_Comm)
  call measure%alloc(Ndim,1,.false.,.true.)
  call solver%alloc(Ndim)   ! CGR work arrays (normally allocated by Walker_alloc)
  call tw%alloc(Ndim,1,1)        ! Tau_m work arrays (normally allocated by Walker_alloc)
  allocate(left(1),right(1),storage(2,1),stab(0:2),gr(1,1,1))
  stab=[0,1,2]
  call left(1)%init(Ndim,'l')
  call right(1)%init(Ndim,'r')
  do i=1,2
    call storage(i,1)%alloc(Ndim)
  enddo
  stack(1)%udvr => right; stack(1)%udvl => left; stack(1)%udvst => storage; stack(1)%solver => solver
  stack(1)%stab_nt(0:) => stab
  lanes(1) = field_view_t(trial,rng,0,report=report)
  pass(1)%lanes = lanes
  pass(1)%Langevin_HMC = [langevin_ref_t(no_forces)]
  pass(1)%measure => measure
  pass(1)%work => tw
  pass(1)%stack = stack(1)
  pass(1)%GR(1:1,1:1,1:1,1:1) => gr
  call Get_seed_Len(k)
  allocate(seed_before(k),seed_after(k),seed_fresh(k))

  do scheme=1,2
    ! MALA uses its cache across decisions; HMC is recomputed here because its
    ! production caller refreshes the force after each completed trajectory.
    call cached%make(trial, .false.,scheme==2,scheme==1,0.8d0,5.d0,2)
    call fresh%make(trial, .false.,scheme==2,scheme==1,0.8d0,5.d0,2)
    call rng%fresh(seed(1),0,0)
    trial%f=0.2d0
    accepted=0; rejected=0
    call reset_storage()
    do i=1,200
      ! Another update may have replaced phi without touching our force cache.
      if (mod(i,13)==0) then
        trial%f(1,1)=trial%f(1,1)+0.875d0
        call reset_storage()
      endif
      force_rejection = i==7 .or. i==25
      before=trial%f
      call rng%export(seed_before)
      measurements_allowed=.false.
      count_before=measurements
      call Langevin_HMC_update([langevin_ref_t(cached)], lanes, phase,gr,stack,measure,1,Ltrot,1)
      call require(measurements==count_before, 'update must not measure')
      after=trial%f; cached_phase=phase(1)
      if (force_rejection) call require(all(after==before), 'forced rejection must exactly restore the field')
      call rng%export(seed_after)
      call check_decision()
      if (maxval(abs(after-before)) > 1.d-12) then
        accepted=accepted+1
      else
        rejected=rejected+1
      endif

      ! Replay the identical proposal, but explicitly recompute the old forces
      ! and determinants. No observation pass is allowed to repair cached first.
      trial%f=before
      call rng%restore(seed_before,0,0)
      call reset_storage()
      call fresh%invalidate()
      call Langevin_HMC_update([langevin_ref_t(fresh)], lanes, phase,gr,stack,measure,1,Ltrot,1)
      call require(maxval(abs(trial%f-after)) < 1.d-10, 'cached and fresh proposals differ')
      call require(abs(phase(1)-cached_phase) < 1.d-10, 'cached and fresh phases differ')
      call rng%export(seed_fresh)
      call require(all(seed_fresh==seed_after), 'cached and fresh RNG states differ')

      ! Measure only the retained state. Use fresh, leaving the MALA cache under
      ! test untouched, so a measurement pass cannot hide rejection-cache bugs.
      retained=after
      measurements_allowed=.true.
      call Langevin_HMC_Forces([langevin_ref_t(fresh)], lanes, phase,gr,stack,measure,1,Ltrot,.true.)
      call require(measurements-count_before==Ltrot, 'must measure after rejection as well as acceptance')
      call reset_storage()
      count_before=tau_measurements
      pass(1)%phase = phase
      call Tau_run(pass, stab, 0, 1, Ltrot)
      call require(tau_measurements-count_before==Ltrot+1, 'missing time-displaced observations')
      measurements_allowed=.false.
      if (scheme==2) then
        call require(.not. cached%matches(after), 'last leapfrog force must be invalid after decision')
        call Langevin_HMC_Forces([langevin_ref_t(cached)], lanes, phase,gr,stack,measure,1,Ltrot,.false.)
        call reset_storage()
      endif
      call cached%remember(after,phase(1))
      call require(cached%matches(after), 'incorrect retained cache validity')
      if (mod(i+1,13)==0) then
        before=after
        before(1,1)=before(1,1)+0.875d0
        call require(.not. cached%matches(before), 'force and determinant survived a field change')
      endif
    enddo
    call require(accepted>0 .and. rejected>0, 'fixture must exercise acceptance and rejection')
    write(*,*) 'Scheme ',scheme,': accepted ',accepted,', rejected ',rejected
    call cached%clean()
    call fresh%clean()
  enddo
  call measure%dealloc()
  call solver%dealloc()
  call tw%dealloc()
  write(*,*) 'Measurement boundary and MALA cache checks passed'
contains
  ! One-orbital action S = x.x/2 - log(2 cosh(0.35 sum(x))).
  ! Use the two Gaussian variates and the acceptance draw directly from
  ! the intrinsic generator, without using the sampler or ALF wrappers.
  subroutine check_decision()
    real(dp) :: x(2), y(2), p(2), noise(2), u(5), dt, rev, log_ratio
    integer :: j, expected(size(seed_before))
    call random_seed(put=seed_before)
    do j=1,5
      call random_number(u(j))
    enddo
    call random_seed(get=expected)
    call require(all(expected==seed_after),'wrong draw count (including rejection)')
    x=real(before(1,:),dp)
    noise=sqrt(-2.d0*log(u(1:3:2)))*cos(2.d0*acos(-1.d0)*u(2:4:2))
    if (scheme==1) then
      dt=4.d0/max(5.d0,maxval(abs(x)))
      y=x-dt*grad(x)+sqrt(2*dt)*noise
      rev=4.d0/max(5.d0,maxval(abs(y)))
      log_ratio=log(dt/rev)-sum((x-y+rev*grad(y))**2)/(4*rev)+sum(noise**2)/2
    else
      y=x
      p=noise
      do j=1,2
        p=p-0.4d0*grad(y)
        y=y+0.8d0*p
        p=p-0.4d0*grad(y)
      enddo
      log_ratio=(sum(noise**2)-sum(p**2))/2
    endif
    log_ratio=log_ratio+(sum(x**2)-sum(y**2))/2+log(cosh(0.35d0*sum(y))/cosh(0.35d0*sum(x)))
    if (force_rejection) log_ratio=log_ratio-100.d0
    if (log(u(5))>=log_ratio) y=x
    call require(maxval(abs(after(1,:)-y))<1.d-10,'retained field differs from analytic decision')
  end subroutine

  pure function grad(x)
    real(dp), intent(in) :: x(2)
    real(dp) :: grad(2)
    grad=x-0.35d0*tanh(0.35d0*sum(x))
  end function

  subroutine reset_storage()
    call Langevin_HMC_Reset_storage(lanes, stack, phase, gr)
  end subroutine
end program
