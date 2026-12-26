!> @brief #345. Two fixed type-1 fields and a two-site Hermitian hopping.
!> @details K**2=I gives exp(h K) in closed form. Two-by-two determinants and
!> adjugates determine all four Green functions and the phase independently.
!> Separate runs supply only the stricter byte comparison of the two schedules.
!> The second pass reverses the order and reuses the completed buffers.
Program check_345
  Use iso_fortran_env, only: error_unit, int8, int64
  Use field_state_mod, only: field_view_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Set_Group_Comm, ham, ham_base
  Use Fields_mod, only: Fields_init
  Use random_wrap, only: legacy_draw_t
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_Ltau
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_layout, Walker_init_GR, &
       & Walker_dealloc, Walker_view
  Use qmc_group_mod, only: walker_group_t, Group_make, Group_free, Group_begin, Group_end
  Use Control, only: Control_init, Control_Is_Finite
  Use Hop_mod, only: Hop_declare_settings, Hop_mod_init
  Use Lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Propagate_slice_pick, Local_update_pick
  Use visit_mod, only: update_plan_t, Plan_make
  Use slice_update_mod, only: Update_slice
  Use householder_qr_mod, only: Householder_qr_declare_settings
  Use stabilisation_mod, only: Stab_pick
  Use slice_stabilise_mod, only: Stab_begin_group, Stabilise_group
  Use Langevin_HMC_mod, only: Langevin_declare_settings
  Use slot_forces_mod, only: Forces_pick
  Use UDV_State_mod, only: UDV_State, UDV_LAYOUT
  Use Tau_m_mod, only: Tau_m_declare_settings, Tau_bind
  Use time_displaced_mod, only: Tau_step_pick, Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end, tau_check_t, &
       & tau_pass_t, tau_spec_t, Tau_spec
  Implicit none
  Integer, parameter :: dp = kind(0.d0), L = 7, nf = 2, interval = 3, cuts(0:3) = [0,3,6,7]
  Integer, parameter :: field(L,2) = reshape([1,-1,1,1,-1,1,1, -1,1,-1,-1,1,1,-1], [L,2])
  Complex(dp), parameter :: g(nf) = [(0.23d0,0.17d0), (-0.09d0,0.11d0)]
  Complex(dp), parameter :: unit(2,2) = reshape([1.d0, 0.d0, 0.d0, 1.d0], [2,2])
  Real(dp), parameter :: hop = 0.13d0, theta(nf) = [0.27d0,-0.41d0], alpha = -0.25d0, tol=1.d-11
  Type(tau_pass_t) :: view(2)
  Type(tau_spec_t) :: spec
  Type(qmc_walker_t), allocatable, target :: w(:)
  Type(walker_group_t) :: pair   ! the walkers of the run: w(1:2), or one walker alone
  Character(32) :: mode
  Integer :: stream(2), solo(2), counts(4)
  Real(dp) :: worst(4), nan
  nan = transfer(int(z'7FF8000000000000', int64), 0.d0)
  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1,mode)
  Allocate(w(2))
  counts = 0
  worst = 0.d0
  Call setup()
  Call strided_groups()
  Call run_case([1],.false.)
  Call run_case([2],.false.)
  Call run_case([1,2],mode=='overlap')
  Close(solo(1))
  Close(solo(2))
  Call Clear_Ham_state()
  If (mode/='overlap' .and. mode/='completed') Call fail('NOT STOPPED')
  Write(*,'(3A,4I6,4ES12.3)') '345 passed ',trim(mode)//' ',UDV_LAYOUT,counts,worst
  Call comm_finalize()

Contains
  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,'(2A)') '345 rejected ',trim(reason)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End subroutine

  Subroutine run_case(ids,overlap)
    Integer, intent(in) :: ids(:)
    Logical, intent(in) :: overlap
    Integer :: nwalk, order(size(ids)), id, j, t, s, b, dir, pass
    nwalk = size(ids)
    order = ids
    Do j=1,nwalk
       w(ids(j))%logical_id=ids(j)-1
       w(ids(j))%parameter_group=0
    Enddo
    Call Group_make(pair,1,w(ids(1):ids(nwalk)))
    Do j=1,nwalk
       id=order(j)
       Open(newunit=stream(id), status='scratch', access='stream', form='unformatted')
       Call init_walker(id)
    Enddo
    Do pass=1,2
     If (pass==2) order=ids(nwalk:1:-1)
     If (nwalk==2) Call check_group(pass)
     Do dir=1,-1,-2
        Call Stab_begin_group(pair, dir)
        Do s=1,L
           t = merge(s,L-s,dir==1)
           Do j=1,nwalk
              Call wrap_and_check(order(j),dir,t)
           Enddo
           Do b=0,3
              If (t/=cuts(b)) Cycle
              Call Stabilise_group(pair,b,dir)
              Do j=1,nwalk
                 Call check_stab(order(j),dir,t,b)
              Enddo
           Enddo
        Enddo
     Enddo
     If (overlap) then
        Do t=0,L
           Do j=1,nwalk
              Call tau_slice(order(j),t,pass==1 .and. j==2)
           Enddo
        Enddo
     Else
        Do j=1,nwalk
           Do t=0,L
              Call tau_slice(order(j),t,.false.)
           Enddo
        Enddo
     Endif
    Enddo
    Do j=1,nwalk
       id=order(j)
       Call Walker_dealloc(w(id))
       Call w(id)%sigma%clear()
       If (nwalk==1) then
          solo(id)=stream(id)
       Else
          Call compare(solo(id),stream(id))
          Close(stream(id))
       Endif
    Enddo
    Call Group_free(pair)
  End subroutine

  ! Odd and even strided groups may run together. An overlapping group
  ! cannot reserve a walker that takes part in a slot call already.
  Subroutine strided_groups()
    Type(qmc_walker_t), allocatable, target :: lane(:)
    Type(walker_group_t) :: odd, even, other
    Type(legacy_draw_t) :: decision
    Type(field_view_t) :: extra
    Integer :: i
    Allocate(lane(4))
    Do i=1,4
       lane(i)%logical_id=i-1
       lane(i)%report%logical_id=i-1
       lane(i)%report%parameter_group=0
       Call lane(i)%rng%fresh(137+i,0,i-1)
    Enddo
    Call Group_make(odd,1,lane(1:3:2))
    Call Group_make(even,4,lane(4:2:-2))
    Do i=1,4
       Call Walker_layout(lane(i),L,interval)
       Call Walker_alloc(lane(i))
       lane(i)%GR=cmplx(i,0,dp)
       lane(i)%Phase=cmplx(0,i,dp)
    Enddo
    If (mode=='wrong-stream') Call lane(3)%rng%fresh(14,1,2)
    If (mode=='wrong-report') lane(3)%report%logical_id=1
    If (mode=='pending-draw') Call lane(3)%rng%prepare(decision)
    Call Group_begin(odd)
    If (mode=='wrong-stream'.or.mode=='wrong-report'.or.mode=='pending-draw') Call fail('NOT STOPPED')
    If (mode=='active-view') then
       extra = Walker_view(lane(3))
       If (associated(extra%sigma)) Call fail('NOT STOPPED')
    Endif
    If (index(mode,'pending-') == 1) then
       If (mode=='pending-release') Call lane(3)%rng%prepare(decision)
       If (mode=='pending-update') lane(3)%updates%pending%n_pend=1
       If (mode=='pending-ratio') lane(3)%updates%valid=.true.
       If (mode=='pending-lowrank') lane(3)%updates%pending%prop_valid=.true.
       If (mode=='pending-host-save') lane(3)%updates%saved=.true.
       If (mode=='pending-device-save') lane(3)%updates%gsave_on=.true.
       Call Group_end(odd,.true.)
       Call fail('NOT STOPPED')
    Endif
    If (mode=='group-member') then
       Call Walker_dealloc(lane(3))
       Call fail('NOT STOPPED')
    Else if (mode=='group-overlap') then
       Call bind_other(other,lane(3:1:-2))
       Call Group_begin(other)
       Call fail('NOT STOPPED')
    Else if (mode=='group-partial') then
       Call bind_other(other,lane(2:3))
       Call Group_begin(other)
       Call fail('NOT STOPPED')
    Else if (mode=='group-scatter') then
       Call bind_other(other,lane(3:1:-2))
       Call Group_end(other,.true.)
       Call fail('NOT STOPPED')
    Endif
    Call Group_begin(even)
    odd%ctx%G(:,:,:,2)=(13.d0,0.d0)
    even%ctx%G(:,:,:,2)=(12.d0,0.d0)
    odd%ctx%phase(2)=(0.d0,13.d0)
    even%ctx%phase(2)=(0.d0,12.d0)
    Call Group_end(even,.true.)
    Call Group_end(odd,.true.)
    ! After a measurement the phase of the call is dropped.
    Call Group_begin(odd)
    odd%ctx%phase=(0.d0,-1.d0)
    Call Group_end(odd,.false.)
    Do i=1,4
       If (.not.all(finite(lane(i)%GR))) Call fail('nonfinite strided result')
       If (any(lane(i)%GR/=cmplx(merge(i+10,i,i==2.or.i==3),0,dp))) Call fail('crossed strided groups')
       If (lane(i)%Phase/=cmplx(0,merge(i+10,i,i==2.or.i==3),dp)) Call fail('crossed strided phases')
       Call Walker_dealloc(lane(i))
    Enddo
    Call Group_free(odd)
    Call Group_free(even)
  End subroutine

  ! A second group over walkers of the first. Group_make refuses to make one, so join the parts by hand.
  ! A pointer dummy, as in Group_make: the group keeps the address (KNOWN_ISSUES T344-6).
  Subroutine bind_other(other,walkers)
    Type(walker_group_t), intent(inout) :: other
    Type(qmc_walker_t), pointer, intent(in) :: walkers(:)
    Integer :: k
    other%walkers => walkers
    Call other%ctx%alloc(2,nf,size(walkers))
    Do k=1,size(walkers)
       other%ctx%lanes(k)%logical_id=walkers(k)%logical_id
    Enddo
  End subroutine

  Subroutine check_group(pass)
    Integer, intent(in) :: pass
    Integer :: i
    Associate (work => pair%ctx)
       ! Reserving A must leave B usable. Reconstructing A before its
       ! reservation completes must fail inside the production call.
       Call w(1)%cgr%reset(2)
       If (pass==1) Call Walker_init_GR(w(2))
       If (mode=='cgr-reuse') Call Walker_init_GR(w(1))
       Call w(1)%cgr%complete()
       Call Group_begin(pair)
       If (mode=='group-reuse') Call Group_begin(pair)
       Do i=1,size(w)
          If (.not.associated(work%lanes(i)%sigma,w(i)%sigma)) Call fail('wrong field')
          If (.not.associated(work%lanes(i)%rng,w(i)%rng)) Call fail('wrong stream')
          If (.not.all(finite(work%G(:,:,:,i))) .or. .not.finite(work%phase(i))) Call fail('nonfinite group')
          If (.not.associated(w(i)%GR,work%G(:,:,:,i))) Call fail('group G')
          If (work%phase(i)/=w(i)%phase) Call fail('group phase')
       Enddo
       Call Group_end(pair,.true.)
    End associate
  End subroutine

  Subroutine compare(ref,actual)
    Integer, intent(in) :: ref,actual
    Integer :: n,m
    Integer(int8), allocatable :: a(:),b(:)
    Inquire(unit=ref,size=n)
    Inquire(unit=actual,size=m)
    If (n<=0 .or. n/=m) Call fail('different trace sizes')
    Allocate(a(n),b(m))
    Read(ref,pos=1) a
    Read(actual,pos=1) b
    If (any(a/=b)) Call fail('different interleaved trace')
  End subroutine

  Subroutine setup()
    Type(Operator), allocatable :: kinetic(:,:), vertex(:,:)
    Integer :: f
    Call set_QMC_runtime_default_var()
    Call set_Ltau(1)
    Call Control_init(comm_world())
    Call Fields_init(1.d0)
    Call Hop_declare_settings()
    Call Propagate_slice_pick('host')
    Call Langevin_declare_settings()
    Call Forces_pick('host')
    Call Lowrank_declare_settings()
    Call Local_update_pick('standard')
    Call Householder_qr_declare_settings()
    Call Stab_pick('householder_qr','host')
    Call Tau_m_declare_settings()
    Call Tau_step_pick('host')
    Allocate(kinetic(1,nf), vertex(1,nf))
    Do f=1,nf
       Call Op_make(kinetic(1,f),2)
       kinetic(1,f)%P = [1,2]
       kinetic(1,f)%O(1,2) = exp(cmplx(0.d0,theta(f),dp))
       kinetic(1,f)%O(2,1) = conjg(kinetic(1,f)%O(1,2))
       kinetic(1,f)%g = cmplx(hop,0.d0,dp)
       Call Op_set(kinetic(1,f))
       Call Op_make(vertex(1,f),1)
       vertex(1,f)%type = 1
       vertex(1,f)%P(1) = 1
       vertex(1,f)%O(1,1) = (1.d0,0.d0)
       vertex(1,f)%g = g(f)
       vertex(1,f)%alpha = cmplx(alpha,0.d0,dp)
       Call Op_set(vertex(1,f))
    Enddo
    Call Set_model_for_testing(2,nf,1,L,0,.false.,.false.,kinetic,vertex)
    Call Setup_flavor_map()
    Call Hop_mod_init()
    Allocate(ham_base :: ham)
  End subroutine

  Logical function both_live()
    both_live = associated(w(1)%GR) .and. associated(w(2)%GR)
  End function

  Subroutine init_walker(i)
    Integer, intent(in) :: i
    w(i)%logical_id=i-1
    w(i)%parameter_group=0
    w(i)%report%logical_id=i-1
    w(i)%report%parameter_group=0
    Call w(i)%rng%fresh(211+i,0,i-1)
    Call w(i)%sigma%make(1,L)
    w(i)%sigma%local_type=1
    w(i)%sigma%local_protocol=1
    w(i)%sigma%f(1,:)=cmplx(field(:,i),0.d0,dp)
    Call Walker_layout(w(i),L,interval)
    If (w(i)%NSTM /= 3 .or. lbound(w(i)%Stab_nt,1) /= 0) Call fail('layout size')
    If (any(w(i)%Stab_nt /= cuts)) Call fail('short interval missing')
    Call Walker_alloc(w(i))
    Call Walker_init_GR(w(i))
    Call check_green(i,0)
    Call check_boundary(i,0,0)

  End subroutine

  Subroutine wrap_and_check(i,d,k)
    Integer, intent(in) :: i,d,k
    Type(field_view_t) :: lane(1)
    Type(update_plan_t) :: plan
    Complex(dp) :: phase(1)

    lane(1) = field_view_t(w(i)%sigma,w(i)%rng,w(i)%logical_id,updates=w(i)%updates,report=w(i)%report)
    Call Plan_make(plan, 1, 1, 0, .false., .false.)     ! no vertex is updated
    phase = w(i)%Phase
    Call Update_slice(lane, w(i)%GR, 1, k-d, d, phase, plan)
    w(i)%Phase = phase(1)
    If (any(w(i)%sigma%f(1,:)/=field(:,i))) Call fail('unexpected field change')
    If (both_live() .and. mode=='bad-G' .and. i==2 .and. k==2) w(i)%GR=w(1)%GR
    Call check_green(i,k)

  End subroutine

  ! After the stabilisation step of the group at cuts(b).
  Subroutine check_stab(i,d,k,b)
    Integer, intent(in) :: i,d,k,b
    If (both_live() .and. mode=='bad-stack' .and. d<0 .and. b==2) w(i)%udvst(3,1)%side='l'
    If (mode=='nan-phase' .and. i==2 .and. k==6) w(i)%Phase_array(1)=cmplx(0.d0,nan,dp)
    If (both_live() .and. mode=='bad-phase' .and. d>0 .and. b==3) w(i)%Phase=conjg(w(i)%Phase)
    Call check_green(i,k)
    Call check_boundary(i,d,b)
  End subroutine

  ! Integer exponent checks remain reliable under fast-math. Check each
  ! component before ABS, MAXVAL or another reduction can hide a NaN.
  Impure elemental logical function finite(value)
    Complex(dp), intent(in) :: value
    finite=Control_Is_Finite(real(value,dp)) .and. Control_Is_Finite(aimag(value))
  End function

  Real(dp) function difference(what,got,want)
    Character(*), intent(in) :: what
    Complex(dp), intent(in) :: got(:,:),want(:,:)
    Complex(dp) :: delta(size(got,1),size(got,2))
    If (.not.all(finite(got)) .or. .not.all(finite(want))) Call fail('nonfinite '//what)
    delta=got-want
    If (.not.all(finite(delta))) Call fail('nonfinite '//what)
    difference=maxval(abs(delta))
  End function

  Subroutine check_green(i,k)
    Integer, intent(in) :: i,k
    Integer :: f
    Complex(dp) :: ph(nf), z, delta(nf+1), expected(2,2)
    Do f=1,nf
       ! Pass named matrices to difference because nvfortran 24.9 reported empty bounds for a reference (T345-7).
       expected=green(i,f,k)
       Call score(1,'G',i,k,difference('G',w(i)%GR(:,:,f),expected))
       z = determinant(unit + product_B(i,f,0,L))
       If (.not.finite(z)) Call fail('nonfinite phase')
       ph(f) = z/abs(z) * exp(cmplx(0.d0,alpha*aimag(g(f))*sum(field(:,i)),dp))
    Enddo
    If (.not.all(finite(ph)) .or. .not.all(finite(w(i)%Phase_array)) .or. .not.finite(w(i)%Phase)) &
         & Call fail('nonfinite phase')
    delta(:nf)=w(i)%Phase_array-ph
    delta(nf+1)=w(i)%Phase-product(ph)
    If (.not.all(finite(delta))) Call fail('nonfinite phase')
    Call score(2,'phase',i,k,maxval(abs(delta)))
    Write(stream(i)) k, w(i)%GR, w(i)%Phase_array, w(i)%Phase
  End subroutine

  Subroutine check_boundary(i,d,b)
    Integer, intent(in) :: i,d,b
    Integer :: f,m
    Logical :: right
    Do f=1,nf
       Call check_udv(i,f,w(i)%udvl(f),cuts(b),.false.)
       Call check_udv(i,f,w(i)%udvr(f),cuts(b),.true.)
       Do m=1,3
          ! The right endpoint is not reset to left identity until nst=0.
          right = (d>0 .and. m<=b) .or. (d<0 .and. b>0 .and. (m<b .or. m==3))
          Call check_udv(i,f,w(i)%udvst(m,f),cuts(m),right)
       Enddo
    Enddo
  End subroutine

  Subroutine check_udv(i,f,x,k,right)
    Integer, intent(in) :: i,f,k
    Class(UDV_State), intent(in) :: x
    Logical, intent(in) :: right
    Complex(dp) :: actual(2,2), expected(2,2), ud(2,2), scale(2)
    Integer :: m
    If (index(merge('rR','lL',right),x%side)==0) Call fail('wrong stack side')
    If (.not.all(finite(x%U)) .or. .not.all(finite(x%V)) .or. .not.finite(x%det_U)) Call fail('nonfinite UDV')
    Do m=1,2
       Call x%getscale(scale(m),m)
       If (.not.finite(scale(m))) Call fail('nonfinite UDV')
       ud(:,m)=x%U(:,m)*scale(m)
    Enddo
    If (right) then
       actual=matmul(ud,x%V)
       expected=product_B(i,f,0,k)
    Else
       actual=matmul(ud,transpose(conjg(x%V)))
       expected=transpose(conjg(product_B(i,f,k,L)))
    Endif
    Call score(3,'UDV',i,k,difference('UDV',actual,expected))
    Write(stream(i)) x%side, x%U, scale, x%V, x%det_ok, x%det_U
  End subroutine

  Subroutine tau_slice(i,k,check_alias)
    Logical, intent(in) :: check_alias
    Integer, intent(in) :: i,k
    Integer :: b,f,q
    Type(tau_check_t) :: chk(4,nf,1)

    Associate(v=>view(i))
       If (k==0) then
          Call Tau_bind(v, w(i))
          spec = Tau_spec(.false., 0, w(i)%Stab_nt, L, 0, .false.)
          Call Tau_step_begin(v, spec)
          If (mode=='early-reuse') then
             Call Tau_step_begin(v, spec)
             Call fail('NOT STOPPED')
          Else if (mode=='teardown') then
             Call Walker_dealloc(w(i))
             Call fail('NOT STOPPED')
          Endif
          If (check_alias) then
             If (associated(v%GT0,view(1)%GT0)) Call fail('aliased live tau buffers')
             If (associated(v%G0T,view(1)%G0T) .or. associated(v%G00,view(1)%G00) .or. associated(v%GTT,view(1)%GTT)) &
                & Call fail('aliased live tau buffers')
          Endif
       Else
          Call Tau_step_slice(v,k,.true.,.true.)
       Endif
       If (both_live() .and. mode=='bad-tau' .and. k==6) v%G0T=-v%G0T
       ! A common error in both schedules defeats the byte comparison.
       If (mode=='nan-tau' .and. i==2 .and. k==6) v%G0T(1,1,1,1)=cmplx(nan,0.d0,dp)
       Call check_tau(i,k)
       Do b=1,3
          If (cuts(b)/=k) Cycle
          Call Tau_step_stab(v, spec, w(i)%Stab_nt, b, chk)
          If (mode=='nan-residual' .and. i==2 .and. k==6) chk(1,1,1)%xmean=nan
          Do f=1,nf
             Do q=1,4
                If (.not.Control_Is_Finite(chk(q,f,1)%xmax) .or. .not.Control_Is_Finite(chk(q,f,1)%xmean)) &
                     & Call fail('nonfinite tau residual')
             Enddo
          Enddo
          If (maxval(chk%xmax)>tol) Call fail('large tau residual')
          Call check_tau(i,k)
       Enddo
       If (k==L) then
          Call Tau_step_end(v, spec)
          Nullify(v%GT0,v%G0T,v%G00,v%GTT)
          If (mode=='stale') then
             Call Tau_step_slice(v,1,.true.,.true.)
             Call fail('NOT STOPPED')
          Endif
       Endif
    End associate

  End subroutine

  Subroutine check_tau(i,k)
    Integer, intent(in) :: i,k
    Integer :: f
    Complex(dp) :: g0(2,2), p(2,2), expected(2,2)
    Do f=1,nf
       g0=green(i,f,0)
       p=product_B(i,f,0,k)
       Associate(v=>view(i))
          expected=matmul(p,g0)
          Call score(4,'GT0',i,k,difference('GT0',v%GT0(:,:,f,1),expected))
          expected=matmul(g0-unit,inverse(p))
          Call score(4,'G0T',i,k,difference('G0T',v%G0T(:,:,f,1),expected))
          Call score(4,'G00',i,k,difference('G00',v%G00(:,:,f,1),g0))
          expected=green(i,f,k)
          Call score(4,'GTT',i,k,difference('GTT',v%GTT(:,:,f,1),expected))
          Write(stream(i)) k, v%GT0(:,:,f,1), v%G0T(:,:,f,1), v%G00(:,:,f,1), v%GTT(:,:,f,1)
       End associate
    Enddo
  End subroutine

  Subroutine score(which,what,i,k,delta)
    Integer, intent(in) :: which,i,k
    Character(*), intent(in) :: what
    Real(dp), intent(in) :: delta
    If (.not. Control_Is_Finite(delta) .or. delta>tol) then
       Write(error_unit,*) 'oracle mismatch ',what,' walker ',i,' slice ',k,' error ',delta
       Call fail(what)
    Endif
    counts(which)=counts(which)+1
    worst(which)=max(worst(which),delta)
  End subroutine

  ! Oracle: B(t) = diag(exp(g_f s_it),1) * exp(h K_f). K is Hermitian, K**2=I.
  Pure Function product_B(i,f,start,finish) result(p)
    Integer, intent(in) :: i,f,start,finish
    Complex(dp) :: p(2,2),a(2,2)
    Integer :: k
    p=unit
    Do k=start+1,finish
       a=cosh(hop)*unit
       a(1,2)=sinh(hop)*cmplx(cos(theta(f)),sin(theta(f)),dp)
       a(2,1)=conjg(a(1,2))
       a(1,:)=a(1,:)*exp(g(f)*field(k,i))
       p=matmul(a,p)
    Enddo
  End function

  Pure Function green(i,f,k) result(z)
    Integer, intent(in) :: i,f,k
    Complex(dp) :: z(2,2)
    z=inverse(unit+matmul(product_B(i,f,0,k),product_B(i,f,k,L)))
  End function

  Pure Complex(dp) Function determinant(a)
    Complex(dp), intent(in) :: a(2,2)
    determinant=a(1,1)*a(2,2)-a(1,2)*a(2,1)
  End function

  Pure Function inverse(a) result(z)
    Complex(dp), intent(in) :: a(2,2)
    Complex(dp) :: z(2,2)
    z=reshape([a(2,2),-a(2,1),-a(1,2),a(1,1)], [2,2])/determinant(a)
  End function
End program
