! 74-tau-dense (ticket #100, spec #82): the time-displaced walk Tau_run (host variant of the slot time_displaced, PROPR / PROPRM1,
! WRAPUR + CGR2_2 at the stabilisation points, the slot measure) against independent references.
!
! The model's ObserT is replaced by a fixture that records GT0, G0T, G00, GTT of every displacement nt = 0..Ltrot. The initial
! state is the code's own (Walker_init_GR), as in a run; G00 is checked too, so a wrong start is seen.
! Conventions (tau = nt dtau, beta = Ltrot dtau, B(t2, t1) = B(t2) ... B(t1 + 1), G = G(0)):
!   GT0(tau) = <c(tau) c^+(0)>  = B(tau, 0) G
!   G0T(tau) = -<c^+(tau) c(0)> = -(1 - G) B(tau, 0)^-1
!   GTT(tau) = [1 + B(tau, 0) B(beta, tau)]^-1,   G00 = G
!
! Case free (U = 0, no vertex): ring of 6 sites, N_FL = 2, flux 0.3 per bond (flavour 2 the opposite flux), mu = 0.4, Ltrot = 16,
! dtau = 0.25, Nwrap = 5 (stabilisation points 5, 10, 15, 16). Closed form with the plane waves of the ring (no matrix exponential):
!   eps_k = -2 t cos(k + theta) - mu,  k = 2 pi m / 6,   X_ij = (1/6) sum_k exp(i k (i - j)) x(eps_k)
!   GT0: x = exp(-tau eps) / (1 + exp(-beta eps)),  G0T: x = -exp(tau eps) / (1 + exp(beta eps)),  G00 = GTT: x = 1 / (1 + exp(-beta eps))
! Cases plain / checkerboard (fixed Ising-like fields): the ring of 4 sites and six non-commuting complex vertices (type 2) of
! 71-wrap-dense, Ltrot = 8, dtau = 0.2, Nwrap = 3 (points 3, 6, 8); one dense Op_T or a checkerboard of four bond Op_T. Dense
! reference with an own matrix exponential and Gauss-Jordan inverse: B(t) = V_6(t) ... V_1(t) B_T, B_T = exp(-dtau T) or
! exp(-dtau T_1) ... exp(-dtau T_4), V_n(t) = exp(g_n phi(f_nt) O_n).
! Check: max over nt of max |X_code - X_ref| / max |X_ref| (both flavours), one check per matrix.
! usage: 74-tau-dense free|plain|checkerboard [control]. Controls plant a defect on the reference side; the program then succeeds
! only if every check that depends on it fails by more than 1e3 x its tolerance:
!   free:tsign   exp(+tau eps) in GT0 and exp(-tau eps) in G0T (wrong direction of propagation; GT0 and G0T only)
!   free:flux    the flux of the other flavour (all four)
!   plain:vsign, checkerboard:vsign   wrong sign of the vertex exponent (all four)
!   plain:vorder                      vertices multiplied in the reverse order (all four)
!   checkerboard:torder               checkerboard bonds in the reverse order (all four)
Module tau_dense_fixture
  Use field_state_mod, only: field_view_t
  Use Hamiltonian_main, only: ham_base, Ndim, N_FL
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Complex (dp), allocatable :: rec(:, :, :, :, :)       ! (Ndim, Ndim, N_FL, 4 = GT0 G0T G00 GTT, 0:Ltrot)
  Logical, allocatable :: seen(:)
  Type, extends(ham_base) :: fixture_ham
   contains
     procedure, nopass :: ObserT => log_tau
  end type fixture_ham
contains
  Subroutine log_tau(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    Integer, intent(in) :: NT
    Complex (dp), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), PHASE
    Real (dp), intent(in) :: Mc_step_weight
    If (seen(NT)) error stop 'ObserT called twice for one nt'
    seen(NT) = .true.
    rec(:, :, :, 1, NT) = GT0; rec(:, :, :, 2, NT) = G0T; rec(:, :, :, 3, NT) = G00; rec(:, :, :, 4, NT) = GTT
  End Subroutine log_tau
End Module tau_dense_fixture

Program Tau_dense
  Use field_state_mod, only: field_view_t
  Use tau_dense_fixture
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, ham, Ltrot
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use accelerate_mod, only: Propagate_slice_pick, Measure_pick
  Use measure_mod, only: Measure_declare_settings
  Use time_displaced_mod, only: Tau_step_pick
  Use Tau_m_mod, only: tau_pass_t, Tau_bind, Tau_run, Tau_m_declare_settings
  Use Langevin_HMC_mod, only: Langevin_declare_settings
  Use slot_forces_mod, only: Forces_pick
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_Ltau
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_GR
  Use iso_fortran_env, only: error_unit
  Implicit none

  Real (dp), parameter :: pi = acos(-1.d0)
  Real (dp), parameter :: TOL = 1.d-11
  Character (len=4), parameter :: NAMES(4) = ['GT0 ', 'G0T ', 'G00 ', 'GTT ']
  ! free case
  Integer, parameter :: NSF = 6, LF = 16, NWF = 5
  Real (dp), parameter :: DTF = 0.25d0, THF = 0.3d0, MUF = 0.4d0
  ! field cases (the model of 71-wrap-dense)
  Integer, parameter :: NS = 4, NOP = 6, LV = 8, NWV = 3, NB = 4
  Real (dp), parameter :: DTV = 0.2d0, MUV = 0.3d0
  Integer, parameter :: bond(2, NB) = Reshape([1, 2, 2, 3, 3, 4, 4, 1], [2, NB])

  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_Vin
  Type (qmc_walker_t), target :: walker
  Type (tau_pass_t) :: pass(1)
  Complex (dp), allocatable :: ref(:, :, :, :, :), Tb(:, :, :, :), Ov(:, :, :), BT(:, :, :)
  Real (dp) :: gv(NOP, 2), thop(NB)
  Integer :: f(NOP, LV), i, j, k, n, nf, t, nfl, ns_, nchecks, nfail, nwrap
  Character (len=16) :: arg, control
  Logical :: cb, free

  nfail = 0; nchecks = 0
  Call get_command_argument(1, arg)
  Call get_command_argument(2, control)
  If (trim(arg) /= 'free' .and. trim(arg) /= 'plain' .and. trim(arg) /= 'checkerboard') then
     Write(error_unit, *) 'usage: 74-tau-dense free|plain|checkerboard [control]'
     error stop 2
  endif
  free = trim(arg) == 'free'
  cb = trim(arg) == 'checkerboard'
  If (len_trim(control) > 0) then
     If (free .and. control /= 'tsign' .and. control /= 'flux') error stop 2
     If (.not. free .and. control /= 'vsign' .and. control /= 'vorder' .and. control /= 'torder') error stop 2
     If (control == 'torder' .and. .not. cb) error stop 2
  endif
  nfl = 2

  Call set_QMC_runtime_default_var()
  Call set_Ltau(1)                    ! Walker_alloc allocates the work arrays of TAU_M
  Call Fields_init(1.d0)              ! first: Op_set tabulates exp(g phi) with the phi values of Fields_init
  Call Hop_declare_settings()
  Call Propagate_slice_pick('host')
  Call Measure_declare_settings()
  Call Measure_pick('host')
  Call Tau_m_declare_settings()
  Call Tau_step_pick('host')
  Call Langevin_declare_settings()    ! the host variant that builds the stack (Walker_init_GR)
  Call Forces_pick('host')

  If (free) then
     ns_ = NSF; nwrap = NWF
     Call build_free_model()
  else
     ns_ = NS; nwrap = NWV
     Call build_field_model()
  endif
  Call Setup_flavor_map()
  Call Hop_mod_init
  Allocate(fixture_ham :: ham)
  Allocate(rec(ns_, ns_, nfl, 4, 0:Ltrot), ref(ns_, ns_, nfl, 4, 0:Ltrot), seen(0:Ltrot))
  seen = .false.

  Call Walker_layout(walker, Ltrot, nwrap)
  Call Walker_alloc(walker)
  Call walker%rng%fresh(1, 0, 0)      ! the view of Tau_bind wants a stream and report owner; the walk draws nothing
  walker%report%parameter_group = 0; walker%report%logical_id = 0
  Call Walker_init_GR(walker)
  Call Tau_bind(pass(1), walker)
  Call Tau_run(pass, walker%Stab_nt, 0, 1, Ltrot)
  If (.not. all(seen)) then
     Write(error_unit, *) 'ObserT not called for every nt = 0..Ltrot'
     error stop 1
  endif

  If (free) then
     Call free_reference()
  else
     Call dense_reference()
  endif
  Do k = 1, 4
     Call report(k)
  Enddo

  Call Walker_dealloc(walker)
  If (allocated(walker%sigma%f)) Call walker%sigma%clear()
  Call Clear_Ham_state()
  If (len_trim(control) == 0) then
     If (nfail > 0) then
        Write(error_unit, *) '74-tau-dense ', trim(arg), ': ', nfail, ' of ', nchecks, ' check(s) failed'
        error stop 1
     endif
     Write(*, *) 'PASS: 74-tau-dense ', trim(arg)
  else
     If (nfail == nchecks .and. nchecks > 0) then
        Write(*, *) 'PASS: 74-tau-dense ', trim(arg), ' control ', trim(control), ' detected by all ', nchecks, ' checks'
     else
        Write(error_unit, *) 'control ', trim(control), ': detected by only ', nfail, ' of ', nchecks, ' checks'
        error stop 1
     endif
  endif

Contains

  !> Ring of NSF sites, one dense Op_T per flavour, no vertex (U = 0).
  Subroutine build_free_model()
    Complex (dp) :: T(NSF, NSF)
    Allocate(Op_T(1, nfl), Op_Vin(0, nfl))
    Do nf = 1, nfl
       T = (0.d0, 0.d0)
       Do i = 1, NSF
          j = Mod(i, NSF) + 1
          T(i, j) = -exp(cmplx(0.d0, theta(nf), dp))
          T(j, i) = conjg(T(i, j))
          T(i, i) = cmplx(-MUF, 0.d0, dp)
       Enddo
       Call Op_make(Op_T(1, nf), NSF)
       Op_T(1, nf)%P = [(i, i = 1, NSF)]
       Op_T(1, nf)%O = T
       Op_T(1, nf)%g = cmplx(-DTF, 0.d0, dp)
       Call Op_set(Op_T(1, nf))
    Enddo
    Call Set_model_for_testing(NSF, nfl, 1, LF, 0, .false., .false., Op_T, Op_Vin)
    Call walker%sigma%make(0, LF)
  end Subroutine build_free_model

  Real (dp) Function theta(nf_)
    Integer, intent(in) :: nf_
    theta = THF * (3 - 2*nf_)
  end Function theta

  !> The closed form of the header (control flux: the flux of the other flavour; tsign: the wrong direction).
  Subroutine free_reference()
    Real (dp) :: kk, eps, tau, beta, s, x(4)
    Integer :: m, nt
    beta = LF * DTF
    s = Merge(-1.d0, 1.d0, control == 'tsign')
    ref = (0.d0, 0.d0)
    Do nf = 1, nfl
       Do nt = 0, LF
          tau = nt * DTF
          Do m = 0, NSF - 1
             kk = 2.d0 * pi * m / NSF
             eps = -2.d0 * cos(kk + Merge(theta(3 - nf), theta(nf), control == 'flux')) - MUF
             x(1) = exp(-s * tau * eps) / (1.d0 + exp(-beta * eps))
             x(2) = -exp(s * tau * eps) / (1.d0 + exp(beta * eps))
             x(3) = 1.d0 / (1.d0 + exp(-beta * eps))
             x(4) = x(3)
             Do i = 1, NSF
                Do j = 1, NSF
                   ref(i, j, nf, :, nt) = ref(i, j, nf, :, nt) + exp(cmplx(0.d0, kk * (i - j), dp)) * x / NSF
                Enddo
             Enddo
          Enddo
       Enddo
    Enddo
  end Subroutine free_reference

  !> The model of 71-wrap-dense with fixed fields.
  Subroutine build_field_model()
    Allocate(Tb(NS, NS, NB, nfl), Ov(NS, NS, NOP), BT(NS, NS, nfl))
    thop = [1.d0, 0.8d0, 1.2d0, 0.9d0]
    Tb = (0.d0, 0.d0)
    Do nf = 1, nfl
       Do k = 1, NB
          i = bond(1, k); j = bond(2, k)
          Tb(i, j, k, nf) = -thop(k) * Merge(exp(cmplx(0.d0, 0.3d0 * (3 - 2*nf), dp)), (1.d0, 0.d0), k == 1)
          Tb(j, i, k, nf) = conjg(Tb(i, j, k, nf))
          Tb(i, i, k, nf) = cmplx(-MUV / 2.d0, 0.d0, dp)
          Tb(j, j, k, nf) = cmplx(-MUV / 2.d0, 0.d0, dp)
       Enddo
    Enddo
    Ov = (0.d0, 0.d0)
    Do n = 1, NB
       i = bond(1, n); j = bond(2, n)
       Ov(i, i, n) = (0.3d0, 0.d0); Ov(j, j, n) = (-0.2d0, 0.d0)
       Ov(i, j, n) = (1.d0, -0.4d0); Ov(j, i, n) = (1.d0, 0.4d0)
    Enddo
    Ov(1, 1, 5) = (1.d0, 0.d0)
    Ov(3, 3, 6) = (1.d0, 0.d0)
    gv(:, 1) = [0.20d0, 0.12d0, 0.18d0, 0.15d0, 0.25d0, 0.22d0]
    gv(:, 2) = [-0.12d0, 0.15d0, -0.10d0, 0.18d0, 0.15d0, -0.20d0]
    If (cb) then
       Allocate(Op_T(NB, nfl))
       Do nf = 1, nfl
          Do k = 1, NB
             Call Op_make(Op_T(k, nf), 2)
             Op_T(k, nf)%P = bond(:, k)
             Op_T(k, nf)%O = Tb(bond(:, k), bond(:, k), k, nf)
             Op_T(k, nf)%g = cmplx(-DTV, 0.d0, dp)
             Call Op_set(Op_T(k, nf))
          Enddo
       Enddo
    else
       Allocate(Op_T(1, nfl))
       Do nf = 1, nfl
          Call Op_make(Op_T(1, nf), NS)
          Op_T(1, nf)%P = [(i, i = 1, NS)]
          Op_T(1, nf)%O = sum(Tb(:, :, :, nf), dim=3)
          Op_T(1, nf)%g = cmplx(-DTV, 0.d0, dp)
          Call Op_set(Op_T(1, nf))
       Enddo
    endif
    Allocate(Op_Vin(NOP, nfl))
    Do nf = 1, nfl
       Do n = 1, NOP
          If (n <= NB) then
             Call Op_make(Op_Vin(n, nf), 2)
             Op_Vin(n, nf)%P = bond(:, n)
             Op_Vin(n, nf)%O = Ov(bond(:, n), bond(:, n), n)
          else
             Call Op_make(Op_Vin(n, nf), 1)
             Op_Vin(n, nf)%P = Merge(1, 3, n == 5)
             Op_Vin(n, nf)%O = (1.d0, 0.d0)
          endif
          Op_Vin(n, nf)%g = cmplx(gv(n, nf), 0.d0, dp)
          Op_Vin(n, nf)%type = 2
          Call Op_set(Op_Vin(n, nf))
       Enddo
    Enddo
    Call Set_model_for_testing(NS, nfl, 1, LV, 0, .false., .false., Op_T, Op_Vin)
    Call walker%sigma%make(NOP, LV)
    Do n = 1, NOP
       walker%sigma%local_type(n) = 2
       walker%sigma%local_protocol(n) = 1
       Do t = 1, LV
          Select Case (Mod(3*n + 5*t, 4))
          Case (0); f(n, t) = -2
          Case (1); f(n, t) = -1
          Case (2); f(n, t) = 1
          Case default; f(n, t) = 2
          End Select
          walker%sigma%f(n, t) = cmplx(real(f(n, t), dp), 0.d0, dp)
       Enddo
    Enddo
  end Subroutine build_field_model

  !> Dense reference of the field cases (header).
  Subroutine dense_reference()
    Complex (dp) :: G0(NS, NS), Bt0(NS, NS), Bbt(NS, NS), Id(NS, NS)
    Integer :: nt
    Id = ident()
    Do nf = 1, nfl
       BT(:, :, nf) = Id
       If (cb) then
          If (control == 'torder') then
             Do k = NB, 1, -1
                BT(:, :, nf) = matmul(BT(:, :, nf), expm(Tb(:, :, k, nf), -DTV))
             Enddo
          else
             Do k = 1, NB
                BT(:, :, nf) = matmul(BT(:, :, nf), expm(Tb(:, :, k, nf), -DTV))
             Enddo
          endif
       else
          BT(:, :, nf) = expm(sum(Tb(:, :, :, nf), dim=3), -DTV)
       endif
       G0 = inv(Id + Bprod(0, LV, nf))
       Do nt = 0, LV
          Bt0 = Bprod(0, nt, nf)
          Bbt = Bprod(nt, LV, nf)
          ref(:, :, nf, 1, nt) = matmul(Bt0, G0)
          ref(:, :, nf, 2, nt) = -matmul(Id - G0, inv(Bt0))
          ref(:, :, nf, 3, nt) = G0
          ref(:, :, nf, 4, nt) = inv(Id + matmul(Bt0, Bbt))
       Enddo
    Enddo
  end Subroutine dense_reference

  !> One check per matrix: the largest relative deviation over nt. A control counts only the checks that depend on it.
  Subroutine report(kind_)
    Integer, intent(in) :: kind_
    Real (dp) :: dev, d
    Integer :: nt, ntmax
    dev = -1.d0; ntmax = -1
    Do nt = 0, Ltrot
       d = maxval(abs(rec(:, :, :, kind_, nt) - ref(:, :, :, kind_, nt))) / maxval(abs(ref(:, :, :, kind_, nt)))
       If (.not. (d <= dev)) then
          dev = d; ntmax = nt
       endif
    Enddo
    Write(*, '(A,A,A,ES10.2,A,I0,A,ES8.1)') ' ', trim(arg), ' '//NAMES(kind_)//' max over nt', dev, ' (nt = ', ntmax, &
         & ')  tol ', TOL
    If (len_trim(control) == 0) then
       nchecks = nchecks + 1
       If (.not. (dev <= TOL)) nfail = nfail + 1
    elseif (control /= 'tsign' .or. kind_ <= 2) then
       nchecks = nchecks + 1
       If (dev > 1.d3 * TOL) nfail = nfail + 1
    endif
  end Subroutine report

  Function ident() Result(R)
    Complex (dp) :: R(NS, NS)
    Integer :: a
    R = (0.d0, 0.d0)
    Do a = 1, NS
       R(a, a) = (1.d0, 0.d0)
    Enddo
  end Function ident

  Real (dp) Function phi2(x)
    Integer, intent(in) :: x
    phi2 = Sign(Sqrt(2.d0 * (3.d0 + Merge(-1.d0, 1.d0, Abs(x) == 1) * Sqrt(6.d0))), real(x, dp))
  end Function phi2

  !> exp(x A): Taylor series with scaling and squaring.
  Function expm(A, x) Result(R)
    Complex (dp), intent(in) :: A(NS, NS)
    Real (dp), intent(in) :: x
    Complex (dp) :: R(NS, NS), Ms(NS, NS), P(NS, NS)
    Integer :: kk, sq, mm
    Real (dp) :: nrm
    nrm = maxval(sum(abs(A), dim=2)) * Abs(x)
    sq = 0
    Do While (nrm / 2.d0**sq > 0.1d0)
       sq = sq + 1
    Enddo
    Ms = A * x / 2.d0**sq
    R = ident(); P = ident()
    Do mm = 1, 30
       P = matmul(P, Ms) / real(mm, dp)
       R = R + P
    Enddo
    Do kk = 1, sq
       R = matmul(R, R)
    Enddo
  end Function expm

  !> Gauss-Jordan inverse with partial pivoting.
  Function inv(A) Result(Ainv)
    Complex (dp), intent(in) :: A(NS, NS)
    Complex (dp) :: Ainv(NS, NS), W(NS, 2*NS), tmp(2*NS)
    Integer :: c, r, p
    W(:, 1:NS) = A
    W(:, NS + 1:) = ident()
    Do c = 1, NS
       p = c
       Do r = c + 1, NS
          If (abs(W(r, c)) > abs(W(p, c))) p = r
       Enddo
       tmp = W(c, :); W(c, :) = W(p, :); W(p, :) = tmp
       W(c, :) = W(c, :) / W(c, c)
       Do r = 1, NS
          If (r /= c) W(r, :) = W(r, :) - W(r, c) * W(c, :)
       Enddo
    Enddo
    Ainv = W(:, NS + 1:)
  end Function inv

  !> V_n(t) of flavour nf_ = exp(g_n phi(f_nt) O_n) (control vsign: the opposite sign)
  Function Vmat(nn, tt, nf_) Result(V)
    Integer, intent(in) :: nn, tt, nf_
    Complex (dp) :: V(NS, NS)
    V = expm(Ov(:, :, nn), Merge(-1.d0, 1.d0, control == 'vsign') * gv(nn, nf_) * phi2(f(nn, tt)))
  end Function Vmat

  !> B(t2, t1) = B(t2) ... B(t1 + 1), B(t) = V_6(t) ... V_1(t) B_T (control vorder: V_1(t) ... V_6(t) B_T)
  Function Bprod(t1, t2, nf_) Result(B)
    Integer, intent(in) :: t1, t2, nf_
    Complex (dp) :: B(NS, NS), V(NS, NS)
    Integer :: tt, nn
    B = ident()
    Do tt = t1 + 1, t2
       V = ident()
       Do nn = 1, NOP
          If (control == 'vorder') then
             V = matmul(V, Vmat(nn, tt, nf_))
          else
             V = matmul(Vmat(nn, tt, nf_), V)
          endif
       Enddo
       B = matmul(V, matmul(BT(:, :, nf_), B))
    Enddo
  end Function Bprod

End Program Tau_dense
