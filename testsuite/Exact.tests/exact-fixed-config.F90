! Case 2 of T15: one fixed HS configuration against a dense computation that does not use the stabilised code.
!
! Model: ring of 4 sites, SU(2) Hubbard (N_FL = 1, N_SUN = 2, HS type 2 with the imaginary coupling g = sqrt(-dtau U / N_SUN), alpha = -1/2, so the
! determinant phase is non-trivial), t = 1, mu = 0.3, U = 4, dtau = 0.25, Ltrot = 6, stabilisation intervals of 2 slices, fixed fields f(n,t).
! Dense reference (own Gauss-Jordan and Taylor expm, no LAPACK, no ALF routine):
!   B(t) = diag(exp(g phi(f_nt))) exp(-dtau T),  G(tau) = (1 + B(tau)...B(1) B(L)...B(tau+1))^-1,
!   W = [ prod_{n,t} exp(g alpha phi(f_nt)) det(1 + B(L)...B(1)) ]^N_SUN prod_{n,t} gamma(f_nt),
!   phi(+-1) = +-sqrt(2(3 - sqrt 6)), phi(+-2) = +-sqrt(2(3 + sqrt 6)), gamma(+-1) = 1 + sqrt6/3, gamma(+-2) = 1 - sqrt6/3.
! Checks (tolerances: G 1e-11, phase 1e-11, ratio 1e-10):
!   (a) G(0) from the UDV chain (WRAPUR with a decomposition every 2 slices, CGR) against the dense G(0);
!   (b) the phase of W: code (CGR phase, Op_phase, ** N_SUN) against W / |W|;
!   (c) G(tau = 4) from the right chain (WRAPUR) and the left chain (WRAPUL) against the dense G(4);
!   (d) Upgrade2 (intermediate mode) of vertex 2 at slice 4: the ratio W(C')/W(C) and the updated G against the dense ones for the flipped field.
! usage: exact-fixed-config [control]   control = field | ratio: the dense side is perturbed (one field changed / a wrong new field); the program then
! succeeds only if the checks FAIL by more than 1e3 x the tolerance (negative control).
Program Exact_fixed_config
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Ndim, N_FL, N_SUN, Op_V, Ltrot
  Use Operator_mod, only: Operator, Op_make, Op_set, Op_phase
  Use Fields_mod, only: Fields_init
  Use Predefined_Int, only: Predefined_Int_U_SUN
  Use Hop_mod, only: Hop_mod_init
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Local_update_pick
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type(Fields), target :: trial
  Type(local_update_t), target :: work_local

  Integer, parameter :: dp = Kind(0.d0), NS = 4, L = 6
  Real (Kind=dp), parameter :: dtau = 0.25d0, U = 4.d0, mu = 0.3d0, tt = 1.d0
  Type (qmc_walker_t), target :: walker
  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_Vin
  Integer :: f(NS, L), n, t, i, j, control, nfail, fnew, n_up, t_up
  Complex (Kind=dp) :: Tm(NS, NS), E(NS, NS), Z, Phase, Prev, Wd, Wd2, Sd, Hs
  Complex (Kind=dp) :: Gd(NS, NS), Gd2(NS, NS), Gc(NS, NS, 1)
  Real (Kind=dp) :: gma, dev
  Character (len=16) :: arg
  Logical :: toggle
  Character (len=64) :: mode
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  nfail = 0; control = 0
  Call get_command_argument(1, arg)
  If (trim(arg) == 'field') control = 1
  If (trim(arg) == 'ratio') control = 2

  ! hopping matrix T of the ring (diagonal -mu, bonds -t) and the model of the code: one Op_T with N = Ndim, Op_V from the predefined SU(N) vertex
  Tm = (0.d0, 0.d0)
  Do i = 1, NS
     Tm(i, i) = cmplx(-mu, 0.d0, dp)
     j = Mod(i, NS) + 1
     Tm(i, j) = cmplx(-tt, 0.d0, dp); Tm(j, i) = cmplx(-tt, 0.d0, dp)
  Enddo
  Call Fields_init(1.d0)            ! first: Op_set tabulates exp(g phi) with the phi values of Fields_init
  Call Lowrank_declare_settings()   ! the variants of the slot local_update (no Setup_accel here); Upgrade2 runs standard
  Call Local_update_pick('standard')
  Allocate(Op_T(1, 1), Op_Vin(NS, 1))
  Call Op_make(Op_T(1, 1), NS)
  Do i = 1, NS
     Op_T(1, 1)%P(i) = i
  Enddo
  Op_T(1, 1)%O = Tm
  Op_T(1, 1)%g = cmplx(-dtau, 0.d0, dp)
  Op_T(1, 1)%alpha = (0.d0, 0.d0)
  Call Op_set(Op_T(1, 1))
  Do i = 1, NS
     Call Predefined_Int_U_SUN(Op_Vin(i, 1), i, 2, dtau, U)
  Enddo
  Call Set_model_for_testing(NS, 1, 2, L, 0, .false., .false., Op_T, Op_Vin)
  Call Setup_flavor_map()
  Call Hop_mod_init
  Call trial%make(NS, L)
  Do n = 1, NS
     trial%local_type(n) = Op_V(n, 1)%type
     trial%local_protocol(n) = Op_V(n, 1)%flip_protocol
  Enddo
  ! fixed fields: values -2, -1, 1, 2 in a pattern that has all of them on every slice and site
  Do n = 1, NS
     Do t = 1, L
        f(n, t) = Merge(-2, 0, Mod(3*n + 5*t, 4) == 0) + Merge(-1, 0, Mod(3*n + 5*t, 4) == 1) + Merge(1, 0, Mod(3*n + 5*t, 4) == 2) &
             &    + Merge(2, 0, Mod(3*n + 5*t, 4) == 3)
        trial%f(n, t) = cmplx(real(f(n, t), dp), 0.d0, dp)
     Enddo
  Enddo
  If (control == 1) f(1, 3) = -f(1, 3)          ! the dense side is told another configuration

  E = expm(Tm, -dtau)

  ! ---- code: right chain to slice 6 in steps of 2, G(0), phase
  Call Walker_layout(walker, L, 2)
  Call Walker_alloc(walker)
  Call walker%udvr(1)%reset('r')
  Do t = 2, L, 2
     Call WRAPUR(trial, t - 2, t, walker%udvr)
  Enddo
  Call walker%udvl(1)%reset('l')
  Gc = (0.d0, 0.d0)
  Call CGR(Z, 1, Gc(:, :, 1), walker%udvr(1), walker%udvl(1), walker%cgr)
  Call Op_phase(Z, Op_V, trial, 1)
  Phase = Z**N_SUN

  ! ---- dense: G(0) and W
  Call dense_G(f, 0, Gd)
  Call dense_W(f, Wd)
  dev = maxdiff(Gc(:, :, 1), Gd)
  Call report('(a) G(0) chain vs dense', dev, 1.d-11)
  dev = abs(Phase - Wd / abs(Wd))
  Call report('(b) phase of W', dev, 1.d-11)

  ! ---- G(4): right chain to 4, left chain from 6 down to 4
  Call walker%udvr(1)%reset('r')
  Call WRAPUR(trial, 0, 2, walker%udvr); Call WRAPUR(trial, 2, 4, walker%udvr)
  Call walker%udvl(1)%reset('l')
  Call WRAPUL(trial, 6, 4, walker%udvl)
  Call CGR(Z, 1, Gc(:, :, 1), walker%udvr(1), walker%udvl(1), walker%cgr)
  Call dense_G(f, 4, Gd2)
  dev = maxdiff(Gc(:, :, 1), Gd2)
  Call report('(c) G(4) from right and left chains vs dense', dev, 1.d-11)

  ! ---- local update of vertex 2 at slice 4: field -> fnew
  n_up = 2; t_up = 4
  fnew = -f(n_up, t_up)
  If (Abs(fnew) == 1) fnew = fnew * 2 / Abs(fnew) * Merge(1, -1, f(n_up, t_up) < 0)      ! +-1 -> +-2 and -+2 -> +-1: another phi, another gamma
  If (Abs(f(n_up, t_up)) == 2) fnew = -f(n_up, t_up) / 2
  Hs = cmplx(real(fnew, dp), 0.d0, dp)
  Prev = (1.d0, 0.d0); Phase = (1.d0, 0.d0); toggle = .false.; mode = 'Intermediate'
  ! Intermediate mode takes one uniform even though its weight always accepts.
  Call walker%rng%fresh(73,0,0)
  call Upgrade_one([field_view_t(trial,walker%rng,0,updates=work_local,report=walker%report)], Gc, n_up, t_up, Phase, Hs, Prev, 1.d0, 1.d0, toggle, mode)
  If (.not.toggle .or. walker%rng%position()/=1) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  f(n_up, t_up) = fnew
  If (control == 2) f(n_up, t_up) = -fnew         ! wrong new field on the dense side
  Call dense_W(f, Wd2)
  Call dense_G(f, 4, Gd2)
  dev = abs(Prev - Wd2 / Wd) / abs(Wd2 / Wd)
  Call report('(d) ratio W(C'')/W(C) of Upgrade2 vs dense', dev, 1.d-10)
  dev = maxdiff(Gc(:, :, 1), Gd2)
  Call report('(d) G after Upgrade2 vs dense G(4) of the new configuration', dev, 1.d-11)

  Call Walker_dealloc(walker)
  Call trial%clear()
  Call Clear_Ham_state()
  If (control == 0) then
     If (nfail > 0) then
        Write(error_unit, *) 'exact-fixed-config: ', nfail, ' check(s) failed'
        error stop 1
     endif
     Write(*, *) 'exact-fixed-config passed'
  else
     ! negative control: every perturbed check must have failed clearly (counted in report)
     If (nfail >= 2) then
        Write(*, *) 'control ', trim(arg), ': detected (', nfail, ' checks failed)'
     else
        Write(error_unit, *) 'control ', trim(arg), ': NOT detected'
        error stop 1
     endif
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains
  include "../upgrade_one.inc"


  Subroutine report(label, dev, tol)
    Character (len=*), intent(in) :: label
    Real (Kind=dp), intent(in) :: dev, tol
    Write(*, '(A,A,ES10.2,A,ES8.1)') ' ', label, dev, '  tol ', tol
    If (control == 0) then
       If (dev > tol) nfail = nfail + 1
    else
       If (dev > 1.d3 * tol) nfail = nfail + 1
    endif
  end Subroutine report

  Real (Kind=dp) Function maxdiff(A, B)
    Complex (Kind=dp), intent(in) :: A(:, :), B(:, :)
    maxdiff = maxval(abs(A - B))
  end Function maxdiff

  Real (Kind=dp) Function phi2(x)
    Integer, intent(in) :: x
    Select Case (x)
    Case (-2); phi2 = -Sqrt(2.d0 * (3.d0 + Sqrt(6.d0)))
    Case (-1); phi2 = -Sqrt(2.d0 * (3.d0 - Sqrt(6.d0)))
    Case ( 1); phi2 =  Sqrt(2.d0 * (3.d0 - Sqrt(6.d0)))
    Case ( 2); phi2 =  Sqrt(2.d0 * (3.d0 + Sqrt(6.d0)))
    End Select
  end Function phi2

  Real (Kind=dp) Function gam2(x)
    Integer, intent(in) :: x
    gam2 = Merge(1.d0 + Sqrt(6.d0) / 3.d0, 1.d0 - Sqrt(6.d0) / 3.d0, Abs(x) == 1)
  end Function gam2

  Function expm(A, x) Result(R)
    Complex (Kind=dp), intent(in) :: A(NS, NS)
    Real (Kind=dp), intent(in) :: x
    Complex (Kind=dp) :: R(NS, NS), Ms(NS, NS), P(NS, NS)
    Integer :: k, sq, mm
    Real (Kind=dp) :: nrm
    nrm = maxval(sum(abs(A), dim=2)) * Abs(x)
    sq = 0
    Do While (nrm / 2.d0**sq > 0.1d0)
       sq = sq + 1
    Enddo
    Ms = A * x / 2.d0**sq
    R = (0.d0, 0.d0); P = (0.d0, 0.d0)
    Do k = 1, NS
       R(k, k) = (1.d0, 0.d0); P(k, k) = (1.d0, 0.d0)
    Enddo
    Do mm = 1, 30
       P = matmul(P, Ms) / real(mm, dp)
       R = R + P
    Enddo
    Do k = 1, sq
       R = matmul(R, R)
    Enddo
  end Function expm

  Subroutine inv_det(A, Ainv, d)
    Complex (Kind=dp), intent(in) :: A(NS, NS)
    Complex (Kind=dp), intent(out) :: Ainv(NS, NS), d
    Complex (Kind=dp) :: W(NS, 2*NS), fac
    Integer :: c, r, p
    W = (0.d0, 0.d0)
    W(:, 1:NS) = A
    Do c = 1, NS
       W(c, NS + c) = (1.d0, 0.d0)
    Enddo
    d = (1.d0, 0.d0)
    Do c = 1, NS
       p = c
       Do r = c + 1, NS
          If (abs(W(r, c)) > abs(W(p, c))) p = r
       Enddo
       If (p /= c) then
          Do r = 1, 2*NS
             fac = W(c, r); W(c, r) = W(p, r); W(p, r) = fac
          Enddo
          d = -d
       endif
       d = d * W(c, c)
       W(c, :) = W(c, :) / W(c, c)
       Do r = 1, NS
          If (r /= c) W(r, :) = W(r, :) - W(r, c) * W(c, :)
       Enddo
    Enddo
    Ainv = W(:, NS + 1:2*NS)
  end Subroutine inv_det

  !> B(t2) ... B(t1+1) as a dense matrix, B(t) = diag(exp(g phi(f_nt))) exp(-dtau T)
  Function Bprod(ff, t1, t2) Result(B)
    Integer, intent(in) :: ff(NS, L), t1, t2
    Complex (Kind=dp) :: B(NS, NS), V(NS, NS)
    Integer :: tt_, k
    B = (0.d0, 0.d0)
    Do k = 1, NS
       B(k, k) = (1.d0, 0.d0)
    Enddo
    Do tt_ = t1 + 1, t2
       V = (0.d0, 0.d0)
       Do k = 1, NS
          V(k, k) = exp(Op_V(k, 1)%g * phi2(ff(k, tt_)))
       Enddo
       B = matmul(V, matmul(E, B))
    Enddo
  end Function Bprod

  Subroutine dense_G(ff, tau, G)
    Integer, intent(in) :: ff(NS, L), tau
    Complex (Kind=dp), intent(out) :: G(NS, NS)
    Complex (Kind=dp) :: M(NS, NS), d
    Integer :: k
    M = matmul(Bprod(ff, 0, tau), Bprod(ff, tau, L))
    Do k = 1, NS
       M(k, k) = M(k, k) + 1.d0
    Enddo
    Call inv_det(M, G, d)
  end Subroutine dense_G

  Subroutine dense_W(ff, W)
    Integer, intent(in) :: ff(NS, L)
    Complex (Kind=dp), intent(out) :: W
    Complex (Kind=dp) :: M(NS, NS), Minv(NS, NS), d, s
    Integer :: k, a, b
    M = Bprod(ff, 0, L)
    Do k = 1, NS
       M(k, k) = M(k, k) + 1.d0
    Enddo
    Call inv_det(M, Minv, d)
    s = (1.d0, 0.d0); gma = 1.d0
    Do a = 1, NS
       Do b = 1, L
          s = s * exp(Op_V(a, 1)%g * Op_V(a, 1)%alpha * phi2(ff(a, b)))
          gma = gma * gam2(ff(a, b))
       Enddo
    Enddo
    W = (s * d)**N_SUN * gma
  end Subroutine dense_W

End Program Exact_fixed_config
