! 71-wrap-dense (ticket #99, spec #82): the propagation of the Green function through a time slice against a dense reference.
!
! Model: ring of 4 sites, N_FL = 2, Ltrot = 4, dtau = 0.2.  Hopping on the four bonds (bond 1 complex, flavour 2 has the conjugate
! hopping), on-site potential; either one dense Op_T (case plain) or one Op_T per bond (case checkerboard, adjacent bonds do not commute).
! Six vertices per slice, field type 2 (values -2, -1, 1, 2): four bond vertices with a complex Hermitian 2 x 2 operator (adjacent bonds do
! not commute, so the order matters) and two on-site vertices (the diagonal path of Op_Wrapup / Op_Wrapdo); g differs per flavour.
!
! Dense reference (own Taylor expm with scaling and squaring, own Gauss-Jordan; own parameters, not read from Op_T / Op_V):
!   B_T = exp(-dtau T)                         (plain)
!   B_T = exp(-dtau T_1) ... exp(-dtau T_4)    (checkerboard; Documentation/stabilization.tex, prod_j e^{-dtau T_j})
!   V_n(t) = exp(g_n phi(f_nt) O_n),  B(t) = V_6(t) ... V_1(t) B_T   (the order of the comment of Wrapgr_PlaceGR)
!   G(t, m) = [1 + V_m..V_1 B_T B(t-1)..B(1) B(L)..B(t+1) V_6..V_{m+1}]^-1,  G(t) = G(t, 6),  G(t, 0) = B_T G(t-1) B_T^-1
!   phi(+-1) = +-sqrt(2(3 - sqrt 6)), phi(+-2) = +-sqrt(2(3 + sqrt 6))
! Checks (max |G_code - G_dense| / max |G_dense| over both flavours):
!   (a) Propagate_slice (slot, host variant) up G(t-1) -> G(t,0) and down G(t,0) -> G(t-1)
!   (b) Wrapgr_PlaceGR up 0 -> 6, 2 -> 5 and down 6 -> 0, 4 -> 1 on slice t
!   (c) WRAPGRUP and WRAPGRDO without updates: G(t-1) -> G(t) and G(t) -> G(t-1)
!   (d) a sweep up (WRAPGRUP, t = 1..L) and down (WRAPGRDO, t = L..1) with sequential updates (standard Upgrade2): after every slice
!       G equals the dense G of the fields as they are now; the sweeps must have changed fields (else the check is vacuous)
! usage: 71-wrap-dense plain|checkerboard [control]   control = vorder | torder | vsign: the dense side gets the wrong vertex order,
! the wrong checkerboard order (checkerboard only) or the wrong sign of the vertex exponent; the program then succeeds only if every
! check that depends on the planted part fails by more than 1e3 x its tolerance (a planted defect of order or sign is detected).
Program Wrap_dense
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, ham, ham_base
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO, Wrapgr_PlaceGR
  Use Lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Local_update_pick, Propagate_slice, Propagate_slice_pick
  Use Random_Wrap, only: legacy_rng_t
  Use walker_report_mod, only: walker_report_t
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type(Fields), target :: trial
  Type(local_update_t), target :: work_local
  Type(legacy_rng_t), target :: test_rng
  Type(walker_report_t), target :: test_report

  Integer, parameter :: dp = Kind(0.d0), NS = 4, NOP = 6, L = 4, NFL = 2, NB = 4
  Real (Kind=dp), parameter :: dtau = 0.2d0, mu = 0.3d0
  Real (Kind=dp), parameter :: TOL = 1.d-11, TOL_SWEEP = 1.d-11
  Integer, parameter :: bond(2, NB) = Reshape([1, 2, 2, 3, 3, 4, 4, 1], [2, NB])
  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_Vin
  Complex (Kind=dp) :: Tb(NS, NS, NB, NFL), Ov(NS, NS, NOP), BT(NS, NS, NFL), Phase
  Complex (Kind=dp), allocatable :: G(:, :, :), Gd(:, :, :)
  Real (Kind=dp) :: gv(NOP, NFL), thop(NB)
  Integer :: f(NOP, L), f0(NOP, L), i, j, k, n, nf, t, nchecks, nfail, nchanged
  Logical :: cb
  Character (len=16) :: arg, control
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)                     ! MPI builds: the code under test asks for the communicator size (#112)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif

  nfail = 0; nchecks = 0
  Call get_command_argument(1, arg)
  Call get_command_argument(2, control)
  If (trim(arg) /= 'plain' .and. trim(arg) /= 'checkerboard') then
     Write(error_unit, *) 'usage: 71-wrap-dense plain|checkerboard [vorder|torder|vsign]'
     error stop 2
  endif
  cb = trim(arg) == 'checkerboard'
  If (len_trim(control) > 0 .and. control /= 'vorder' .and. control /= 'torder' .and. control /= 'vsign') error stop 2
  If (control == 'torder' .and. .not. cb) error stop 2

  ! ---- model parameters (the dense side uses these, the code gets them through Op_T / Op_V)
  thop = [1.d0, 0.8d0, 1.2d0, 0.9d0]
  Tb = (0.d0, 0.d0)
  Do nf = 1, NFL
     Do k = 1, NB
        i = bond(1, k); j = bond(2, k)
        Tb(i, j, k, nf) = -thop(k) * Merge(exp(cmplx(0.d0, 0.3d0 * (3 - 2*nf), dp)), (1.d0, 0.d0), k == 1)
        Tb(j, i, k, nf) = conjg(Tb(i, j, k, nf))
        Tb(i, i, k, nf) = cmplx(-mu / 2.d0, 0.d0, dp)   ! every site is on two bonds: -mu in total
        Tb(j, j, k, nf) = cmplx(-mu / 2.d0, 0.d0, dp)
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

  ! ---- the code's model
  Call Fields_init(1.d0)            ! first: Op_set tabulates exp(g phi) with the phi values of Fields_init
  Call Lowrank_declare_settings()   ! variants of the slot local_update (no Setup_accel here)
  Call Local_update_pick('standard')
  Call Hop_declare_settings()       ! variants of the slot propagate_slice
  Call Propagate_slice_pick('host')
  If (cb) then
     Allocate(Op_T(NB, NFL))
     Do nf = 1, NFL
        Do k = 1, NB
           Call Op_make(Op_T(k, nf), 2)
           Op_T(k, nf)%P = bond(:, k)
           Op_T(k, nf)%O = Tb(bond(:, k), bond(:, k), k, nf)
           Op_T(k, nf)%g = cmplx(-dtau, 0.d0, dp)
           Call Op_set(Op_T(k, nf))
        Enddo
     Enddo
  else
     Allocate(Op_T(1, NFL))
     Do nf = 1, NFL
        Call Op_make(Op_T(1, nf), NS)
        Op_T(1, nf)%P = [(i, i = 1, NS)]
        Op_T(1, nf)%O = sum(Tb(:, :, :, nf), dim=3)
        Op_T(1, nf)%g = cmplx(-dtau, 0.d0, dp)
        Call Op_set(Op_T(1, nf))
     Enddo
  endif
  Allocate(Op_Vin(NOP, NFL))
  Do nf = 1, NFL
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
  Call Set_model_for_testing(NS, NFL, 2, L, 0, .false., .false., Op_T, Op_Vin)
  Call Setup_flavor_map()
  Call Hop_mod_init
  Allocate(ham_base :: ham)         ! S0 = 1 for type-2 fields
  Call trial%make(NOP, L)
  Do n = 1, NOP
     trial%local_type(n) = 2
     trial%local_protocol(n) = 1
  Enddo
  Do n = 1, NOP
     Do t = 1, L
        Select Case (Mod(3*n + 5*t, 4))
        Case (0); f(n, t) = -2
        Case (1); f(n, t) = -1
        Case (2); f(n, t) = 1
        Case default; f(n, t) = 2
        End Select
        trial%f(n, t) = cmplx(real(f(n, t), dp), 0.d0, dp)
     Enddo
  Enddo
  Call test_rng%fresh(4711,0,0)
  Allocate(G(NS, NS, NFL), Gd(NS, NS, NFL))

  ! ---- dense hopping propagator
  Do nf = 1, NFL
     If (cb) then
        BT(:, :, nf) = ident()
        If (control == 'torder') then
           Do k = NB, 1, -1
              BT(:, :, nf) = matmul(BT(:, :, nf), expm(Tb(:, :, k, nf), -dtau))
           Enddo
        else
           Do k = 1, NB
              BT(:, :, nf) = matmul(BT(:, :, nf), expm(Tb(:, :, k, nf), -dtau))
           Enddo
        endif
     else
        BT(:, :, nf) = expm(sum(Tb(:, :, :, nf), dim=3), -dtau)
     endif
  Enddo

  t = 3
  ! (a) the hopping through the slot
  Call dense_G(t - 1, NOP, G)
  Call Propagate_slice(G, NS, NFL, 1, t, +1)
  Call dense_G(t, 0, Gd)
  Call report('(a) Propagate_slice up   G(t-1) -> G(t,0)', G, Gd, TOL, 'T')
  Call dense_G(t, 0, G)
  Call Propagate_slice(G, NS, NFL, 1, t, -1)
  Call dense_G(t - 1, NOP, Gd)
  Call report('(a) Propagate_slice down G(t,0) -> G(t-1)', G, Gd, TOL, 'T')

  ! (b) the vertex wraps
  Call place(0, NOP, '(b) Wrapgr_PlaceGR up   m = 0 -> 6')
  Call place(2, 5, '(b) Wrapgr_PlaceGR up   m = 2 -> 5')
  Call place(NOP, 0, '(b) Wrapgr_PlaceGR down m = 6 -> 0')
  Call place(4, 1, '(b) Wrapgr_PlaceGR down m = 4 -> 1')

  ! (c) one slice without updates (empty sequential range, no global tau moves)
  Phase = (1.d0, 0.d0)
  Call dense_G(t - 1, NOP, G)
  Call WRAPGRUP([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, t - 1, Phase, .false., 1, 0, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
  Call dense_G(t, NOP, Gd)
  Call report('(c) WRAPGRUP, no update  G(t-1) -> G(t)', G, Gd, TOL, 'TV')
  Call dense_G(t, NOP, G)
  Call WRAPGRDO([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, t, Phase, .false., 1, 0, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
  Call dense_G(t - 1, NOP, Gd)
  Call report('(c) WRAPGRDO, no update  G(t) -> G(t-1)', G, Gd, TOL, 'TV')

  ! (d) sweeps with sequential updates: after every slice G is the dense G of the fields as they are now
  f0 = f
  Call dense_G(0, NOP, G)
  Do t = 1, L
     Call WRAPGRUP([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, t - 1, Phase, .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
     Call read_fields()
     Call dense_G(t, NOP, Gd)
     Call report('(d) sweep up,   updates: G after WRAPGRUP', G, Gd, TOL_SWEEP, 'TV')
  Enddo
  Do t = L, 1, -1
     Call WRAPGRDO([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, t, Phase, .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
     Call read_fields()
     Call dense_G(t - 1, NOP, Gd)
     Call report('(d) sweep down, updates: G after WRAPGRDO', G, Gd, TOL_SWEEP, 'TV')
  Enddo
  nchanged = count(f /= f0)
  Write(*, '(A,I0,A,I0)') ' fields changed by the sweeps: ', nchanged, ' of ', NOP * L
  If (nchanged == 0) then
     Write(error_unit, *) 'no field changed: check (d) is vacuous'
     error stop 1
  endif

  Call trial%clear()
  Call Clear_Ham_state()
  If (len_trim(control) == 0) then
     If (nfail > 0) then
        Write(error_unit, *) '71-wrap-dense ', trim(arg), ': ', nfail, ' of ', nchecks, ' check(s) failed'
        error stop 1
     endif
     Write(*, *) 'PASS: 71-wrap-dense ', trim(arg)
  else
     If (nfail == nchecks) then
        Write(*, *) 'PASS: 71-wrap-dense ', trim(arg), ' control ', trim(control), ' detected by all ', nchecks, ' checks'
     else
        Write(error_unit, *) 'control ', trim(control), ': detected by only ', nfail, ' of ', nchecks, ' checks'
        error stop 1
     endif
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Subroutine place(m, m1, label)
    Integer, intent(in) :: m, m1
    Character (len=*), intent(in) :: label
    Call dense_G(t, m, G)
    Call Wrapgr_PlaceGR([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, m, m1, t)
    Call dense_G(t, m1, Gd)
    Call report(label, G, Gd, TOL, 'V')
  end Subroutine place

  Subroutine read_fields()
    Integer :: a, b
    Do a = 1, NOP
       Do b = 1, L
          f(a, b) = nint(real(trial%f(a, b)))
       Enddo
    Enddo
  end Subroutine read_fields

  !> deps: what the check depends on, T (hopping), V (vertices) or TV. A control counts only the checks that depend on the planted part:
  !> a wrong vertex order or sign cannot show in the hopping wrap, a wrong checkerboard order not in the vertex wraps.
  Subroutine report(label, A, B, tol_, deps)
    Character (len=*), intent(in) :: label, deps
    Complex (Kind=dp), intent(in) :: A(:, :, :), B(:, :, :)
    Real (Kind=dp), intent(in) :: tol_
    Real (Kind=dp) :: dev
    dev = maxval(abs(A - B)) / maxval(abs(B))
    Write(*, '(A,A,ES10.2,A,ES8.1)') ' ', label, dev, '  tol ', tol_
    If (len_trim(control) == 0) then
       nchecks = nchecks + 1
       If (.not. (dev <= tol_)) nfail = nfail + 1
    elseif (index(deps, Merge('T', 'V', control == 'torder')) > 0) then
       nchecks = nchecks + 1
       If (dev > 1.d3 * tol_) nfail = nfail + 1
    endif
  end Subroutine report

  Function ident() Result(R)
    Complex (Kind=dp) :: R(NS, NS)
    Integer :: a
    R = (0.d0, 0.d0)
    Do a = 1, NS
       R(a, a) = (1.d0, 0.d0)
    Enddo
  end Function ident

  Real (Kind=dp) Function phi2(x)
    Integer, intent(in) :: x
    phi2 = Sign(Sqrt(2.d0 * (3.d0 + Merge(-1.d0, 1.d0, Abs(x) == 1) * Sqrt(6.d0))), real(x, dp))
  end Function phi2

  Function expm(A, x) Result(R)
    Complex (Kind=dp), intent(in) :: A(NS, NS)
    Real (Kind=dp), intent(in) :: x
    Complex (Kind=dp) :: R(NS, NS), Ms(NS, NS), P(NS, NS)
    Integer :: kk, sq, mm
    Real (Kind=dp) :: nrm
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

  Function inv(A) Result(Ainv)
    Complex (Kind=dp), intent(in) :: A(NS, NS)
    Complex (Kind=dp) :: Ainv(NS, NS), W(NS, 2*NS), tmp(2*NS)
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

  !> V_n(t) of flavour nf = exp(g_n phi(f_nt) O_n)
  Function Vmat(nn, tt, nf_) Result(V)
    Integer, intent(in) :: nn, tt, nf_
    Complex (Kind=dp) :: V(NS, NS)
    Real (Kind=dp) :: s
    s = Merge(-1.d0, 1.d0, control == 'vsign')
    V = expm(Ov(:, :, nn), s * gv(nn, nf_) * phi2(f(nn, tt)))
  end Function Vmat

  !> V_m2 ... V_m1 of slice tt (the identity if m2 < m1); control vorder: V_m1 ... V_m2
  Function Vprod(m1, m2, tt, nf_) Result(V)
    Integer, intent(in) :: m1, m2, tt, nf_
    Complex (Kind=dp) :: V(NS, NS)
    Integer :: nn
    V = ident()
    Do nn = m1, m2
       If (control == 'vorder') then
          V = matmul(V, Vmat(nn, tt, nf_))
       else
          V = matmul(Vmat(nn, tt, nf_), V)
       endif
    Enddo
  end Function Vprod

  !> B(t2) ... B(t1+1), B(t) = V_6(t) ... V_1(t) B_T
  Function Bprod(t1, t2, nf_) Result(B)
    Integer, intent(in) :: t1, t2, nf_
    Complex (Kind=dp) :: B(NS, NS)
    Integer :: tt
    B = ident()
    Do tt = t1 + 1, t2
       B = matmul(Vprod(1, NOP, tt, nf_), matmul(BT(:, :, nf_), B))
    Enddo
  end Function Bprod

  !> G(tt, m) of the current fields f (tt = 0 is G(L))
  Subroutine dense_G(tt, m, Gout)
    Integer, intent(in) :: tt, m
    Complex (Kind=dp), intent(out) :: Gout(:, :, :)
    Complex (Kind=dp) :: Lf(NS, NS), Rt(NS, NS)
    Integer :: nf_, ts
    Do nf_ = 1, NFL
       If (tt == 0) then
          If (m /= NOP) error stop 3
          Lf = ident(); Rt = Bprod(0, L, nf_)
       else
          Lf = matmul(Vprod(1, m, tt, nf_), matmul(BT(:, :, nf_), Bprod(0, tt - 1, nf_)))
          ts = tt
          Rt = matmul(Bprod(ts, L, nf_), Vprod(m + 1, NOP, tt, nf_))
       endif
       Gout(:, :, nf_) = inv(ident() + matmul(Lf, Rt))
    Enddo
  end Subroutine dense_G

End Program Wrap_dense
