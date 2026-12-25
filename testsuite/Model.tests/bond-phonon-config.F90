! Test model Bond_Phonon at fixed configurations, against a dense computation that uses no routine and no operator of ALF
! (luisthremer/ALF#463).  Chain of 4 sites, 3 bonds, 6 time slices, U = -2: four on-site vertices and three bond vertices per
! slice; neighbouring bonds do not commute, so the order of the vertices matters.
!
! Reference (this file, from the formulas of the model): with h the 4 x 4 matrix of the open chain (h_{b,b+1} = 1) and h_b its bond b,
!   B(t) = e^{-dtau lambda Q_3 h_3} e^{-dtau lambda Q_2 h_2} e^{-dtau lambda Q_1 h_1} diag(e^{g eta(l_i)}) e^{dtau t h},  g = sqrt(-dtau U / 2),
!   W = [ prod_{i,t} e^{-g eta(l_it)/2} det(1 + B(L)...B(1)) ]^2  prod_{i,t} gamma(l_it)  exp(-S0),
!   S0 = sum_{b,t} [ M/(2 dtau) (Q_{b,t+1} - Q_{b,t})^2 + dtau K/2 Q_{b,t}^2 ],  t = L+1 is t = 1.
! Checks:
!   (a) G(4) of the code against the dense one; (b) for every vertex of slice 4: the ratio of one move, the determinant part from Upgrade2
!   and the bare action from S0, against W(C')/W(C), and G after the move;
!   (c) S0 of single moves against the direct sum; (d) the force against the central difference of the direct S0;
!   (e) Get_Delta_S0_global against S0(new) - S0(old), when one field changes, when two coupled fields change (the same bond on
!   neighbouring slices, across the period), and for the global move of the model.
! usage: bond-phonon-config [field|product]     negative controls, each must be detected:
!   field: the reference is told another field (all checks that use it must fail);
!   product: (e) calls Delta_S0_global, which this model does not override: the default of the base class.  It multiplies the
!   single-field ratios, all taken at the new configuration: right for one field, wrong for two coupled fields (luisthremer/ALF#471).
!   When #471 is fixed this control stops being "detected"; it must then become a check that the default agrees.
Program Bond_Phonon_config
#ifdef MPI
  Use mpi
#endif
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields, Fields_init
  Use Hamiltonian_main, only: Alloc_Ham, ham, Validate_Ham_Variables, Setup_flavor_map, Op_V, Ndim, N_FL, N_SUN, Ltrot, Set_Group_Comm
  Use Hop_mod, only: Hop_mod_init
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR
  Use Lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Local_update_pick, Local_wrap
  Use program_variant_mod, only: Tempering_folder
  Use iso_fortran_env, only: error_unit
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), NS = 4, NB = 3, L = 6, NV = NS + NB
  Real (Kind=dp), parameter :: dtau = 0.2d0, tt = 1.d0, U = -2.d0, lambda = 0.7d0, M = 1.3d0, K = 0.8d0
  Real (Kind=dp), parameter :: eps = 1.d-4
  Type (Fields), target :: sigma, sigma_old
  Type (local_update_t), target :: work
  Type (qmc_walker_t), target :: walker
  Character (len=64) :: ham_name, arg, mode
  Real (Kind=dp) :: f(NV, L), f2(NV, L), dev_G, dev_R, dev_G2, dev_S, dev_F, dev_1, dev_2, dev_M, T0, clust, slope, G0(NS,NS), G1(NS,NS)
  Real (Kind=dp), allocatable :: force(:,:)
  Complex (Kind=dp) :: Gc(NS,NS,1), Gs(NS,NS,1), Z, Phase, Prev, Hs, Hs_old(1)
  Integer :: n, t, unit_para, control, nfail, nchecks, i
  Logical :: toggle
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  nfail = 0; nchecks = 0; control = 0
  Call get_command_argument(1, arg)
  If (trim(arg) == 'field')   control = 1
  If (trim(arg) == 'product') control = 2

  Open(newunit=unit_para, file=Tempering_folder(0)//'parameters', status='replace', action='write')
  Write(unit_para, '(A,I0,A)') '&VAR_lattice L1 = ', NS, ' /'
  Write(unit_para, '(2(A,F8.4),A)') '&VAR_Model_Generic N_SUN = 2, N_FL = 1, Symm = .F., Dtau = ', dtau, ', Beta = ', L*dtau, ' /'
  Write(unit_para, '(5(A,F8.4),A)') '&VAR_Bond_Phonon Ham_T = ', tt, ', Ham_U = ', U, ', Ham_lambda = ', lambda, ', Ham_M = ', M, &
       & ', Ham_K = ', K, ' /'
  Close(unit_para)

  Call Fields_init(1.d0)            ! first: Op_set tabulates exp(g phi)
  ham_name = 'Bond_Phonon'
  Call Alloc_Ham(ham_name)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  Call Hop_mod_init
  Call Lowrank_declare_settings()
  Call Local_update_pick('standard')
  If (Ndim /= NS .or. N_FL /= 1 .or. N_SUN /= 2 .or. Ltrot /= L .or. size(Op_V,1) /= NV) then
     Write(error_unit, *) 'unexpected size of the model'
     error stop 1
  endif

  ! configuration: every value of the discrete field, and irregular phonon coordinates
  Do t = 1, L
     Do n = 1, NS
        i = Mod(3*n + 5*t, 4)
        f(n, t) = real(i - 2 + i/2, dp)          ! 0,1,2,3 -> -2,-1,1,2
     Enddo
     Do n = NS + 1, NV
        f(n, t) = -0.9d0 + 0.7d0*sin(1.3d0*n + 2.1d0*t)
     Enddo
  Enddo
  Call make_fields(sigma)
  Call make_fields(sigma_old)
  Call put(sigma, f)

  ! ---- (a) G(4) from the right and the left chain
  Call Walker_layout(walker, L, 2)
  Call Walker_alloc(walker)
  Call walker%udvr(1)%reset('r')
  Call WRAPUR(sigma, 0, 2, walker%udvr); Call WRAPUR(sigma, 2, 4, walker%udvr)
  Call walker%udvl(1)%reset('l')
  Call WRAPUL(sigma, 6, 4, walker%udvl)
  Call CGR(Z, 1, Gc(:,:,1), walker%udvr(1), walker%udvl(1), walker%cgr)
  Gs = Gc
  f2 = f
  If (control == 1) f2(NS+2, 2) = f2(NS+2, 2) + 0.3d0
  Call dense_G(f2, 4, NV, G0)
  dev_G = maxval(abs(Gc(:,:,1) - G0))

  ! ---- (b) one move of every vertex of slice 4, as the sweep does it: G is taken down to the vertex below n, then
  ! wrapped up into the eigenbasis of vertex n (type 1), updated, and wrapped out of it (type 2)
  Call walker%rng%fresh(73, 0, 0)
  dev_R = 0.d0; dev_G2 = 0.d0
  Do n = 1, NV
     Call put(sigma, f)
     Gc = Gs
     Do i = NV, n, -1
        Hs_old(1) = sigma%f(i, 4)
        Call Local_wrap(view(), Gc, NS, 1, 1, i, 4, Hs_old, 2, -1, .true.)
        Call Local_wrap(view(), Gc, NS, 1, 1, i, 4, Hs_old, 1, -1, .true.)
     Enddo
     Call Local_wrap(view(), Gc, NS, 1, 1, n, 4, Hs_old, 1, +1, .true.)
     f2 = f
     If (n <= NS) then
        f2(n, 4) = -f(n, 4)
        If (Mod(n, 2) == 0) f2(n, 4) = sign(3.d0 - abs(f(n, 4)), f(n, 4))      ! +-1 <-> +-2: another gamma
     else
        f2(n, 4) = f(n, 4) + 0.6d0
     endif
     Hs = cmplx(f2(n, 4), 0.d0, dp)
     T0 = ham%S0(sigma, n, 4, Hs)
     Prev = (1.d0, 0.d0); Phase = (1.d0, 0.d0); toggle = .false.; mode = 'Intermediate'
     call Upgrade_one(view(), Gc, n, 4, Phase, Hs, Prev, 1.d0, 1.d0, toggle, mode)
     If (.not. toggle) then
        Write(error_unit, *) 'Upgrade2 did not accept'
        error stop 1
     endif
     Call Local_wrap(view(), Gc, NS, 1, 1, n, 4, Hs_old, 2, +1, .true.)
     If (control == 1) f2(NS+2, 2) = f2(NS+2, 2) + 0.3d0
     Call dense_G(f2, 4, n, G1)
     dev_G2 = max(dev_G2, maxval(abs(Gc(:,:,1) - G1)))
     dev_R = max(dev_R, abs(Prev*T0/exp(log_weight(f2) - log_weight(f)) - 1.d0))
  Enddo
  Call put(sigma, f)

  ! ---- (c), (d) single field ratio and force of the bare action
  dev_S = 0.d0; dev_F = 0.d0
  Allocate(force(NV, L)); force = 7.d0
  Call ham%Ham_Langevin_HMC_S0(sigma, force)
  Do t = 1, L
     Do n = 1, NV
        f2 = f; f2(n, t) = f(n, t) + 0.4d0
        If (n <= NS) f2(n, t) = -f(n, t)
        T0 = ham%S0(sigma, n, t, cmplx(f2(n, t), 0.d0, dp))
        If (control == 1) f2(NS+2, 2) = f2(NS+2, 2) + 0.3d0
        dev_S = max(dev_S, abs(log(T0) + bare_action(f2) - bare_action(f)))
        slope = 0.d0
        If (n > NS) then
           f2 = f; f2(n, t) = f(n, t) + eps
           slope = bare_action(f2)
           f2(n, t) = f(n, t) - eps
           slope = (slope - bare_action(f2))/(2.d0*eps)
        endif
        If (control == 1) slope = slope + 0.3d0
        dev_F = max(dev_F, abs(force(n, t) - slope))
     Enddo
  Enddo

  ! ---- (e) difference of two configurations
  Call put(sigma_old, f)
  f2 = f; f2(NS+1, 3) = f(NS+1, 3) + 0.5d0
  dev_1 = delta_dev(f2)
  f2(NS+1, 4) = f(NS+1, 4) - 0.4d0
  dev_2 = delta_dev(f2)                                        ! one bond, slices 3 and 4
  f2 = f; f2(NS+3, L) = f(NS+3, L) + 0.5d0; f2(NS+3, 1) = f(NS+3, 1) + 0.9d0
  If (control == 0) then                                       ! one bond, slices L and 1; a control must be seen by both
     dev_2 = max(dev_2, delta_dev(f2))
  else
     dev_2 = min(dev_2, delta_dev(f2))
  endif
  dev_M = 0.d0
  Do i = 1, 5
     Call put(sigma, f)
     Call ham%Global_move(sigma, walker%rng, T0, sigma_old, clust)
     f2 = real(sigma%f, dp)
     n = count(any(abs(f2 - f) > 0.d0, dim=2))
     If (n /= 1 .or. any(abs(f2(1:NS,:) - f(1:NS,:)) > 0.d0) .or. abs(T0 - 1.d0) > 0.d0) then
        Write(error_unit, *) 'the global move must change one phonon column, with T0 = 1'
        error stop 1
     endif
     dev_M = max(dev_M, delta_dev(f2))
  Enddo

  If (control /= 2) then
     Call report('(a) G(4)', dev_G, 1.d-11)
     Call report('(b) ratio of one move', dev_R, 1.d-10)
     Call report('(b) G after the move', dev_G2, 1.d-10)
     Call report('(c) S0, one field', dev_S, 1.d-11)
     Call report('(d) force', dev_F, 1.d-7)
  endif
  If (control == 2) then
     If (dev_1 > 1.d-11) then
        Write(error_unit, *) 'base-class default: one changed field must agree, deviation ', dev_1
        error stop 1
     endif
  else
     Call report('(e) difference, one field', dev_1, 1.d-11)
  endif
  Call report('(e) difference, two coupled fields', dev_2, 1.d-11)
  Call report('(e) difference, global move', dev_M, 1.d-11)

  If (control == 0) then
     If (nfail > 0) then
        Write(error_unit, *) 'bond-phonon-config: ', nfail, ' check(s) failed'
        error stop 1
     endif
     Write(*, *) 'bond-phonon-config passed'
  else
     If (nfail < nchecks) then
        Write(error_unit, *) 'control ', trim(arg), ': NOT detected by ', nchecks - nfail, ' check(s)'
        error stop 1
     endif
     Write(*, *) 'control ', trim(arg), ': detected by all ', nchecks, ' checks'
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains
  include "../upgrade_one.inc"


  Subroutine report(label, dev, tol)
    Character (len=*), intent(in) :: label
    Real (Kind=dp), intent(in) :: dev, tol
    Write(*, '(1X,A,T44,ES10.2,A,ES8.1)') label, dev, '  tol ', tol
    nchecks = nchecks + 1
    If (control == 0) then
       If (.not. (dev <= tol)) nfail = nfail + 1
    else
       If (dev > 1.d3 * tol) nfail = nfail + 1
    endif
  end Subroutine report

  Subroutine make_fields(s)
    Type (Fields), intent(inout) :: s
    Integer :: j
    Call s%make(NV, L)
    Do j = 1, NV
       s%local_type(j) = Op_V(j, 1)%type
       s%local_protocol(j) = Op_V(j, 1)%flip_protocol
    Enddo
  end Subroutine make_fields

  Subroutine put(s, x)
    Type (Fields), intent(inout) :: s
    Real (Kind=dp), intent(in) :: x(NV, L)
    s%f = cmplx(x, 0.d0, dp)
  end Subroutine put

  Function view() Result(v)
    Type (field_view_t) :: v(1)
    v(1) = field_view_t(sigma, walker%rng, 0, updates=work, report=walker%report)
  end Function view

  !> | Get_Delta_S0_global(x, f) + S0(x) - S0(f) |; control product: the default of the base class instead
  Real (Kind=dp) Function delta_dev(x)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Real (Kind=dp) :: got, y(NV, L)
    Call put(sigma, x)
    If (control == 2) then
       got = log(ham%Delta_S0_global(sigma, sigma_old))
    else
       got = ham%Get_Delta_S0_global(sigma, sigma_old)
    endif
    y = x
    If (control == 1) y(NS+2, 2) = y(NS+2, 2) + 0.3d0
    delta_dev = abs(got + bare_action(y) - bare_action(f))
  end Function delta_dev

  Real (Kind=dp) Function bare_action(x)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Real (Kind=dp) :: y(NB, L)
    y = x(NS+1:NV, :)
    bare_action = M/(2.d0*dtau)*sum((cshift(y, 1, dim=2) - y)**2) + 0.5d0*dtau*K*sum(y**2)
  end Function bare_action

  !> Factor n of slice t: n = 0 hopping, 1..NS on-site, NS+1..NV bond.  exp(a h_b) = 1 + (cosh a - 1) P_b + sinh a h_b.
  Function factor(x, n, t) Result(B)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Integer, intent(in) :: n, t
    Real (Kind=dp) :: B(NS, NS), h(NS, NS), P(NS, NS), a
    Integer :: j
    B = 0.d0
    Do j = 1, NS
       B(j, j) = 1.d0
    Enddo
    If (n == 0) then                       ! Taylor series of exp(dtau t h); norm <= 0.4
       h = 0.d0
       Do j = 1, NB
          h(j, j+1) = dtau*tt; h(j+1, j) = dtau*tt
       Enddo
       P = B
       Do j = 1, 25
          P = matmul(P, h)/real(j, dp)
          B = B + P
       Enddo
    elseif (n <= NS) then
       B(n, n) = exp(sqrt(-dtau*U/2.d0)*eta(x(n, t)))
    else
       j = n - NS
       a = -dtau*lambda*x(n, t)
       B(j, j) = cosh(a); B(j+1, j+1) = cosh(a)
       B(j, j+1) = sinh(a); B(j+1, j) = sinh(a)
    endif
  end Function factor

  Real (Kind=dp) Function eta(x)
    Real (Kind=dp), intent(in) :: x
    eta = sign(sqrt(2.d0*(3.d0 + merge(-1.d0, 1.d0, abs(x) < 1.5d0)*sqrt(6.d0))), x)
  end Function eta

  !> 1 + the product of all factors once around the period, the last one (leftmost) being factor nv0 of slice tau
  Subroutine dense_M(x, tau, nv0, A)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Integer, intent(in) :: tau, nv0
    Real (Kind=dp), intent(out) :: A(NS, NS)
    Integer :: s, t1, j
    A = 0.d0
    Do j = 1, NS
       A(j, j) = 1.d0
    Enddo
    Do j = nv0 + 1, NV
       A = matmul(factor(x, j, tau), A)
    Enddo
    Do s = 1, L - 1
       t1 = Mod(tau + s - 1, L) + 1
       Do j = 0, NV
          A = matmul(factor(x, j, t1), A)
       Enddo
    Enddo
    Do j = 0, nv0
       A = matmul(factor(x, j, tau), A)
    Enddo
    Do j = 1, NS
       A(j, j) = A(j, j) + 1.d0
    Enddo
  end Subroutine dense_M

  Subroutine dense_G(x, tau, nv0, G)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Integer, intent(in) :: tau, nv0
    Real (Kind=dp), intent(out) :: G(NS, NS)
    Real (Kind=dp) :: A(NS, NS), d
    Call dense_M(x, tau, nv0, A)
    Call inv_det(A, G, d)
  end Subroutine dense_G

  Real (Kind=dp) Function log_weight(x)
    Real (Kind=dp), intent(in) :: x(NV, L)
    Real (Kind=dp) :: A(NS, NS), Ainv(NS, NS), d
    Integer :: a1, b1
    Call dense_M(x, L, NV, A)
    Call inv_det(A, Ainv, d)
    log_weight = 2.d0*log(abs(d)) - bare_action(x)
    Do b1 = 1, L
       Do a1 = 1, NS
          log_weight = log_weight - sqrt(-dtau*U/2.d0)*eta(x(a1, b1)) &
               &     + log(1.d0 + merge(1.d0, -1.d0, abs(x(a1, b1)) < 1.5d0)*sqrt(6.d0)/3.d0)
       Enddo
    Enddo
  end Function log_weight

  Subroutine inv_det(A, Ainv, d)
    Real (Kind=dp), intent(in) :: A(NS, NS)
    Real (Kind=dp), intent(out) :: Ainv(NS, NS), d
    Real (Kind=dp) :: W(NS, 2*NS), row(2*NS)
    Integer :: c, r, p
    W = 0.d0
    W(:, 1:NS) = A
    Do c = 1, NS
       W(c, NS + c) = 1.d0
    Enddo
    d = 1.d0
    Do c = 1, NS
       p = c - 1 + maxloc(abs(W(c:NS, c)), dim=1)
       If (p /= c) then
          row = W(c, :); W(c, :) = W(p, :); W(p, :) = row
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
End Program Bond_Phonon_config
