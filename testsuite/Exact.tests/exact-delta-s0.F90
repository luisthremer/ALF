! Bare action of the shipped models that couple several fields, for two configurations that differ everywhere (luisthremer/ALF#471, #473, #294).
! ham%Get_Delta_S0_global (tempering, HMC, global MALA, global moves) must be S0(old) - S0(new) of the full action, which this file sums itself:
!   LRC           S0 = dtau N/4 sum_t phi(t) V^-1 phi(t)                                    (Documentation/LRC.tex; V^-1 phi by elimination)
!   Spin_Peierls  S0 = sum_{b,t} M/(2 dtau) (phi_b(t+1) - phi_b(t))^2 + dtau k/2 (phi_b(t) + J_b/(4k))^2,  k = 1/(2 Lambda), M = k/Omega0^2
!   Z2_Matter     e^-S0 = prod <s'|e^{dtau g tau^x}|s> prod <tau'|e^{dtau h tau^x}|tau> exp(-dtau sum [K flux + J mu s])
!                 time is periodic at finite temperature and open for the projector (Documentation/Z2_Matter.tex)
! Further checks: the default of the base class (Delta_S0_global, from the single-field ratios S0) for small changes of all fields; for LRC the
! force dS0/dphi of Ham_Langevin_HMC_S0 and of its single-field form against the central difference of the sum.
! usage: exact-delta-s0 LRC|Spin_Peierls|Z2|Z2_projector|Z2_gauge|Z2_matter [control]   control: one coupling of the reference times 1.01;
!   more than half of the checks must then fail (two configurations may agree in the term of that coupling).
Program Exact_delta_s0
#ifdef MPI
  Use mpi
#endif
  Use Fields_mod, only: Fields, Fields_init
  Use Hamiltonian_main, only: Alloc_Ham, ham, Validate_Ham_Variables, Setup_flavor_map, Op_V, Ltrot, Thtrot, Ndim, N_SUN, Set_Group_Comm
  Use LRC_mod, only: LRC_V_int
  Use program_variant_mod, only: Tempering_folder
  Implicit none

  Integer, parameter :: dp = Kind(0.d0)
  Real (Kind=dp), parameter :: dtau = 0.1d0, eps = 1.d-4
  Real (Kind=dp), parameter :: Lam = 0.4d0, Om = 1.3d0, J = 0.6d0, K = 0.7d0, g = 0.9d0, h = 1.1d0, t = 1.d0, tz2 = 0.8d0
  Type (Fields) :: new, old
  Character (len=64) :: cas, arg, ham_name
  Character (len=:), allocatable :: pars
  Integer :: unit_para, nop, n, nt, r, state = 4711, nchecks = 0, nbad = 0
  Real (Kind=dp) :: pert, ref, scale
  Real (Kind=dp), allocatable :: force(:,:), V(:,:)
  Integer, allocatable :: kind_(:)     ! Z2_Matter: 1 gauge link, 2 matter link, 3 matter field of the reference site
  Logical :: open_time
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  Call get_command_argument(1, cas)
  Call get_command_argument(2, arg)
  pert = merge(1.01d0, 1.d0, trim(arg) == 'control')
  open_time = trim(cas) == 'Z2_projector'

  Select case (trim(cas))
  Case ('LRC')
     ham_name = 'LRC'
     pars = '&VAR_LRC ham_T = 1.0, Ham_chem = 0.0, Ham_U = 4.0, ham_alpha = 0.3 /'
  Case ('Spin_Peierls')
     ham_name = 'Spin_Peierls'
     pars = '&VAR_Spin_Peierls Ham_Jx = 1.0, Ham_Jy = 0.6, Ham_U = 1.0, Ham_Lambda = 0.4, Ham_Omega0 = 1.3 /'
  Case ('Z2', 'Z2_projector')
     ham_name = 'Z2_Matter'
     pars = '&VAR_Z2_Matter ham_T = 1.0, ham_TZ2 = 0.8, Ham_J = 0.6, Ham_K = 0.7, Ham_h = 1.1, Ham_g = 0.9, Dtau = 0.1, Beta = 0.4, Theta = 0.2,' &
          & //' N_SUN = 2, Projector = '//merge('.T.', '.F.', open_time)//' /'
  Case ('Z2_gauge')                    ! no matter field; the model name in another spelling
     ham_name = 'Z2_Matter'
     pars = '&VAR_Z2_Matter ham_T = 0.0, ham_TZ2 = 0.8, Ham_J = 0.6, Ham_K = 0.7, Ham_h = 1.1, Ham_g = 0.9, Dtau = 0.1, Beta = 0.4 /'
  Case ('Z2_matter')                   ! no gauge field
     ham_name = 'Z2_Matter'
     pars = '&VAR_Z2_Matter ham_T = 1.0, ham_TZ2 = 0.0, Ham_J = 0.6, Ham_K = 0.7, Ham_h = 1.1, Ham_g = 0.9, Dtau = 0.1, Beta = 0.4 /'
  Case default
     error stop 'unknown case'
  end Select
  Open(newunit=unit_para, file=Tempering_folder(0)//'parameters', status='replace', action='write')
  arg = ham_name
  If (trim(cas) == 'Z2_gauge') arg = 'z2_matter'
  Write(unit_para, '(3A)') '&VAR_lattice Model = "', trim(arg), '", Lattice_type = "Square", L1 = 4, L2 = 4 /'
  Write(unit_para, '(A)') '&VAR_Model_Generic N_SUN = 2, N_FL = 1, Dtau = 0.1, Beta = 0.4 /'
  Write(unit_para, '(A)') pars
  Close(unit_para)

  Call Fields_init(1.d0)
  Call Alloc_Ham(ham_name)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  nop = size(Op_V, 1)
  Call make_fields(new)
  Call make_fields(old)
  If (open_time .and. Thtrot == 0) error stop 'not a projector run'
  If (ham_name == 'LRC') then
     Allocate(V(nop, nop))
     Do n = 1, nop
        Do r = 1, nop
           V(r, n) = LRC_V_int(r, n)
        Enddo
     Enddo
  endif
  Allocate(kind_(nop))
  kind_ = 0
  If (ham_name == 'Z2_Matter') then
     Do n = 1, nop
        If (Op_V(n,1)%N == 1) kind_(n) = 3
        If (abs(abs(Op_V(n,1)%g) - dtau*tz2) < 1.d-12) kind_(n) = 1
        If (abs(abs(Op_V(n,1)%g) - dtau*t)   < 1.d-12) kind_(n) = 2
     Enddo
     If (count(kind_ == 2) /= merge(0, 2*Ndim, trim(cas) == 'Z2_gauge') .or. count(kind_ == 1) /= merge(0, 2*Ndim, trim(cas) == 'Z2_matter')) &
          & error stop 'field identification failed'
  endif

  Do r = 1, 10
     Call draw(old)
     Call draw(new)
     Call check('Get_Delta_S0_global, all fields', ham%Get_Delta_S0_global(new, old), action(old) - action(new))
     ! the default of the base class: exp(-S0) must stay a real number, so continuous fields change by a tenth only
     scale = merge(1.d0, 0.1d0, ham_name == 'Z2_Matter')
     If (scale < 1.d0) then
        Do nt = 1, Ltrot
           Do n = 1, nop
              If (new%local_type(n) == 3) new%f(n,nt) = old%f(n,nt) + scale*new%f(n,nt)
              If (new%local_type(n) == 4) new%f(n,nt) = cmplx(real(new%f(n,nt)), aimag(old%f(n,nt)) + scale*aimag(new%f(n,nt)), dp)
           Enddo
        Enddo
     endif
     If (ham_name /= 'Z2_Matter' .or. trim(cas) == 'Z2_gauge') &    ! S0 of Z2_Matter does not know the matter fields (Global_move_tau does)
          & Call check('base default, all fields', log(ham%Delta_S0_global(new, old)), action(old) - action(new))
  Enddo

  If (ham_name == 'LRC') then
     Allocate(force(nop, Ltrot))
     Call ham%Ham_Langevin_HMC_S0(new, force)
     old%f = new%f
     Do r = 1, 20
        n = 1 + mod(7*r, nop); nt = 1 + mod(3*r, Ltrot)
        old%f(n,nt) = new%f(n,nt) + eps
        ref = action(old)
        old%f(n,nt) = new%f(n,nt) - eps
        ref = (ref - action(old))/(2.d0*eps)
        old%f(n,nt) = new%f(n,nt)
        Call check('force', force(n,nt), ref, 1.d-7)
        Call ham%Ham_Langevin_HMC_S0_single(new, scale, n, nt)
        Call check('force of one field', scale, ref, 1.d-7)
     Enddo
  endif

  If (pert > 1.d0) nbad = merge(0, 1, 2*nbad > nchecks)     ! control
  If (nbad > 0) then
     Write(*, *) 'FAIL: exact-delta-s0 ', trim(cas), ', control: ', pert > 1.d0, ': ', nbad, ' of ', nchecks
     error stop 1
  endif
  Write(*, *) 'PASS: exact-delta-s0 ', trim(cas), ', control: ', pert > 1.d0, ', checks: ', nchecks
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Subroutine check(label, got, want, tol)
    Character (len=*), intent(in) :: label
    Real (Kind=dp), intent(in) :: got, want
    Real (Kind=dp), intent(in), optional :: tol
    Real (Kind=dp) :: limit
    limit = 1.d-10
    If (present(tol)) limit = tol
    nchecks = nchecks + 1
    If (abs(got - want) <= limit*max(1.d0, abs(want))) return
    nbad = nbad + 1
    If (nbad <= 4) Write(*, '(1X,A,2(A,ES24.15))') label, ': got ', got, ', want ', want
  End Subroutine check

  Subroutine make_fields(s)
    Type (Fields), intent(inout) :: s
    Integer :: i
    Call s%make(nop, Ltrot)
    Do i = 1, nop
       s%local_type(i) = Op_V(i,1)%type
       s%local_protocol(i) = Op_V(i,1)%flip_protocol
    Enddo
  End Subroutine make_fields

  !> A random configuration; matter links mu_ij = tau_i tau_j of random tau.
  Subroutine draw(s)
    Type (Fields), intent(inout) :: s
    Integer :: i, l, tau(Ndim)
    Do l = 1, Ltrot
       Do i = 1, Ndim
          tau(i) = merge(1, -1, rnd() < 0.5d0)
       Enddo
       Do i = 1, nop
          Select case (s%local_type(i))
          Case (3)
             s%f(i,l) = cmplx(4.d0*rnd() - 2.d0, 0.d0, dp)
          Case (4)
             s%f(i,l) = cmplx(merge(1.d0, -1.d0, rnd() < 0.5d0), rnd() - 0.5d0, dp)
          Case default
             s%f(i,l) = cmplx(merge(1.d0, -1.d0, rnd() < 0.5d0), 0.d0, dp)
          end Select
          If (kind_(i) == 2) s%f(i,l) = cmplx(tau(Op_V(i,1)%P(1))*tau(Op_V(i,1)%P(2)), 0, dp)
          If (kind_(i) == 3) s%f(i,l) = cmplx(tau(Op_V(i,1)%P(1)), 0, dp)
       Enddo
    Enddo
  End Subroutine draw

  Real (Kind=dp) Function action(s)
    Type (Fields), intent(in) :: s
    Select case (trim(ham_name))
    Case ('LRC');          action = action_lrc(s)
    Case ('Spin_Peierls'); action = action_phonon(s)
    Case default;          action = action_z2(s)
    end Select
  End Function action

  Real (Kind=dp) Function action_lrc(s)
    Type (Fields), intent(in) :: s
    Integer :: l
    action_lrc = 0.d0
    Do l = 1, Ltrot
       action_lrc = action_lrc + pert*dtau*real(N_SUN,dp)/4.d0*dot_product(real(s%f(:,l),dp), solve(V, real(s%f(:,l),dp)))
    Enddo
  End Function action_lrc

  !> x = A^-1 b, Gaussian elimination with partial pivoting
  Function solve(A, b) Result(x)
    Real (Kind=dp), intent(in) :: A(:,:), b(:)
    Real (Kind=dp) :: x(size(b)), M(size(b), size(b)+1), row(size(b)+1)
    Integer :: i, l, p
    M(:,1:size(b)) = A
    M(:,size(b)+1) = b
    Do i = 1, size(b)
       p = i - 1 + maxloc(abs(M(i:,i)), 1)
       row = M(i,:); M(i,:) = M(p,:); M(p,:) = row
       M(i,:) = M(i,:)/M(i,i)
       Do l = 1, size(b)
          If (l /= i) M(l,:) = M(l,:) - M(l,i)*M(i,:)
       Enddo
    Enddo
    x = M(:,size(b)+1)
  End Function solve

  Real (Kind=dp) Function action_phonon(s)
    Type (Fields), intent(in) :: s
    Real (Kind=dp) :: k_, M, Jb, a, b
    Integer :: i, l
    k_ = pert/(2.d0*Lam)
    M = k_/Om**2
    action_phonon = 0.d0
    Do i = 1, nop
       If (s%local_type(i) /= 4) cycle
       Jb = real(Op_V(i,1)%g**2, dp)*4.d0/dtau
       Do l = 1, Ltrot
          a = aimag(s%f(i,l))
          b = aimag(s%f(i,1 + mod(l, Ltrot)))
          action_phonon = action_phonon + M*(b - a)**2/(2.d0*dtau) + dtau*k_*(a + Jb/(4.d0*k_))**2/2.d0
       Enddo
    Enddo
  End Function action_phonon

  Real (Kind=dp) Function action_z2(s)
    Type (Fields), intent(in) :: s
    Integer :: i, l, l1, tau(Ndim, Ltrot), x
    tau = 0
    Do l = 1, Ltrot                    ! tau from the reference site along the matter links
       Do i = 1, nop
          If (kind_(i) == 3) tau(Op_V(i,1)%P(1), l) = nint(real(s%f(i,l)))
       Enddo
       Do while (any(kind_ == 2) .and. any(tau(:,l) == 0))
          Do i = 1, nop
             If (kind_(i) /= 2) cycle
             Associate (a => tau(Op_V(i,1)%P(1), l), b => tau(Op_V(i,1)%P(2), l))
               If (a == 0 .and. b /= 0) a = b*nint(real(s%f(i,l)))
               If (b == 0 .and. a /= 0) b = a*nint(real(s%f(i,l)))
             End associate
          Enddo
       Enddo
    Enddo
    action_z2 = 0.d0
    Do l = 1, Ltrot
       l1 = 1 + mod(l, Ltrot)
       If (any(kind_ == 1)) then
          Do i = 1, nop
             If (kind_(i) /= 1) cycle
             If (.not. (open_time .and. l == Ltrot)) action_z2 = action_z2 - log_weight(pert*g, s%f(i,l), s%f(i,l1))
             x = 0
             If (any(kind_ == 2)) x = tau(Op_V(i,1)%P(1), l)*tau(Op_V(i,1)%P(2), l)
             action_z2 = action_z2 + dtau*pert*J*x*real(s%f(i,l), dp)
          Enddo
          action_z2 = action_z2 + dtau*K*flux(s, l)
       endif
       If (any(kind_ == 2) .and. .not. (open_time .and. l == Ltrot)) then
          Do i = 1, Ndim
             action_z2 = action_z2 - log_weight(pert*h, cmplx(tau(i,l), 0, dp), cmplx(tau(i,l1), 0, dp))
          Enddo
       endif
    Enddo
  End Function action_z2

  Real (Kind=dp) Function log_weight(a, x, y)
    Real (Kind=dp), intent(in) :: a
    Complex (Kind=dp), intent(in) :: x, y
    log_weight = log(merge(cosh(dtau*a), sinh(dtau*a), abs(x - y) < 0.5d0))
  End Function log_weight

  !> Sum over the plaquettes (x,y), (x+1,y), (x+1,y+1), (x,y+1) of the product of their gauge links.
  Real (Kind=dp) Function flux(s, l)
    Type (Fields), intent(in) :: s
    Integer, intent(in) :: l
    Integer :: ix, iy
    flux = 0.d0
    Do ix = 0, 3
       Do iy = 0, 3
          flux = flux + link(s, l, ix, iy, ix+1, iy)*link(s, l, ix+1, iy, ix+1, iy+1)*link(s, l, ix, iy+1, ix+1, iy+1)*link(s, l, ix, iy, ix, iy+1)
       Enddo
    Enddo
  End Function flux

  Real (Kind=dp) Function link(s, l, x1, y1, x2, y2)
    Type (Fields), intent(in) :: s
    Integer, intent(in) :: l, x1, y1, x2, y2
    Integer :: i, a, b
    a = site(x1, y1); b = site(x2, y2)
    Do i = 1, nop
       If (kind_(i) /= 1) cycle
       If ((Op_V(i,1)%P(1) == a .and. Op_V(i,1)%P(2) == b) .or. (Op_V(i,1)%P(1) == b .and. Op_V(i,1)%P(2) == a)) then
          link = real(s%f(i,l), dp); return
       endif
    Enddo
    error stop 'link not found'
  End Function link

  Integer Function site(x, y)
    Use Lattices_v3, only: Lattice, Unit_cell
    Use Predefined_Lattices, only: Predefined_Latt
    Integer, intent(in) :: x, y
    Type (Lattice), save :: Latt
    Type (Unit_cell), save :: Latt_unit
    Integer, allocatable, save :: List(:,:), Invlist(:,:)
    Integer :: nd, i
    Character (len=64) :: lattice_type
    lattice_type = 'Square'
    If (.not. allocated(List)) Call Predefined_Latt(lattice_type, 4, 4, nd, List, Invlist, Latt, Latt_unit)
    site = 0
    Do i = 1, 16
       If (modulo(Latt%list(i,1) - x, 4) == 0 .and. modulo(Latt%list(i,2) - y, 4) == 0) site = i
    Enddo
  End Function site

  Real (Kind=dp) Function rnd()
    state = mod(state*16807_8, 2147483647_8)
    rnd = real(state, dp)/2147483647.d0
  End Function rnd
End Program Exact_delta_s0
