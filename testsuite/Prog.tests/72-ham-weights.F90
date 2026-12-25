! 72-ham-weights (ticket #101, spec #82): the weights of the seven models against an independent value at a fixed configuration.
!
! Every case starts a real model (Alloc_Ham, Ham_set, as main does) with parameters that differ from each other, so a swapped or
! wrongly scaled weight shows. Two kinds of checks:
!  (1) Equal-time scalar observables of ham%Obser at a fixed Green function: a random Gaussian state per flavour,
!      C = <c^dagger_i c_j> = U diag(p) U^dagger (own Gram-Schmidt, p in (0.1, 0.9)), GR = 1 - C^T, the same for every colour.
!      Reference: the documented Hamiltonian term written mode by mode (site, colour, flavour) from the model's documentation
!      (Documentation/Model_classes.tex, Kondo_SUN.tex, LRC.tex, Hubbard_Plain.tex, Spin_Peierls.tex, Z2_Matter.tex) and
!      evaluated with Wick's theorem on single modes, <x1 x2 x3 x4> = <x1x2><x3x4> - <x1x3><x2x4> + <x1x4><x2x3>; the colour
!      sums are explicit loops (the code sums them in closed form). Bonds come from the geometry: positions of the orbitals of
!      the lattice (Predefined_Latt), minimal image, nearest neighbours by distance, interlayer bonds by the z offset.
!  (2) The bosonic weight S0(n, nt, new) of ham%S0 at a fixed field configuration (LRC, Spin_Peierls, Z2_Matter) against
!      W(C') / W(C) of the documented bosonic action, evaluated over the whole configuration (compared as logarithms); fields are identified by their
!      operator in Op_V (sites, |g|), not by the model's field lists.
! Conventions of the observables (the reference follows them; they are the documented terms up to one-body parts):
!  Pot of Hubbard, Plain_Vanilla, LRC is the two-body part of the interaction (at N = 2: U n_up n_dn, V_ij n_i n_j); Plain_Vanilla's Kin is the
!  hopping only (the other models include -mu N); Kondo's Pot is U_c/N (n^c - N/2)^2 + the J term of H_QMC in the constrained
!  form -(J/2N)(D^dag D + D D^dag) + J/4 per site (Kondo_SUN.tex), its Constraint (1/N)(n^f - N/2)^2; Spin_Peierls' Pot is
!  sum_i n_up n_dn without weight. Tolerance |code - ref| <= 1e-10 max(1, |ref|).
! usage: 72-ham-weights <case> [control]   case = Hubbard | Hubbard-mz | Hubbard-SU4 | Hubbard-mz-SU4 | Hubbard-2flavour |
!   Hubbard_Plain_Vanilla | tV | Kondo | Kondo-3x3 | Kondo-SU4 | LRC | LRC-SU4 | LRC-ladder | Spin_Peierls | Z2_Matter. control: the reference uses one coupling of the case times 1.01 (a planted weight defect); the program
!   then succeeds only if every check that depends on that coupling fails and every other check passes.
Program Ham_weights
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main
  Use Predefined_Lattices, only: Predefined_Latt
  Use Lattices_v3, only: Lattice, Unit_cell
  Implicit none
  Type(Fields) :: trial

  Integer, parameter :: dp = Kind(0.d0)
  Real (Kind=dp), parameter :: TOL = 1.d-10, PLANT = 1.01d0
  Character (len=64) :: cas, ctl, lat, ham_name
  Logical :: control
  Integer :: nchecks, nbad, unit_para, L1, L2, NTM
  Real (Kind=dp) :: dtau, pert
  Type (Lattice) :: Lt
  Type (Unit_cell) :: Lu
  Integer, allocatable :: Lst(:,:), Inv(:,:)
  Integer :: Nd
  Real (Kind=dp), allocatable :: pos(:,:)
  Complex (Kind=dp), allocatable :: C(:,:,:), GR(:,:,:)
  Integer :: NS, NFL            ! colours and flavours of the model after Ham_set
  Integer(8) :: seed = 20261208_8
  Real (Kind=dp) :: kp, jm, g          ! Z2_Matter: K, J, g of the reference
  Integer, allocatable :: kind_(:)     ! Z2_Matter: 1 gauge field, 2 matter bond field, 0 other
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif

  Call get_command_argument(1, cas)
  Call get_command_argument(2, ctl)
  control = trim(ctl) == 'control'
  pert = 1.d0
  If (control) pert = PLANT
  nchecks = 0; nbad = 0
  NTM = 2

  Select Case (trim(cas))
  Case ('Hubbard');               Call case_hubbard('')
  Case ('Hubbard-mz');            Call case_hubbard('mz')
  Case ('Hubbard-SU4');           Call case_hubbard('SU4')
  Case ('Hubbard-mz-SU4');        Call case_hubbard('mz-SU4')
  Case ('Hubbard-2flavour');      Call case_hubbard('2flavour')
  Case ('Hubbard_Plain_Vanilla'); Call case_pv()
  Case ('tV');                    Call case_tv()
  Case ('Kondo');                 Call case_kondo(2, 'Bilayer_square', 4)
  Case ('Kondo-3x3');             Call case_kondo(2, 'Bilayer_honeycomb', 3)
  Case ('Kondo-SU4');             Call case_kondo(4, 'Bilayer_square', 4)
  Case ('LRC');                   Call case_lrc(2)
  Case ('LRC-SU4');               Call case_lrc(4)
  Case ('LRC-ladder');            Call case_lrc(2, 'N_leg_ladder')
  Case ('Spin_Peierls');          Call case_sp()
  Case ('Z2_Matter');             Call case_z2()
  Case Default
     Write(*,*) 'usage: 72-ham-weights <case> [control], cases in the header of 72-ham-weights.F90'
     error stop 2
  end Select

  If (nbad == 0) then
     If (control) then
        Write(*,'(A,A,A,I0,A)') 'PASS: 72-ham-weights ', trim(cas), ' control: planted weight detected (', nchecks, ' checks)'
     else
        Write(*,'(A,A,A,I0,A)') 'PASS: 72-ham-weights ', trim(cas), ' (', nchecks, ' checks)'
     endif
  else
     Write(*,'(A,A,A,I0,A,I0)') 'FAIL: 72-ham-weights ', trim(cas), ': ', nbad, ' of ', nchecks
     error stop 1
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

contains

  ! ===================================================================== cases

  Subroutine case_hubbard(variant)
    Character (len=*), intent(in) :: variant   ! '', mz, SU4, mz-SU4, 2flavour (flavours that differ only by the pinning field)
    Logical :: mz
    Real (Kind=dp) :: t, t2, tp, mu, u, u2, ui
    Integer :: i, s, s2, f, f2
    Complex (Kind=dp) :: kin, pot
    t = 0.9d0; t2 = 1.3d0; tp = 0.6d0; mu = 0.25d0; u = 3.1d0; u2 = 5.3d0
    mz = variant(1:min(2, len(variant))) == 'mz'
    If (mz) then
       lat = 'Square'; L1 = 4; L2 = 4
    else
       lat = 'Bilayer_honeycomb'; L1 = 3; L2 = 3
    endif
    Call start_par()
    Write(unit_para,'(2(A,I0),A)') '&VAR_Model_Generic N_SUN = ', merge(2, 4, variant == '' .or. variant == 'mz'), ', N_FL = ', &
         & merge(2, 1, mz .or. variant == '2flavour'), ', Dtau = 0.1, Beta = 0.5, Checkerboard = .false. /'
    If (mz) then
       Write(unit_para,'(A)') '&VAR_Hubbard ham_T = 0.9, Ham_chem = 0.25, Ham_U = 3.1, Mz = .true. /'
    else
       Write(unit_para,'(A)') '&VAR_Hubbard ham_T = 0.9, ham_T2 = 1.3, ham_Tperp = 0.6, Ham_chem = 0.25, Ham_U = 3.1,'
       Write(unit_para,'(A)') ' Ham_U2 = 5.3, Mz = .false. /'
    endif
    Call start_model('Hubbard')
    Call measure()
    kin = hopping(t, t2, tp) - mu*density_all()
    ! two-body part (pairs of different modes of a site) of (U/N) (n - N/2)^2, N all modes, and with Mz of
    ! -(U/2n) [sum_colours (n_1 - n_2)]^2, n colours per flavour: U n_up n_dn for two modes
    pot = 0.d0
    Do i = 1, Nd
       ! bilayer: U on layer 1, U2 on layer 2 (the control perturbs U2); Mz case (square): U everywhere (the control perturbs U)
       ui = merge(merge(u2*pert, u, layer(i) == 2), u*pert, .not. mz)
       Do f = 1, NFL; Do s = 1, NS; Do f2 = 1, NFL; Do s2 = 1, NS
          If (f == f2 .and. s == s2) cycle
          pot = pot + merge(-merge(1, -1, f == f2)*ui/(2.d0*NS), ui/(NS*NFL), mz) &
               &      *ev4(md(i,[s,f]), .true., md(i,[s,f]), .false., md(i,[s2,f2]), .true., md(i,[s2,f2]), .false.)
       Enddo; Enddo; Enddo; Enddo
    Enddo
    Call check('Kin',  obs('Kin', 1),  kin, .false.)
    Call check('Pot',  obs('Pot', 1),  pot, .true.)
    Call check('Part', obs('Part', 1), density_all(), .false.)
    Call check('Ener', obs('Ener', 1), kin + pot, .true.)
    If (NFL == 2) Call check_spin()
    Call check_kin_pair()
  end Subroutine case_hubbard

  !> SpinZ and SpinXY of two flavours (#474): S^z_i = sum_s (n_1s - n_2s), S^+_i = sum_s c^dag_1s c_2s, SpinXY = <S^+ S^- + S^- S^+>;
  !> summed over all pairs at the same distance.
  Subroutine check_spin()
    Complex (Kind=dp), allocatable :: zz(:,:,:), xy(:,:,:)
    Complex (Kind=dp) :: m0
    Integer :: i, j, s, s2, f, f2, ci, cj, oi, oj, k
    Allocate(zz(Lt%N, Lu%Norb, Lu%Norb), xy(Lt%N, Lu%Norb, Lu%Norb))
    zz = 0.d0; xy = 0.d0; m0 = 0.d0
    Do i = 1, Nd
       ci = Lst(i,1); oi = Lst(i,2)
       Do s = 1, NS
          If (oi == 1) m0 = m0 - cc(md(i,[s,1]), md(i,[s,1])) + cc(md(i,[s,2]), md(i,[s,2]))
       Enddo
       Do j = 1, Nd
          cj = Lst(j,1); oj = Lst(j,2); k = Lt%imj(ci, cj)
          Do s = 1, NS; Do s2 = 1, NS
             Do f = 1, 2
                Do f2 = 1, 2
                   zz(k,oi,oj) = zz(k,oi,oj) + merge(1, -1, f == f2) &
                        &       *ev4(md(i,[s,f]), .true., md(i,[s,f]), .false., md(j,[s2,f2]), .true., md(j,[s2,f2]), .false.)
                Enddo
                f2 = 3 - f
                xy(k,oi,oj) = xy(k,oi,oj) + ev4(md(i,[s,f]), .true., md(i,[s,f2]), .false., md(j,[s2,f2]), .true., md(j,[s2,f]), .false.)
             Enddo
          Enddo; Enddo
       Enddo
    Enddo
    If (Obs_eq(2)%File_Latt /= 'SpinZ' .or. Obs_eq(3)%File_Latt /= 'SpinXY' .or. Obs_eq(4)%File_Latt /= 'SpinT') error stop 'order of Obs_eq'
    Do k = 1, Lt%N
       Call check('SpinZ',  Obs_eq(2)%Obs_Latt(k,1,1,Lu%Norb), zz(k,1,Lu%Norb), .false.)
       Call check('SpinXY', Obs_eq(3)%Obs_Latt(k,1,1,Lu%Norb), xy(k,1,Lu%Norb), .false.)
       Call check('SpinT',  Obs_eq(4)%Obs_Latt(k,1,1,Lu%Norb), (zz(k,1,Lu%Norb) + 2.d0*xy(k,1,Lu%Norb))/3.d0, .false.)
    Enddo
    Call check('SpinZ0', Obs_eq(2)%Obs_Latt0(1), m0, .false.)
  end Subroutine check_spin

  !> Predefined_Obs_dimer_kin0_eq, _kin_eq (#474): K_im = sum_{s,f} c^dag_i c_m + h.c.; <K_im> and <K_im K_jn> for four different sites.
  Subroutine check_kin_pair()
    Use Predefined_Obs, only: Predefined_Obs_dimer_kin0_eq, Predefined_Obs_dimer_kin_eq
    Integer, parameter :: b(2,4) = reshape([1,2, 2,1, 3,5, 5,3], [2,4])
    Integer :: s, f, s2, f2, p, q
    Complex (Kind=dp) :: k0, kk, GRC(Nd,Nd,NFL)
    GRC = C
    k0 = 0.d0; kk = 0.d0
    Do f = 1, NFL; Do s = 1, NS
       Do p = 1, 2
          k0 = k0 + cc(md(b(1,p),[s,f]), md(b(2,p),[s,f]))
          Do f2 = 1, NFL; Do s2 = 1, NS; Do q = 3, 4
             kk = kk + ev4(md(b(1,p),[s,f]), .true., md(b(2,p),[s,f]), .false., md(b(1,q),[s2,f2]), .true., md(b(2,q),[s2,f2]), .false.)
          Enddo; Enddo; Enddo
       Enddo
    Enddo; Enddo
    Call check('kin0', Predefined_Obs_dimer_kin0_eq(1, 2, GR, NS, NFL), k0, .false.)
    Call check('kin kin', Predefined_Obs_dimer_kin_eq(1, 2, 3, 5, GR, GRC, NS, NFL), kk, .false.)
  end Subroutine check_kin_pair

  Subroutine case_pv()
    Real (Kind=dp), parameter :: t = 0.9d0, u = 3.7d0
    Integer :: i
    Complex (Kind=dp) :: kin, pot
    lat = 'Square'; L1 = 3; L2 = 4
    Call start_par()
    Write(unit_para,'(A)') '&VAR_Hubbard_Plain_Vanilla ham_T = 0.9, Ham_chem = 0.3, Ham_U = 3.7, Dtau = 0.1, Beta = 0.5 /'
    Call start_model('Hubbard_Plain_Vanilla')
    Call measure()
    kin = hopping(t, t, t)          ! Kin of this model: hopping only (no -mu N)
    pot = 0.d0
    Do i = 1, Nd
       pot = pot + u*pert*ev4(md(i,[1,1]), .true., md(i,[1,1]), .false., md(i,[1,2]), .true., md(i,[1,2]), .false.)
    Enddo
    Call check('Kin',  obs('Kin', 1),  kin, .false.)
    Call check('Pot',  obs('Pot', 1),  pot, .true.)
    Call check('Part', obs('Part', 1), density_all(), .false.)
    Call check('Ener', obs('Ener', 1), kin + pot, .true.)
  end Subroutine case_pv

  Subroutine case_tv()
    Real (Kind=dp) :: t, t2, tp, mu, v, v2, vp, vb
    Integer :: i, j
    Complex (Kind=dp) :: kin, pot
    t = 0.9d0; t2 = 1.2d0; tp = 0.7d0; mu = 0.2d0; v = 1.3d0; v2 = 0.8d0; vp = 0.5d0*pert
    lat = 'Bilayer_square'; L1 = 4; L2 = 4
    Call start_par()
    Write(unit_para,'(A)') '&VAR_Model_Generic N_SUN = 3, N_FL = 1, Dtau = 0.1, Beta = 0.5, Checkerboard = .false. /'
    Write(unit_para,'(A)') '&VAR_tV ham_T = 0.9, ham_T2 = 1.2, ham_Tperp = 0.7, Ham_chem = 0.2, ham_V = 1.3, ham_V2 = 0.8,'
    Write(unit_para,'(A)') ' ham_Vperp = 0.5 /'
    Call start_model('tV')
    Call measure()
    kin = hopping(t, t2, tp) - mu*density_all()
    ! H_V = sum_b -(V_b / N) b_b^2, b_b = sum_sigma c^dag_i c_j + h.c. (Model_classes.tex, same sign as the hopping)
    pot = 0.d0
    Do i = 1, Nd
       Do j = i + 1, Nd
          vb = 0.d0
          If (is_nn(i, j)) vb = merge(v, v2, layer(i) == 1)
          If (is_perp(i, j)) vb = vp
          If (vb /= 0.d0) pot = pot - vb/NS*bond_sq(i, j)
       Enddo
    Enddo
    Call check('Kin',  obs('Kin', 1),  kin, .false.)
    Call check('Pot',  obs('Pot', 1),  pot, .true.)
    Call check('Part', obs('Part', 1), density_all(), .false.)
    Call check('Ener', obs('Ener', 1), kin + pot, .true.)
  end Subroutine case_tv

  Subroutine case_kondo(n_col, lattice_name, L)
    Integer, intent(in) :: n_col, L
    Character (len=*), intent(in) :: lattice_name
    Real (Kind=dp) :: t, mu, uc, jk
    Integer :: i, s, s2, ic, if_, nc
    Complex (Kind=dp) :: kin, pot, con, z
    t = 0.9d0; mu = 0.15d0; uc = 1.7d0; jk = 1.9d0*pert
    lat = lattice_name; L1 = L; L2 = L
    Call start_par()
    Write(unit_para,'(A,I0,A)') '&VAR_Model_Generic N_SUN = ', n_col, ', N_FL = 1, Dtau = 0.1, Beta = 0.5, Checkerboard = .false. /'
    Write(unit_para,'(A)') '&VAR_Kondo ham_T = 0.9, Ham_chem = 0.15, Ham_Uc = 1.7, ham_Uf = 2.3, Ham_JK = 1.9 /'
    Call start_model('Kondo')
    Call measure()
    ! hopping and chemical potential on the conduction layer (z = 0) only (Kondo_SUN.tex)
    kin = hopping(t, 0.d0, 0.d0)
    pot = 0.d0; con = 0.d0
    Do i = 1, Nd
       If (layer(i) == 1) kin = kin - mu*density_site(i)
    Enddo
    nc = 0
    Do ic = 1, Nd
       If (layer(ic) /= 1) cycle
       if_ = partner(ic)
       nc = nc + 1
       pot = pot + uc/NS*sq_dev(ic) + jk/4.d0
       z = 0.d0
       Do s = 1, NS
          Do s2 = 1, NS
             ! D^dag D + D D^dag, D^dag = sum_s c^dag_s f_s
             z = z + ev4(md(ic,[s,1]), .true., md(if_,[s,1]), .false., md(if_,[s2,1]), .true., md(ic,[s2,1]), .false.) &
                  &+ ev4(md(if_,[s,1]), .true., md(ic,[s,1]), .false., md(ic,[s2,1]), .true., md(if_,[s2,1]), .false.)
          Enddo
       Enddo
       pot = pot - jk/(2.d0*NS)*z
       con = con + sq_dev(if_)/NS
    Enddo
    Call check('Kin',        obs('Kin', 1),        kin, .false.)
    Call check('Pot',        obs('Pot', 1),        pot, .true.)
    Call check('Part',       obs('Part', 1),       density_all(), .false.)
    Call check('Ener',       obs('Ener', 1),       kin + pot, .true.)
    Call check('Constraint', obs('Constraint', 1), con, .false.)
  end Subroutine case_kondo

  Subroutine case_lrc(n_col, lattice)
    Integer, intent(in) :: n_col
    Character(*), intent(in), optional :: lattice     ! default honeycomb
    Real (Kind=dp) :: t, mu, u, alpha, dmin, d
    Real (Kind=dp), allocatable :: V(:,:), Vi(:,:), phi(:,:)
    Integer :: i, j, n, nt, k, s, s2
    Integer, allocatable :: site(:)
    Complex (Kind=dp) :: kin, pot
    Real (Kind=dp) :: new, x_old, x_new
    t = 0.9d0; mu = 0.35d0; u = 3.d0; alpha = 0.3d0*pert
    lat = 'Honeycomb'; L1 = 3; L2 = 3
    If (present(lattice)) then
       lat = lattice; L1 = 4
    endif
    Call start_par()
    Write(unit_para,'(A,I0,A)') '&VAR_Model_Generic N_SUN = ', n_col, ', N_FL = 1, Dtau = 0.1, Beta = 0.5, Checkerboard = .false. /'
    Write(unit_para,'(A)') '&VAR_LRC ham_T = 0.9, ham_Tperp = 0.9, Ham_chem = 0.35, Ham_U = 3.0, ham_alpha = 0.3 /'
    Call start_model('LRC')
    ! V_ij = U (i = j), U alpha d_min / ||r_i - r_j|| (minimal image) otherwise; d_min the smallest orbital distance (LRC.tex)
    allocate(V(Nd,Nd), Vi(Nd,Nd))
    dmin = huge(1.d0)
    Do i = 1, Nd
       Do j = 1, Nd
          If (i /= j) dmin = min(dmin, dist(i, j))
       Enddo
    Enddo
    Do i = 1, Nd
       Do j = 1, Nd
          V(i,j) = u
          If (i /= j) V(i,j) = u*alpha*dmin/dist(i, j)
       Enddo
    Enddo
    Call measure()
    kin = hopping(t, t, t) - mu*density_all()
    pot = 0.d0
    Do i = 1, Nd
       ! two-body part of (1/N) sum_ij (n_i - N/2) V_ij (n_j - N/2)
       Do s = 1, NS
          Do s2 = 1, NS
             If (s /= s2) pot = pot + V(i,i)/NS*ev4(md(i,[s,1]), .true., md(i,[s,1]), .false., md(i,[s2,1]), .true., md(i,[s2,1]), .false.)
          Enddo
       Enddo
       Do j = i + 1, Nd
          pot = pot + 2.d0*V(i,j)/NS*nn_corr(i, j)
       Enddo
    Enddo
    Call check('Kin',  obs('Kin', 1),  kin, .false.)
    Call check('Pot',  obs('Pot', 1),  pot, .true.)
    Call check('Part', obs('Part', 1), density_all(), .false.)
    Call check('Ener', obs('Ener', 1), kin + pot, .true.)
    ! bosonic weight W_B = exp(-N dtau / 4 sum_ij phi_i V^-1_ij phi_j) per slice (LRC.tex); field n acts on site P(1) of Op_V(n)
    Vi = inverse(V)
    Call make_fields()
    allocate(site(size(Op_V,1)), phi(Nd, Ltrot))
    Do n = 1, size(Op_V,1)
       site(n) = Op_V(n,1)%P(1)
    Enddo
    Do nt = 1, Ltrot
       Do n = 1, size(Op_V,1)
          trial%f(n,nt) = cmplx(2.d0*rnd() - 1.d0, 0.d0, dp)
       Enddo
    Enddo
    Do k = 1, 4
       n = 1 + mod(5*k, size(Op_V,1)); nt = 1 + mod(k, Ltrot); new = 2.d0*rnd() - 1.d0
       phi = 0.d0
       Do i = 1, size(Op_V,1)
          phi(site(i), nt) = real(trial%f(i,nt), dp)
       Enddo
       x_old = dot_product(phi(:,nt), matmul(Vi, phi(:,nt)))
       phi(site(n), nt) = new
       x_new = dot_product(phi(:,nt), matmul(Vi, phi(:,nt)))
       Call check('log S0', cmplx(log(ham%S0(trial, n, nt, cmplx(new, 0.d0, dp))), 0.d0, dp), &
            &     cmplx(-NS*dtau/4.d0*(x_new - x_old), 0.d0, dp), .true.)
    Enddo
  end Subroutine case_lrc

  Subroutine case_sp()
    Real (Kind=dp) :: jx, jy, lambda, omega0, kk, mm, jb, s_old, s_new
    Complex (Kind=dp) :: pot, phx, phy, new
    Integer :: i, n, nt
    Logical, allocatable :: xb(:)
    jx = 1.1d0; jy = 0.7d0; lambda = 0.4d0*pert; omega0 = 0.6d0
    lat = 'Square'; L1 = 4; L2 = 4
    Call start_par()
    Write(unit_para,'(A)') '&VAR_Model_Generic N_SUN = 2, N_FL = 1, Dtau = 0.1, Beta = 0.5, Checkerboard = .false. /'
    Write(unit_para,'(A)') '&VAR_Spin_Peierls Ham_Jx = 1.1, Ham_Jy = 0.7, Ham_U = 1.3, Ham_Lambda = 0.4, Ham_Omega0 = 0.6 /'
    Call start_model('Spin_Peierls')
    Call make_fields()
    ! phonon fields: operators of type 4 on a bond; orientation from the positions of the two sites
    allocate(xb(size(Op_V,1)))
    Do n = 1, size(Op_V,1)
       xb(n) = .false.
       If (Op_V(n,1)%type == 4) xb(n) = abs(pos(Op_V(n,1)%P(1),2) - pos(Op_V(n,1)%P(2),2)) < 1.d-8
       Do nt = 1, Ltrot
          trial%f(n,nt) = cmplx(real(1 + mod(n + nt, 2), dp)*merge(1.d0, -1.d0, mod(n, 3) == 0), 0.d0, dp)
          If (Op_V(n,1)%type == 4) trial%f(n,nt) = cmplx(1.d0, 2.d0*rnd() - 1.d0, dp)
       Enddo
    Enddo
    Call measure()
    pot = 0.d0
    Do i = 1, Nd
       pot = pot + ev4(md(i,[1,1]), .true., md(i,[1,1]), .false., md(i,[2,1]), .true., md(i,[2,1]), .false.)
    Enddo
    phx = 0.d0; phy = 0.d0
    Do n = 1, size(Op_V,1)
       If (Op_V(n,1)%type /= 4) cycle
       If (xb(n)) then
          phx = phx + aimag(trial%f(n,NTM))
       else
          phy = phy + aimag(trial%f(n,NTM))
       endif
    Enddo
    Call check('Pot',     obs('Pot', 1),  pot, .false.)
    Call check('Part',    obs('Part', 1), density_all(), .false.)
    Call check('PhiXY_x', obs('PhiXY', 1), phx/(L1*L2), .false.)
    Call check('PhiXY_y', obs('PhiXY', 2), phy/(L1*L2), .false.)
    ! S_phi = sum_{b,tau} dtau [ M/2 ((phi_{tau+1} - phi_tau)/dtau)^2 + k/2 (phi + J_b/(4k))^2 ], k = 1/(2 lambda),
    ! M = k / omega0^2 (Spin_Peierls.tex), periodic in tau
    kk = 1.d0/(2.d0*lambda); mm = kk/omega0**2
    Do n = 1, size(Op_V,1)          ! every phonon field (x and y bonds), on varying slices
       If (Op_V(n,1)%type /= 4) cycle
       nt = 1 + mod(n, Ltrot)
       jb = merge(jx, jy, xb(n))
       new = cmplx(1.d0, 2.d0*rnd() - 1.d0, dp)
       s_old = phonon_action(n, jb, kk, mm)
       Call swap_field(n, nt, new)
       s_new = phonon_action(n, jb, kk, mm)
       Call swap_field(n, nt, new)                      ! back to the old configuration
       Call check('log S0', cmplx(log(ham%S0(trial, n, nt, new)), 0.d0, dp), cmplx(-(s_new - s_old), 0.d0, dp), .true.)
    Enddo
  end Subroutine case_sp

  Subroutine case_z2()
    Real (Kind=dp) :: tz2, tm
    Integer, allocatable :: tau(:,:)
    Integer :: n, nt, i, k, nplaq
    Complex (Kind=dp) :: fl1, fl2
    Real (Kind=dp) :: w_old, w_new
    Integer :: f_old, f_new
    tz2 = 0.8d0; tm = 1.0d0; kp = 0.7d0*pert; jm = 0.6d0; g = 0.9d0
    lat = 'Square'; L1 = 4; L2 = 4
    Call start_par()
    Write(unit_para,'(A)') '&VAR_Model_Generic N_SUN = 2, N_FL = 1 /'
    Write(unit_para,'(A)') '&VAR_Z2_Matter ham_T = 1.0, ham_TZ2 = 0.8, Ham_chem = 0.1, Ham_U = 0.0, Ham_J = 0.6, Ham_K = 0.7,'
    Write(unit_para,'(A)') ' Ham_h = 1.1, Ham_g = 0.9, Dtau = 0.1, Beta = 0.5 /'
    Call start_model('Z2_Matter')
    Call make_fields()
    ! kind_: 1 gauge sigma (two sites, |g| = dtau t_Z2), 2 matter bond mu (two sites, |g| = dtau t), 0 other
    allocate(kind_(size(Op_V,1)), tau(Nd, Ltrot))
    Do n = 1, size(Op_V,1)
       kind_(n) = 0
       If (Op_V(n,1)%N == 2) then
          If (abs(abs(Op_V(n,1)%g) - dtau*tz2) < 1.d-12) kind_(n) = 1
          If (abs(abs(Op_V(n,1)%g) - dtau*tm)  < 1.d-12) kind_(n) = 2
       endif
    Enddo
    If (count(kind_ == 1) /= 2*Nd .or. count(kind_ == 2) /= 2*Nd) error stop 'Z2: field identification failed'
    ! random gauge fields; matter bonds mu_ij = tau_i tau_j of random tau (zero flux by construction); others +1
    Do nt = 1, Ltrot
       Do i = 1, Nd
          tau(i,nt) = merge(1, -1, rnd() < 0.5d0)
       Enddo
       Do n = 1, size(Op_V,1)
          trial%f(n,nt) = (1.d0, 0.d0)
          If (kind_(n) == 1 .and. rnd() < 0.5d0) trial%f(n,nt) = (-1.d0, 0.d0)
          If (kind_(n) == 2) trial%f(n,nt) = cmplx(tau(Op_V(n,1)%P(1),nt)*tau(Op_V(n,1)%P(2),nt), 0, dp)
       Enddo
    Enddo
    Call measure()
    fl1 = 0.d0; fl2 = 0.d0
    Do i = 1, Nd
       fl1 = fl1 + plaquette(i, NTM, 1)
       fl2 = fl2 + plaquette(i, NTM, 2)
    Enddo
    Call check('Part',   obs('Part', 1), density_all(), .false.)
    Call check('Flux_1', obs('Flux', 1), fl1, .false.)
    Call check('Flux_2', obs('Flux', 2), fl2, .false.)
    ! gauge weight of H_I (Z2_Matter.tex): prod_{b,tau} <s_{tau+1}| e^{dtau g sigma^x} |s_tau> (cosh equal, sinh else)
    ! x exp(-dtau sum_tau [K sum_plaq prod sigma + J sum_b mu sigma])
    nplaq = 0
    Do k = 1, 8
       n = 0
       Do i = 1 + mod(11*k, size(Op_V,1)), size(Op_V,1)
          If (kind_(i) == 1) then
             n = i; exit
          endif
       Enddo
       If (n == 0) cycle
       nt = 1 + mod(2*k, Ltrot)
       w_old = gauge_logw(); f_old = flux_sum(nt)
       trial%f(n,nt) = -trial%f(n,nt)
       w_new = gauge_logw(); f_new = flux_sum(nt)
       trial%f(n,nt) = -trial%f(n,nt)
       nplaq = nplaq + 1
       ! the control perturbs K: only flips that change the flux of slice nt depend on it
       Call check('log S0', cmplx(log(ham%S0(trial, n, nt, -trial%f(n,nt))), 0.d0, dp), cmplx(w_new - w_old, 0.d0, dp), &
            &     f_new /= f_old)
    Enddo
    If (nplaq < 4) error stop 'Z2: too few gauge flips'
  end Subroutine case_z2

  ! ===================================================================== Z2_Matter helpers

  Real (Kind=dp) function gauge_logw()
    Integer :: b, t1, i2
    gauge_logw = 0.d0
    Do t1 = 1, Ltrot
       Do b = 1, size(Op_V,1)
          If (kind_(b) /= 1) cycle
          If (trial%i(b,t1) == trial%i(b, 1 + mod(t1, Ltrot))) then
             gauge_logw = gauge_logw + log(cosh(dtau*g))
          else
             gauge_logw = gauge_logw + log(sinh(dtau*g))
          endif
          gauge_logw = gauge_logw - dtau*jm*trial%i(b,t1)*trial%i(bond_field(Op_V(b,1)%P(1), Op_V(b,1)%P(2), 2), t1)
       Enddo
       Do i2 = 1, Nd
          gauge_logw = gauge_logw - dtau*kp*plaquette(i2, t1, 1)
       Enddo
    Enddo
  end function gauge_logw
  Integer function flux_sum(t1)
    Integer, intent(in) :: t1
    Integer :: i
    flux_sum = 0
    Do i = 1, Nd
       flux_sum = flux_sum + plaquette(i, t1, 1)
    Enddo
  end function flux_sum

  Integer function bond_field(i1, i2, kd)
    Integer, intent(in) :: i1, i2, kd
    Integer :: b
    Do b = 1, size(Op_V,1)
       If (kind_(b) == kd .and. ((Op_V(b,1)%P(1) == i1 .and. Op_V(b,1)%P(2) == i2) .or. &
            &                    (Op_V(b,1)%P(1) == i2 .and. Op_V(b,1)%P(2) == i1))) then
          bond_field = b; return
       endif
    Enddo
    error stop 'Z2: bond without field'
  end function bond_field
  ! product of the fields of kind kd around the plaquette with lower left corner i
  Integer function plaquette(i, t1, kd)
    Integer, intent(in) :: i, t1, kd
    Integer :: ix, iy, iy_
    ix = site_at(i, 1, 0); iy = site_at(i, 0, 1); iy_ = site_at(i, 1, 1)
    plaquette = trial%i(bond_field(i, ix, kd), t1)*trial%i(bond_field(ix, iy_, kd), t1)* &
         &      trial%i(bond_field(iy, iy_, kd), t1)*trial%i(bond_field(i, iy, kd), t1)
  end function plaquette

  ! ===================================================================== set-up

  Subroutine start_par()
    Open(newunit=unit_para, file='parameters', status='replace', action='write')
    Write(unit_para,'(A,A,A,I0,A,I0)') '&VAR_lattice Lattice_type = "', trim(lat), '", L1 = ', L1, ', L2 = ', L2
    Write(unit_para,'(A)') '/'
  end Subroutine start_par

  Subroutine start_model(name)
    Character (len=*), intent(in) :: name
    Integer :: i, nf, k
    Complex (Kind=dp), allocatable :: X(:,:)
    Real (Kind=dp) :: p
    Close(unit_para)
    dtau = 0.1d0
    ham_name = name
    Call Alloc_Ham(ham_name)
    Call ham%Ham_set()
    Call Validate_Ham_Variables()
    Call Setup_flavor_map()
    Call ham%Alloc_obs(0)
    Call ham%Init_obs(0)
    NS = N_SUN; NFL = N_FL
    ! own copy of the lattice for the geometry of the reference
    Call Predefined_Latt(lat, L1, L2, Nd, Lst, Inv, Lt, Lu)
    If (Nd /= Ndim) error stop 'lattice size differs from Ndim'
    allocate(pos(Nd,3))
    pos = 0.d0
    Do i = 1, Nd
       pos(i,1:2) = Lst_cell_pos(i)
       pos(i,1:2) = pos(i,1:2) + Lu%Orb_pos_p(Lst(i,2),1:2)
       If (size(Lu%Orb_pos_p,2) > 2) pos(i,3) = Lu%Orb_pos_p(Lst(i,2),3)
    Enddo
    ! random Gaussian state per flavour, the same for every colour
    allocate(C(Nd,Nd,NFL), GR(Nd,Nd,NFL), X(Nd,Nd))
    Do nf = 1, NFL
       Do i = 1, Nd
          Do k = 1, Nd
             X(k,i) = cmplx(rnd() - 0.5d0, rnd() - 0.5d0, dp)
          Enddo
       Enddo
       Call gram_schmidt(X)
       C(:,:,nf) = 0.d0
       Do k = 1, Nd
          p = 0.1d0 + 0.8d0*rnd()
          Do i = 1, Nd
             C(i,:,nf) = C(i,:,nf) + p*conjg(X(i,k))*X(:,k)   ! <c^dag_i c_j> = sum_k p_k conj(u_ik) u_jk
          Enddo
       Enddo
       GR(:,:,nf) = -transpose(C(:,:,nf))
       Do i = 1, Nd
          GR(i,i,nf) = GR(i,i,nf) + 1.d0
       Enddo
    Enddo
  end Subroutine start_model

  Function Lst_cell_pos(i) result(r)
    Integer, intent(in) :: i
    Real (Kind=dp) :: r(2)
    r = Lt%list(Lst(i,1),1)*Lt%a1_p(1:2) + Lt%list(Lst(i,1),2)*Lt%a2_p(1:2)
  end Function Lst_cell_pos

  Subroutine make_fields()
    Integer :: n
    Call trial%make(size(Op_V,1), Ltrot)
    Do n = 1, size(Op_V,1)
       trial%local_type(n) = Op_V(n,1)%type
       trial%local_protocol(n) = Op_V(n,1)%flip_protocol
    Enddo
  end Subroutine make_fields

  Subroutine measure()
    Call ham%Obser(trial, Obs_scal, Obs_local, Obs_eq, GR, (1.d0, 0.d0), NTM, 1.d0)
  end Subroutine measure

  Complex (Kind=dp) function obs(name, comp)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: comp
    Integer :: k
    Do k = 1, size(Obs_scal)
       If (trim(Obs_scal(k)%File_Vec) == name) then
          obs = Obs_scal(k)%Obs_vec(comp)/Obs_scal(k)%N
          return
       endif
    Enddo
    Write(*,*) 'no scalar observable ', name
    error stop 2
  end function obs

  Subroutine check(name, code, ref, dep)
    Character (len=*), intent(in) :: name
    Complex (Kind=dp), intent(in) :: code, ref
    Logical, intent(in) :: dep       ! depends on the coupling that the control perturbs
    Real (Kind=dp) :: d
    Logical :: ok
    nchecks = nchecks + 1
    d = abs(code - ref)/max(1.d0, abs(ref))
    ok = d <= TOL
    Write(*,'(A,A12,2ES24.15,A,ES10.2,A,L1)') '  ', name, real(code), real(ref), '  rel ', d, '  ok ', ok
    If (control .and. dep) then
       If (ok .or. d < 1.d3*TOL) nbad = nbad + 1     ! the planted weight must be seen
    elseif (.not. ok) then
       nbad = nbad + 1
    endif
  end Subroutine check

  ! ===================================================================== geometry

  Function min_image(i, j) result(r)
    Integer, intent(in) :: i, j
    Real (Kind=dp) :: r(3), x(3), best
    Integer :: n1, n2
    best = huge(1.d0)
    Do n1 = -2, 2
       Do n2 = -2, 2
          If (lat == 'N_leg_ladder' .and. n2 /= 0) cycle       ! open across the legs
          x = pos(j,:) - pos(i,:)
          x(1:2) = x(1:2) + n1*Lt%L1_p(1:2) + n2*Lt%L2_p(1:2)
          If (norm2(x) < best - 1.d-10) then
             best = norm2(x); r = x
          endif
       Enddo
    Enddo
  end Function min_image

  Real (Kind=dp) function dist(i, j)
    Integer, intent(in) :: i, j
    Real (Kind=dp) :: r(3)
    ! Not norm2(min_image(i, j)): nvfortran gets a wrong descriptor for an array-valued function result passed straight in as
    ! an argument (nvhpc 25.5, found with gdb: a bad read inside the callee; the same call died with "Unsupported type ...
    ! for norm2" on nvhpc 25.5/26.11 and PGI 24.9). A variable is fine. KNOWN_ISSUES MG8.
    r = min_image(i, j)
    dist = norm2(r)
  end function dist

  Integer function layer(i)
    Integer, intent(in) :: i
    layer = 1
    If (pos(i,3) < -0.5d0) layer = 2
  end function layer

  ! in-plane nearest neighbours of the same layer (distance of the closest in-plane pair)
  Logical function is_nn(i, j)
    Integer, intent(in) :: i, j
    Real (Kind=dp) :: r(3)
    r = min_image(i, j)
    is_nn = abs(r(3)) < 1.d-8 .and. abs(norm2(r) - dnn()) < 1.d-8
  end function is_nn

  Logical function is_perp(i, j)
    Integer, intent(in) :: i, j
    Real (Kind=dp) :: r(3)
    r = min_image(i, j)
    is_perp = norm2(r(1:2)) < 1.d-8 .and. abs(abs(r(3)) - 1.d0) < 1.d-8
  end function is_perp

  Real (Kind=dp) function dnn()
    Integer :: j
    Real (Kind=dp) :: r(3)
    dnn = huge(1.d0)
    Do j = 2, Nd
       r = min_image(1, j)
       If (abs(r(3)) < 1.d-8) dnn = min(dnn, norm2(r))
    Enddo
  end function dnn

  Integer function partner(i)          ! the orbital straight below i (other layer)
    Integer, intent(in) :: i
    Integer :: j
    Do j = 1, Nd
       If (is_perp(i, j)) then
          partner = j; return
       endif
    Enddo
    error stop 'no partner orbital'
  end function partner

  Integer function site_at(i, d1, d2)   ! the site at r_i + d1 a1 + d2 a2
    Integer, intent(in) :: i, d1, d2
    Integer :: j
    Real (Kind=dp) :: r(3), w(3)
    w = 0.d0; w(1:2) = d1*Lt%a1_p(1:2) + d2*Lt%a2_p(1:2)
    Do j = 1, Nd
       r = min_image(i, j)
       If (norm2(r - w) < 1.d-8) then
          site_at = j; return
       endif
    Enddo
    error stop 'site_at: not found'
  end function site_at

  ! ===================================================================== Wick on single modes

  Integer function md(i, sf)          ! mode of site i, colour sf(1), flavour sf(2)
    Integer, intent(in) :: i, sf(2)
    md = i + Nd*(sf(1) - 1) + Nd*NS*(sf(2) - 1)
  end function md

  Complex (Kind=dp) function cc(a, b)  ! <c^dag_a c_b>
    Integer, intent(in) :: a, b
    Integer :: ia, ib, ra, rb
    ia = mod(a - 1, Nd) + 1; ib = mod(b - 1, Nd) + 1
    ra = (a - 1)/Nd; rb = (b - 1)/Nd    ! colour and flavour together
    cc = 0.d0
    If (ra == rb) cc = C(ia, ib, ra/NS + 1)
  end function cc

  Complex (Kind=dp) function pr(a, da, b, db)   ! contraction <x_a x_b>, d = .true. for c^dag
    Integer, intent(in) :: a, b
    Logical, intent(in) :: da, db
    pr = 0.d0
    If (da .and. .not. db) pr = cc(a, b)
    If (.not. da .and. db) then
       pr = -cc(b, a)
       If (a == b) pr = pr + 1.d0
    endif
  end function pr

  Complex (Kind=dp) function ev4(a, da, b, db, c_, dc, d, dd)
    Integer, intent(in) :: a, b, c_, d
    Logical, intent(in) :: da, db, dc, dd
    ev4 = pr(a,da,b,db)*pr(c_,dc,d,dd) - pr(a,da,c_,dc)*pr(b,db,d,dd) + pr(a,da,d,dd)*pr(b,db,c_,dc)
  end function ev4

  Complex (Kind=dp) function density_site(i)
    Integer, intent(in) :: i
    Integer :: s, f
    density_site = 0.d0
    Do f = 1, NFL
       Do s = 1, NS
          density_site = density_site + cc(md(i,[s,f]), md(i,[s,f]))
       Enddo
    Enddo
  end function density_site

  Complex (Kind=dp) function density_all()
    Integer :: i
    density_all = 0.d0
    Do i = 1, Nd
       density_all = density_all + density_site(i)
    Enddo
  end function density_all

  Complex (Kind=dp) function nn_corr(i, j)   ! <n_i n_j>, n = sum over colours and flavours
    Integer, intent(in) :: i, j
    Integer :: s, f, s2, f2
    nn_corr = 0.d0
    Do f = 1, NFL
       Do s = 1, NS
          Do f2 = 1, NFL
             Do s2 = 1, NS
                nn_corr = nn_corr + ev4(md(i,[s,f]), .true., md(i,[s,f]), .false., md(j,[s2,f2]), .true., md(j,[s2,f2]), .false.)
             Enddo
          Enddo
       Enddo
    Enddo
  end function nn_corr

  Complex (Kind=dp) function sq_dev(i)       ! <(n_i - N/2)^2> (flavour 1)
    Integer, intent(in) :: i
    sq_dev = nn_corr(i, i) - NS*density_site(i) + NS*NS/4.d0
  end function sq_dev

  ! sum over bonds -t_b <c^dag_i c_j + c^dag_j c_i>, all colours and flavours; t in layer 1, t2 in layer 2, tp between layers
  Complex (Kind=dp) function hopping(t, t2, tp)
    Real (Kind=dp), intent(in) :: t, t2, tp
    Integer :: i, j, s, f
    Real (Kind=dp) :: tb
    hopping = 0.d0
    Do i = 1, Nd
       Do j = i + 1, Nd
          tb = 0.d0
          If (is_nn(i, j)) tb = merge(t, t2, layer(i) == 1)
          If (is_perp(i, j)) tb = tp
          If (tb == 0.d0) cycle
          Do f = 1, NFL
             Do s = 1, NS
                hopping = hopping - tb*(cc(md(i,[s,f]), md(j,[s,f])) + cc(md(j,[s,f]), md(i,[s,f])))
             Enddo
          Enddo
       Enddo
    Enddo
  end function hopping

  Complex (Kind=dp) function bond_sq(i, j)   ! <b^2>, b = sum_s c^dag_i c_j + c^dag_j c_i (flavour 1)
    Integer, intent(in) :: i, j
    Integer :: s, s2, p, q
    Integer :: e(2,2)
    e = reshape([i, j, j, i], [2, 2])
    bond_sq = 0.d0
    Do s = 1, NS
       Do s2 = 1, NS
          Do p = 1, 2
             Do q = 1, 2
                bond_sq = bond_sq + ev4(md(e(1,p),[s,1]), .true., md(e(2,p),[s,1]), .false., &
                     &                  md(e(1,q),[s2,1]), .true., md(e(2,q),[s2,1]), .false.)
             Enddo
          Enddo
       Enddo
    Enddo
  end function bond_sq

  ! ===================================================================== Spin_Peierls helpers

  Real (Kind=dp) function phonon_action(n, jb, kk, mm)  ! the part of S_phi that contains field n
    Integer, intent(in) :: n
    Real (Kind=dp), intent(in) :: jb, kk, mm
    Integer :: t1
    Real (Kind=dp) :: p0, p1
    phonon_action = 0.d0
    Do t1 = 1, Ltrot
       p0 = aimag(trial%f(n,t1)); p1 = aimag(trial%f(n, 1 + mod(t1, Ltrot)))
       phonon_action = phonon_action + dtau*(mm/2.d0*((p1 - p0)/dtau)**2 + kk/2.d0*(p0 + jb/(4.d0*kk))**2)
    Enddo
  end function phonon_action

  Subroutine swap_field(n, nt, z)
    Integer, intent(in) :: n, nt
    Complex (Kind=dp), intent(inout) :: z
    Complex (Kind=dp) :: tmp
    tmp = trial%f(n,nt); trial%f(n,nt) = z; z = tmp
  end Subroutine swap_field

  ! ===================================================================== numerics

  Real (Kind=dp) function rnd()        ! own LCG (Knuth MMIX), independent of the code's generator
    seed = seed*6364136223846793005_8 + 1442695040888963407_8
    rnd = real(ishft(seed, -11), dp)/2.d0**53
  end function rnd

  Subroutine gram_schmidt(X)
    Complex (Kind=dp), intent(inout) :: X(:,:)
    Integer :: k, l
    Do k = 1, size(X,2)
       Do l = 1, k - 1
          X(:,k) = X(:,k) - dot_product(X(:,l), X(:,k))*X(:,l)
       Enddo
       X(:,k) = X(:,k)/sqrt(real(dot_product(X(:,k), X(:,k)), dp))
    Enddo
  end Subroutine gram_schmidt

  Function inverse(A) result(B)        ! Gauss-Jordan with partial pivoting
    Real (Kind=dp), intent(in) :: A(:,:)
    Real (Kind=dp) :: B(size(A,1),size(A,1)), M(size(A,1),2*size(A,1)), row(2*size(A,1))
    Integer :: n, k, p
    n = size(A,1)
    M = 0.d0; M(:,1:n) = A
    Do k = 1, n
       M(k,n+k) = 1.d0
    Enddo
    Do k = 1, n
       p = k - 1 + maxloc(abs(M(k:n,k)), 1)
       row = M(k,:); M(k,:) = M(p,:); M(p,:) = row
       M(k,:) = M(k,:)/M(k,k)
       Do p = 1, n
          If (p /= k) M(p,:) = M(p,:) - M(p,k)*M(k,:)
       Enddo
    Enddo
    B = M(:,n+1:2*n)
  end Function inverse

end Program Ham_weights
