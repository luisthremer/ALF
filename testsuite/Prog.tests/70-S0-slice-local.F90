! Probe of the declaration S0_slice_local (ADR 0010) against the model's actual ham%S0.
! Usage: 70-S0-slice-local <Hamiltonian name> [own_S0|base_S0]   (one ctest per entry of Prog/Hamiltonians.list; CMakeLists.txt
! passes own_S0 when the model's source binds its own S0).
!
! A model that declares S0_slice_local = .true. promises: ham%S0(b,nt,Hs_new) depends on no field of slice nt other than
! field b. The device vertex-block pass relies on it: it computes the S0 ratios of all vertices of a slice from the
! fields at the start of the pass (up-front order) instead of after each earlier update (sequential order).
! The probe takes N_CONF random field configurations and three slices; for every ordered pair (a, b) of fields of one
! slice (all pairs) it proposes Hs_b
! for b, then compares S0(b, nt, Hs_b) before and after field a is changed to a proposal of its own. The two numbers are
! the S0 ratio of b in the up-front and in the sequential order. A model that declares itself slice-local and shows a
! difference (relative > 1e-12) fails. A model that declares .false. passes either way (the safe default); the program
! reports how many coupled pairs it saw, so a declaration .false. on a model with no coupling is visible in the log.
! Model parameters: the built-in defaults (as 36-Ham-smoke), except nonzero phonon and exchange couplings for
! Spin_Peierls and continuous fields for Hubbard, without which their S0 is 1. The program also counts the S0 ratios
! that differ from 1, so that a pass on an S0 that is 1 everywhere is visible. A probe is data-dependent: it can miss a coupling that appears only for some
! field values or parameters (ADR 0010).
! Planted defect (ADR 0010): declare Z2_Matter slice-local in its Ham_set; this program must then fail for Z2_Matter.
Program Test_S0_slice_local
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main
  Use Fields_mod, only: Fields_init
  Use Random_Wrap, only: legacy_rng_t
  Implicit None
  Type(Fields) :: trial

  Integer, parameter :: dp = Kind(0.d0)
  Integer, parameter :: N_CONF = 3         ! random field configurations
  Real (Kind=dp), parameter :: TOL = 1.d-12
  Character (len=64) :: name, s0_kind
  Type(legacy_rng_t) :: rng
  Integer :: unit_para, nop, n, k, nt, it, a, b, iconf, n_pairs, n_coupled, n_nontrivial, seed(1), nts(3), a1, b1, nt1
  Complex (Kind=dp), allocatable :: hs(:)
  Real (Kind=dp), allocatable :: r_up(:)
  Complex (Kind=dp) :: f_a
  Real (Kind=dp) :: r_seq, d, d_max
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif

  Call get_command_argument(1, name)
  Call get_command_argument(2, s0_kind)
  if (len_trim(name) == 0) then
     Write(*,*) 'usage: 70-S0-slice-local <Hamiltonian name>'
     error stop 2
  endif

  Open(newunit=unit_para, file='parameters', status='replace', action='write')
  Write(unit_para,'(A)') '&VAR_lattice /'
  Write(unit_para,'(A)') '&VAR_Model_Generic /'
  if (trim(name) == 'Spin_Peierls') then
     Write(unit_para,'(A)') '&VAR_Spin_Peierls'
     Write(unit_para,'(A)') ' Ham_Jx=1.0, Ham_Jy=1.0, Ham_Lambda=1.0, Ham_Omega0=1.0'
     Write(unit_para,'(A)') '/'
  elseif (trim(name) == 'Hubbard') then
     Write(unit_para,'(A)') '&VAR_Hubbard'
     Write(unit_para,'(A)') ' Continuous=.T.'
     Write(unit_para,'(A)') '/'
  else
     Write(unit_para,'(A)') '&VAR_' // trim(name) // ' /'
  endif
  Close(unit_para)

  Call Alloc_Ham(name)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  Call Fields_init(1.d0)
  seed(1) = 4782347
  Call rng%fresh(seed(1),0,0)

  nop = size(Op_V, 1)
  Call trial%make(nop, Ltrot)
  do n = 1, nop
     trial%local_type(n)             = Op_V(n,1)%type
     trial%local_protocol(n) = Op_V(n,1)%flip_protocol
  enddo
  allocate(hs(nop), r_up(nop))
  nts = (/ 1, max(1, Ltrot/2), Ltrot /)
  n_pairs = 0; n_coupled = 0; n_nontrivial = 0; d_max = 0.d0; a1 = 0; b1 = 0; nt1 = 0
  do iconf = 1, N_CONF
  ! random fields: start at 1 (a valid value of every field type), then one to three proposals accepted
  trial%f = cmplx(1.d0, 0.d0, dp)
  do nt = 1, Ltrot
     do n = 1, nop
        do k = 1, 1 + mod(n + 7*nt + iconf, 3)
           trial%f(n,nt) = trial%flip(n,nt,rng)
        enddo
     enddo
  enddo
  do it = 1, size(nts)
     nt = nts(it)
     if (it > 1) then
        if (nt == nts(it-1)) cycle
     endif
     do b = 1, nop
        hs(b)   = trial%flip(b,nt,rng)           ! depends on field b only (Fields_flip)
        r_up(b) = ham%S0(trial, b, nt, hs(b))        ! up-front order: all fields of the slice as at the start
        if (abs(r_up(b) - 1.d0) > TOL) n_nontrivial = n_nontrivial + 1
     enddo
     do a = 1, nop
        f_a = trial%f(a,nt)
        trial%f(a,nt) = trial%flip(a,nt,rng)    ! field a updated first (sequential order)
        do b = 1, nop
           if (b == a) cycle
           r_seq = ham%S0(trial, b, nt, hs(b))
           n_pairs = n_pairs + 1
           d = abs(r_seq - r_up(b)) / max(abs(r_seq), abs(r_up(b)), tiny(1.d0))
           if (d > TOL) then
              n_coupled = n_coupled + 1
              if (d > d_max) then
                 d_max = d; a1 = a; b1 = b; nt1 = nt
              endif
           endif
        enddo
        trial%f(a,nt) = f_a
     enddo
  enddo
  enddo

  Write(*,'(A,A,A,L1,A,I0,A,I0,A,I0,A,ES10.3)') 'S0 probe: ', trim(name), '  declared S0_slice_local=', S0_slice_local, &
       & '  pairs=', n_pairs, '  coupled=', n_coupled, '  fields=', nop, '  max rel. change=', d_max
  Write(*,'(A,I0,A,I0)') '  S0 ratios different from 1: ', n_nontrivial, ' of ', N_CONF*nop*count_slices(nts)
  if (n_coupled > 0) Write(*,'(A,I0,A,I0,A,I0)') '  largest change: S0 of field ', b1, ' when field ', a1, &
       & ' changes, slice ', nt1
  if (S0_slice_local .and. n_coupled > 0) then
     Write(*,'(A,A,A)') 'FAIL: ', trim(name), ' declares S0_slice_local, but its S0 couples fields of one slice'
     error stop 1
  endif
  ! a declaration .true. of a model with its own S0 is only tested if the probe's parameters switch that S0 on
  if (S0_slice_local .and. trim(s0_kind) == 'own_S0' .and. n_nontrivial == 0) then
     Write(*,'(A,A,A)') 'FAIL: ', trim(name), ' declares S0_slice_local and has its own S0, but every S0 ratio of the ' // &
          & 'probe is 1: the declaration is untested (set parameters in this program that switch the S0 on)'
     error stop 1
  endif
  if (.not. S0_slice_local .and. n_coupled == 0) Write(*,'(A)') &
       & '  note: declared .false. (safe) and no coupling seen with these fields and parameters'
  Write(*,'(A,A)') 'PASS: ', trim(name)
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
contains

  Integer function count_slices(v)
    Integer, intent(in) :: v(:)
    Integer :: i
    count_slices = 1
    do i = 2, size(v)
       if (v(i) /= v(i-1)) count_slices = count_slices + 1
    enddo
  end function count_slices

end Program Test_S0_slice_local
