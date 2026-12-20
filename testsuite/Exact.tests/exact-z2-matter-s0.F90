! Ticket #225: Z2_Matter Get_Delta_S0_global.  4x4 lattice, Ham_K = Ham_J = 0, so the only weight that changes between two configurations is the
! tau^x term of the gauge links: per link and time bond the Trotter weight is <s|exp(dtau g tau^x)|s'> = cosh(dtau g) if s = s', sinh(dtau g) if s /= s'
! (Documentation/Z2_Matter.tex).  The reference below sums log(weight) over all gauge links and time bonds of the new and the old configuration.
! It uses Ham_g only; the code used Ham_h (which is 0 here: Ham_h /= Ham_g, and Ham_h = 0 gives sinh(0) = 0).
! usage: exact-z2-matter-s0 gauge|matter|control.  gauge: Ham_T = 0 (gauge fields only); matter: Ham_T = 1, Ham_h = 0.7 (matter fields are equal in the
! two configurations); control: the reference uses Ham_h instead of Ham_g and must therefore be detected as different.
Program Exact_z2_matter_s0
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main
  Use Fields_mod, only: Fields, Fields_init
  Use Set_random, only: Set_Random_number_Generator
  Use Random_Wrap, only: legacy_rng_t
  Use iso_fortran_env, only: error_unit
  Use program_variant_mod, only: Tempering_folder
  Implicit none
  Type(Fields) :: trial

  Integer, parameter :: dp = Kind(0.d0), NG = 32
  Real (Kind=dp), parameter :: dtau = 0.1d0, g = 0.8d0, h = 0.7d0
  Type(legacy_rng_t) :: rng
  Integer :: unit_para, nop, n, nt, nt1, k, nfail, seed_in, state, mode
  Type (Fields) :: nsigma_old
  Real (Kind=dp) :: ref, got, wnew, wold, gref
  Character (len=64) :: ham_name, arg, file_seeds
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  nfail = 0
  Call get_command_argument(1, arg)
  mode = 1
  If (trim(arg) == 'matter') mode = 2
  If (trim(arg) == 'control') mode = 3
  gref = g
  If (mode == 3) gref = h

  Open(newunit=unit_para, file=Tempering_folder(0)//'parameters', status='replace', action='write')
  Write(unit_para, '(A)') '&VAR_lattice'
  Write(unit_para, '(A)') ' Lattice_type = "Square", L1 = 4, L2 = 4'
  Write(unit_para, '(A)') '/'
  Write(unit_para, '(A)') '&VAR_Z2_Matter'
  If (mode == 1) then
     Write(unit_para, '(A)') ' Ham_T = 0.d0, Ham_TZ2 = 1.d0, Ham_J = 0.d0, Ham_K = 0.d0, Ham_h = 0.7d0, Ham_g = 0.8d0, Ham_U = 0.d0, Dtau = 0.1d0, Beta = 0.4d0'
  else
     Write(unit_para, '(A)') ' Ham_T = 1.d0, Ham_TZ2 = 1.d0, Ham_J = 0.d0, Ham_K = 0.d0, Ham_h = 0.7d0, Ham_g = 0.8d0, Ham_U = 0.d0, Dtau = 0.1d0, Beta = 0.4d0'
  endif
  Write(unit_para, '(A)') '/'
  Close(unit_para)

  ham_name = 'Z2_Matter'
  Call Alloc_Ham(ham_name)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  Call Fields_init(1.d0)
  nop = Size(Op_V, 1)
  Call trial%make(nop, Ltrot)
  Do n = 1, nop
     trial%local_type(n) = Op_V(n, 1)%type
     trial%local_protocol(n) = Op_V(n, 1)%flip_protocol
  Enddo
  file_seeds = 'seeds'
  Call Set_Random_number_Generator(file_seeds, seed_in, rng, 0, 0)
  Call nsigma_old%make(nop, Ltrot)
  nsigma_old%local_type = trial%local_type
  state = 12345
  Do n = 1, nop
     Do nt = 1, Ltrot
        trial%f(n, nt) = cmplx(rnd(), 0.d0, dp)
        nsigma_old%f(n, nt) = trial%f(n, nt)
     Enddo
  Enddo
  If (nop < NG) then
     Write(error_unit, *) 'fewer than ', NG, ' fields: ', nop; error stop 1
  endif

  Do k = 1, 20
     ! new configuration: the gauge rows are redrawn, the matter rows stay equal to the old ones
     Do n = 1, NG
        Do nt = 1, Ltrot
           nsigma_old%f(n, nt) = trial%f(n, nt)
           trial%f(n, nt) = cmplx(rnd(), 0.d0, dp)
        Enddo
     Enddo
     ref = 0.d0
     Do n = 1, NG
        Do nt = 1, Ltrot
           nt1 = nt + 1
           If (nt == Ltrot) nt1 = 1
           wnew = merge(cosh(dtau*gref), sinh(dtau*gref), nint(real(trial%f(n, nt))) == nint(real(trial%f(n, nt1))))
           wold = merge(cosh(dtau*gref), sinh(dtau*gref), nint(real(nsigma_old%f(n, nt))) == nint(real(nsigma_old%f(n, nt1))))
           ref = ref + log(wnew) - log(wold)
        Enddo
     Enddo
     got = ham%Get_Delta_S0_global(trial, nsigma_old)
     If (.not. (abs(got - ref) < 1.d-10 * max(1.d0, abs(ref)))) nfail = nfail + 1
  Enddo
  If (mode /= 3) then
     If (nfail > 0) then
        Write(error_unit, *) 'exact-z2-matter-s0: ', nfail, ' of 20 configurations differ from the reference'
        error stop 1
     endif
     Write(*, *) 'exact-z2-matter-s0 passed'
  else
     If (nfail < 15) then
        Write(error_unit, *) 'control: NOT detected (', nfail, ' of 20)'; error stop 1
     endif
     Write(*, *) 'control: detected in ', nfail, ' of 20'
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Real (Kind=dp) Function rnd()
    state = Mod(state * 1103515245 + 12345, 2147483647)
    If (Mod(state / 65536, 2) == 0) then
       rnd = 1.d0
    else
       rnd = -1.d0
    endif
  End Function rnd
End Program Exact_z2_matter_s0
