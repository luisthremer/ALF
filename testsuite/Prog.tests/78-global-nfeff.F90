! 78-global-nfeff (issue #223, #178): Compute_Ratio_Global when Calc_Fl reduces the flavours (N_FL_eff < N_FL).
! Model: Hubbard_Plain_Vanilla at half filling (Ham_chem = 0): N_FL = 2, N_FL_eff = 1, Calc_Fl_map = [2], flavour 1 is reconstructed
! by weight_reconstruction (weight(1) = conjg(weight(2))).  The arrays Phase_Det_old/new and Det_vec are sized N_FL_eff and hold the
! computed flavour in column 1; the weights Ratio_1_array are per flavour (N_FL).
! Test: old and new configuration equal (Phi, Gama ratios 1), Det_vec equal, Phase_Det_old = 1, Phase_Det_new = z = 2 exp(i 0.7).
! Closed form (N_SUN = 1): Ratio(1) = z * conjg(z) = |z|^2 = 4, Ratio(2) = 0.  The wrong indexing (Ratio_1_array(nf_eff) = Ratio_1_array(nf)*...)
! gave Ratio(1) = 1 (the phase ratio was written to flavour 1 and then overwritten by the reconstruction).
! usage: 78-global-nfeff [control]; control: the expected value is moved to |z|^2 + 1 (must then be detected).
Program Global_nfeff
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main
  Use Fields_mod, only: Fields, Fields_init
  Use Global_mod, only: Compute_Ratio_Global
  Use program_variant_mod, only: Tempering_folder
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type(Fields) :: trial

  Integer, parameter :: dp = Kind(0.d0)
  Integer :: unit_para, nop, nt, n
  Type (Fields) :: nsigma_old
  Complex (Kind=dp), allocatable :: Phase_old(:), Phase_new(:)
  Real (Kind=dp), allocatable :: Det_old(:,:), Det_new(:,:)
  Complex (Kind=dp) :: Ratio(2), Rtot, z, expect
  Character (len=64) :: ham_name, arg
  Logical :: control
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  Call get_command_argument(1, arg)
  control = trim(arg) == 'control'

  Open(newunit=unit_para, file=Tempering_folder(0)//'parameters', status='replace', action='write')
  Write(unit_para, '(A)') '&VAR_lattice'
  Write(unit_para, '(A)') ' Lattice_type = "Square", L1 = 2, L2 = 2'
  Write(unit_para, '(A)') '/'
  Write(unit_para, '(A)') '&VAR_Model_Generic'
  Write(unit_para, '(A)') ' Checkerboard = .F., Symm = .F., Dtau = 0.1d0, Beta = 1.d0'
  Write(unit_para, '(A)') '/'
  Write(unit_para, '(A)') '&VAR_Hubbard_Plain_Vanilla'
  Write(unit_para, '(A)') ' Ham_chem = 0.d0, Ham_U = 4.d0'
  Write(unit_para, '(A)') '/'
  Close(unit_para)

  ham_name = 'Hubbard_Plain_Vanilla'
  Call Alloc_Ham(ham_name)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  If (N_FL /= 2 .or. N_FL_eff /= 1 .or. Calc_Fl_map(1) /= 2 .or. .not. reconstruction_needed) then
     Write(error_unit, *) 'setup: expected N_FL = 2, N_FL_eff = 1, map = [2], reconstruction; got ', N_FL, N_FL_eff
     error stop 2
  endif
  Call Fields_init(1.d0)
  nop = Size(Op_V, 1)
  Call trial%make(nop, Ltrot)
  Call nsigma_old%make(nop, Ltrot)
  Do n = 1, nop
     trial%local_type(n) = Op_V(n, 1)%type
     trial%local_protocol(n) = Op_V(n, 1)%flip_protocol
     Do nt = 1, Ltrot
        trial%f(n, nt) = cmplx(Merge(1.d0, -1.d0, Mod(n + nt, 2) == 0), 0.d0, dp)
     Enddo
  Enddo
  nsigma_old%local_type = trial%local_type
  nsigma_old%local_protocol = trial%local_protocol
  nsigma_old%f = trial%f

  Allocate(Phase_old(N_FL_eff), Phase_new(N_FL_eff), Det_old(Ndim, N_FL_eff), Det_new(Ndim, N_FL_eff))
  z = 2.d0 * exp(cmplx(0.d0, 0.7d0, dp))
  Phase_old = (1.d0, 0.d0)
  Phase_new = z
  Det_old = 0.3d0
  Det_new = 0.3d0
  Rtot = Compute_Ratio_Global(trial, Phase_old, Phase_new, Det_old, Det_new, nsigma_old, 0.d0, Ratio)

  expect = cmplx(abs(z)**2, 0.d0, dp)
  If (control) expect = expect + 1.d0
  If (abs(Ratio(1) - expect) > 1.d-12 .or. abs(Ratio(2)) > 1.d-12 .or. abs(Rtot - expect) > 1.d-12) then
     Write(error_unit, *) 'Ratio(1) = ', Ratio(1), ' Ratio(2) = ', Ratio(2), ' total = ', Rtot, ' expected ', expect
     If (control) then
        Write(*, *) 'PASS: 78-global-nfeff control detected'
     else
        error stop 1
     endif
  else
     If (control) error stop 1
     Write(*, *) 'PASS: 78-global-nfeff'
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
End Program Global_nfeff
