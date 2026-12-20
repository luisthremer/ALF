! Case 3 of T15: the Hubbard global move is an involution (4x4 square, Mz, continuous HS fields).
! The move picks one random site n and negates all its fields along the time direction: f(n,:) -> -f(n,:), the rest unchanged, T0_Proposal_ratio = 1,
! size_clust = Ltrot.  Test: (i) every move changes exactly one row, to the exact negative (bitwise), with T0 = 1 and size_clust = Ltrot;
! (ii) two moves in a row that hit the same site return the start configuration bitwise (at least 5 such pairs among 800 are required: expected 50).
! usage: exact-global-move [control]; control: the second move is compared with the first result instead of the start (must then FAIL, detected).
! The discrete-field move (Continuous = .F.) is not in this line yet; it is tested in the GPU line by the same program with `discrete`.
Program Exact_global_move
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

  Integer, parameter :: dp = Kind(0.d0)
  Type(legacy_rng_t) :: rng
  Integer :: unit_para, nop, nt, n, k, n1, n2, pairs, nfail, seed_in, control
  Type (Fields) :: nsigma_old
  Complex (Kind=dp), allocatable :: A(:, :), B(:, :)
  Real (Kind=dp) :: T0, T0b, sc, scb
  Character (len=64) :: ham_name, arg, file_seeds
  Logical :: discrete
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  nfail = 0; pairs = 0; control = 0; discrete = .false.
  Call get_command_argument(1, arg)
  If (trim(arg) == 'control') control = 1
  If (trim(arg) == 'discrete') discrete = .true.

  ! tempering builds read the parameters of set 0 from Temp_0/ (the folder is made by CMakeLists.txt)
  Open(newunit=unit_para, file=Tempering_folder(0)//'parameters', status='replace', action='write')
  Write(unit_para, '(A)') '&VAR_lattice'
  Write(unit_para, '(A)') ' Lattice_type = "Square", L1 = 4, L2 = 4'
  Write(unit_para, '(A)') '/'
  Write(unit_para, '(A)') '&VAR_Model_Generic'
  Write(unit_para, '(A)') ' Checkerboard = .F., Symm = .F., N_SUN = 2, Dtau = 0.1d0, Beta = 1.d0'
  Write(unit_para, '(A)') '/'
  Write(unit_para, '(A)') '&VAR_Hubbard'
  If (discrete) then
     Write(unit_para, '(A)') ' Mz = .T., Continuous = .F., ham_U = 4.d0'
  else
     Write(unit_para, '(A)') ' Mz = .T., Continuous = .T., ham_U = 4.d0'
  endif
  Write(unit_para, '(A)') '/'
  Close(unit_para)

  ham_name = 'Hubbard'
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
  Do n = 1, nop
     Do nt = 1, Ltrot
        If (discrete) then
           trial%f(n, nt) = cmplx(real(Merge(1, -1, Mod(n + 3*nt, 2) == 0) * (1 + Mod(n*nt, 2)), dp), 0.d0, dp)
        else
           trial%f(n, nt) = cmplx(sin(0.37d0 * n + 1.1d0 * nt) + 0.01d0 * n, 0.d0, dp)
        endif
     Enddo
  Enddo
  Call nsigma_old%make(nop, Ltrot)
  nsigma_old%local_type = trial%local_type
  Allocate(A(nop, Ltrot), B(nop, Ltrot))

  Do k = 1, 800
     A = trial%f
     nsigma_old%f = A
     Call ham%Global_move(trial, rng, T0, nsigma_old, sc)
     B = trial%f
     n1 = changed_row(A, B)
     If (n1 == 0) then
        Write(error_unit, *) 'move ', k, ': no row changed'; nfail = nfail + 1; Cycle
     endif
     If (.not. all(B(n1, :) == -A(n1, :))) then
        Write(error_unit, *) 'move ', k, ': row ', n1, ' is not the exact negative'; nfail = nfail + 1
     endif
     If (T0 /= 1.d0 .or. sc /= real(Ltrot, dp)) then
        Write(error_unit, *) 'move ', k, ': T0 = ', T0, ' size_clust = ', sc; nfail = nfail + 1
     endif
     nsigma_old%f = B
     Call ham%Global_move(trial, rng, T0b, nsigma_old, scb)
     n2 = changed_row(B, trial%f)
     If (n2 == n1) then
        pairs = pairs + 1
        If (control == 0) then
           If (.not. all(trial%f == A)) then
              Write(error_unit, *) 'pair ', k, ': the second move did not return the start configuration'; nfail = nfail + 1
           endif
        else
           If (.not. all(trial%f == B)) nfail = nfail + 1      ! compared with the wrong configuration: must differ every time
        endif
     endif
  Enddo
  If (pairs < 5) then
     Write(error_unit, *) 'only ', pairs, ' pairs hit the same site'; nfail = nfail + 1
  endif
  If (control == 0) then
     If (nfail > 0) then
        Write(error_unit, *) 'exact-global-move: ', nfail, ' failure(s)'
        error stop 1
     endif
     Write(*, *) 'exact-global-move passed (', pairs, ' same-site pairs)'
  else
     If (nfail >= pairs .and. pairs >= 5) then
        Write(*, *) 'control: detected in all ', pairs, ' pairs'
     else
        Write(error_unit, *) 'control: NOT detected (', nfail, ' of ', pairs, ')'
        error stop 1
     endif
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Integer Function changed_row(X, Y)
    Complex (Kind=dp), intent(in) :: X(:, :), Y(:, :)
    Integer :: r, c
    changed_row = 0
    Do r = 1, Size(X, 1)
       If (any(X(r, :) /= Y(r, :))) then
          If (changed_row /= 0) then          ! two rows changed: report 0 (caught as an error by the caller)
             changed_row = 0; Return
          endif
          changed_row = r
       endif
    Enddo
    c = 0
  end Function changed_row

End Program Exact_global_move
