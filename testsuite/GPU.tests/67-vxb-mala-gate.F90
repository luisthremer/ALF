! Seam S4 of the vertex-block gate (ticket luisthremer/ALF#51, KNOWN_ISSUES T39-1): gpu_vxb_on refuses sequential MALA by itself.
! A vertex block draws the proposals of a whole slice up front, which sequential MALA (a force-driven move of one vertex, made
! inside the sweep) cannot use. Today this is safe only because MALA sweeps run on the host and never reach the gate.
! Usage: 67-vxb-mala-gate <plain|mala|draws>; one ctest per mode (the gate decides once per process).
! The plain and mala modes use tV 4x4 (N_FL = 1, S0_slice_local,
! non-diagonal vertices, so the automatic scheme gives the standard device path the blocks need) on a started device path, the conditions under which the gate says yes.
!   draws: host proposal tickets, including skipped draws, with no model or device setup.
!   plain: Sequential_MALA off: gpu_vxb_on must be .true. (control: the test sees a gate that can say yes).
!   mala : Sequential_MALA on:  gpu_vxb_on must be .false., and the info file gives the reason (it names sequential MALA).
Program Test_vxb_mala_gate
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Clear_Ham_state, Ltrot, N_FL
#ifdef MPI
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, get_Nwrap, &
       &                     set_NSweep, set_NBin, set_Sequential_MALA
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Finalize_gpu => Device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use gpu_state_mod, only: gpu_active
  Use gpu_vxb_mod, only: gpu_vxb_on, Vxb_refusal
  Use gpu_lowrank_mod, only: gpu_lr_mode
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type (qmc_walker_t) :: walker
  Character (len=64) :: mode
  Integer :: n_fail
  Logical :: mala_requested
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  n_fail = 0
  Call get_command_argument(1, mode)
  If (all(trim(mode) /= [Character(len=5) :: 'plain', 'mala', 'draws'])) then
     Write(error_unit,*) 'usage: 67-vxb-mala-gate plain|mala|draws'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  If (mode == 'draws') Then
     Call conditional_draws()
  Else
     Call check_gate()
  Endif
  If (n_fail > 0) then
     Write(error_unit,*) 'vxb-mala-gate test (', trim(mode), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'vxb-mala-gate OK: ', trim(mode)

contains

  Subroutine check_gate()
    Character (len=200) :: why, line
    Integer :: N_op, u, ios
    Logical :: on, found
    mala_requested = (trim(mode) == 'mala')
    Call setup_model_for_run(.true., N_op)
    Call Walker_layout(walker, Ltrot, get_Nwrap())
    Call Walker_alloc(walker)
    Call Setup_gpu(walker, 'info')
    If (.not. gpu_active) Then
       Call fail('GPU path inactive')
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    If (Vxb_refusal(why) .neqv. (trim(mode) == 'mala')) Call fail('Vxb_refusal does not follow Sequential_MALA')
    on = gpu_vxb_on(.true., gpu_lr_mode())
    If (trim(mode) == 'plain' .and. .not. on) Call fail('control: gpu_vxb_on is .false. without Sequential_MALA')
    If (trim(mode) == 'mala') then
       If (on) Call fail('gpu_vxb_on is .true. with Sequential_MALA')
       found = .false.
       Open(newunit=u, file='info', status='old', action='read', iostat=ios)
       Do while (ios == 0)
          Read(u, '(A)', iostat=ios) line
          If (ios == 0 .and. index(line, 'GPU vertex blocks') > 0 .and. index(line, 'sequential MALA') > 0) found = .true.
       Enddo
       If (.not. found) Call fail('no reason naming sequential MALA in the info file')
       Close(u)
    Endif
    Call Finalize_gpu(walker)
    Call Walker_dealloc(walker)
    Call Clear_Ham_state()
  End Subroutine check_gate

  ! Exercise an actual skipped T0 proposal even where no enabled model
  ! uses that gate. Reuse the same ticket storage in the next block.
  Subroutine conditional_draws()
    Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, Get_seed_Len
    Use gpu_vxb_mod, only: Vxb_prepare
    Type(legacy_rng_t) :: owner(2),reference(2)
    Type(legacy_draw_t) :: ticket(5,2)
    Integer :: i,w,n,pass
    Integer, allocatable :: words(:),expected(:)
    Real(Kind=Kind(0.d0)) :: p,x,y,value(5,2)
    Logical :: active(5,2),allowed
    Call Get_seed_Len(n)
    Allocate(words(n),expected(n))
    Do w=1,2
       Call owner(w)%fresh(4711+409*w,0,w)
       Call reference(w)%fresh(4711+409*w,0,w)
    Enddo
    Do pass=1,2
       Do i=1,5
          Do w=1,2
             p=merge(1.5d0,0.d0,mod(w+i+pass,2)==0)
             active(i,w)=Vxb_prepare(owner(w),p,ticket(i,w))
             allowed=p>reference(w)%uniform()
             If (active(i,w).neqv.allowed) Call fail('wrong T0 gate')
             If (allowed) Then
                value(i,w)=reference(w)%uniform()
                If (ticket(i,w)%offset()/=reference(w)%position()) Call fail('wrong draw position')
                If (ticket(i,w)%value()/=value(i,w)) Call fail('wrong comparison')
             Else
                If (ticket(i,w)%offset()/=0) Call fail('skip retained a prepared word')
             Endif
          Enddo
       Enddo
       Do w=2,1,-1
          Do i=1,5
             If (.not.active(i,w)) cycle
             If (owner(3-w)%next(ticket(i,w))) Call fail('foreign comparison')
             Call owner(w)%consume(ticket(i,w),x)
             If (x/=value(i,w)) Call fail('changed comparison')
          Enddo
          If (.not.owner(w)%idle()) Call fail('pending block')
          Call owner(w)%export(words)
          Call reference(w)%export(expected)
          If (any(words/=expected)) Call fail('conditional draw state')
          x=owner(w)%uniform()
          y=reference(w)%uniform()
          If (x/=y) Call fail('extra prepared draw')
       Enddo
    Enddo
  End Subroutine

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit,*) 'FAILED: ', msg
    n_fail = n_fail + 1
  end Subroutine fail

  Subroutine setup_model_for_run(checkerboard, N_op)
    Logical, intent(in) :: checkerboard
    Integer, intent(out) :: N_op
    Integer :: u, i
    Open(newunit=u, file='parameters', status='replace', action='write')
    Write(u,'(A)') '&VAR_lattice'
    Write(u,'(A)') 'L1 = 4'
    Write(u,'(A)') 'L2 = 4'
    Write(u,'(A)') 'Lattice_type = "Square"'
    Write(u,'(A)') 'Model = "tV"'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Model_Generic'
    If (checkerboard) then
       Write(u,'(A)') 'Checkerboard = .T.'
    else
       Write(u,'(A)') 'Checkerboard = .F.'
    endif
    Write(u,'(A)') 'Symm = .T.'
    Write(u,'(A)') 'N_SUN = 1'
    Write(u,'(A)') 'N_FL = 1'
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_tV'
    Write(u,'(A)') 'ham_T = 1.d0'
    Write(u,'(A)') 'ham_chem = 0.d0'
    Write(u,'(A)') 'ham_V = 1.d0'
    Write(u,'(A)') 'ham_T2 = 0.d0'
    Write(u,'(A)') 'ham_V2 = 0.d0'
    Write(u,'(A)') 'ham_Tperp = 0.d0'
    Write(u,'(A)') 'ham_Vperp = 0.d0'
    Write(u,'(A)') '/'
    Close(u)
    Open(newunit=u, file='seeds', status='replace', action='write')
    Do i = 1, 12
       Write(u,'(I10)') 1000003 * i + 17
    Enddo
    Close(u)
    Call set_QMC_runtime_default_var()
    If (mala_requested) Call set_Sequential_MALA(.true.)   ! the settings are locked after the setup
    Call Test_debug_from_env()     ! debug namelist of the test (ALF_TEST_DEBUG), debug builds only
    Call Test_accel_from_env()    ! acceleration file of the test (ALF_TEST_ACCEL)
    Call Setup_accel()
    Call set_ham_name('tV')
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(N_op)
    Call Setup_fields(walker%sigma, N_op, walker%rng)
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
  end Subroutine setup_model_for_run

end Program Test_vxb_mala_gate
