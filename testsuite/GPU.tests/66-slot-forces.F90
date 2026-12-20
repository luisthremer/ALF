! Seam S3 of the slots langevin_forces and walker_sync (ticket luisthremer/ALF#29), registered only when the build has
! -DALF_GPU. Usage: 66-slot-forces compare | refuse; one ctest per case, every run in its own directory.
!
!   compare  Hubbard Mz 4x4 with continuous fields, beta = 2, Nwrap = 5. Two walkers with the same initial stacks and Green
!            function (Walker_init_stack / Walker_init_GR): wh stays on the host, w is handed to the device (Setup_gpu_stack).
!            Through the slot: Forces_pass of the device variant (openmp_offload, on w) against the host variant (on wh):
!            forces and phase 1e-10 relative; then the fields change on the host, Forces_reset of both: phase and G on slice
!            0 1e-10, then the forces of the new fields (must differ from the old ones: the comparison tells configurations
!            apart). Forces_on_device_now: device variant .true., host .false. walker_sync: Walker_to_host of the device
!            variant after a device-only step brings G to the host (= host reference), the host variant leaves it alone.
!   refuse   langevin_forces = host (ALF_TEST_ACCEL) with the GPU path active: Setup_gpu_stack must stop the run.
! This program should exit successfully (return code 0) in the mode compare.
Program Test_slot_forces
  Use field_state_mod, only: field_view_t
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: ham, Clear_Ham_state, Ltrot, Group_Comm
#ifdef MPI
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Setup_gpu_stack => Device_setup_stack, Finalize_gpu => Device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR
  Use gpu_state_mod, only: gpu_active
  Use gpu_stab_mod, only: gpu_stab_on
  Use gpu_update_mod, only: gpu_g_host
  Use slot_forces_mod, only: Forces_pass, Forces_reset, Forces_on_device_now, Forces_pick
  Use slot_walker_sync_mod, only: Walker_to_host, Walker_sync_pick
  Use Control, only: Control_init
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none

  Type (qmc_walker_t) :: w, wh
  Character (len=64) :: mode
  Integer :: N_op, u, i, n, nt
  Complex (Kind=Kind(0.d0)), allocatable :: Fh(:,:), Fd(:,:), F0(:,:), G0(:,:,:)
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  Call get_command_argument(1, mode)
  If (trim(mode) /= 'compare' .and. trim(mode) /= 'refuse') then
     Write(error_unit,*) 'usage: 66-slot-forces compare|refuse'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  Open(newunit=u, file='parameters', status='replace', action='write')
  Write(u,'(A)') '&VAR_lattice'
  Write(u,'(A)') 'L1 = 4'
  Write(u,'(A)') 'L2 = 4'
  Write(u,'(A)') 'Lattice_type = "Square"'
  Write(u,'(A)') 'Model = "Hubbard"'
  Write(u,'(A)') '/'
  Write(u,'(A)') '&VAR_Model_Generic'
  Write(u,'(A)') 'Checkerboard = .T.'
  Write(u,'(A)') 'Symm = .T.'
  Write(u,'(A)') 'N_SUN = 2'
  Write(u,'(A)') 'N_FL = 2'
  Write(u,'(A)') 'Dtau = 0.1d0'
  Write(u,'(A)') 'Beta = 2.d0'
  Write(u,'(A)') 'Projector = .F.'
  Write(u,'(A)') '/'
  Write(u,'(A)') '&VAR_Hubbard'
  Write(u,'(A)') 'Mz = .T.'
  Write(u,'(A)') 'Continuous = .T.'
  Write(u,'(A)') 'ham_T = 1.d0'
  Write(u,'(A)') 'ham_chem = 0.d0'
  Write(u,'(A)') 'ham_U = 4.d0'
  Write(u,'(A)') '/'
  Close(u)
  Open(newunit=u, file='seeds', status='replace', action='write')
  Do i = 1, 12
     Write(u,'(I10)') 1000003 * i + 17
  Enddo
  Close(u)
  Call set_QMC_runtime_default_var()
  Call Test_debug_from_env()
  Call Test_accel_from_env()
  Call Setup_accel()
  Call set_ham_name('Hubbard')
  Call set_Nwrap(5)
  Call set_NSweep(1)
  Call set_NBin(1)
  Call set_Ltau(0)
  Call Setup_model(N_op)
  Call Setup_fields(w%sigma, N_op, w%rng)
  Call ham%Alloc_obs(0)
  Call Setup_update_schemes(w%sigma, N_op, 'info')
  Call Control_init(Group_Comm)
  Call Walker_layout(w, Ltrot, 5)
  Call Walker_alloc(w)
  wh%sigma = w%sigma
  Call Walker_layout(wh, Ltrot, 5)
  Call Walker_alloc(wh)
  Call Setup_gpu(w, 'info')
  If (.not. gpu_active .or. .not. gpu_stab_on) then
     Write(error_unit,*) 'GPU path or device stabilisation inactive'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  Call ham%Init_obs(0)
  Call Walker_init_stack(w)
  Call Walker_init_GR(w)
  Call Walker_init_stack(wh)
  Call Walker_init_GR(wh)
  Call Setup_gpu_stack(w)          ! mode refuse stops here
  If (trim(mode) == 'refuse') then
     Write(error_unit,*) 'refuse: the run did not stop'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  allocate(Fh(N_op, Ltrot), Fd(N_op, Ltrot), F0(N_op, Ltrot))

  ! forces pass: device variant on w, host variant on wh
  Call Forces_pick('openmp_offload')
  Call check(Forces_on_device_now(w%device), 'device variant: data on the device')
  Call pass(w, Fd)
  Call Forces_pick('host')
  Call check(.not. Forces_on_device_now(w%device), 'host variant: data on the host')
  Call pass(wh, Fh)
  Call close_enough(reshape(Fd, [size(Fd)]), reshape(Fh, [size(Fh)]), 'forces')
  Call close_phase(w%Phase, wh%Phase, 'phase after the forces pass')
  F0 = Fh

  ! new fields (on the host, as the Langevin step does), then the storage reset of both
  Do nt = 1, Ltrot
     Do n = 1, N_op
        w%sigma%f(n, nt) = w%sigma%f(n, nt) + cmplx(0.3d0*sin(real(n + 7*nt, kind(0.d0))), 0.d0, kind(0.d0))
     Enddo
  Enddo
  Call Forces_pick('openmp_offload')
  Call Forces_reset(w%cgr, w%device, w%sigma, w%Phase, w%GR, w%udvr, w%udvl, w%Stab_nt, w%udvst)
  Call gpu_g_host(w%device%g,w%GR)
  Call Forces_pick('host')
  wh%sigma = w%sigma
  Call Forces_reset(wh%cgr, wh%device, wh%sigma, wh%Phase, wh%GR, wh%udvr, wh%udvl, wh%Stab_nt, wh%udvst)
  Call close_enough(reshape(w%GR, [size(w%GR)]), reshape(wh%GR, [size(wh%GR)]), 'G after the reset')
  Call close_phase(w%Phase, wh%Phase, 'phase after the reset')

  ! forces of the new fields; they must differ from the old ones
  Call Forces_pick('openmp_offload')
  Call pass(w, Fd)
  Call Forces_pick('host')
  Call pass(wh, Fh)
  Call close_enough(reshape(Fd, [size(Fd)]), reshape(Fh, [size(Fh)]), 'forces of the new fields')
  If (maxval(abs(Fh - F0)) < 1.d-6 * maxval(abs(F0))) then
     Write(error_unit,*) 'control: the forces of the new fields equal the old ones'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif

  ! walker_sync: after the device pass G of w lives on the device (slice Ltrot). The host variant leaves the host copy
  ! alone (stale), the device variant brings it to the host.
  allocate(G0(size(w%GR,1), size(w%GR,2), size(w%GR,3)))
  G0 = w%GR
  Call Walker_sync_pick('host')
  Call Walker_to_host(w)
  Call check(all(w%GR == G0), 'walker_sync host: no copy')
  Call Walker_sync_pick('openmp_offload')
  Call Walker_to_host(w)
  Call close_enough(reshape(w%GR, [size(w%GR)]), reshape(wh%GR, [size(wh%GR)]), 'G after Walker_to_host')

  Call Finalize_gpu(w)
  Call Walker_dealloc(w)
  Call Walker_dealloc(wh)
  Call Clear_Ham_state()
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'slot-forces test passed: ', trim(mode)

contains

  Subroutine pass(x, F)
    Type (qmc_walker_t), intent(inout), target :: x
    Complex (Kind=Kind(0.d0)), intent(inout) :: F(:,:)
    F = cmplx(0.d0, 0.d0, kind(0.d0))
    Call Forces_pass([field_view_t(x%sigma,report=x%report)], F, x%Phase, x%GR, x%cgr, x%device, x%measure, x%Test, x%udvr, x%udvl, x%Stab_nt, x%udvst, 1, Ltrot, .false., 1.d0)
  end Subroutine pass

  Subroutine close_enough(a, b, what)
    Complex (Kind=Kind(0.d0)), intent(in) :: a(:), b(:)
    Character (len=*), intent(in) :: what
    Real (Kind=Kind(0.d0)) :: d, s
    d = maxval(abs(a - b)); s = maxval(abs(b))
    Write(*,'(A,A,ES10.2,A,ES10.2)') what, ': max diff ', d, ', scale ', s
    If (.not. (d <= 1.d-10 * s) .or. s == 0.d0) then
       Write(error_unit,*) what, ': device variant differs from the host variant'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
  end Subroutine close_enough

  Subroutine close_phase(a, b, what)
    Complex (Kind=Kind(0.d0)), intent(in) :: a, b
    Character (len=*), intent(in) :: what
    If (.not. (abs(a - b) <= 1.d-10 * abs(b))) then
       Write(error_unit,*) what, ': ', a, ' /= ', b
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
  end Subroutine close_phase

  Subroutine check(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    If (.not. ok) then
       Write(error_unit,*) 'failed: ', what
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
  end Subroutine check

end Program Test_slot_forces
