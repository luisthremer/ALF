! Seam S3 of the slot local_update, device variants (ticket luisthremer/ALF#23): the variant of a GPU build (Sequential_scheme
! = standard | delayed | submatrix, run on the device copy of G) against the host variant standard_host, through the slot.
! Usage: 62-slot-local-update-device <up|down|pending-fetch|pending-store|wrong-owner|stale|nested-save>
! The scheme comes from ALF_TEST_ACCEL (Sequential_scheme=..., N_delay=...), one
! ctest per scheme and direction, each in its own directory. The model is Hubbard on a 4x4 square lattice, beta = 2, Dtau = 0.1.
!
! The pending cases interrupt a down sweep before any acceptance, with a wrap deferred or a submatrix block open.
! The vertex loop of WRAPGRUP (up) or WRAPGRDO (down) over all slices, random proposals (probability 0.8), the decision of
! Upgrade2: the device variant must give the same accept / reject sequence, the same fields, the same next random number,
! the same phase and the same flushed G (1e-10 relative; on GPU=host only the summation order differs). Control: one
! N_Type 1 wrap of the first vertex in the wrong direction must be told apart (KNOWN_ISSUES T23-1). Then LOCAL_G_SAVE / LOCAL_G_RESTORE: an
! explicit update, then the restore, must give back the saved G and (with the fields reset by the caller) the old fields on
! the device.
Program Test_slot_local_update_device
  Use field_state_mod, only: field_view_t
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Clear_Ham_state, Ltrot, Ndim, N_FL, N_FL_eff
#ifdef MPI
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, get_Nwrap, &
       &                     set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Finalize_gpu => Device_finalize, Device_walker_store
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use device_memory_mod, only: G_d, nsigma_d, Sync_to_device, Sync_to_host
  Use gpu_state_mod, only: gpu_active
  Use gpu_update_mod, only: gpu_g_host, gpu_g_host_wrote, gpu_g_wrap
  Use upgrade_mod, only: Upgrade2
  Use Random_Wrap, only: Get_seed_Len
  Use accelerate_mod, only: Local_wrap, Local_flush, Local_update_pick, Local_update_on_device, LOCAL_SLICE_ENTER, &
       &                    LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_G_SAVE, LOCAL_G_RESTORE
  Use accel_config_mod, only: Accel_get_str
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit, output_unit
  Implicit none
  Integer, parameter :: MAX_PROP = 8192
  Real (Kind=Kind(0.d0)), parameter :: TOL = 1.d-10, PROPOSE_PROB = 0.8d0
  Type (qmc_walker_t), target :: walker
  Character (len=64) :: mode, scheme
  Integer :: n_fail, N_op, dir, np_r, np_c, k_seed, M_ops, nslices
  Integer, allocatable :: rng_state(:)
  Logical :: tog_r(MAX_PROP), tog_c(MAX_PROP)
  Complex (Kind=Kind(0.d0)), allocatable :: G0(:,:,:), Gr(:,:,:), Gc(:,:,:), f_save(:,:), f_ref(:,:)
  Complex (Kind=Kind(0.d0)) :: phase0, phase_r, phase_c
  Real (Kind=Kind(0.d0)) :: next_r, next_c, gerr
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  n_fail = 0
  Call get_command_argument(1, mode)
  If (all(trim(mode) /= [Character(len=16) :: 'up', 'down', 'pending-fetch', 'pending-store', 'wrong-owner', 'stale', 'nested-save'])) then
     Write(error_unit,*) 'usage: 62-slot-local-update-device up|down|pending-fetch|pending-store|wrong-owner|stale|nested-save'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  dir = 1
  If (trim(mode) == 'down') dir = -1

  Call setup_model_for_run(.true., N_op)
  Call Walker_layout(walker, Ltrot, get_Nwrap())
  Call Walker_alloc(walker)
  Call Setup_gpu(walker, 'info')
  If (.not. gpu_active) Call fail('GPU path inactive')
  If (.not. Local_update_on_device()) Call fail('the chosen variant is not a device variant')
  scheme = Accel_get_str('Sequential_scheme')
  M_ops = size(walker%sigma%f, 1)
  nslices = size(walker%sigma%f, 2)

  allocate(G0(Ndim,Ndim,N_FL), Gr(Ndim,Ndim,N_FL), Gc(Ndim,Ndim,N_FL))
  Call random_G(G0)
  phase0 = cmplx(cos(0.3d0), sin(0.3d0), kind(0.d0))
  f_save = walker%sigma%f
  Call Get_seed_Len(k_seed)
  allocate(rng_state(k_seed))
  Call walker%rng%fresh(4711,0,walker%logical_id)
  Call walker%rng%export(rng_state)

  If (mode == 'wrong-owner' .or. mode == 'stale' .or. mode == 'nested-save') then
     walker%GR = G0
     Call gpu_g_wrap(walker%device%g,walker%GR,walker%updates)
     If (mode == 'stale') Call gpu_g_host(walker%device%g,walker%GR)
     If (mode == 'nested-save') then
        Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], &
             & G_d, Ndim, N_FL, 1, LOCAL_G_SAVE)
        Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], &
             & G_d, Ndim, N_FL, 1, LOCAL_G_SAVE)
     Else
        Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id+merge(1,0,mode=='wrong-owner'), &
             & updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
     Endif
     Write(error_unit,*) 'NOT STOPPED: ', trim(mode)
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  If (mode == 'pending-fetch' .or. mode == 'pending-store') Call interrupt_down()

  ! reference: the host variant
  Call Local_update_pick('standard_host')
  walker%sigma%f = f_save
  Call walker%rng%restore(rng_state,0,walker%logical_id)
  Gr = G0; phase_r = phase0
  Call slot_run(Gr, phase_r, dir, tog_r, np_r, .false.)
  next_r = walker%rng%uniform()
  f_ref = walker%sigma%f

  ! candidate and its control row
  Call candidate(.false.)
  Call candidate(.true.)

  Call save_restore()

  Call Finalize_gpu(walker)
  Call Walker_dealloc(walker)
  Call Clear_Ham_state()
  If (n_fail > 0) then
     Write(error_unit,*) 'slot-local-update-device test (', trim(mode), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'slot-local-update-device test passed: ', trim(scheme), ' ', trim(mode)

contains

  !> The first down vertex has no proposal. Its wrap still belongs to this walker until flush.
  Subroutine interrupt_down()
    Complex (Kind=Kind(0.d0)) :: hs(1)
    walker%GR = G0
    Call gpu_g_host_wrote(walker%device%g)
    Call gpu_g_wrap(walker%device%g,walker%GR,walker%updates)
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_SLICE_BEGIN)
    hs(1) = walker%sigma%f(M_ops, nslices)
    Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, M_ops, nslices, hs, 2, -1, .false.)
    Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, M_ops, nslices, hs, 1, -1, .false.)
    If (mode == 'pending-fetch') then
       Call gpu_g_host(walker%device%g,walker%GR)
    else
       Call Device_walker_store(walker, 1, 2)
    endif
    Write(error_unit,*) 'NOT STOPPED: ', trim(mode)
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine interrupt_down

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit,*) 'FAILED: ', msg
    n_fail = n_fail + 1
  end Subroutine fail

  !> The candidate variant (the scheme of the acceleration file, device) on the same input; control: a wrong wrap
  Subroutine candidate(control)
    Logical, intent(in) :: control
    Logical :: ok
    Integer(Kind=Kind(0_8)) :: attempted, took, lr_attempted, lr_took
    Associate (counts => walker%updates%gpu_counts)
       attempted = counts%site_proposals
       took = counts%site_accepted
       lr_attempted = counts%proposals
       lr_took = counts%accepted
    End associate
    Call Local_update_pick(trim(scheme))
    walker%sigma%f = f_save
    nsigma_d = walker%sigma%f
    Call Sync_to_device('test input', size(nsigma_d), nsigma_d)
    Call walker%rng%restore(rng_state,0,walker%logical_id)
    Gc = G0; phase_c = phase0
    walker%GR = Gc
    Call gpu_g_host_wrote(walker%device%g)
    Call gpu_g_wrap(walker%device%g,walker%GR,walker%updates)                                    ! Upload Gc from the bound host array
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
    Call slot_run(G_d, phase_c, dir, tog_c, np_c, control)
    Associate (counts => walker%updates%gpu_counts)
       If (counts%site_proposals-attempted /= np_c .or. counts%site_accepted-took /= count(tog_c(1:np_c))) &
            & Call fail('device decision counts disagree with the vertex sequence')
       If (trim(scheme) /= 'standard') then
          If (counts%proposals-lr_attempted /= np_c*N_FL_eff .or. &
               & counts%accepted-lr_took /= count(tog_c(1:np_c))) Call fail('wrong low-rank decision counts')
          If (counts%flushes <= 0 .or. counts%flushes /= counts%capacity+counts%forced) &
               & Call fail('missing low-rank flush attribution')
       Endif
    End associate
    next_c = walker%rng%uniform()
    Call gpu_g_host(walker%device%g,walker%GR)
    Gc = walker%GR
    gerr = maxval(abs(Gc - Gr)) / maxval(abs(Gr))
    ok = np_c == np_r .and. next_c == next_r .and. gerr <= TOL .and. abs(phase_c - phase_r) <= TOL
    If (ok) ok = all(tog_c(1:np_c) .eqv. tog_r(1:np_r)) .and. all(walker%sigma%f == f_ref)
    Write(*,'(A,A,1X,A,A,I6,A,I6,A,ES10.3,A,ES10.3)') ' ', trim(scheme), trim(mode), merge(' CONTROL', '        ', control), &
         & np_c, ' proposals ', count(tog_c(1:np_c)), ' accepted, G err ', gerr, ' dPhase ', abs(phase_c - phase_r)
    Flush(output_unit)
    If (control) then
       If (ok) Call fail('the control (a wrong wrap) is not detected')
    else
       If (.not. ok) Call fail('device variant differs from the host variant')
       ! the device copy of the fields follows the accepted flips (no stale nsigma_d)
       Call Sync_to_host('test output', size(nsigma_d), nsigma_d)     ! (on GPU=host the same memory: nothing to see)
       If (any(nsigma_d /= walker%sigma%f)) Call fail('nsigma_d differs from the host field')
    Endif
  end Subroutine candidate

  !> The vertex loop of WRAPGRUP / WRAPGRDO over all slices through the slot (slot_run of 36-lowrank-unit)
  Subroutine slot_run(G, phase, dir, tog, nprop, control)
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(:,:,:), phase
    Integer, intent(in) :: dir
    Logical, intent(out) :: tog(MAX_PROP)
    Integer, intent(out) :: nprop
    Logical, intent(in) :: control
    Integer :: it, nt, i, n, d1
    Complex (Kind=Kind(0.d0)) :: hs(1), hs_new, prev
    Logical :: acc
    Character (len=64) :: m
    m = "Final"
    nprop = 0
    Do it = 1, nslices
       nt = it
       If (dir < 0) nt = nslices + 1 - it
       Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, LOCAL_SLICE_BEGIN)
       Do i = 1, M_ops
          n = i
          If (dir < 0) n = M_ops + 1 - i
          d1 = dir
          If (control .and. it == 1 .and. i == 1) d1 = -dir
          hs(1) = walker%sigma%f(n, nt)
          If (dir > 0) then
             Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, n, nt, hs, 1, d1, .false.)
          else
             Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, n, nt, hs, 2, -1, .false.)
          endif
          If (walker%rng%uniform() < PROPOSE_PROB) then
             hs_new = walker%sigma%flip(n, nt,walker%rng)
             prev = cmplx(1.d0, 0.d0, kind(0.d0))
             Call Upgrade2([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, n, nt, phase, hs_new, prev, 1.d0, 1.d0, acc, m, .false.)
             nprop = nprop + 1
             If (nprop > MAX_PROP) Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
             tog(nprop) = acc
          endif
          If (dir > 0) then
             Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, n, nt, hs, 2, +1, .false.)
          else
             hs(1) = walker%sigma%f(n, nt)      ! the field after the update
             Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, n, nt, hs, 1, d1, .false.)
          endif
       Enddo
       Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, Ndim, N_FL, 1, LOCAL_SLICE_END)
    Enddo
  end Subroutine slot_run

  !> LOCAL_G_SAVE, an explicit update of vertex 1 (mode Intermediate: always accepted), the fields reset by the caller,
  !> LOCAL_G_RESTORE: G and the device fields are as before
  Subroutine save_restore()
    Complex (Kind=Kind(0.d0)) :: hs(1), hs_new, prev, ph
    Complex (Kind=Kind(0.d0)), allocatable :: Gs(:,:,:)
    Logical :: acc
    Character (len=64) :: m
    Integer :: nt
    m = "Intermediate"
    nt = 2
    Call Local_update_pick(trim(scheme))
    walker%sigma%f = f_save
    nsigma_d = walker%sigma%f
    Call Sync_to_device('test input', size(nsigma_d), nsigma_d)
    Gc = G0
    walker%GR = Gc
    Call gpu_g_host_wrote(walker%device%g)
    Call gpu_g_wrap(walker%device%g,walker%GR,walker%updates)
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_G_SAVE)
    hs(1) = walker%sigma%f(1, nt)
    Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, 1, nt, hs, 1, +1, .true.)
    hs_new = walker%sigma%flip(1, nt,walker%rng)
    prev = cmplx(1.d0, 0.d0, kind(0.d0)); ph = phase0
    Call Upgrade2([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, 1, nt, ph, hs_new, prev, 1.d0, 1.d0, acc, m, .true.)
    Call Local_wrap([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, 1, nt, hs, 2, +1, .true.)
    If (.not. acc) Call fail('save/restore: the intermediate update was not accepted')
    allocate(Gs(Ndim,Ndim,N_FL))
    Call Sync_to_host('test output', size(G_d), G_d)           ! read G_d directly: G stays device-resident for the restore
    Gs = G_d
    If (maxval(abs(Gs - G0)) / maxval(abs(G0)) < 1.d-3) Call fail('save/restore: the explicit update did not change G')
    walker%sigma%f = f_save                                           ! the caller resets the fields ...
    Call Local_flush([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, Ndim, N_FL, 1, LOCAL_G_RESTORE)       ! ... and the restore puts G and the device fields back
    Call Sync_to_host('test output', size(nsigma_d), nsigma_d)
    If (any(nsigma_d /= walker%sigma%f)) Call fail('save/restore: nsigma_d differs from the host field')
    Call Sync_to_host('test output', size(G_d), G_d)
    gerr = maxval(abs(G_d - G0)) / maxval(abs(G0))
    Write(*,'(A,ES10.3)') ' save / restore: G_d after the restore vs the saved G ', gerr
    If (gerr > 1.d-14) Call fail('save/restore: G is not the saved one')
  end Subroutine save_restore

  Subroutine random_G(G)
    Complex (Kind=Kind(0.d0)), intent(out) :: G(:,:,:)
    Real (Kind=Kind(0.d0)) :: re(size(G,1),size(G,2),size(G,3)), im(size(G,1),size(G,2),size(G,3))
    Integer, allocatable :: seed(:)
    Integer :: n
    Call random_seed(size=n)
    allocate(seed(n))
    seed = 4711
    Call random_seed(put=seed)
    Call random_number(re)
    Call random_number(im)
    G = cmplx(re - 0.5d0, im - 0.5d0, kind(0.d0))
  end Subroutine random_G

  !> Hubbard model, parameters and seeds written here, model and fields set up as main does (58-slot-propagate).
  Subroutine setup_model_for_run(checkerboard, N_op)
    Logical, intent(in) :: checkerboard
    Integer, intent(out) :: N_op
    Integer :: u, i
    Open(newunit=u, file='parameters', status='replace', action='write')
    Write(u,'(A)') '&VAR_lattice'
    Write(u,'(A)') 'L1 = 4'
    Write(u,'(A)') 'L2 = 4'
    Write(u,'(A)') 'Lattice_type = "Square"'
    Write(u,'(A)') 'Model = "Hubbard"'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Model_Generic'
    If (checkerboard) then
       Write(u,'(A)') 'Checkerboard = .T.'
    else
       Write(u,'(A)') 'Checkerboard = .F.'
    endif
    Write(u,'(A)') 'Symm = .T.'
    Write(u,'(A)') 'N_SUN = 2'
    Write(u,'(A)') 'N_FL = 1'
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Hubbard'
    Write(u,'(A)') 'Mz = .T.'
    Write(u,'(A)') 'Continuous = .F.'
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
    Call Test_debug_from_env()     ! debug namelist of the test (ALF_TEST_DEBUG), debug builds only
    Call Test_accel_from_env()    ! acceleration file of the test (ALF_TEST_ACCEL)
    Call Setup_accel()
    Call set_ham_name('Hubbard')
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(N_op)
    Call Setup_fields(walker%sigma, N_op, walker%rng)
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
  end Subroutine setup_model_for_run

end Program Test_slot_local_update_device
