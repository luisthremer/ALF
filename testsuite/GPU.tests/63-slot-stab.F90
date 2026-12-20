! Seam S3 of the slot stab_scheme (ticket luisthremer/ALF#25): the device variant of householder_qr against the host variant,
! through the slot. Usage: 63-slot-stab <mode>; one ctest per mode, each in its own directory.
! The model is Hubbard on a 4x4 square lattice, beta = 2, Dtau = 0.1, Nwrap = 5 (as 58-slot-propagate); two walkers from the
! same fields, one with its stack on the device, one on the host. No local updates in between: the stabilisation steps of two
! sweeps (up and down, ending with nst = 0), each through Stab_step.
!
!   su2 | mz      N_FL = 1, N_SUN = 2 (complex phases) | N_FL = 2, N_SUN = 2, Mz: after every step G (device copy fetched with
!                 gpu_g_host) agrees with the host variant to 1e-12 (relative Frobenius norm), the CGR phases to 1e-12, the
!                 guard numbers (max |G_new - G_wrapped|) to 1e-10 and no non-finite entry is counted. The comparison can fail:
!                 a host G with one element moved by 1e-8 is told apart.
!   disabled      acceleration file gpu_disable = .true.: the device variant is picked and runs the host variant, bit for bit
!                 (G, phase, guard numbers, UDV storage).
!   nwrap         Walker_set_nwrap with the stack on the device stops the run.
! This program should exit successfully (return code 0) in the modes that are expected to pass.
Program Test_slot_stab
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Clear_Ham_state, Ltrot, Ndim, N_FL, N_FL_eff, Calc_Fl_map
#ifdef MPI
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, get_Nwrap, &
       &                     set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Setup_gpu_stack => Device_setup_stack, Finalize_gpu => Device_finalize, Device_retire
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR, &
       &                    Walker_set_nwrap
  Use gpu_state_mod, only: gpu_active
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_untrack
  Use gpu_tau_mod, only: gpu_host_sweep
  Use gpu_update_mod, only: gpu_g_host, gpu_g_host_wrote, gpu_g_wrap
  Use device_path_mod, only: Device_walker_store, Device_walker_load
  Use stabilisation_mod, only: g_check_t, Stab_pick, Stab_begin, Stab_step
  Use Control, only: control_init
  Use linalg_mod, only: la_device_t, la_set_device
  Use device_memory_mod, only: Sync_sweep, Sync_bytes, SYNC_RUN
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit, int64
  Implicit none

  Real (Kind=Kind(0.d0)), parameter :: TOL = 1.d-12, TOL_GUARD = 1.d-10
  Type (qmc_walker_t) :: w, h
  Type (g_check_t) :: cw(2), ch(2)
  Character (len=64) :: mode
  Integer :: n_fail, N_op, pass, nst, group_comm, n_sync
  Complex (Kind=Kind(0.d0)), allocatable :: G_first(:,:,:)
  Logical :: bitwise
  Real (Kind=Kind(0.d0)) :: d
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
  group_comm = MPI_COMM_WORLD
#else
  group_comm = 0
#endif
  n_fail = 0
  Call get_command_argument(1, mode)
  If (all(trim(mode) /= [Character(len=12) :: 'su2', 'mz', 'disabled', 'nwrap', 'fetch', 'switch', 'crossed', 'parked-stab', 'host-layout', 'host-sweep', 'nested-sweep'])) then
     Write(error_unit,*) 'usage: 63-slot-stab su2|mz|disabled|nwrap|fetch|switch|crossed|parked-stab|host-layout|host-sweep|nested-sweep'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  bitwise = trim(mode) == 'disabled'

  Call setup_model_for_run(any(trim(mode)==[Character(len=11) :: 'mz','fetch','switch','crossed','parked-stab']),N_op)
  Call control_init(group_comm)
  Call Walker_layout(w, Ltrot, get_Nwrap())
  Call Walker_alloc(w)
  Call Setup_gpu(w, 'info')
  If (bitwise) then
     If (gpu_active) Call fail('GPU path active with gpu_disable')
  else
     If (.not. gpu_active) Call fail('GPU path inactive')
     If (.not. gpu_stab_on) Call fail('device stabilisation off')
  Endif
  Call Walker_init_stack(w)
  Call Walker_init_GR(w)
  Call Setup_gpu_stack(w)
  h%sigma = w%sigma
  Call Walker_layout(h, Ltrot, get_Nwrap())
  Call Walker_alloc(h)
  Call Walker_init_stack(h)
  Call Walker_init_GR(h)

  If (trim(mode) == 'nwrap') then
     Call Walker_set_nwrap(w, Ltrot, 3)          ! stops: the stack is on the device
     Call fail('Walker_set_nwrap accepted a device stack')
  Endif

  allocate(G_first(Ndim,Ndim,N_FL))
  G_first = h%GR
  Do pass = 1, 2
     Call both_begin(+1)
     Do nst = 1, w%NSTM
        Call both_step(nst, +1)
     Enddo
     Call both_begin(-1)
     Do nst = w%NSTM - 1, 1, -1
        Call both_step(nst, -1)
     Enddo
     Call both_step(0, -1)
  Enddo
  If (.not. bitwise) then
     ! the comparison can fail: one element of the host G moved by 1e-8
     G_first = h%GR
     G_first(1,2,1) = G_first(1,2,1) + cmplx(1.d-8, 0.d0, kind(0.d0))
     If (rel_diff(w%GR, G_first) <= TOL) Call fail('a changed G is not detected')
  Endif

  If (mode=='switch' .or. mode=='crossed' .or. mode=='parked-stab') Call switch_walkers()
  If (mode=='fetch') Call fetch_check()
  If (mode=='host-layout') then
     ! Only w owns the device stack. The host comparison walker can rewrap.
     Call Walker_set_nwrap(h,Ltrot,3)
     If (h%Stab_nt(1)/=3) Call fail('host stack layout stayed fixed')
  Endif
  If (mode=='host-sweep' .or. mode=='nested-sweep') then
     Call gpu_host_sweep(w,.true.)
     If (.not.gpu_stab_on) Call fail('host sweep changed the run configuration')
     If (mode=='nested-sweep') Call gpu_host_sweep(w,.true.)
     Call gpu_host_sweep(w,.false.)
     If (.not.gpu_stab_on) Call fail('host sweep lost device stabilisation')
  Endif
  Call Finalize_gpu(w)
  Call Walker_dealloc(w)
  Call Walker_dealloc(h)
  Call Clear_Ham_state()
  If (n_fail > 0) then
     Write(error_unit,*) 'slot-stab test (', trim(mode), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'slot-stab test passed: ', trim(mode)

contains

  Subroutine count_sync()
    n_sync=n_sync+1
  End Subroutine count_sync

  ! GPU=host has an empty backend table. Count explicit waits around the
  ! real host reader without replacing any vendor routine.
  Subroutine fetch_check()
    Type(la_device_t) :: backend
    Integer(int64) :: bytes
    Character(*), parameter :: down='G, after the device update'
    If (N_FL_eff/=2) Call fail('expected two computed flavours')
    Call gpu_g_host_wrote(w%device%g)
    w%GR=(7.d0,9.d0)
    G_first=w%GR
    Call gpu_g_wrap(w%device%g,w%GR)
    w%GR=(0.d0,0.d0)
    Call Sync_sweep()
    bytes=Sync_bytes(SYNC_RUN,down)
    n_sync=0
    backend%sync=>count_sync
    Call la_set_device(backend)
    Call gpu_g_host(w%device%g,w%GR)
    If (n_sync/=0) Call fail('redundant wait before synchronous download')
    If (any(transfer(w%GR,[0_int64])/=transfer(G_first,[0_int64]))) Call fail('stale host data')
    If (Sync_bytes(SYNC_RUN,down)-bytes/=32_int64*Ndim*Ndim) Call fail('wrong G download size')
    bytes=Sync_bytes(SYNC_RUN,down)
    Call w%device%g%device_read(w%logical_id,1)
    Call gpu_g_host(w%device%g,w%GR)
    Call gpu_g_host(w%device%g,w%GR)
    If (n_sync/=1) Call fail('expected one wait for an outstanding reader without a copy')
    If (Sync_bytes(SYNC_RUN,down)/=bytes) Call fail('coherent G downloaded again')
    Call la_set_device(la_device_t())
  End Subroutine fetch_check

  !> @brief The real wk_c store and load retain both the device values and
  !> the per-flavour choice of host or device data. Poison stale host entries.
  Subroutine switch_walkers()
    Integer(int64), allocatable :: first(:),second(:)
    If (N_FL_eff/=2 .or. N_FL/=2) Call fail('expected two computed flavours')
    h%logical_id=1
    w%GR(:,:,1)=(1.d0,2.d0)
    w%GR(:,:,2)=(3.d0,4.d0)
    first=transfer(w%GR,[0_int64])
    Call gpu_g_host_wrote(w%device%g)
    Call w%device%g%to_device(0,1,w%GR,'test flavour')
    Call w%device%g%device_wrote(0,1)
    w%GR(:,:,1)=(-9.d0,0.d0)
    Call gpu_stab_untrack(w%device,1,1)
    w%device%st_det_ok(1,2)=.false.
    Call Device_walker_store(w,1,2)
    Call Setup_gpu_stack(h)
    If (w%device%w_det_ok(1,1) .or. w%device%st_det_ok(1,2)) Call fail('lost parked determinant status')
    If (.not.h%device%w_det_ok(1,1) .or. .not.h%device%st_det_ok(1,2)) Call fail('crossed determinant status')
    If (mode=='parked-stab') then
       ! A parked walker must not reset the other walker's live UDV stack.
       Call Stab_begin(w,+1)
       Call fail('reset accepted a parked walker')
    Endif
    h%GR=(-5.d0,6.d0)
    second=transfer(h%GR,[0_int64])
    Call gpu_g_wrap(h%device%g,h%GR)
    h%GR=(-8.d0,0.d0)
    Call Device_walker_store(h,2,2)
    If (mode=='crossed') Call Device_walker_load(w,2,2)
    Call Device_walker_load(w,1,2)
    If (w%device%w_det_ok(1,1) .or. w%device%st_det_ok(1,2)) Call fail('lost restored determinant status')
    If (w%device%g%device_valid(0,2)) Call fail('lost host-only flavour')
    Call gpu_g_host(w%device%g,w%GR)
    If (any(transfer(w%GR,[0_int64])/=first)) Call fail('crossed device or host flavour')
    Call Device_walker_store(w,1,2)
    Call Device_walker_load(h,2,2)
    Call gpu_g_host(h%device%g,h%GR)
    If (any(transfer(h%GR,[0_int64])/=second)) Call fail('wrong second walker')
    Call Device_walker_store(h,2,2)
    Call Device_retire(h)
  End Subroutine switch_walkers

  Subroutine both_begin(dir)
    Integer, intent(in) :: dir
    Call Stab_pick('householder_qr', 'host')
    Call Stab_begin(h, dir)
    Call Stab_pick('householder_qr', 'openmp_offload')
    Call Stab_begin(w, dir)
  end Subroutine both_begin

  !> One step of both variants, then the comparison of G, the CGR phases and the guard numbers.
  Subroutine both_step(nst, dir)
    Integer, intent(in) :: nst, dir
    Integer :: nf, nf_eff
    Character (len=64) :: lab
    cw = g_check_t(); ch = g_check_t()
    w%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
    h%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
    Call Stab_pick('householder_qr', 'host')
    Call Stab_step(h, nst, dir, ch)
    Call Stab_pick('householder_qr', 'openmp_offload')
    Call Stab_step(w, nst, dir, cw)
    If (.not. bitwise) Call gpu_g_host(w%device%g,w%GR)
    Write(lab, '(A,I0,A,I0)') 'nst = ', nst, ' dir = ', dir
    If (bitwise) then
       If (any(w%GR /= h%GR) .or. any(w%Phase_array /= h%Phase_array)) Call fail(trim(lab)//': not the host variant bit for bit')
       Do nf_eff = 1, N_FL_eff
          nf = Calc_Fl_map(nf_eff)
          If (cw(nf)%xmax /= ch(nf)%xmax .or. cw(nf)%xsum /= ch(nf)%xsum) Call fail(trim(lab)//': guard numbers differ')
       Enddo
       Return
    Endif
    d = rel_diff(w%GR, h%GR)
    Write(*,'(A,A,A,ES10.3)') ' ', trim(lab), '  device vs host, G: ', d
    If (.not. (d <= TOL)) Call fail(trim(lab)//': G differs from the host variant')
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       If (.not. (abs(w%Phase_array(nf) - h%Phase_array(nf)) <= TOL)) Call fail(trim(lab)//': CGR phase differs')
       If (.not. (abs(cw(nf)%xmax - ch(nf)%xmax) <= TOL_GUARD)) Call fail(trim(lab)//': guard xmax differs')
       If (cw(nf)%n_bad_new /= 0 .or. cw(nf)%n_bad_old /= 0) Call fail(trim(lab)//': non-finite entries counted')
    Enddo
  end Subroutine both_step

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit,*) 'FAILED: ', msg
    n_fail = n_fail + 1
  end Subroutine fail

  !> max over the computed flavours of |A - B|_F / |B|_F
  Real (Kind=Kind(0.d0)) Function rel_diff(A, B)
    Complex (Kind=Kind(0.d0)), intent(in) :: A(:,:,:), B(:,:,:)
    Integer :: nf_eff, nf
    rel_diff = 0.d0
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       rel_diff = max(rel_diff, sqrt(sum(abs(A(:,:,nf) - B(:,:,nf))**2) / sum(abs(B(:,:,nf))**2)))
    Enddo
  end Function rel_diff

  !> Hubbard model, parameters and seeds written here, model and fields set up as main does (58-slot-propagate).
  Subroutine setup_model_for_run(mz, N_op)
    Logical, intent(in) :: mz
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
    Write(u,'(A)') 'Checkerboard = .T.'
    Write(u,'(A)') 'Symm = .T.'
    If (mz) then
       Write(u,'(A)') 'N_SUN = 2'
       Write(u,'(A)') 'N_FL = 2'
    else
       Write(u,'(A)') 'N_SUN = 2'
       Write(u,'(A)') 'N_FL = 1'
    endif
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Hubbard'
    If (mz) then
       Write(u,'(A)') 'Mz = .T.'
    else
       Write(u,'(A)') 'Mz = .F.'
    endif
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
    Call Test_debug_from_env()
    Call Test_accel_from_env()
    Call Setup_accel()
    Call set_ham_name('Hubbard')
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(N_op)
    Call Setup_fields(w%sigma, N_op, w%rng)
    Call Setup_update_schemes(w%sigma, N_op, 'info')
  end Subroutine setup_model_for_run

end Program Test_slot_stab
