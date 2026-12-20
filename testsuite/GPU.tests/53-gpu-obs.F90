! Test of the slot measure, device variant 'openmp_offload' (gpu_measure_mod) against the host variant 'host' (measure_mod),
! seam S3 (ticket luisthremer/ALF#28); registered only when the build has -DALF_GPU.
! Usage: 53-gpu-obs eq <case> [symm_row] | control 1 | cover <model> [N_SUN N_FL] | plan <rule>; one ctest per case (see
! CMakeLists.txt), every run in its own directory.
!
! Random G (and random GT0, G0T, G00, GTT, which are not Green functions: the observables are algebraic in them) go through
! Measure_eq / Measure_tau of the slot, once with the host variant (the model's ham%Obser / ham%ObserT on Symm(G), as the
! sweep) and once with the device variant (the plan of Predefined_Obs helper calls recorded at Setup_gpu, evaluated on the
! device copies G_d, GT0_d, ...) + gpu_measure_flush.  Every observable (counters, sign, scalars, Obs_Latt, Obs_Latt0,
! Obs_local) must agree to 1e-12 relative to the largest entry of that observable.  The first equal-time measurement
! uploads the host G (gpu_measure_g_dev), the second reads G_d only (the host array handed over is zero).
!
!   case   model         lattice            N_FL  Symm  ham_h0  tau on the device
!   sq1    Hubbard       Square 4x4          1    F     0       yes
!   sq1s   Hubbard       Square 4x4          1    T     0       yes
!   sq2    Hubbard       Square 4x4          2    F     0       yes
!   sq2s   Hubbard       Square 4x4          2    T     0       yes
!   sq2h   Hubbard       Square 4x4          2    T     0.5     yes (local observable)
!   bil1   Hubbard       Bilayer_honeycomb   1    F     0       yes (U = 4, U2 = 2)
!   bil2   Hubbard       Bilayer_honeycomb   2    T     0       yes
!   kondo  Kondo         Bilayer_square 4x4  1    T     -       yes (dimer and cotunneling, equal time and tau)
!   tv     tV            Square 4x4          1    T     -       yes (N_SUN = 1)
!   lrc    LRC           Square 4x4          1    T     -       yes
!   sp     Spin_Peierls  Square 4x4          1    T     -       yes (dimer, equal time and tau)
!   kondo4, kondo6, kondo8   as kondo with N_SUN = 4, 6, 8 (#44)
!   (sp4, sp2f: Spin_Peierls with N_SUN = 4 and with N_FL = 2 were removed with T44-3: the model refuses both sets)
!   spgarb as sp, with every observable accumulator NaN while Setup_gpu records and probes the plan (Alloc_obs has run, Init_obs
!          not: unset memory, as on the Max 1550, KNOWN_ISSUES T44-1): the probe must not read them; the plan stays on the device
!   spnan  as sp, with every field value NaN while Setup_gpu probes (restored afterwards): a NaN in a probe is never taken as
!          "the same twice", so the plan must go to the host variant (a formula reading G times a NaN field must not pass)
!   kondoheap, spheap  as kondo, sp (equal time and time displaced), seam S4, ticket #50: the heap holds NaN before the observables
!          are allocated, so every accumulator that is not zeroed at allocation starts as NaN (Alloc_obs has run, Init_obs not,
!          as at Device_setup). Expected, from the specification and not from the code: the arrays are 0 right after
!          Alloc_obs (bit pattern), and the start-up coverage puts both plans on the device. No measurement compare.
!   pv     Plain_Vanilla Square 4x4          2    T     -       yes (U > 0 at half filling: particle-hole reconstruction)
!   pvneg  Plain_Vanilla Square 4x4          2    T     -       yes (U < 0: reconstruction by complex conjugation)
!   pvnr   Plain_Vanilla Square 4x4          2    F     -       yes (chem /= 0, U > 0: no reconstruction, one-pass SpinDen)
!   pvf    Plain_Vanilla Square 4x4          2    F     -       yes (U > 0 at half filling, Symm F: reconstruction in place on G)
!   z2     Z2_Matter     Square 4x4          1    T     -       yes (parity sum and correlation, Green with site signs)
!
!   cover <model> [N_SUN N_FL]  coverage check: the model with its built-in defaults (empty namelists, as 36-Ham-smoke;
!               N_SUN and N_FL in VAR_Model_Generic if given), Ltau = 1,
!               sequential updates; the equal-time and the time-displaced plan must both run on the device. One ctest per
!               model of Prog/Hamiltonians.list, so a model that still measures a formula on the host fails here.
!
!   plan <rule> rules of the device plan (Z2_Matter set up; one helper call recorded by hand, the plan check must send it to the
!               host variant with a reason naming the rule): wcorr-tau (a weighted correlation helper in ObserT),
!               weights-parity (field weights not N x N and N), weights-gsign (fewer site signs than sites).
!
!   eq <case> <symm_row>  as eq <case>, and the DEVICE COVERAGE box after Setup_gpu must have the row of the Symm half step of
!               the measurement that the acceleration setting gpu_meas_symm_fact asks for (ticket #57; spec: with Symm on and the
!               device measurement on, one device row under the slot measure naming how Symm is applied):
!               symm_row = fact   'Symm half step: group kernels (gpu_meas_symm_fact = .true.)', no dense row
!               symm_row = dense  'Symm half step: dense products', no group-kernel row
!               symm_row = none   no Symm row at all (Symm = .F.)
!               The cases with gpu_meas_symm_fact = .true. (ctest gpu-obs-msf-*) compare the device variant with the factorised
!               Symm against the host variant, as every eq case.
!
!   probe       sq2h recording must leave production data intact and retain no pointer into the recording set
!   owners      two sq2h owners, until flush. Compare every channel to the isolated host subsequence, repeat the flush.
!   invalid-control  a nonfinite device value must be rejected even by the negative control on bil2
!   control 1   negative control on bil2: the device G + 1e-6; the disagreement must exceed the tolerance by at least 1e3
!               (ALF_GPU_FAULT=obs is run as an eq case that must fail).
! This program should exit successfully (return code 0) in the modes that are expected to pass.
Program Test_gpu_obs
  Use field_state_mod, only: field_view_t
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: ham, Clear_Ham_state, Ltrot, N_FL, Ndim, Obs_scal, Obs_eq, Obs_tau, Obs_local
#ifdef MPI
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Finalize_gpu => Device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use device_memory_mod, only: G_d, GT0_d, G0T_d, GTT_d, Sync_to_device
  Use gpu_state_mod, only: gpu_active
  Use gpu_stab_mod, only: gpu_stab_on
  Use gpu_measure_mod, only: gpu_measure_eq_dev, gpu_measure_tau_dev, gpu_measure_g_dev, &
       &                     gpu_measure_flush
  Use accelerate_mod, only: Measure_eq, Measure_tau, Measure_pick
  Use accel_coverage_mod, only: Coverage_write
  Use gpu_measure_mod, only: gpu_measure_plan_ok
  Use Predefined_Obs_device, only: Obs_dev_reset, Obs_dev_record_begin, Obs_dev_record_end, OBS_PLAN_EQ, OBS_PLAN_TAU
  Use Predefined_Obs_Parity, only: Predefined_Obs_eq_parity_measure, Predefined_Obs_eq_Green_sign_measure
  Use Predefined_Lattices, only: Predefined_Latt
  Use Lattices_v3, only: Lattice, Unit_cell
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit, int64
  Use ieee_arithmetic, only: ieee_value, ieee_quiet_nan

  Implicit none

  Type (qmc_walker_t), target :: walker
  Character (len=64) :: mode, cname, a3, a4, symm_row
  Integer :: n_fail, ncontrol
  Real (Kind=Kind(0.d0)), parameter :: tol = 1.d-12
  Complex (Kind=Kind(0.d0)), Allocatable :: buf(:)
  Integer :: nbuf
  Integer :: blk(64), nblk
  Character (len=24) :: blabel(64)
  Integer(int64) :: seed
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  n_fail = 0
  symm_row = ''
  seed = 987654321_int64
  Call get_command_argument(1, mode)
  Call get_command_argument(2, cname)
  Select case (trim(mode))
  Case ('eq')
     Call get_command_argument(3, symm_row)
     Call run_case(trim(cname), 0)
  Case ('groupeq','groupeq-four','groupeq-cross','groupeq-flush','groupeq-skip','groupeq-dense', &
       & 'groupeq-dest','groupeq-bin','groupeq-unflushed','groupeq-fixed','groupeq-layout','groupeq-dims','groupeq-live')
     Call run_case('sq2s',0)
  Case ('grouptau','grouptau-fixed','grouptau-four','grouptau-cross','grouptau-dest','grouptau-nt', &
       & 'grouptau-dense','grouptau-with-eq','grouptau-clock','grouptau-origin')
     Call run_case('sq2s',0)
  Case ('grouptau-recon')
     Call run_case('pv',0)
  Case ('grouptau-conj')
     Call run_case('pvneg',0)
  Case ('groupeq-local','grouptau-local')
     Call run_case('sq2h',0)
  Case ('groupeq-su2','grouptau-su2')
     Call run_case('sq1s',0)
  Case ('groupeq-plain','grouptau-plain')
     Call run_case('sq2',0)
  Case ('probe','owners')
     Call run_case('sq2h', 0)
  Case ('busy-eq','busy-tau','own-tau')
     Call run_case('sq2s', 0)
  Case ('invalid-control')
     Call run_case('bil2', 1)
  Case ('control')
     Read(cname,*) ncontrol
     Call run_case('bil2', ncontrol)
  Case ('cover')
     Call get_command_argument(3, a3)
     Call get_command_argument(4, a4)
     Call cover_model(trim(cname), trim(a3), trim(a4))
  Case ('plan')
     Call plan_rule(trim(cname))
  Case default
     Write(error_unit,*) 'usage: 53-gpu-obs eq <case> | busy-eq | busy-tau | control 1 | cover <model> [N_SUN N_FL] | plan <rule>'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Select
  If (n_fail > 0) then
     Write(error_unit,*) 'gpu-obs test FAILED (', trim(mode), ' ', trim(cname), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'gpu-obs test passed: ', trim(mode), ' ', trim(cname)

contains

  !> One case (see the header). control = 0: device against host, must agree. 1: device G + 1e-6, the disagreement must
  !> be at least 1e3 times the tolerance.
  Subroutine run_case(cs, control)
    Use Hamiltonian_main, only: observable_owner, Setup_observable_owners, Clear_observable_owners
    Use debug_config_mod, only: Debug_load
    Character (len=*), intent(in) :: cs
    Integer, intent(in) :: control
    Type(observable_owner) :: owners(2)
    Complex (Kind=Kind(0.d0)), Allocatable :: saved_owner(:,:)
    Integer :: nfl_req, nsun, L1, L2, k, nt
    Integer :: nts(3)
    Logical :: symm_c, tau_dev, dimer, nan_fields, nan_obs, heap_nan
    Integer :: io
    Complex (Kind=Kind(0.d0)) :: znan
    Complex (Kind=Kind(0.d0)), Allocatable :: f_save(:,:)
    Real (Kind=Kind(0.d0)) :: h0, w(3)
    Character (len=64) :: lat, model
    Complex (Kind=Kind(0.d0)), Allocatable :: Gh(:,:,:,:), Gs(:,:,:), Z0(:,:,:), Hbuf(:), Dbuf(:)
    Complex (Kind=Kind(0.d0)), Allocatable :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    Complex (Kind=Kind(0.d0)) :: ph(3)
    Integer :: hblk(64), nhb
    Character (len=24) :: hlabel(64)
    Integer :: N_op
    Real (Kind=Kind(0.d0)) :: worst, e
    Logical :: ok

    model = 'Hubbard'; lat = 'Square'; L1 = 4; L2 = 4; nsun = 2; h0 = 0.d0; tau_dev = .true.; dimer = .false.
    nan_fields = .false.; nan_obs = .false.; heap_nan = .false.
    Select case (cs)
    Case ('sq1');  nfl_req = 1; symm_c = .false.
    Case ('sq1s'); nfl_req = 1; symm_c = .true.
    Case ('sq2');  nfl_req = 2; symm_c = .false.
    Case ('sq2s'); nfl_req = 2; symm_c = .true.
    Case ('sq2h'); nfl_req = 2; symm_c = .true.;  h0 = 0.5d0
    Case ('bil1'); lat = 'Bilayer_honeycomb'; L1 = 2; L2 = 2; nfl_req = 1; symm_c = .false.
    Case ('bil2'); lat = 'Bilayer_honeycomb'; L1 = 2; L2 = 2; nfl_req = 2; symm_c = .true.
    Case ('kondo'); model = 'Kondo'; lat = 'Bilayer_square'; nfl_req = 1; symm_c = .true.; dimer = .true.
    Case ('tv');   model = 'tV'; nfl_req = 1; nsun = 1; symm_c = .true.
    Case ('lrc');  model = 'LRC'; nfl_req = 1; symm_c = .true.
    Case ('sp');   model = 'Spin_Peierls'; nfl_req = 1; symm_c = .true.; dimer = .true.
    Case ('kondo4', 'kondo6', 'kondo8')
       model = 'Kondo'; lat = 'Bilayer_square'; nfl_req = 1; symm_c = .true.; dimer = .true.; Read(cs(6:6),*) nsun
    Case ('kondoheap'); model = 'Kondo'; lat = 'Bilayer_square'; L1 = 16; L2 = 16; nfl_req = 1; symm_c = .true.; dimer = .true.; heap_nan = .true.
    Case ('sq2hheap'); nfl_req = 2; symm_c = .true.;  h0 = 0.5d0; L1 = 16; L2 = 16; heap_nan = .true.   ! Hubbard: Obs_local
    Case ('spheap'); model = 'Spin_Peierls'; L1 = 16; L2 = 16; nfl_req = 1; symm_c = .true.; dimer = .true.; heap_nan = .true.
    Case ('spnan'); model = 'Spin_Peierls'; nfl_req = 1; symm_c = .true.; dimer = .true.; nan_fields = .true.
    Case ('spgarb'); model = 'Spin_Peierls'; nfl_req = 1; symm_c = .true.; dimer = .true.; nan_obs = .true.
    Case ('pv');   model = 'Hubbard_Plain_Vanilla'; nfl_req = 2; nsun = 1; symm_c = .true.
    Case ('pvneg'); model = 'Hubbard_Plain_Vanilla'; nfl_req = 2; nsun = 1; symm_c = .true.; h0 = -1.d0
    Case ('pvnr'); model = 'Hubbard_Plain_Vanilla'; nfl_req = 2; nsun = 1; symm_c = .false.; h0 = 1.d0
    Case ('pvf');  model = 'Hubbard_Plain_Vanilla'; nfl_req = 2; nsun = 1; symm_c = .false.
    Case ('z2');   model = 'Z2_Matter'; nfl_req = 1; symm_c = .true.
    Case default
       Write(error_unit,*) 'unknown case ', cs
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    End Select
    nts = [0, 3, 7]
    Call write_parameters(trim(model), trim(lat), L1, L2, nfl_req, nsun, symm_c, h0)
    Call set_QMC_runtime_default_var()
    Call Test_debug_from_env()     ! debug namelist of the test (ALF_TEST_DEBUG), debug builds only
    ! The environment helper splits on commas, including those in a transfer name.
    If (mode=='groupeq-bin') Call Debug_load("&DEBUG"//new_line('a')//"sync_skip='observables, end of bin'"// &
         & new_line('a')//"/"//new_line('a'),"bin transfer control")
    Call Test_accel_from_env()    ! acceleration file of the test (ALF_TEST_ACCEL)
    Call Setup_accel()            ! acceleration settings: built-in defaults (no file); offers both variants of measure
    Call set_ham_name(trim(model))
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)            ! the start-up check of P2.8 needs at least one bin
    Call set_Ltau(merge(0,1,index(mode,'groupeq')==1))
    Call Setup_model(N_op)
    Call Setup_fields(walker%sigma, N_op, walker%rng)
    If (heap_nan) Call poison_heap()
    Call ham%Alloc_obs(merge(0,1,index(mode,'groupeq')==1))
    If (mode == 'owners') then
       ! A nonzero starting ID distinguishes the local offset from the ID.
       Call Setup_observable_owners(owners, [2,3])
       owners(1)%data%eq(1)%N = 9
       owners(2)%data%local(1)%Obs_Latt = (1.d0, 3.d0)
       owners(2)%data%tau(1)%Obs_Latt0 = (-4.d0, 2.d0)
       Do io = 1, 2
          Call pack_owner(owners(io), Hbuf)
          If (io == 1) Allocate(saved_owner(size(Hbuf), 2))
          saved_owner(:,io) = Hbuf
       Enddo
    Endif
    If (heap_nan) then
       Call check_allocated_zero()
    Endif
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
    Call Walker_layout(walker, Ltrot, 5)
    Call Walker_alloc(walker)
    If (index(mode,'group')==1) Then
       Call group_case()
       Call Walker_dealloc(walker)
       Call Clear_Ham_state()
       Return
    Endif
    znan = cmplx(ieee_value(1.d0, ieee_quiet_nan), ieee_value(1.d0, ieee_quiet_nan), kind(0.d0))
    If (nan_fields) then
       f_save = walker%sigma%f
       walker%sigma%f = znan
    Endif
    If (nan_obs) then                  ! unset accumulators (ham%Init_obs runs below, before the measurements)
       Do io = 1, size(Obs_scal); Obs_scal(io)%Obs_vec = znan; Enddo
       Do io = 1, size(Obs_eq); Obs_eq(io)%Obs_Latt = znan; Obs_eq(io)%Obs_Latt0 = znan; Enddo
       If (allocated(Obs_tau)) then
          Do io = 1, size(Obs_tau); Obs_tau(io)%Obs_Latt = znan; Obs_tau(io)%Obs_Latt0 = znan; Enddo
       Endif
    Endif
    If (mode == 'probe') then
       ! A plan may not borrow persistent destinations, even temporarily.
       Obs_scal(1)%N = 7
       Obs_scal(1)%Ave_sign = -0.5d0
       Obs_scal(1)%Obs_vec = (2.d0, -4.d0)
       Obs_local(1)%Obs_Latt = (1.d0, -3.d0)
       Obs_eq(1)%Obs_Latt = (-1.d0, 3.d0)
       Obs_tau(1)%Obs_Latt0 = (-4.d0, 2.d0)
       Call pack_all(Hbuf, nhb, hblk, hlabel)
    Endif
    Call Setup_gpu(walker, 'info')     ! records the plans of ham%Obser / ham%ObserT and decides device or host
    If (mode=='own-tau') Then
       If (.not.gpu_measure_eq_dev().or.gpu_measure_tau_dev()) Then
          Write(error_unit,*) 'missed a time-displaced formula outside the helpers'
          n_fail=n_fail+1
       Endif
       Call Finalize_gpu(walker)
       Call Walker_dealloc(walker)
       Call Clear_Ham_state()
       Return
    Endif
    If (len_trim(symm_row) > 0) Call check_symm_row(trim(symm_row))
    If (nan_fields) then
       walker%sigma%f = f_save
       If (gpu_measure_eq_dev()) then
          Write(error_unit,*) 'NaN fields in the probe: the plan must go to the host variant, it is on the device'
          n_fail = n_fail + 1
       Else
          Write(*,*) 'gpu-obs ', trim(cs), ': plan on the host variant as expected (NaN in the probe)'
       Endif
       Call Finalize_gpu(walker)
       Call Walker_dealloc(walker)
       Call Clear_Ham_state()
       Return
    Endif
    If (.not. gpu_active .or. .not. gpu_stab_on) then
       Write(error_unit,*) 'GPU path or device stabilisation inactive'
       n_fail = n_fail + 1
       Return
    Endif
#if defined(ALF_LA_HIP)
    If (dimer) then
       ! GPU=amd declines plans with a dimer step (KNOWN_ISSUES T28-1): the host variant measures
       If (gpu_measure_eq_dev()) then
          Write(error_unit,*) 'device variant of measure active with a dimer step on GPU=amd (expected: declined, T28-1)'
          n_fail = n_fail + 1
       Else
          Write(*,*) 'gpu-obs ', trim(cs), ': device variant declined on GPU=amd as expected (T28-1)'
       Endif
       Return
    Endif
#endif
    If (.not. gpu_measure_eq_dev()) then
       Write(error_unit,*) 'device variant of measure inactive (equal time), see the info file'
       n_fail = n_fail + 1
       Return
    Endif
    If (gpu_measure_tau_dev() .neqv. tau_dev) then
       Write(error_unit,*) 'device variant of measure (time displaced): active ', gpu_measure_tau_dev(), ', expected ', tau_dev
       n_fail = n_fail + 1
       Return
    Endif

    If (mode == 'probe') then
       Call check_detached_plan()
       Call check_lazy_pools(.false.)
       Call pack_all(Dbuf, nbuf, blk, blabel)
       Call require_pair(Hbuf, Dbuf, 'probe')
       If (any(Hbuf /= Dbuf)) then
          Write(error_unit,*) 'recording changed the sentinel values'
          n_fail = n_fail + 1
       Endif
       Deallocate(Hbuf)
    Endif
    Allocate(Gh(Ndim,Ndim,N_FL,2), Gs(Ndim,Ndim,N_FL), Z0(Ndim,Ndim,N_FL))
    Z0 = (0.d0, 0.d0)
    Do k = 1, 2
       Call fill_random(Gh(:,:,:,k))
    Enddo
    ph(1) = cmplx(1.d0, 0.d0, kind(0.d0)); ph(2) = cmplx(-0.6d0, 0.2d0, kind(0.d0)); ph(3) = cmplx(0.9d0, -0.1d0, kind(0.d0))
    w(1) = 1.d0; w(2) = 0.7d0; w(3) = 1.3d0

    If (mode == 'owners') then
       Do io = 1, 2
          Call pack_owner(owners(io), Dbuf)
          Call require_pair(saved_owner(:,io), Dbuf, 'owner sentinel')
          If (any(saved_owner(:,io) /= Dbuf)) then
             Write(error_unit,*) 'recording touched a walker destination'
             n_fail = n_fail+1
          Endif
       Enddo
       Call check_owners(owners, ph, w)
       Call Finalize_gpu(walker)
       Call Walker_dealloc(walker)
       Call Clear_observable_owners(owners)
       Call Clear_Ham_state()
       Return
    Endif

    ! ---- equal time, host variant: two measurements
    Call Measure_pick('host')
    Call ham%Init_obs(1)
    Do k = 1, 2
       Gs = Gh(:,:,:,k)
       Call Measure_eq(walker%measure, [field_view_t(walker%sigma)], Gs, Ndim, N_FL, 1, [ph(k)], 1, w(k))
    Enddo
    Allocate(Hbuf(1))
    Call pack_all(Hbuf, nhb, hblk, hlabel)

    ! ---- equal time, device variant: the first measurement uploads the host G, the second reads the device G only
    Call Measure_pick('openmp_offload')
    Call ham%Init_obs(1)
    Gs = Gh(:,:,:,1)
    If (control == 1) Gs = Gs + 1.d-6*Gh(:,:,:,2)     ! perturbed host G (uploaded)
    walker%GR = Gs
    Call gpu_measure_g_dev(walker%device%g,walker%GR)
    If (mode=='busy-eq') Call walker%measure%reset(Ndim,N_FL,.true.,.false.)
    Call Measure_eq(walker%measure, [field_view_t(walker%sigma)], G_d, Ndim, N_FL, 1, [ph(1)], 1, w(1))
    If (mode=='busy-eq') Call walker%measure%complete()
    Call walker%device%g%complete(walker%logical_id,0)
    G_d = Gh(:,:,:,2)
    If (control == 1) G_d = G_d + 1.d-6*Gh(:,:,:,1)
    ! H->D: test input, the device copy of G is set by the host
    Call Sync_to_device('test input', size(G_d), G_d)
    Do k=1,N_FL
       Call walker%device%g%device_wrote(walker%logical_id,k)
    Enddo
    walker%GR = Z0
    Call gpu_measure_g_dev(walker%device%g,walker%GR)                         ! G_d is current: nothing is copied
    Call Measure_eq(walker%measure, [field_view_t(walker%sigma)], G_d, Ndim, N_FL, 1, [ph(2)], 1, w(2))
    Call gpu_measure_flush()
    Call pack_all(Dbuf, nbuf, blk, blabel)
    ! Even a deliberate disagreement must consist of valid measurements.
    If (mode == 'invalid-control') Dbuf(1) = znan
    worst = compare(Hbuf, Dbuf, nhb, hblk, hlabel, 'equal time')

    ! ---- time displaced (device: GT0_d, G0T_d, GTT_d of the tau pass, G_d as G00)
    If (tau_dev) then
       Allocate(GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL))
       Call Measure_pick('host')
       Call ham%Init_obs(1)
       seed = 555555555_int64
       Do k = 1, 3
          nt = nts(k)
          Call fill_random(GT0); Call fill_random(G0T); Call fill_random(G00); Call fill_random(GTT)
          Call Measure_tau(walker%measure, [field_view_t(walker%sigma)], GT0, G0T, G00, GTT, Ndim, N_FL, 1, [ph(k)], nt, nt, 0, w(k), .false.)
       Enddo
       Call pack_all(Hbuf, nhb, hblk, hlabel)
       If (mode == 'probe') Call check_lazy_pools(.true.)
       Call Measure_pick('openmp_offload')
       Call ham%Init_obs(1)
       seed = 555555555_int64                       ! same matrices again: replay the fill
       Do k = 1, 3
          nt = nts(k)
          Call fill_random(GT0); Call fill_random(G0T); Call fill_random(G00); Call fill_random(GTT)
          If (control == 1) GT0 = GT0 + 1.d-6*G0T
          GT0_d = GT0; G0T_d = G0T; G_d = G00; GTT_d = GTT
          ! H->D: test input
          Call Sync_to_device('test input', size(GT0_d), GT0_d)
          Call Sync_to_device('test input', size(G0T_d), G0T_d)
          Call Sync_to_device('test input', size(G_d), G_d)
          Call Sync_to_device('test input', size(GTT_d), GTT_d)
          walker%measure%g00_same=.false.
          If (mode=='busy-tau') Call walker%measure%reset(Ndim,N_FL,.true.,.true.)
          Call Measure_tau(walker%measure, [field_view_t(walker%sigma)], GT0_d, G0T_d, G_d, GTT_d, Ndim, N_FL, 1, [ph(k)], nt, nt, 0, w(k), .false.)
          If (mode=='busy-tau') Call walker%measure%complete()
       Enddo
       Call gpu_measure_flush()
       Call pack_all(Dbuf, nbuf, blk, blabel)
       e = compare(Hbuf, Dbuf, nhb, hblk, hlabel, 'time displaced')
       worst = max(worst, e)
    Endif

    Select case (control)
    Case (0)
       ok = (worst <= tol)
       Write(*,'(A,A,A,ES10.3,A,ES9.2)') ' gpu-obs ', cs, ': largest relative disagreement ', worst, ', tolerance ', tol
       If (.not. ok) n_fail = n_fail + 1
    Case default
       ok = (worst >= 1.d3*tol)
       Write(*,'(A,I0,A,ES10.3,A,ES9.2,A,L1)') ' gpu-obs negative control ', control, ': disagreement ', worst, ', 1e3 x tolerance ', &
            & 1.d3*tol, ', exceeded ', ok
       If (.not. ok) n_fail = n_fail + 1
    End Select
    Call Finalize_gpu(walker)
    If (mode == 'probe') Call check_lazy_pools(.false.)
    Call Walker_dealloc(walker)
    Call Clear_Ham_state()
  end Subroutine run_case

  !> The probe uses one sq2h owner. An eligible device plan may still
  !> execute tau on the host. A dormant plan needs no deferred pool.
  Subroutine check_lazy_pools(equal_time)
    Use gpu_measure_mod, only: gpu_measure_pool_bytes
    Use device_memory_mod, only: acc, tacc
    Logical, intent(in) :: equal_time
    Integer(int64) :: expected
    expected = 0_int64
    If (equal_time) expected = 16_int64 * (16 + 5*(16+1))
    If (allocated(tacc) .or. (allocated(acc) .neqv. equal_time) .or. gpu_measure_pool_bytes() /= expected) then
       Write(error_unit,*) 'inactive observable pool (expected vs counted bytes)', expected, gpu_measure_pool_bytes()
       n_fail = n_fail+1
    Endif
  End Subroutine check_lazy_pools

  !> Compare each device lane to its own host subsequence and compare the
  !> final pool in logical ID order. Visit the high IDs first. Leave the low
  !> group idle in the second bin and include positive and negative signs.
  Subroutine group_case()
    Use omp_lib, only: omp_is_initial_device
    Use Hamiltonian_main, only: observable_owner, Setup_observable_owners, Clear_observable_owners, Pool_observables
    Use resident_layout_mod, only: resident_shape_t
    Use device_memory_mod, only: G00_d
    Use device_memory_mod, only: Sync_bytes, SYNC_SETUP, resident_range_t, Dev_resident_publish, Dev_resident_begin, Dev_resident_end, &
         & Dev_resident_fetch, phase_d, prepared_d, nsigma_d, udw_U, udw_V, udw_D, udw_det, udv_U, udv_V, udv_D, udv_det
    Use gpu_state_mod, only: gpu_resident_prepare, gpu_resident_start, gpu_resident_finish
    Use gpu_wrap_mod, only: gpu_group_hop_init
    Use gpu_measure_mod, only: gpu_measure_group_plan, gpu_measure_group_setup, gpu_measure_finalize, &
         & gpu_measure_pool_bytes, gpu_measure_group_stats, group_measure_stats_t
    Integer, parameter :: ids(4)=[2,3,4,5], dp=kind(0.d0)
    Type(resident_shape_t) :: s
    Type(group_measure_stats_t) :: stats
    Type(observable_owner) :: owners(4)
    Type(qmc_walker_t), target :: lane(4)
    Type(field_view_t) :: views(4)
    Type(resident_range_t) :: ranges(4)
    Integer :: width,i,lo,hi,first,f,ib,j,nrep(4),groups,nh,hblk(64)
    Integer :: nt,ntimes,ngtau,neq,im,nscalar,nrecon,lt
    Integer(int64) :: before,start_bytes,fixture_bytes
    Character(24) :: labels(64)
    Complex(dp), allocatable :: g(:,:,:,:),ref(:,:),got(:),again(:),pooled(:),out(:),work(:,:,:)
    Complex(dp), allocatable :: tau(:,:,:,:,:,:),tw(:,:,:,:),last_tau(:,:,:)
    Complex(dp) :: phase(4)
    Real(dp) :: weight,worst
    Logical :: initial,with_eq,recon
    !$omp target map(from:initial)
    initial=omp_is_initial_device()
    !$omp end target
    Write(*,'(a,l1)') 'initial device=',initial
    width=merge(4,2,index(mode,'four')/=0)
    lt=merge(1,0,index(mode,'grouptau')==1)
    recon=mode=='grouptau-recon'.or.mode=='grouptau-conj'
    ntimes=3*lt
    nscalar=merge(4,3,recon)
    fixture_bytes=0
    Call Setup_observable_owners(owners,ids)
    Call gpu_resident_prepare(walker,'info',s)
    s%width=width
    s%owners=4
    s%first_id=ids(1)
    If (mode=='groupeq-dims') s%n=s%n+1
    Call gpu_measure_group_plan(walker%sigma,s)
    If (mode=='groupeq-layout') s%eq_slots=s%eq_slots-1
    Call gpu_resident_start(s)
    Call gpu_group_hop_init()
    Call gpu_measure_group_setup()
    Call check_detached_plan()
    If (.not.gpu_measure_eq_dev().or.(gpu_measure_tau_dev().neqv.(lt==1))) n_fail=n_fail+1
    If (lt==1) Allocate(tau(Ndim,Ndim,N_FL,4,4,ntimes),tw(Ndim,Ndim,N_FL,4))
    Allocate(g(Ndim,Ndim,N_FL,4),work(Ndim,Ndim,N_FL))
    phase_d=1
    prepared_d=0
    udw_U=0
    udw_V=0
    udw_D=1
    udw_det=1
    udv_U=0
    udv_V=0
    udv_D=1
    udv_det=1
    Do i=1,4
       lane(i)%sigma=walker%sigma
       Call lane(i)%rng%fresh(4219+i,0,ids(i))
       views(i)=field_view_t(lane(i)%sigma,lane(i)%rng,logical_id=ids(i))
       Call fill_random(g(:,:,:,i))
       If (lt==1) Then
          Do im=1,ntimes
             Do j=1,4
                Call fill_random(tau(:,:,:,i,j,im))
             Enddo
          Enddo
       Endif
       f=1+(i-1)*N_FL
       G_d(:,:,f:f+N_FL-1)=g(:,:,:,i)
       phase(i)=cmplx((-1)**i*cos(i*0.2d0),sin(i*0.2d0),dp)
       phase_d(N_FL+1,i)=phase(i)
       nsigma_d(:,(i-1)*Ltrot+1:i*Ltrot)=lane(i)%sigma%f
       Call Dev_resident_publish(ranges(i),ids(i),0)
    Enddo

    groups=0
    ngtau=0
    neq=0
    worst=0.d0
    start_bytes=Sync_bytes(SYNC_SETUP,'')
    Do ib=1,2
       nrep=3-ib
       If (width==2.and.index(mode,'fixed')==0) nrep(1:2)=2-ib
       Call Measure_pick('host')
       Call ham%Init_obs(lt)
       Do i=1,4
          Do j=1,nrep(i)
             weight=(2*j+ib)*0.25d0
             work=g(:,:,:,i)
             Call Measure_eq(walker%measure,views(i:i),work,Ndim,N_FL,1,[phase(i)],j,weight)
             Do im=1,ntimes
                nt=(im-1)*Ltrot/2
                tw=tau(:,:,:,i,:,im)
                with_eq=mode=='grouptau-with-eq'.and.nt==Ltrot
                Call Measure_tau(walker%measure,views(i:i),tw(:,:,:,1),tw(:,:,:,2),tw(:,:,:,3),tw(:,:,:,4), &
                     & Ndim,N_FL,1,[phase(i)],nt,nt,0,weight,with_eq)
             Enddo
          Enddo
          Call pack_owner(owners(i),got)
          If (.not.allocated(ref)) Allocate(ref(size(got),4))
          ref(:,i)=got
       Enddo
       Call Pool_observables()
       Call pack_all(pooled,nh,hblk,labels)
       Call Measure_pick('openmp_offload')
       Call ham%Init_obs(lt)
       Do hi=4,width,-width
          lo=hi-width+1
          If (nrep(lo)==0) cycle
          Call Dev_resident_begin(ranges(lo:hi),ids(lo:hi),0,first)
          f=1+(lo-1)*N_FL
          If (mode=='groupeq-dest') owners(lo)%data%scal(1)%owner_slot=hi
          If (mode=='groupeq-cross') Call Measure_eq(walker%measure,views(hi:lo:-1),G_d(1,1,f),Ndim,N_FL,width, &
               & phase(lo:hi),1,1.d0)
          Do j=1,nrep(lo)
             weight=(2*j+ib)*0.25d0
             Call Measure_eq(walker%measure,views(lo:hi),G_d(1,1,f),Ndim,N_FL,width,phase(lo:hi),j,weight)
             groups=groups+1
             neq=neq+1
             Do im=1,ntimes
                nt=(im-1)*Ltrot/2
                ! Each displacement carries distinct complex matrices. Count only the fixture writes here.
                GT0_d=reshape(tau(:,:,:,lo:hi,1,im),shape(GT0_d))
                G0T_d=reshape(tau(:,:,:,lo:hi,2,im),shape(G0T_d))
                G00_d=reshape(tau(:,:,:,lo:hi,3,im),shape(G00_d))
                GTT_d=reshape(tau(:,:,:,lo:hi,4,im),shape(GTT_d))
                Call Sync_to_device('tau test input',size(GT0_d),GT0_d)
                Call Sync_to_device('tau test input',size(G0T_d),G0T_d)
                Call Sync_to_device('tau test input',size(G00_d),G00_d)
                Call Sync_to_device('tau test input',size(GTT_d),GTT_d)
                fixture_bytes=fixture_bytes+64_int64*Ndim*Ndim*N_FL*width
                If (mode=='grouptau-cross') Call Measure_tau(walker%measure,views(lo:hi),G0T_d,GT0_d,G00_d,GTT_d, &
                     & Ndim,N_FL,width,phase(lo:hi),0,0,0,1.d0,.false.)
                If (mode=='grouptau-clock') Call Measure_tau(walker%measure,views(lo:hi),GT0_d,G0T_d,G00_d,GTT_d, &
                     & Ndim,N_FL,width,phase(lo:hi),Ltrot,Ltrot/2,0,weight,.false.)
                If (mode=='grouptau-origin') Call Measure_tau(walker%measure,views(lo:hi),GT0_d,G0T_d,G00_d,GTT_d, &
                     & Ndim,N_FL,width,phase(lo:hi),nt,nt,1,weight,.false.)
                If (mode=='grouptau-nt') nt=Ltrot+1
                If (mode=='grouptau-dest') owners(lo)%data%tau(1)%owner_slot=hi
                with_eq=mode=='grouptau-with-eq'.and.nt==Ltrot
                If (with_eq) neq=neq+1
                Call Measure_tau(walker%measure,views(lo:hi),GT0_d,G0T_d,G00_d,GTT_d, &
                     & Ndim,N_FL,width,phase(lo:hi),nt,nt,0,weight,with_eq)
                ngtau=ngtau+1
             Enddo
          Enddo
          If (mode=='groupeq-flush') Call gpu_measure_flush()
          Call Dev_resident_end(ranges(lo:hi))
       Enddo
       Do i=1,4
          Call pack_owner(owners(i),got)
          If (any(got(blk(1:nblk))/=ref(blk(1:nblk),i))) n_fail=n_fail+1
          If (any(abs(owners(i)%data%eq(1)%Obs_Latt)>0.d0)) n_fail=n_fail+1
       Enddo
       If (mode=='groupeq-live') Call gpu_resident_finish(ranges)
       If (mode=='groupeq-unflushed') Call gpu_measure_finalize()
       before=flush_bytes()
       Call gpu_measure_flush()
       If (flush_bytes()-before/=2*gpu_measure_pool_bytes()) n_fail=n_fail+1
       Do i=1,4
          Call pack_owner(owners(i),got)
          worst=max(worst,compare(ref(:,i),got,nblk,blk,blabel,'raw grouped owner'))
          If (any(got(blk(1:nblk))/=ref(blk(1:nblk),i))) n_fail=n_fail+1
          If (i==4) Then
             If (compare(ref(:,3),got,nblk,blk,blabel,'crossed owner')<1.d3*tol) n_fail=n_fail+1
             If (lt==1) Then
                ! Removing just one displacement cannot be hidden by the bin totals.
                last_tau=owners(i)%data%tau(1)%Obs_Latt(:,Ltrot+1,:,:)
                owners(i)%data%tau(1)%Obs_Latt(:,Ltrot+1,:,:)=(0.d0,0.d0)
                Call pack_owner(owners(i),again)
                If (compare(ref(:,i),again,nblk,blk,blabel,'dropped tau')<1.d3*tol) n_fail=n_fail+1
                Associate(x=>owners(i)%data%tau(1)%Obs_Latt)
                  x(:,Ltrot+1,:,:)=x(:,Ltrot/2+1,:,:)
                  x(:,Ltrot/2+1,:,:)=last_tau
                  Call pack_owner(owners(i),again)
                  If (compare(ref(:,i),again,nblk,blk,blabel,'exchanged tau slices')<1.d3*tol) n_fail=n_fail+1
                  x(:,Ltrot/2+1,:,:)=x(:,Ltrot+1,:,:)
                  x(:,Ltrot+1,:,:)=last_tau
                End Associate
             Endif
             again=got
             again(2)=again(2)+(0.d0,0.01d0)
             If (compare(ref(:,i),again,nblk,blk,blabel,'altered imaginary')<1.d3*tol) n_fail=n_fail+1
          Endif
       Enddo
       Call Pool_observables()
       Call pack_all(out,nh,hblk,labels)
       worst=max(worst,compare(pooled,out,nh,hblk,labels,'pooled'))
       before=flush_bytes()
       Call gpu_measure_flush()
       If (flush_bytes()/=before) n_fail=n_fail+1
       Call Pool_observables()
       Call pack_all(again,nh,hblk,labels)
       If (any(out/=again)) n_fail=n_fail+1
    Enddo
    Call gpu_measure_group_stats(stats)
    nrecon=merge(neq+3*ngtau,0,recon)
    If (ngtau/=ntimes*groups.or.stats%tau/=ngtau.or.stats%tcorr/=3*ngtau.or.stats%recon/=nrecon) n_fail=n_fail+1
    If (stats%eq/=neq.or.stats%flush/=2.or.stats%scalar/=nscalar*neq.or.stats%corr/=3*neq) n_fail=n_fail+1
    If (stats%vec/=merge(neq,0,allocated(Obs_local))) n_fail=n_fail+1
    If (stats%scalar_bytes/=16_int64*s%measure_steps*width*neq) n_fail=n_fail+1
    If (stats%weight_bytes/=16_int64*s%measure_steps*width*(neq+ngtau)) n_fail=n_fail+1
    If (stats%bin_bytes/=4*gpu_measure_pool_bytes()) n_fail=n_fail+1
    If (Sync_bytes(SYNC_SETUP,'tau test input')/=fixture_bytes) n_fail=n_fail+1
    If (Sync_bytes(SYNC_SETUP,'')-start_bytes-fixture_bytes/=stats%scalar_bytes+stats%weight_bytes+stats%bin_bytes) n_fail=n_fail+1
    Write(*,*) 'tau samples, eq, scalar, correlations, recon=',ngtau,neq,stats%scalar,stats%tcorr,stats%recon
    Write(*,*) 'group measures, width, max error=',groups,width,worst
    If (worst>tol) n_fail=n_fail+1
    Do i=1,4
       Call Dev_resident_fetch(ranges(i),ids(i),0)
       f=1+(i-1)*N_FL
       If (any(G_d(:,:,f:f+N_FL-1)/=g(:,:,:,i))) n_fail=n_fail+1
    Enddo
    Call gpu_measure_finalize()
    Call gpu_resident_finish(ranges)
    Call Clear_observable_owners(owners)
  End Subroutine group_case

  !> Compare each interleaved destination to its own host-only subsequence.
  !> Each slot call is still width one. The second bin leaves owner 0 idle.
  Subroutine check_owners(owners, ph, w)
    Use Hamiltonian_main, only: observable_owner
    Type(observable_owner), intent(in) :: owners(:)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph(3)
    Real (Kind=Kind(0.d0)), intent(in) :: w(3)
    Type :: result
       Complex (Kind=Kind(0.d0)), allocatable :: v(:)
    End Type
    Type(result) :: ref(2), got(2)
    Complex (Kind=Kind(0.d0)), allocatable :: again(:)
    Integer :: ib, i, j, last, ids(3)
    Integer(int64) :: before
    Real (Kind=Kind(0.d0)) :: e

    Do ib = 1, 2
       ids = [0,1,0]
       last = 3
       If (ib == 2) then
          ids(1) = 1
          last = 1
       Endif
       Call Measure_pick('host')
       Do i = 1, 2
          Call ham%Init_obs(1)
          Do j = 1, last
             If (ids(j) == i-1) Call owner_sample(.false., 0, j, ph(j), w(j))
          Enddo
          Call pack_owner(owners(1), ref(i)%v)
       Enddo
       ! Ensure that the reference is sensitive to a crossed owner or a
       ! lost destination. Each nonempty sample includes all four families.
       Call require_pair(ref(1)%v, ref(2)%v, 'host reference contrast')
       If (maxval(abs(ref(1)%v-ref(2)%v)) < 1.d3*tol) then
          Write(error_unit,*) 'host reference lacks owner contrast'
          n_fail = n_fail+1
       Endif
       Call Measure_pick('openmp_offload')
       Call ham%Init_obs(1)
       Do j = 1, last
          Call owner_sample(.true., ids(j), j, ph(j), w(j))
       Enddo
       Do i = 1, 2
          Call check_deferred(owners(i), ref(i)%v, ib == 1 .or. i == 2)
       Enddo
       before = flush_bytes()
       Call gpu_measure_flush()
       Call check_pool_bytes(flush_bytes()-before)
       Do i = 1, 2
          Call pack_owner(owners(i), got(i)%v)
          e = compare(ref(i)%v, got(i)%v, nblk, blk, blabel, 'raw owner')
          Write(*,*) 'bin, owner, error', ib, i-1, e
          If (e > tol) n_fail = n_fail+1
          ! Packed counters (real part) and signed weights (imaginary) are exact.
          If (any(ref(i)%v(blk(1:nblk)) /= got(i)%v(blk(1:nblk)))) n_fail = n_fail+1
       Enddo
       ! Reject swapped ownership even when the bin sum is unchanged.
       e = compare(ref(1)%v, got(2)%v, nblk, blk, blabel, 'crossed')
       If (e < 1.d3*tol) n_fail = n_fail+1
       Call gpu_measure_flush()
       Do i = 1, 2
          Call pack_owner(owners(i), again)
          Call require_pair(got(i)%v, again, 'second flush')
          If (any(again /= got(i)%v)) then
             Write(error_unit,*) 'second flush changed owner ', i-1
             n_fail = n_fail+1
          Endif
       Enddo
    Enddo
  End Subroutine check_owners

  !> For this pinned model, the scalar values and all counters are immediate.
  !> Every other payload, including the backgrounds, must still be zero.
  !> Require a nonzero reference for each family on each contributing owner.
  Subroutine check_deferred(owner, reference, active)
    Use Hamiltonian_main, only: observable_owner
    Type(observable_owner), intent(in) :: owner
    Complex (Kind=Kind(0.d0)), intent(in) :: reference(:)
    Logical, intent(in) :: active
    Complex (Kind=Kind(0.d0)), allocatable :: pending(:), expected(:)
    Integer :: b, a, z
    Logical :: contrast(4)

    Call pack_owner(owner, pending)
    Call require_pair(reference, pending, 'before flush')
    expected = reference
    contrast = .false.
    Do b = 1, nblk
       a = blk(b)+1
       z = blk(b+1)-1
       If (reference(a-1) /= pending(a-1)) n_fail = n_fail+1
       If (maxval(abs(reference(a:z))) > 1.d3*tol) then
          Select case (blabel(b)(1:2))
          Case ('sc')
             contrast(1) = .true.
          Case ('lo')
             contrast(2) = .true.
          Case ('eq')
             contrast(3) = .true.
          Case ('ta')
             contrast(4) = .true.
          End Select
       Endif
       If (blabel(b)(1:2) == 'sc') cycle
       expected(a:z) = (0.d0, 0.d0)
       If (any(pending(a:z) /= (0.d0, 0.d0))) then
          Write(error_unit,*) 'deferred payload was visible before flush: ', trim(blabel(b))
          n_fail = n_fail+1
       Endif
    Enddo
    If (any(contrast .neqv. active)) then
       Write(error_unit,*) 'insufficient family contrast: ', contrast
       n_fail = n_fail+1
    Endif
    If (compare(expected, pending, nblk, blk, blabel, 'before flush') > tol) n_fail = n_fail+1
  End Subroutine check_deferred

  !> Check actual allocations and named transfers against the sq2h layout.
  !> Two walkers, 16 local elements, five equal-time and five tau channels,
  !> each with one background. Every channel here has a single orbital.
  Subroutine check_pool_bytes(transferred)
    Use gpu_measure_mod, only: gpu_measure_pool_bytes
    Use device_memory_mod, only: acc, acc0, tacc, tacc0, ob_vacc
    Integer(int64), intent(in) :: transferred
    Integer(int64) :: expected, actual
    expected = 2_int64 * 16 * (16 + 5*(16+1) + 5*(16*(Ltrot+1)+1))
    If (.not. (allocated(acc) .and. allocated(acc0) .and. allocated(tacc) .and. allocated(tacc0) .and. allocated(ob_vacc))) then
       Write(error_unit,*) 'missing deferred observable pool'
       n_fail = n_fail+1
       Return
    Endif
    actual = 16_int64 * (size(acc) + size(acc0) + size(tacc) + size(tacc0) + size(ob_vacc))
    If (gpu_measure_pool_bytes() /= expected .or. actual /= expected .or. transferred /= 2*expected) then
       Write(error_unit,*) 'pool bytes (expected, estimate, allocated, transferred)', &
            & expected, gpu_measure_pool_bytes(), actual, transferred
       n_fail = n_fail+1
    Endif
  End Subroutine check_pool_bytes

  Integer(int64) Function flush_bytes()
    Use device_memory_mod, only: Sync_bytes, SYNC_SETUP
    ! All calls here precede the first Monte Carlo sweep.
    flush_bytes = Sync_bytes(SYNC_SETUP, 'observables, end of bin') + Sync_bytes(SYNC_SETUP, 'tau observables, end of bin')
  End Function flush_bytes

  !> The matrices and weights depend only on the sample number, independent
  !> of the execution order. Each sample has an independent tau origin.
  Subroutine owner_sample(device, id, j, phase, weight)
    Logical, intent(in) :: device
    Integer, intent(in) :: id, j
    Complex (Kind=Kind(0.d0)), intent(in) :: phase
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Complex (Kind=Kind(0.d0)) :: g(Ndim,Ndim,N_FL), gt0(Ndim,Ndim,N_FL), g0t(Ndim,Ndim,N_FL), gtt(Ndim,Ndim,N_FL)
    Type(field_view_t) :: lane(1)

    lane(1) = field_view_t(walker%sigma, logical_id=2+id)
    seed = 88888_int64 + j
    Call fill_random(g)
    If (device) then
       G_d = g
       Call Sync_to_device('test input', size(G_d), G_d)
       Call Measure_eq(walker%measure, lane, G_d, Ndim, N_FL, 1, [phase], 1, weight)
    Else
       Call Measure_eq(walker%measure, lane, g, Ndim, N_FL, 1, [phase], 1, weight)
    Endif
    Call fill_random(gt0); Call fill_random(g0t); Call fill_random(g); Call fill_random(gtt)
    walker%measure%g00_same = .false.
    If (device) then
       GT0_d = gt0; G0T_d = g0t; G_d = g; GTT_d = gtt
       Call Sync_to_device('test input', size(GT0_d), GT0_d)
       Call Sync_to_device('test input', size(G0T_d), G0T_d)
       Call Sync_to_device('test input', size(G_d), G_d)
       Call Sync_to_device('test input', size(GTT_d), GTT_d)
       Call Measure_tau(walker%measure, lane, GT0_d, G0T_d, G_d, GTT_d, Ndim, N_FL, 1, [phase], 0, 0, 0, weight, .false.)
    Else
       Call Measure_tau(walker%measure, lane, gt0, g0t, g, gtt, Ndim, N_FL, 1, [phase], 0, 0, 0, weight, .false.)
    Endif
  End Subroutine owner_sample

  Subroutine pack_owner(owner, v)
    Use Hamiltonian_main, only: observable_owner
    Type(observable_owner), intent(in) :: owner
    Complex (Kind=Kind(0.d0)), allocatable, intent(out) :: v(:)
    Integer :: nb
    Call pack_set(v, nb, blk, blabel, owner%data%scal, owner%data%local, owner%data%eq, owner%data%tau)
  End Subroutine pack_owner

  !> A completed plan must retain only channel indices, with no dangling target.
  Subroutine check_detached_plan()
    Use Predefined_Obs_device, only: obs_nref, obs_refs
    Integer :: r
    If (obs_nref < 1) n_fail = n_fail + 1
    Do r = 1, obs_nref
       If (associated(obs_refs(r)%latt) .or. associated(obs_refs(r)%latt0) .or. associated(obs_refs(r)%loc)) then
          Write(error_unit,*) 'recorded observable still retains a live pointer', r
          n_fail = n_fail + 1
          Return
       Endif
    Enddo
  End Subroutine check_detached_plan

  !> The Symm row of the DEVICE COVERAGE box (see the header, eq <case> <symm_row>): written to a file, searched line by line.
  Subroutine check_symm_row(want)
    Character (len=*), intent(in) :: want
    Character (len=*), parameter :: FACT = 'Symm half step: group kernels (gpu_meas_symm_fact = .true.)'
    Character (len=*), parameter :: DENSE = 'Symm half step: dense products'
    Character (len=300) :: line
    Integer :: u, ios, n_fact, n_dense, n_any
    Logical :: ok
    Open(newunit=u, file='coverage.txt', status='replace', action='readwrite')
    Call Coverage_write(u, .true.)
    Rewind(u)
    n_fact = 0; n_dense = 0; n_any = 0
    Do
       Read(u,'(A)', iostat=ios) line
       If (ios /= 0) exit
       If (index(line, 'Symm half step') > 0) n_any = n_any + 1
       If (index(line, 'device') > 0 .and. index(line, FACT) > 0) n_fact = n_fact + 1
       If (index(line, 'device') > 0 .and. index(line, DENSE) > 0) n_dense = n_dense + 1
    Enddo
    Close(u)
    Select case (want)
    Case ('fact');  ok = (n_fact == 1 .and. n_any == 1)
    Case ('dense'); ok = (n_dense == 1 .and. n_any == 1)
    Case ('none');  ok = (n_any == 0)
    Case default
       Write(error_unit,*) 'unknown symm_row ', want
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    End Select
    Write(*,'(A,A,A,I0,A,I0,A,I0,A,L1)') ' gpu-obs symm row ', want, ': group-kernel rows ', n_fact, ', dense rows ', n_dense, &
         & ', Symm rows ', n_any, ', ok ', ok
    If (.not. ok) n_fail = n_fail + 1
  end Subroutine check_symm_row

  !> Coverage check of one model (see the header): built-in defaults, Ltau = 1; both plans must run on the device.
  Subroutine cover_model(model, nsun, nfl)
    Character (len=*), intent(in) :: model, nsun, nfl
    Integer :: u, i, N_op
    Open(newunit=u, file='parameters', status='replace', action='write')
    Write(u,'(A)') '&VAR_lattice /'
    If (len(nsun) > 0) then                      ! a parameter set other than the defaults (#44)
       Write(u,'(A)') '&VAR_Model_Generic'
       Write(u,'(A)') ' N_SUN = '//nsun//', N_FL = '//nfl
       Write(u,'(A)') '/'
    else
       Write(u,'(A)') '&VAR_Model_Generic /'
    endif
    If (model == 'Spin_Peierls') then            ! the phonon parameters have no usable default (as 36-Ham-smoke)
       Write(u,'(A)') '&VAR_Spin_Peierls'
       Write(u,'(A)') ' Ham_Lambda=1.0, Ham_Omega0=1.0'
       Write(u,'(A)') '/'
    else
       Write(u,'(A)') '&VAR_'//model//' /'
    endif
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
    Call set_ham_name(model)
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(N_op)
    Call Setup_fields(walker%sigma, N_op, walker%rng)
    Call ham%Alloc_obs(1)
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
    Call Walker_layout(walker, Ltrot, 5)
    Call Walker_alloc(walker)
    Call Setup_gpu(walker, 'info')
    If (.not. gpu_active .or. .not. gpu_stab_on) then
       Write(error_unit,*) 'cover ', model, ': GPU path or device stabilisation inactive'
       n_fail = n_fail + 1
    elseif (.not. gpu_measure_eq_dev()) then
       Write(error_unit,*) 'cover ', model, ': equal-time observables measured on the host (reason: info file, step 1e)'
       n_fail = n_fail + 1
    elseif (.not. gpu_measure_tau_dev()) then
       Write(error_unit,*) 'cover ', model, ': time-displaced observables measured on the host (reason: info file, step 1e)'
       n_fail = n_fail + 1
    else
       Write(*,*) 'gpu-obs cover ', model, ': equal time and time displaced on the device'
    endif
    Call Finalize_gpu(walker)
    Call Walker_dealloc(walker)
    Call Clear_Ham_state()
  end Subroutine cover_model

  !> One plan rule (see the header): Z2_Matter set up as the case z2, then one helper call recorded by hand into a fresh
  !> plan; the plan check must refuse it with a reason that names the rule.
  Subroutine plan_rule(rule)
    Character (len=*), intent(in) :: rule
    Integer :: N_op, p, nd, N
    Integer, allocatable :: List(:,:), Invlist(:,:), isign(:)
    Real (Kind=Kind(0.d0)), allocatable :: facc(:,:), fac(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Gz(:,:,:)
    Character (len=64) :: lt
    Character (len=256) :: reason
    Character (len=16) :: want
    Type (Lattice) :: Latt
    Type (Unit_cell) :: Latt_unit
    Logical :: lk, ok
    Call write_parameters('Z2_Matter', 'Square', 4, 4, 1, 2, .true., 0.d0)
    Call set_QMC_runtime_default_var()
    Call Test_debug_from_env()
    Call Test_accel_from_env()
    Call Setup_accel()
    Call set_ham_name('Z2_Matter')
    Call set_Nwrap(5)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(N_op)
    Call Setup_fields(walker%sigma, N_op, walker%rng)
    Call ham%Alloc_obs(1)
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
    Call Walker_layout(walker, Ltrot, 5)
    Call Walker_alloc(walker)
    Call Setup_gpu(walker, 'info')
    lt = 'Square'
    Call Predefined_Latt(lt, 4, 4, nd, List, Invlist, Latt, Latt_unit)
    N = Latt%N
    Allocate(Gz(Ndim, Ndim, N_FL), isign(N), facc(N, N), fac(N))
    Gz = (0.d0, 0.d0); isign = 1; facc = 1.d0; fac = 1.d0
    Call Obs_dev_reset()
    Select case (rule)
    Case ('wcorr-tau')
       p = OBS_PLAN_TAU; want = 'ObserT'
       Call Obs_dev_record_begin(p)
       Call Predefined_Obs_eq_parity_measure(Latt, Gz, Gz, 2, facc, fac, (1.d0,0.d0), (1.d0,0.d0), Obs_eq(1))
    Case ('weights-parity')
       p = OBS_PLAN_EQ; want = 'weights'
       Deallocate(facc); Allocate(facc(N, N-1)); facc = 1.d0
       Call Obs_dev_record_begin(p)
       Call Predefined_Obs_eq_parity_measure(Latt, Gz, Gz, 2, facc, fac, (1.d0,0.d0), (1.d0,0.d0), Obs_eq(1))
    Case ('weights-gsign')
       p = OBS_PLAN_EQ; want = 'weights'
       Deallocate(isign); Allocate(isign(N-1)); isign = 1
       Call Obs_dev_record_begin(p)
       Call Predefined_Obs_eq_Green_sign_measure(Latt, Gz, 2, isign, (1.d0,0.d0), (1.d0,0.d0), Obs_eq(1))
    Case default
       Write(error_unit,*) 'unknown plan rule ', rule
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    End Select
    lk = Obs_dev_record_end()
    reason = ''
    ok = gpu_measure_plan_ok(p, lk, reason)
    If (ok) then
       Write(error_unit,*) 'plan ', rule, ': the plan check accepted the plan'
       n_fail = n_fail + 1
    elseif (index(reason, trim(want)) == 0) then
       Write(error_unit,*) 'plan ', rule, ': refused, but the reason does not name the rule: ', trim(reason)
       n_fail = n_fail + 1
    else
       Write(*,*) 'gpu-obs plan ', rule, ': refused (', trim(reason), ')'
    endif
    Call Obs_dev_reset()
    Call Finalize_gpu(walker)
    Call Walker_dealloc(walker)
    Call Clear_Ham_state()
  end Subroutine plan_rule

  !> Fills the heap with NaN: complex arrays of every size from 1 to 6000 elements (and larger ones up to 2**20) are allocated,
  !> set to NaN and freed, so a later allocation of a similar size is likely to reuse NaN memory (seam S4, ticket #50).
  Subroutine poison_heap()
    Type blk_t
       Complex (Kind=Kind(0.d0)), Allocatable :: z(:)
    End Type blk_t
    Type (blk_t), Allocatable :: held(:)
    Integer :: i, nh, sz
    Complex (Kind=Kind(0.d0)) :: znan
    znan = cmplx(ieee_value(1.d0, ieee_quiet_nan), ieee_value(1.d0, ieee_quiet_nan), kind(0.d0))
    nh = 6000 + 14
    Allocate(held(nh))
    Do i = 1, nh
       If (i <= 6000) then
          sz = i
       Else
          sz = 6000 * 2**(i - 6000)
          If (sz > 2**20) sz = 2**20
       Endif
       Allocate(held(i)%z(sz))
       held(i)%z = znan
    Enddo
    Deallocate(held)
  End Subroutine poison_heap

  !> Right after Alloc_obs (no Init_obs yet): every accumulator is 0 in its bit pattern. Expected value from the specification
  !> (an allocated accumulator holds no measurement). The compare is on the bit pattern: -ffast-math may fold NaN == 0.
  Subroutine check_allocated_zero()
    Integer :: io, nbad
    nbad = 0
    If (allocated(Obs_scal)) then
       Do io = 1, size(Obs_scal)
          nbad = nbad + nonzero_bits(Obs_scal(io)%Obs_vec) + nz_ns(Obs_scal(io)%N, Obs_scal(io)%Ave_Sign)
       Enddo
    Endif
    If (allocated(Obs_eq)) then
       Do io = 1, size(Obs_eq)
          nbad = nbad + nonzero_bits(reshape(Obs_eq(io)%Obs_Latt, [size(Obs_eq(io)%Obs_Latt)])) + nonzero_bits(reshape(Obs_eq(io)%Obs_Latt0, [size(Obs_eq(io)%Obs_Latt0)])) &
               &  + nz_ns(Obs_eq(io)%N, Obs_eq(io)%Ave_Sign)
       Enddo
    Endif
    If (allocated(Obs_tau)) then
       Do io = 1, size(Obs_tau)
          nbad = nbad + nonzero_bits(reshape(Obs_tau(io)%Obs_Latt, [size(Obs_tau(io)%Obs_Latt)])) + nonzero_bits(reshape(Obs_tau(io)%Obs_Latt0, [size(Obs_tau(io)%Obs_Latt0)])) &
               &  + nz_ns(Obs_tau(io)%N, Obs_tau(io)%Ave_Sign)
       Enddo
    Endif
    If (allocated(Obs_local)) then
       Do io = 1, size(Obs_local)
          nbad = nbad + nonzero_bits(reshape(Obs_local(io)%Obs_Latt, [size(Obs_local(io)%Obs_Latt)])) &
               &  + nz_ns(Obs_local(io)%N, Obs_local(io)%Ave_Sign)
       Enddo
    Endif
    If (nbad > 0) then
       Write(error_unit,*) 'observable arrays not zero at allocation: ', nbad, ' non-zero words (heap was NaN before Alloc_obs)'
       n_fail = n_fail + 1
    Endif
  End Subroutine check_allocated_zero

  Integer Function nz_ns(n, s)
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(in) :: s
    nz_ns = count(transfer(s, [0_int64]) /= 0_int64)
    If (n /= 0) nz_ns = nz_ns + 1
  End Function nz_ns

  Integer Function nonzero_bits(x)
    Complex (Kind=Kind(0.d0)), intent(in) :: x(:)
    nonzero_bits = count(transfer(x, [0_int64], 2*size(x)) /= 0_int64)
  End Function nonzero_bits

  !> random complex entries in (-0.5, 0.5)
  Subroutine fill_random(A)
    Complex (Kind=Kind(0.d0)), intent(out) :: A(:,:,:)
    Integer :: i, j, f
    Real (Kind=Kind(0.d0)) :: x, y
    Do f = 1, size(A,3)
       Do j = 1, size(A,2)
          Do i = 1, size(A,1)
             x = rnd01(seed) - 0.5d0
             y = rnd01(seed) - 0.5d0
             A(i,j,f) = cmplx(x, y, kind(0.d0))
          Enddo
       Enddo
    Enddo
  end Subroutine fill_random

  !> every counter and accumulator of the Obs_* into one vector; blocks (start index) and labels in nb, bs, bl
  Subroutine pack_all(v, nb_out, bs, bl)
    Complex (Kind=Kind(0.d0)), Allocatable, intent(inout) :: v(:)
    Integer, intent(out) :: nb_out, bs(64)
    Character (len=24), intent(out) :: bl(64)
    Call pack_set(v, nb_out, bs, bl, Obs_scal, Obs_local, Obs_eq, Obs_tau)
  End Subroutine pack_all

  Subroutine pack_set(v, nb_out, bs, bl, Obs_scal, Obs_local, Obs_eq, Obs_tau)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_local
    Complex (Kind=Kind(0.d0)), Allocatable, intent(inout) :: v(:)
    Integer, intent(out) :: nb_out, bs(64)
    Character (len=24), intent(out) :: bl(64)
    Type(Obser_Vec), allocatable, intent(in) :: Obs_scal(:)
    Type(Obser_Latt_local), allocatable, intent(in) :: Obs_local(:)
    Type(Obser_Latt), allocatable, intent(in) :: Obs_eq(:), Obs_tau(:)
    Integer :: i
    Character (len=24) :: nm
    nblk = 0
    If (allocated(buf)) deallocate(buf)
    Allocate(buf(0))
    Do i = 1, size(Obs_scal,1)
       Write(nm,'(A,I0)') 'scal ', i
       Call push_start(nm, bs, bl)
       Call push([cmplx(dble(Obs_scal(i)%N), Obs_scal(i)%Ave_sign, kind(0.d0))])
       Call push(Obs_scal(i)%Obs_vec)
    Enddo
    If (allocated(Obs_local)) then
       Call push_start('local', bs, bl)
       Call push([cmplx(dble(Obs_local(1)%N), Obs_local(1)%Ave_sign, kind(0.d0))])
       Call push(reshape(Obs_local(1)%Obs_Latt, [size(Obs_local(1)%Obs_Latt)]))
    Endif
    Do i = 1, size(Obs_eq,1)
       Write(nm,'(A,A)') 'eq ', trim(Obs_eq(i)%File_Latt)
       If (i == 3 .and. size(Obs_eq,1) == 5) nm = 'eq SpinXY'
       If (i == 4 .and. size(Obs_eq,1) == 5) nm = 'eq SpinT'
       Call push_start(nm, bs, bl)
       Call push([cmplx(dble(Obs_eq(i)%N), Obs_eq(i)%Ave_sign, kind(0.d0))])
       Call push(reshape(Obs_eq(i)%Obs_Latt, [size(Obs_eq(i)%Obs_Latt)]))
       Call push(Obs_eq(i)%Obs_Latt0)
    Enddo
    If (allocated(Obs_tau)) then
       Do i = 1, size(Obs_tau,1)
          Write(nm,'(A,I0,A,A)') 'tau ', i, ' ', trim(Obs_tau(i)%File_Latt)
          Call push_start(nm, bs, bl)
          Call push([cmplx(dble(Obs_tau(i)%N), Obs_tau(i)%Ave_sign, kind(0.d0))])
          Call push(reshape(Obs_tau(i)%Obs_Latt, [size(Obs_tau(i)%Obs_Latt)]))
          Call push(Obs_tau(i)%Obs_Latt0)
       Enddo
    Endif
    nb_out = nblk
    bs(nblk+1) = size(buf) + 1
    If (allocated(v)) deallocate(v)
    Allocate(v(size(buf)))
    v = buf
  end Subroutine pack_set

  Subroutine push_start(label, bs, bl)
    Character (len=*), intent(in) :: label
    Integer, intent(inout) :: bs(64)
    Character (len=24), intent(inout) :: bl(64)
    nblk = nblk + 1
    bs(nblk) = size(buf) + 1
    bl(nblk) = label
  end Subroutine push_start

  Subroutine push(x)
    Complex (Kind=Kind(0.d0)), intent(in) :: x(:)
    Complex (Kind=Kind(0.d0)), Allocatable :: t(:)
    Allocate(t(size(buf) + size(x)))
    t(1:size(buf)) = buf
    t(size(buf)+1:) = x
    Call move_alloc(t, buf)
  end Subroutine push

  !> A malformed comparison cannot be scored as a large disagreement.
  !> Use exponent bits because -ffast-math can suppress floating-point NaN checks.
  Subroutine require_pair(H, D, what)
    Complex (Kind=Kind(0.d0)), intent(in) :: H(:), D(:)
    Character (len=*), intent(in) :: what
    If (size(H) == 0 .or. size(H) /= size(D) .or. &
         & any(ibits(transfer(H,[0_int64]),52,11) == 2047) .or. &
         & any(ibits(transfer(D,[0_int64]),52,11) == 2047)) then
       Write(error_unit,'(A)') 'gpu-obs invalid comparison: '//trim(what)
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
  End Subroutine require_pair

  !> largest per-block relative difference max|D-H| / max(max|H|, 1e-3); printed per block
  Real (Kind=Kind(0.d0)) Function compare(H, D, nb, bs, bl, what)
    Complex (Kind=Kind(0.d0)), intent(in) :: H(:), D(:)
    Integer, intent(in) :: nb, bs(64)
    Character (len=24), intent(in) :: bl(64)
    Character (len=*), intent(in) :: what
    Integer :: b, a, z
    Real (Kind=Kind(0.d0)) :: dm, hm, r
    compare = 0.d0
    Call require_pair(H, D, what)
    Do b = 1, nb
       a = bs(b); z = bs(b+1) - 1
       If (z < a) cycle
       dm = maxval(abs(D(a:z) - H(a:z)))
       hm = maxval(abs(H(a:z)))
       r = dm/max(hm, 1.d-3)
       If (any(ibits(transfer([dm,hm,r],[0_int64]),52,11) == 2047)) then
          Write(error_unit,'(A)') 'gpu-obs nonfinite relative error: '//trim(what)
          Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
       Endif
       compare = max(compare, r)
       If (r > 1.d-13 .and. what /= 'crossed') Write(*,'(A,A,A,A,A,ES10.3,A,ES10.3)') ' ', what, ' ', trim(bl(b)), ': max|D-H| ', dm, ', relative ', r
    Enddo
  end Function compare

  !> uniform number in [0,1)
  Real (Kind=Kind(0.d0)) function rnd01(s)
    Integer(int64), intent(inout) :: s
    s = mod(1103515245_int64*s + 12345_int64, 2147483648_int64)
    rnd01 = real(s, kind(0.d0))/2147483648.d0
  end function rnd01

  Subroutine write_parameters(model, lat, L1, L2, nfl_req, nsun, symm_c, h0)
    Character (len=*), intent(in) :: model, lat
    Integer, intent(in) :: L1, L2, nfl_req, nsun
    Logical, intent(in) :: symm_c
    Real (Kind=Kind(0.d0)), intent(in) :: h0
    Integer :: u, i
    Open(newunit=u, file='parameters', status='replace', action='write')
    Write(u,'(A)') '&VAR_lattice'
    Write(u,'(A,I0)') 'L1 = ', L1
    Write(u,'(A,I0)') 'L2 = ', L2
    Write(u,'(A)') 'Lattice_type = "'//lat//'"'
    Write(u,'(A)') 'Model = "'//model//'"'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Model_Generic'
    Write(u,'(A,L1)') 'Checkerboard = ',index(mode,'dense')==0
    If (index(mode,'group')==1.and.model=='Hubbard') Write(u,'(A)') 'Phi_X = 0.17d0'
    If (symm_c) then
       Write(u,'(A)') 'Symm = .T.'
    else
       Write(u,'(A)') 'Symm = .F.'
    endif
    Write(u,'(A,I0)') 'N_SUN = ', nsun
    Write(u,'(A,I0)') 'N_FL = ', nfl_req
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Select case (model)
    Case ('Hubbard')
       Write(u,'(A)') '&VAR_Hubbard'
       If (nfl_req == 2) then
          Write(u,'(A)') 'Mz = .T.'
       else
          Write(u,'(A)') 'Mz = .F.'
       endif
       Write(u,'(A)') 'Continuous = .F.'
       Write(u,'(A)') 'ham_T = 1.d0'
       Write(u,'(A)') 'ham_T2 = 1.d0'
       Write(u,'(A)') 'ham_Tperp = 1.d0'
       Write(u,'(A)') 'ham_chem = 0.d0'
       Write(u,'(A)') 'ham_U = 4.d0'
       Write(u,'(A)') 'ham_U2 = 2.d0'
       Write(u,'(A,F6.2)') 'ham_h0 = ', h0
    Case ('Kondo')
       Write(u,'(A)') '&VAR_Kondo'
       Write(u,'(A)') 'ham_T = 1.d0'
       Write(u,'(A)') 'ham_chem = 0.d0'
       Write(u,'(A)') 'ham_Uc = 0.5d0'
       Write(u,'(A)') 'ham_Uf = 1.d0'
       Write(u,'(A)') 'ham_JK = 2.d0'
    Case ('tV')
       Write(u,'(A)') '&VAR_tV'
       Write(u,'(A)') 'ham_T = 1.d0'
       Write(u,'(A)') 'ham_chem = 0.d0'
       Write(u,'(A)') 'ham_V = -1.d0'
       Write(u,'(A)') 'ham_T2 = 0.d0'
       Write(u,'(A)') 'ham_V2 = 4.d0'
       Write(u,'(A)') 'ham_Tperp = 0.d0'
       Write(u,'(A)') 'ham_Vperp = 1.d0'
    Case ('LRC')
       Write(u,'(A)') '&VAR_LRC'
       Write(u,'(A)') 'ham_T = 1.d0'
       Write(u,'(A)') 'ham_T2 = 1.d0'
       Write(u,'(A)') 'ham_Tperp = 1.d0'
       Write(u,'(A)') 'ham_chem = 1.d0'
       Write(u,'(A)') 'ham_U = 4.d0'
       Write(u,'(A)') 'ham_alpha = 0.1d0'
       Write(u,'(A)') 'Percent_change = 0.1d0'
    Case ('Hubbard_Plain_Vanilla')            ! h0 selects the Calc_Fl case: 0 half filling, U > 0; -1 U < 0; 1 chem /= 0
       Write(u,'(A)') '&VAR_Hubbard_Plain_Vanilla'
       Write(u,'(A)') 'ham_T = 1.d0'
       If (h0 < 0.d0) then
          Write(u,'(A)') 'ham_U = -4.d0'
          Write(u,'(A)') 'ham_chem = 0.5d0'
       elseif (h0 > 0.d0) then
          Write(u,'(A)') 'ham_U = 4.d0'
          Write(u,'(A)') 'ham_chem = 0.3d0'
       else
          Write(u,'(A)') 'ham_U = 4.d0'
          Write(u,'(A)') 'ham_chem = 0.d0'
       endif
       Write(u,'(A)') 'Dtau = 0.1d0'
       Write(u,'(A)') 'Beta = 2.d0'
    Case ('Z2_Matter')
       Write(u,'(A)') '&VAR_Z2_Matter'
       Write(u,'(A)') 'ham_T = 1.d0'
       Write(u,'(A)') 'ham_TZ2 = 1.d0'
       Write(u,'(A)') 'Ham_chem = 0.2d0'
       Write(u,'(A)') 'Ham_U = 0.5d0'
       Write(u,'(A)') 'Dtau = 0.1d0'
       Write(u,'(A)') 'Beta = 2.d0'
    Case ('Spin_Peierls')
       Write(u,'(A)') '&VAR_Spin_Peierls'
       Write(u,'(A)') 'ham_Jx = 1.d0'
       Write(u,'(A)') 'ham_Jy = 1.d0'
       Write(u,'(A)') 'ham_U = 1.5d0'
       Write(u,'(A)') 'ham_Lambda = 0.1d0'
       Write(u,'(A)') 'ham_omega0 = 0.5d0'
    End Select
    Write(u,'(A)') '/'
    Close(u)
    Open(newunit=u, file='seeds', status='replace', action='write')
    Do i = 1, 12
       Write(u,'(I10)') 1000003 * i + 17
    Enddo
    Close(u)
  end Subroutine write_parameters

end Program Test_gpu_obs
