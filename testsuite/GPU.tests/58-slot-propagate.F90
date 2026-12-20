! Seam S3 of the slot propagate_slice (ticket luisthremer/ALF#20): every variant against the host variant, through the slot.
! Usage: 58-slot-propagate <mode>; one ctest per mode, each in its own directory (Ham_set and the mirror write ./info).
! The model is Hubbard on a 4x4 square lattice, beta = 2, Dtau = 0.1 (as 51-gpu-wrap).
!
!   checkerboard | dense  random G (one walker, every flavour), slices 1, Ltrot/2, Ltrot, both directions: the
!                         openmp_offload variant on the device copy G_d agrees with the host variant within 1e-12
!                         (relative Frobenius norm); given host data it leaves the call to the host variant (bit for bit);
!                         the opposite direction is told apart (the comparison can fail). 'dense': Checkerboard = .F.
!   refuse                propagate_slice = host in the acceleration file while the GPU path is active: the run stops.
! This program should exit successfully (return code 0) in the modes that are expected to pass.
Program Test_slot_propagate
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
  Use device_path_mod, only: Setup_gpu => Device_setup, Finalize_gpu => Device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use device_memory_mod, only: G_d, Sync_to_device, Sync_to_host
  Use resident_layout_mod, only: resident_shape_t
  Use device_memory_mod, only: resident_range_t, Dev_resident_publish, Dev_resident_begin, Dev_resident_end, &
       & Dev_resident_fetch, Sync_bytes, Sync_sweep, SYNC_RUN, nsigma_d, phase_d, prepared_d, &
       & udw_U, udw_V, udw_D, udw_det, udv_U, udv_V, udv_D, udv_det
  Use gpu_state_mod, only: gpu_active, gpu_resident_prepare, gpu_resident_start, gpu_resident_finish
  Use gpu_wrap_mod, only: gpu_group_hop_init, gpu_group_products, gpu_group_gemms, gpu_wrapur_group, gpu_wrapul_group
  Use Hop_mod, only: Hop_mod_mmthr, Hop_mod_mmthlc
  Use Operator_mod, only: Op_mmultR
  Use Hamiltonian_main, only: Op_V
  Use iso_fortran_env, only: int64
  Use omp_lib, only: omp_is_initial_device
  Use accelerate_mod, only: Propagate_slice, Propagate_slice_pick
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none

  Real (Kind=Kind(0.d0)), parameter :: TOL = 1.d-12
  Type (qmc_walker_t) :: walker
  Character (len=64) :: mode
  Logical :: initial
  Integer :: n_fail, N_op, it, id, t, dir, ts(3)
  Complex (Kind=Kind(0.d0)), allocatable :: G0(:,:,:), Gh(:,:,:), Gx(:,:,:), Gw(:,:,:)
  Real (Kind=Kind(0.d0)) :: d
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif
  n_fail = 0
  Call get_command_argument(1, mode)
  If (index(mode,'group')/=1 .and. index(mode,'crossed')/=1 .and. all(trim(mode) /= [Character(len=12) :: 'checkerboard', 'dense', 'refuse'])) then
     Write(error_unit,*) 'usage: 58-slot-propagate checkerboard|dense|refuse'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif

  Call setup_model_for_run(index(mode,'dense') == 0, N_op)
  Call Walker_layout(walker, Ltrot, get_Nwrap())
  Call Walker_alloc(walker)
  If (index(mode,'group')==1 .or. index(mode,'crossed')==1) Then
     !$omp target map(from:initial)
     initial=omp_is_initial_device()
     !$omp end target
     Write(*,'(a,l1)') 'initial device=',initial
     Call group_case()
  Else
     Call individual_case()
  Endif
  Call Walker_dealloc(walker)
  Call Clear_Ham_state()
  If (n_fail > 0) then
     Write(error_unit,*) 'slot-propagate test (', trim(mode), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'slot-propagate test passed: ', trim(mode)

contains

  Subroutine group_case()
    Type(resident_shape_t) :: s
    Type(resident_range_t) :: r(4)
    Integer, parameter :: ids(4)=[0,1,2,3], steps(4)=[1,5,6,20]
    Integer :: f,i,lo,hi,width,first,pass,slot,ns,fe,nf,op,e,crossed
    Integer(int64) :: before
    Complex(Kind=Kind(0.d0)), allocatable :: ref(:,:,:,:), other(:,:,:), u(:,:,:,:,:)
    Real(Kind=Kind(0.d0)) :: worst
    Call gpu_resident_prepare(walker,'info',s)
    width=merge(4,2,index(mode,'four')/=0)
    s%owners=4
    s%width=width
    Call gpu_resident_start(s)
    Call gpu_group_hop_init()
    If (.not.gpu_active) Call fail('resident preparation inactive')
    If (s%nfe/=merge(1,2,index(mode,'su2')/=0)) Call fail('wrong flavour count')
    Allocate(ref(Ndim,Ndim,N_FL,4),other(Ndim,Ndim,N_FL))
    Do i=1,4
       Call random_G(ref(:,:,:,i))
       ref(:,:,:,i)=ref(:,:,:,i)*cmplx(i,i-1,kind(0.d0))
    Enddo
    Allocate(u(Ndim,Ndim,2,s%nfe,4))
    Do i=1,4
       nsigma_d(:,(i-1)*Ltrot+1:i*Ltrot)=cshift(walker%sigma%f,i,dim=2)
       Do fe=1,s%nfe
          u(:,:,1,fe,i)=ref(:,:,Calc_Fl_map(fe),i)
          u(:,:,2,fe,i)=conjg(u(:,:,1,fe,i))
       Enddo
    Enddo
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
       f=(i-1)*N_FL+1
       G_d(:,:,f:f+N_FL-1)=ref(:,:,:,i)
       udw_U(:,:,:,(i-1)*s%nfe+1:i*s%nfe)=u(:,:,:,:,i)
       Call Dev_resident_publish(r(i),ids(i),0)
    Enddo
    Call Sync_sweep()
    worst=0
    Do pass=1,2
       dir=3-2*pass
       Do slot=1,4/width
          lo=1+(slot-1)*width
          If (dir<0) lo=5-slot*width
          hi=lo+width-1
          Call Dev_resident_begin(r(lo:hi),ids(lo:hi),0,first)
          If (mode=='crossed-u') Then
             Call gpu_wrapur_group(udw_U(1,1,2,1+2*s%nfe),Ndim,2*s%nfe,width,Calc_Fl_map(1),first,4,7)
             Call fail('wrong U accepted')
          Endif
          If (mode=='crossed-gap') Then
             Call gpu_wrapul_group(udw_U(1,1,1,1),Ndim,1,width,Calc_Fl_map(1),first,4,7)
             Call fail('wrong stride accepted')
          Endif
          f=1+(first-1)*N_FL
          before=Sync_bytes(SYNC_RUN,'')
          other=ref(:,:,:,lo)
          Do i=1,size(steps)
             t=steps(merge(i,5-i,dir>0))
             Call Propagate_slice_pick('host')
             Call Propagate_slice(ref(1,1,1,lo),Ndim,N_FL,width,t,dir)
             Call Propagate_slice(other,Ndim,N_FL,1,t,-dir)
             Call Propagate_slice_pick('openmp_offload')
             If (mode=='crossed') Call Propagate_slice(G_d(1,1,1+N_FL),Ndim,N_FL,width,t,dir)
             Call Propagate_slice(G_d(1,1,f),Ndim,N_FL,width,t,dir)
          Enddo
          Do fe=1,s%nfe
             nf=Calc_Fl_map(fe)
             e=(first-1)*s%nfe+fe
             If (dir>0) Then
                Call gpu_wrapur_group(udw_U(1,1,2,e),Ndim,2*s%nfe,width,nf,first,4,7)
             Else
                Call gpu_wrapul_group(udw_U(1,1,1,e),Ndim,2*s%nfe,width,nf,first,4,7)
             Endif
             Do i=lo,hi
                Do t=merge(5,7,dir>0),merge(7,5,dir>0),dir
                   If (dir>0) Call Hop_mod_mmthr(u(:,:,3-pass,fe,i),nf,t)
                   Do op=merge(1,N_op,dir>0),merge(N_op,1,dir>0),dir
                      Call Op_mmultR(u(:,:,3-pass,fe,i),Op_V(op,nf),nsigma_d(op,t+(i-1)*Ltrot),merge('n','c',dir>0),t)
                   Enddo
                   If (dir<0) Call Hop_mod_mmthlc(u(:,:,3-pass,fe,i),nf,t)
                Enddo
             Enddo
          Enddo
          Call Dev_resident_end(r(lo:hi))
          If (Sync_bytes(SYNC_RUN,'')/=before) Call fail('slice traffic')
          Do i=lo,hi
             Call Dev_resident_fetch(r(i),ids(i),0)
             f=1+(i-1)*N_FL
             d=rel_diff(G_d(:,:,f:f+N_FL-1),ref(:,:,:,i))
             If (.not.(d<=TOL)) Call fail('group product')
             worst=max(worst,d)
             Do fe=1,s%nfe
                e=(i-1)*s%nfe+fe
                d=sqrt(sum(abs(udw_U(:,:,:,e)-u(:,:,:,fe,i))**2)/sum(abs(u(:,:,:,fe,i))**2))
                If (.not.(d<=TOL)) Call fail('ordered U propagation')
                worst=max(worst,d)
             Enddo
             crossed=hi
             If (i==hi) crossed=lo
             If (rel_diff(G_d(:,:,f:f+N_FL-1),ref(:,:,:,crossed))<=TOL) Call fail('swapped ID')
             If (i==lo .and. rel_diff(G_d(:,:,f:f+N_FL-1),other)<=TOL) Call fail('direction')
          Enddo
       Enddo
    Enddo
    ns=2*4/width*(size(steps)*2+3)*N_FL_eff
    If (gpu_group_products/=ns) Call fail('product count')
    If (gpu_group_gemms/=merge(ns,0,s%dense .and. .not.initial)) Call fail('batch GEMM count')
    Write(*,'(a,i0,a,i0,a,i0,a,i0,a,es12.4)') 'width=',width,' nfe=',N_FL_eff,' products=',gpu_group_products, &
         & ' GEMMs=',gpu_group_gemms,' max error=',worst
    Call gpu_resident_finish(r)
  End Subroutine

  Subroutine individual_case()
    Call Setup_gpu(walker, 'info')                  ! mode refuse: stops here
    If (.not. gpu_active) Then
       Call fail('GPU path inactive')
       Return
    Endif

    allocate(G0(Ndim,Ndim,N_FL), Gh(Ndim,Ndim,N_FL), Gx(Ndim,Ndim,N_FL), Gw(Ndim,Ndim,N_FL))
    Call random_G(G0)
    ts = [1, Ltrot/2, Ltrot]
    Do it = 1, 3
       Do id = 1, 2
          t = ts(it)
          dir = 3 - 2*id                            ! +1, then -1
          ! host variant: the reference
          Call Propagate_slice_pick('host')
          Gh = G0
          Call Propagate_slice(Gh, Ndim, N_FL, 1, t, dir)
          ! device variant on the device copy
          Call Propagate_slice_pick('openmp_offload')
          G_d = G0
          Call Sync_to_device('test input', size(G_d), G_d)
          Call Propagate_slice(G_d, Ndim, N_FL, 1, t, dir)
          Call Sync_to_host('test output', size(G_d), G_d)
          d = rel_diff(G_d, Gh)
          Write(*,'(A,I3,A,I3,A,ES10.3)') ' t =', t, '  dir =', dir, '  device vs host: ', d
          If (.not. (d <= TOL)) Call fail('openmp_offload differs from host')
          ! device variant given host data: the host variant, bit for bit
          Gx = G0
          Call Propagate_slice(Gx, Ndim, N_FL, 1, t, dir)
          If (any(Gx /= Gh)) Call fail('openmp_offload on host data is not the host variant')
          ! experimental example variant (docs/ai/EXPERIMENT_PROTOCOL.md): bit for bit the host variant
          Call Propagate_slice_pick('noop')
          Gx = G0
          Call Propagate_slice(Gx, Ndim, N_FL, 1, t, dir)
          If (any(Gx /= Gh)) Call fail('noop differs from host')
          ! the comparison can fail: the host variant in the opposite direction
          If (it == 1) then
             Call Propagate_slice_pick('host')
             Gw = G0
             Call Propagate_slice(Gw, Ndim, N_FL, 1, t, -dir)
             If (rel_diff(G_d, Gw) <= TOL) Call fail('the opposite direction is not detected')
          Endif
       Enddo
    Enddo

    Call Finalize_gpu(walker)
  End Subroutine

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

  !> Hubbard model, parameters and seeds written here, model and fields set up as main does (51-gpu-wrap).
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
    If (index(mode,'group')==1 .or. index(mode,'crossed')==1) Write(u,'(A)') 'Phi_X = 0.17d0'
    Write(u,'(A)') 'Symm = .T.'
    Write(u,'(A)') 'N_SUN = 2'
    Write(u,'(A)') 'N_FL = 1'
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Hubbard'
    Write(u,'(A,L1)') 'Mz = ',index(mode,'su2')==0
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

end Program Test_slot_propagate
