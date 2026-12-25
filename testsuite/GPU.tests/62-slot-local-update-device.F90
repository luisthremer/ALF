! Seam S3 of the slot local_update, device variants (ticket luisthremer/ALF#23): the variant of a GPU build (Sequential_scheme
! = standard | delayed | submatrix, run on the device copy of G) against the host variant standard_host, through the slot.
! Usage: 62-slot-local-update-device <up|down|philox-up|philox-down|pending-fetch|pending-store|wrong-owner|stale|nested-save>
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
       &                     set_NSweep, set_NBin, set_Propose_S0
  Use qmc_setup_mod, only: Setup_model, Setup_fields, Setup_update_schemes, Setup_accel
  Use device_path_mod, only: Setup_gpu => Device_setup, Finalize_gpu => Device_finalize, Device_walker_store
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use device_memory_mod, only: G_d, nsigma_d, Sync_to_device, Sync_to_host
  Use gpu_state_mod, only: gpu_active
  Use gpu_update_mod, only: gpu_g_host, gpu_g_host_wrote, gpu_g_wrap
  Use Random_Wrap, only: Get_seed_Len, RNG_PHILOX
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
  Logical :: tog_r(MAX_PROP), tog_c(MAX_PROP), individual_philox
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
  individual_philox = index(mode,'philox-') == 1
  If (index(mode,'group')/=1 .and. all(trim(mode) /= [Character(len=16) :: 'up', 'down', &
       & 'philox-up', 'philox-down', 'pending-fetch', 'pending-store', 'wrong-owner', 'stale', 'nested-save'])) then
     Write(error_unit,*) 'usage: 62-slot-local-update-device up|down|philox-up|philox-down|pending-fetch|', &
          & 'pending-store|wrong-owner|stale|nested-save'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  Endif
  dir = 1
  If (mode == 'down' .or. mode == 'philox-down') dir = -1

  Call setup_model_for_run(.true., N_op)
  Call Walker_layout(walker, Ltrot, get_Nwrap())
  Call Walker_alloc(walker)
  If (index(mode,'group')==1) Then
     scheme='standard'
     Call group_case()
  Else
     Call individual_case()
  Endif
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
  include "../upgrade_one.inc"


  ! Compare complex ratios with the host variant before applying a mixed mask.
  ! Then compare natural decisions with four separate one-walker runs, including
  ! the host stream position and the device copy of the field and total phase.
  Subroutine group_case()
    Use resident_layout_mod, only: resident_shape_t
    Use device_memory_mod, only: resident_range_t, Dev_resident_publish, Dev_resident_begin, Dev_resident_end, &
         & Dev_resident_fetch, Sync_bytes, Sync_sweep, SYNC_RUN, phase_d, prepared_d, &
         & udw_U, udw_V, udw_D, udw_det, udv_U, udv_V, udv_D, udv_det
    Use gpu_state_mod, only: gpu_resident_prepare, gpu_resident_start, gpu_resident_finish
    Use gpu_wrap_mod, only: gpu_group_hop_init
    Use gpu_update_mod, only: gpu_local_group_plan, gpu_group_ratios, gpu_group_updates, gpu_group_uniform_count
    Use accelerate_mod, only: Local_ratio, Local_accept, Propagate_slice_pick, Propagate_slice
    Use slice_update_mod, only: Update_slice, Update_takes_group
    Use visit_mod, only: update_plan_t, Plan_make
    Use iso_fortran_env, only: int64
    Use omp_lib, only: omp_is_initial_device
    Use Random_Wrap, only: legacy_draw_t, rng_state_t
    Type(update_plan_t) :: plan
    Type(resident_shape_t) :: s
    Type(resident_range_t) :: r(4)
    Type(qmc_walker_t), target :: lane(4), ref(4)
    Type(field_view_t) :: candidate(4), host(4)
    Type(legacy_draw_t) :: stray
    Type(rng_state_t) :: actual,expected
    Integer, parameter :: ids(4)=[0,1,2,3]
    Integer :: width,i,slot,lo,hi,first,f,pass,t,j,op,direction
    Integer, allocatable :: words(:),words_ref(:)
    Integer(int64) :: before,groups
    Complex(Kind=Kind(0.d0)), allocatable :: g(:,:,:,:), old(:,:,:,:)
    Complex(Kind=Kind(0.d0)) :: ph(4),ph_ref(4),new(4),prev(4),ratio(4),ratio_ref(4)
    Real(Kind=Kind(0.d0)) :: worst,d,draw,expect
    Character(len=160) :: reason
    Logical :: mask(4),initial,one_call,philox,ok
    Integer(int64) :: traffic,generated,required
    philox=index(mode,"philox")/=0
    !$omp target map(from:initial)
    initial=omp_is_initial_device()
    !$omp end target
    Write(*,'(a,l1)') 'initial device=',initial
    If (mode=='group-inactive') Then
       Call Setup_gpu(walker,'info')
       If (gpu_active) Call fail('expected a disabled device')
       Call Local_update_pick('standard')
       Call Propagate_slice_pick('openmp_offload')
       one_call=Update_takes_group(reason)
       If (one_call.or.index(reason,'one walker')==0) Call fail('device update grouped without residency')
       Call Finalize_gpu(walker)
       Return
    Endif
    Call gpu_resident_prepare(walker,'info',s)
    width=merge(4,2,index(mode,'four')/=0)
    s%width=width
    s%owners=4
    Call Plan_make(plan,width,1,N_op,.false.,.false.)
    s%with_philox=philox
    Call gpu_local_group_plan(s)
    Call gpu_resident_start(s)
    Call gpu_group_hop_init()
    If (s%nfe/=merge(1,2,index(mode,'su2')/=0)) Call fail('wrong flavour count')
    Call Get_seed_Len(k_seed)
    Allocate(words(k_seed),words_ref(k_seed))
    Allocate(g(Ndim,Ndim,N_FL,4),old(Ndim,Ndim,N_FL,4))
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
       lane(i)%sigma%f=cshift(walker%sigma%f,i,dim=2)
       lane(i)%report%logical_id=ids(i)
       lane(i)%report%parameter_group=0
       ref(i)%sigma=lane(i)%sigma
       ref(i)%report=lane(i)%report
       If (philox) Then
          Call lane(i)%rng%seed(RNG_PHILOX,4711+317*i,0,ids(i),ok)
          If (.not.ok) Call fail('seed')
          Call ref(i)%rng%seed(RNG_PHILOX,4711+317*i,0,ids(i),ok)
          If (.not.ok) Call fail('reference seed')
          draw=lane(i)%rng%gaussian()
          expect=ref(i)%rng%gaussian()
          If (draw/=expect) Call fail('initial Gaussian')
       Else
          Call lane(i)%rng%fresh(4711+317*i,0,ids(i))
          Call ref(i)%rng%fresh(4711+317*i,0,ids(i))
       Endif
       candidate(i)=field_view_t(lane(i)%sigma,lane(i)%rng,logical_id=ids(i),updates=lane(i)%updates,report=lane(i)%report)
       host(i)=field_view_t(ref(i)%sigma,ref(i)%rng,logical_id=ids(i),updates=ref(i)%updates,report=ref(i)%report)
       Call random_G(g(:,:,:,i))
       g(:,:,:,i)=g(:,:,:,i)*cmplx(0.015d0*i,0.01d0*i,kind(0.d0))
       Do j=1,Ndim
          g(j,j,:,i)=0.4d0+g(j,j,:,i)
       Enddo
       f=1+(i-1)*N_FL
       G_d(:,:,f:f+N_FL-1)=g(:,:,:,i)
       ph(i)=cmplx(cos(i*0.1d0),sin(i*0.1d0),kind(0.d0))
       phase_d(N_FL+1,i)=ph(i)
       nsigma_d(:,(i-1)*Ltrot+1:i*Ltrot)=lane(i)%sigma%f
       Call Dev_resident_publish(r(i),ids(i),0)
    Enddo
    ph_ref=ph
    Call Sync_sweep()
    If (index(mode,'reference')/=0.or.index(mode,'replay')/=0) Then
       Call replay_case(lane,candidate,r,ids,g,ph,width)
       Call gpu_resident_finish(r)
       Return
    Endif
    worst=0
    Do pass=1,2
       direction=3-2*pass
       op=merge(1,N_op,direction==1)
       Do slot=1,4/width
          lo=1+(slot-1)*width
          If (direction<0) lo=5-slot*width
          hi=lo+width-1
          Call Dev_resident_begin(r(lo:hi),ids(lo:hi),0,first)
          f=1+(first-1)*N_FL
          before=Sync_bytes(SYNC_RUN,'')
          generated=gpu_group_uniform_count
          old(:,:,:,lo:hi)=g(:,:,:,lo:hi)
          Do i=lo,hi
             new(i)=-lane(i)%sigma%f(op,5)
             prev(i)=cmplx(0.5d0,i*0.13d0,kind(0.d0))
             mask(i)=mod(i+pass,2)==0
          Enddo
          Call Local_update_pick('standard_host')
          Call Local_ratio(host(lo:hi),g(1,1,1,lo),Ndim,N_FL,width,op,5,new(lo:hi),prev(lo:hi),ratio_ref(lo:hi),.false.)
          Call Local_accept(host(lo:hi),g(1,1,1,lo),Ndim,N_FL,width,op,5,new(lo:hi),mask(lo:hi),.false.)
          Call Local_update_pick('standard')
          If (mode=='group-owner') Then
             Call Local_flush(candidate(hi:lo:-1),G_d(1,1,f),Ndim,N_FL,width,LOCAL_SLICE_ENTER)
             Call fail('accepted swapped owners')
          Endif
          Call Local_ratio(candidate(lo:hi),G_d(1,1,f),Ndim,N_FL,width,op,5,new(lo:hi),prev(lo:hi),ratio(lo:hi),.false.)
          If (mode=='group-order') Then
             Call Propagate_slice_pick('openmp_offload')
             Call Propagate_slice(G_d(1,1,f),Ndim,N_FL,width,5,+1)
          Endif
          If (mode=='group-unfinished') Call Dev_resident_end(r(lo:hi))
          If (mode=='group-pending') Call Local_flush(candidate(lo:hi),G_d(1,1,f),Ndim,N_FL,width,LOCAL_SLICE_END)
          If (mode=='group-proposal') new(hi)=-new(hi)
          Do i=lo,hi
             d=abs(ratio(i)-ratio_ref(i))/max(1.d0,abs(ratio_ref(i)))
             If (.not.(d<=1.d-12)) Call fail('complex ratio')
             worst=max(worst,d)
             If (abs(ratio(i)*1.01d0-ratio_ref(i))<=TOL) Call fail('insensitive ratio')
             d=maxval(abs(old(:,:,:,i)-g(:,:,:,i)))
             If (mask(i).neqv.(d>1.d-8)) Call fail('insensitive mixed mask')
          Enddo
          Call Local_accept(candidate(lo:hi),G_d(1,1,f),Ndim,N_FL,width,op,5,new(lo:hi),mask(lo:hi),.false.)
          If (mode=='group-draw') Then
             Call lane(hi)%rng%prepare(stray)
             Call Local_flush(candidate(lo:hi),G_d(1,1,f),Ndim,N_FL,width,LOCAL_SLICE_END)
          Endif

          Do j=1,2
             t=merge(j-1,3-j,direction==1)
             Call Local_update_pick('standard_host')
             Call Propagate_slice_pick('host')
             Do i=lo,hi
                Call Update_slice(host(i:i),g(1,1,1,i),1,t,direction,ph_ref(i:i),plan)
             Enddo
             Call Local_update_pick('standard')
             Call Propagate_slice_pick('openmp_offload')
             Call Update_slice(candidate(lo:hi),G_d(1,1,f),width,t,direction,ph(lo:hi),plan)
          Enddo
          Call Dev_resident_end(r(lo:hi))
          traffic=int(1+2*N_op,int64)*width*16*(3*N_FL_eff+2)
          If (philox) Then
             ! Two slices. Every owner draws a gate and a decision. A
             ! four-valued field also needs one proposal choice.
             required=2_int64*N_op
             Do j=1,N_op
                If (walker%sigma%t(j)==2) required=required+1
             Enddo
             required=2_int64*width*required
             If (gpu_group_uniform_count-generated/=required) Call fail('wrong grouped Philox uniform count')
             If (Sync_bytes(SYNC_RUN,'resident Philox draws')==0) Call fail('missing grouped Philox generation')
             traffic=traffic+2_int64*N_op*width*(8+4)*8
          Endif
          If (Sync_bytes(SYNC_RUN,'')-before/=traffic) Call fail('vertex transfers')
          Do i=lo,hi
             Call Dev_resident_fetch(r(i),ids(i),0)
             f=1+(i-1)*N_FL
             d=maxval(abs(G_d(:,:,f:f+N_FL-1)-g(:,:,:,i)))/max(1.d0,maxval(abs(g(:,:,:,i))))
             worst=max(worst,d)
             If (.not.(d<=TOL)) Call fail('lost update or wrong order')
             If (.not.(abs(ph(i)-ph_ref(i))<=TOL.and.abs(phase_d(N_FL+1,i)-ph_ref(i))<=TOL)) Call fail('phase')
             If (any(nsigma_d(:,(i-1)*Ltrot+1:i*Ltrot)/=ref(i)%sigma%f)) Call fail('device field')
             If (any(lane(i)%sigma%f/=ref(i)%sigma%f)) Call fail('host field')
             If (lane(i)%report%stats%NC_up/=pass*2*N_op .or. &
                  & lane(i)%report%stats%ACC_up/=ref(i)%report%stats%ACC_up) Call fail('decision counts')
             If (.not.lane(i)%rng%idle().or.lane(i)%rng%position()/=ref(i)%rng%position()) Call fail('draw positions')
             If (philox) Then
                Call lane(i)%rng%snapshot(actual,ok)
                If (.not.ok) Call fail('Philox export')
                Call ref(i)%rng%snapshot(expected,ok)
                If (.not.ok) Call fail('reference export')
                If (any(actual%philox%counter/=expected%philox%counter).or.actual%philox%p/=expected%philox%p.or. &
                     & .not.actual%philox%has_spare.or.actual%philox%spare/=expected%philox%spare) Call fail('Philox cursor')
                Call lane(i)%rng%install(actual,0,ids(i),ok)
                If (.not.ok) Call fail('Philox resume')
             Else
                Call lane(i)%rng%export(words)
                Call ref(i)%rng%export(words_ref)
                If (any(words/=words_ref)) Call fail('restart')
                Call lane(i)%rng%restore(words,0,ids(i))
                Call ref(i)%rng%restore(words_ref,0,ids(i))
             Endif
             draw=lane(i)%rng%uniform()
             expect=ref(i)%rng%uniform()
             If (draw/=expect) Call fail('draw after restore')
          Enddo
       Enddo
    Enddo
    groups=2*(4/width)*(1+2*N_op)
    If (gpu_group_ratios/=groups.or.gpu_group_updates/=groups) Call fail('group counts')
    Write(*,'(a,i0,a,i0,a,i0,a,es12.4)') 'width=',width,' nfe=',N_FL_eff,' groups=',groups,' max error=',worst
    Call gpu_resident_finish(r)
  End Subroutine

  ! Host recordings and forced replays run in separate processes. One reference
  ! record per ID and direction is independent of the order of the device groups.
  Subroutine replay_case(lane,views,r,ids,g,ph,width)
    Use replay_mod, only: Replay_init, Replay_finish
    Use Random_Wrap, only: rng_state_t, legacy_rng_t
    Use device_memory_mod, only: resident_range_t, Dev_resident_begin, Dev_resident_end, Dev_resident_fetch, phase_d
    Use slice_update_mod, only: Update_slice
    Use visit_mod, only: update_plan_t, Plan_make
    Use accelerate_mod, only: Propagate_slice_pick
    Use iso_fortran_env, only: int64
    Type(update_plan_t) :: plan
    Type(qmc_walker_t), intent(inout) :: lane(4)
    Type(field_view_t), intent(in) :: views(4)
    Type(resident_range_t), intent(inout) :: r(4)
    Integer, intent(in) :: ids(4),width
    Complex(Kind=Kind(0.d0)), intent(inout) :: g(Ndim,Ndim,N_FL,4),ph(4)
    Complex(Kind=Kind(0.d0)) :: expected(Ndim,Ndim,N_FL),fields(N_op,Ltrot),phase
    Integer :: pass,t,i,lo,hi,first,f,u,step,slot,direction,owner,words(k_seed),state(k_seed)
    Integer(int64) :: count,accepted,position
    Real(Kind=Kind(0.d0)) :: d,draw,next
    Logical :: record,ok
    Type(rng_state_t) :: snapshot
    Type(legacy_rng_t) :: copy(4)
    Integer(int64) :: cursor(9),saved(9)
    record=index(mode,'reference')/=0
    Call Plan_make(plan,width,1,N_op,.false.,.false.)
    Call Replay_init(lane%report,[0,0,0,0],ids)
    If (record) Then
       Call Local_update_pick('standard_host')
       Call Propagate_slice_pick('host')
       Open(newunit=u,file='scalar-states',status='replace',action='write',form='unformatted')
    Else
       Call Local_update_pick('standard')
       Call Propagate_slice_pick('openmp_offload')
       Open(newunit=u,file='scalar-states',status='old',action='read',form='unformatted')
    Endif
    Do pass=1,2
       direction=3-2*pass
       step=merge(1,width,record)
       Do slot=1,4/step
          lo=1+(slot-1)*step
          If (pass==2) lo=5-slot*step
          hi=lo+step-1
          If (.not.record) Then
             Call Dev_resident_begin(r(lo:hi),ids(lo:hi),0,first)
             f=1+(first-1)*N_FL
          Endif
          Do t=merge(0,2,pass==1),1,direction
             If (record) Then
                Call Update_slice(views(lo:hi),g(1,1,1,lo),1,t,direction,ph(lo:hi),plan)
             Else
                Call Update_slice(views(lo:hi),G_d(1,1,f),width,t,direction,ph(lo:hi),plan)
             Endif
          Enddo
          If (.not.record) Call Dev_resident_end(r(lo:hi))
       Enddo
       Do i=1,4
          If (.not.lane(i)%rng%idle().or.lane(i)%report%last%position/=lane(i)%rng%position()) Call fail('pending replay')
          If (lane(i)%report%written/=pass*2*N_op) Call fail('replay count')
          ! Probe restore on a copy so the continuing replay keeps its scalar positions.
          cursor=0
          If (lane(i)%rng%uses_philox()) Then
             words=0
             Call lane(i)%rng%snapshot(snapshot,ok)
             If (.not.ok) Call fail('replay snapshot')
             Call copy(i)%install(snapshot,0,ids(i),ok)
             If (.not.ok) Call fail('replay resume')
             draw=copy(i)%uniform()
             Associate(p=>snapshot%philox)
               cursor=[p%key,p%counter,int(p%p,int64),merge(1_int64,0_int64,p%has_spare),transfer(p%spare,0_int64)]
             End Associate
          Else
             Call lane(i)%rng%export(words)
             Call restored_draw(words,ids(i),draw)
          Endif
          If (record) Then
             Write(u) ids(i),g(:,:,:,i),lane(i)%sigma%f,ph(i),lane(i)%report%stats%NC_up,lane(i)%report%stats%ACC_up, &
                  & lane(i)%rng%position(),words,draw,cursor
          Else
             Call Dev_resident_fetch(r(i),ids(i),0)
             f=1+(i-1)*N_FL
             Read(u) owner,expected,fields,phase,count,accepted,position,state,next,saved
             d=maxval(abs(G_d(:,:,f:f+N_FL-1)-expected))/max(1.d0,maxval(abs(expected)))
             If (.not.(d<=TOL.and.abs(ph(i)-phase)<=TOL.and.abs(phase_d(N_FL+1,i)-phase)<=TOL).or. &
                  & owner/=ids(i).or.any(fields/=lane(i)%sigma%f).or.any(fields/=nsigma_d(:,(i-1)*Ltrot+1:i*Ltrot)).or. &
                  & count/=lane(i)%report%stats%NC_up.or.accepted/=lane(i)%report%stats%ACC_up.or. &
                  & position/=lane(i)%rng%position().or.any(words/=state).or.draw/=next.or.any(cursor/=saved)) Call fail('mismatched replay state')
          Endif
       Enddo
    Enddo
    Close(u)
    Call Replay_finish(lane%report)
  End Subroutine

  Subroutine restored_draw(words,id,draw)
    Use Random_Wrap, only: legacy_rng_t
    Integer, intent(in) :: words(:),id
    Real(Kind=Kind(0.d0)), intent(out) :: draw
    Type(legacy_rng_t) :: restored
    Call restored%restore(words,0,id)
    draw=restored%uniform()
  End Subroutine

  Subroutine individual_case()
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
  If (individual_philox) then
     If (.not.walker%rng%uses_philox()) Call fail('expected a Philox stream')
  Else
     Call Get_seed_Len(k_seed)
     allocate(rng_state(k_seed))
     Call walker%rng%fresh(4711,0,walker%logical_id)
     Call walker%rng%export(rng_state)
  Endif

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
  Call restart_draws()
  Gr = G0; phase_r = phase0
  Call slot_run(Gr, phase_r, dir, tog_r, np_r, .false.)
  If (individual_philox) then
     If (all(tog_r(1:np_r)) .or. .not.any(tog_r(1:np_r))) Call fail('expected both accepts and rejects')
  Endif
  next_r = walker%rng%uniform()
  f_ref = walker%sigma%f

  ! candidate and its control row
  Call candidate(.false.)
  Call candidate(.true.)

  Call save_restore()

  Call Finalize_gpu(walker)
  End Subroutine

  ! Start the reference, candidate and wrong-wrap control at the same draw.
  Subroutine restart_draws()
    If (individual_philox) then
       Call walker%rng%fresh(4711,0,walker%logical_id,RNG_PHILOX)
    Else
       Call walker%rng%restore(rng_state,0,walker%logical_id)
    Endif
  End Subroutine restart_draws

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
    Call restart_draws()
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
             call Upgrade_one([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G, n, nt, phase, hs_new, prev, 1.d0, 1.d0, acc, m, .false.)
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
    call Upgrade_one([field_view_t(walker%sigma,walker%rng,logical_id=walker%logical_id,updates=walker%updates,report=walker%report)], G_d, 1, nt, ph, hs_new, prev, 1.d0, 1.d0, acc, m, .true.)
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
    If (index(mode,'group')==1) Write(u,'(A)') 'Phi_X = 0.17d0'
    Write(u,'(A)') 'Symm = .T.'
    Write(u,'(A)') 'N_SUN = 2'
    Write(u,'(A)') 'N_FL = 1'
    Write(u,'(A)') 'Dtau = 0.1d0'
    Write(u,'(A)') 'Beta = 2.d0'
    Write(u,'(A)') 'Projector = .F.'
    Write(u,'(A)') '/'
    Write(u,'(A)') '&VAR_Hubbard'
    Write(u,'(A,L1)') 'Mz = ',index(mode,'su2')==0
    Write(u,'(A,L1)') 'Continuous = ',mode=='group-continuous'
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
    If (mode=='group-action') Call set_Propose_S0(.true.)
    Call Setup_model(N_op)
    If (individual_philox) then
       Call Setup_fields(walker%sigma, N_op, walker%rng, algorithm=RNG_PHILOX)
    Else
       Call Setup_fields(walker%sigma, N_op, walker%rng)
    Endif
    Call Setup_update_schemes(walker%sigma, N_op, 'info')
  end Subroutine setup_model_for_run

end Program Test_slot_local_update_device
