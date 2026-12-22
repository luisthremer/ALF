! Exercise actual mapped storage. A queued write touches every persistent family
! at a different offset for each owner. The reference uses only the logical ID.
#include "omp_capabilities.inc"
Program resident_test
  Use iso_fortran_env, only: int64, error_unit
  Use comm_mod, only: comm_init, comm_finalize
  Use accelerate_mod, only: Accel_init
  Use linalg_mod, only: la_device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env
  Use device_memory_mod, only: Dev_map_g, Dev_resident_host_valid
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan
  Use philox_cases_mod, only: philox_cases
  Use device_memory_mod, only: Device_workspace, Dev_resident_map, Dev_resident_publish, Dev_resident_begin, &
       & Dev_resident_end, Dev_resident_fetch, Dev_resident_unmap, Dev_resident_check, &
       & G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udv_det, udw_U, udw_V, udw_D, udw_det, &
       & acc, acc0, ob_vacc, tacc, tacc0, GT0_d, GTT_d, G0T_d, G00_d, Sync_bytes, Sync_reset, Sync_sweep, &
       & SYNC_SETUP, SYNC_RUN
  Implicit none
  Type(resident_shape_t) :: s
  Type(resident_plan_t) :: plan
  Type(Device_workspace) :: owner(4), stale
  Character(32) :: mode
  Integer :: ids(4), i, j, lo, hi, first, direction, width, count, f, cycle_no
  Integer(int64) :: matrices, expected, elements
  Logical :: initial
  Call comm_init()
  Call Accel_init()
  Call Test_debug_from_env()
  Call get_command_argument(1,mode)
  !$omp target map(from:initial)
  initial = omp_is_initial_device()
  !$omp end target
  Write(*,'(a,l1)') 'initial device=', initial
  width = 2
  count = 4
  If (mode == 'one') Then
     width = 1
     count = 1
  Endif
  If (mode == 'four') width = 4
  ids = [31,32,33,34]
  s%n=3
  s%nfl=2
  s%nfe=2
  s%nop=5
  s%ltrot=7
  s%nstm=3
  s%owners=count
  s%width=width
  s%first_id=ids(1)
  s%parameter_group=8
  s%sites=3
  s%bands=2
  s%eq_slots=2
  s%tau_slots=3
  s%times=4
  s%local_values=5
  s%with_tau=.true.
  s%shared_bytes=733
  s%backend_bytes=257
  s%scratch_bytes=137
  If (mode == 'overflow') s%n = huge(0)
  If (mode == 'nofields-size') Then
     s%nop=0
     s%ltrot=huge(0)
  Endif
  If (mode == 'negative-fields') s%nop=-1
  If (mode == 'sum') s%backend_bytes = huge(0_int64)
  If (mode == 'short') s%owners=3
  Call Resident_plan(s,plan)
  ! One G, the field history, phases, two draw values and five UDV blocks per flavour.
  matrices = 3*3*2 + 5*7 + 3 + 2*(3+2)*(2*3*3+3+1)
  elements = matrices + 2*(3*2*2+2) + 3*(3*4*2*2+2) + 5
  expected = count*(16*elements+2*8) + width*(4*3*3*2*16+137) + 733 + 257
  Call require(plan%total_bytes == expected, 'byte plan')
  If (mode == 'capacity') Call Dev_resident_map(s,free_limit=(5*expected-1)/4)
  If (mode == 'cases') Then
     Call philox_cases()
  Else If (index(mode,'philox')==1) Then
     Call philox_case()
  Else If (mode == 'minimum') Then
     Call minimum()
  Else
     Call exercise()
  Endif
  Call la_device_finalize()
  Call comm_finalize()
Contains
  Subroutine exercise()
    Do cycle_no=1,2
       Call Sync_reset()
       Call Dev_resident_map(s,free_limit=(5*expected+3)/4)
       If (mode=='mixed') Then
          Call Dev_map_g(owner(1)%g)
          Call require(.false.,'double mapping succeeded')
       Endif
       Call Sync_reset()  ! backend initialisation is counted separately
       If (mode == 'setup') Call Dev_resident_begin(owner(1:width)%range, ids(:width),8,first)
       Do i=1,count
          f = 2*i-1
          G_d(:,:,f:f+1)=ids(i)
          nsigma_d(:,7*i-6:7*i)=ids(i)+10
          phase_d(:,i)=ids(i)+20
          prepared_d(:,i)=ids(i)+30
          udv_U(:,:,:,f:f+1)=ids(i)+40
          udv_V(:,:,:,f:f+1)=ids(i)+50
          udv_D(:,:,f:f+1)=ids(i)+60
          udv_det(:,f:f+1)=ids(i)+70
          udw_U(:,:,:,f:f+1)=ids(i)+80
          udw_V(:,:,:,f:f+1)=ids(i)+90
          udw_D(:,:,f:f+1)=ids(i)+100
          udw_det(:,f:f+1)=ids(i)+110
          Call Dev_resident_publish(owner(i)%range,ids(i),8)
          Call require(Dev_resident_host_valid(owner(i)%range,ids(i),8),'published')
          If (mode == 'partial' .and. i == width) Call Dev_resident_begin(owner(:width)%range, ids(:width),8,first)
       Enddo
       Call require(Sync_bytes(SYNC_SETUP,'') == count*(16*elements+16), 'initial upload')
       Call require(size(GT0_d,3)==2*width .and. size(G0T_d,3)==2*width .and. &
            & size(GTT_d,3)==2*width .and. size(G00_d,3)==2*width, 'concurrent tau scratch')
       If (mode == 'flavour') Call Dev_resident_check(owner(1)%range,31,8,2)
       If (mode == 'namespace') Call Dev_resident_check(owner(1)%range,31,7,1)
       If (mode == 'duplicate') Call Dev_resident_begin(owner(:2)%range,[31,31],8,first)
       If (mode == 'crossed') Call Dev_resident_begin(owner(2:3)%range,ids(2:3),8,first)
       If (mode == 'shrink') Call Dev_resident_begin(owner(:1)%range,ids(:1),8,first)
       If (mode == 'reuse' .and. cycle_no==2) Call Dev_resident_check(stale%range,31,8,1)
       stale%range=owner(1)%range
       Call Sync_sweep()
       Do direction=1,-1,-2
          Do j=1,count/width
             lo=1+(j-1)*width
             If (direction == -1) lo=count+1-j*width
             hi=lo+width-1
             Call Dev_resident_begin(owner(lo:hi)%range, ids(lo:hi),8,first)
             Call require(first==lo,'active group')
             Call enqueue(first,width,merge(1,2,direction==1))
             If (mode == 'pending') Call Dev_resident_fetch(owner(lo)%range,ids(lo),8)
             If (mode == 'teardown') Call Dev_resident_unmap(owner(:count)%range)
             Call Dev_resident_end(owner(lo:hi)%range)
             If (mode == 'stale') Call Dev_resident_check(stale%range,31,8,1)
          Enddo
       Enddo
       Call require(Sync_bytes(SYNC_RUN,'')==0,'slice traffic')
       Do i=count,1,-1
          Call require(.not.Dev_resident_host_valid(owner(i)%range,ids(i),8),'invalidated')
          Call Dev_resident_fetch(owner(i)%range,ids(i),8)
          Call require(Dev_resident_host_valid(owner(i)%range,ids(i),8),'checkpoint')
          f=2*i
          Call require(G_d(3,3,f)==ids(i)+3 .and. G_d(1,1,f-1)==ids(i),'G')
          Call require(nsigma_d(5,7*i)==ids(i)+13 .and. phase_d(3,i)==ids(i)+23 .and. &
               & prepared_d(2,i)==ids(i)+33, 'fields, phase and prepared draws')
          Call require(udv_U(3,3,3,f)==ids(i)+43 .and. udv_V(3,3,3,f)==ids(i)+53 .and. &
               & udv_D(3,3,f)==ids(i)+63 .and. udv_det(3,f)==ids(i)+73,'stack')
          Call require(udw_U(3,3,2,f)==ids(i)+83 .and. udw_V(3,3,2,f)==ids(i)+93 .and. &
               & udw_D(3,2,f)==ids(i)+103 .and. udw_det(2,f)==ids(i)+113,'working factors')
          Call require(acc(3,1,2,2,2*i)==3*i .and. acc0(2,2*i)==3*i .and. ob_vacc(5*i)==3*i .and. &
               & tacc(3,4,2,2,3*i)==3*i .and. tacc0(2,3*i)==3*i, 'observable owners')
       Enddo
       Call require(Sync_bytes(SYNC_RUN,'')==count*(16*elements+16),'checkpoint transfer')
       Call Dev_resident_unmap(owner(:count)%range)
       Call require(.not.allocated(G_d) .and. .not.allocated(udv_U) .and. .not.allocated(tacc),'teardown')
    Enddo
    Call require(mode=='one' .or. mode=='two' .or. mode=='four','missed negative control')
    Write(*,'(a,i0,a,i0,a,i0)') 'resident PASS width=',width,' owners=',count,' bytes=',expected
  End Subroutine
  ! Exercise the same grouped generation as the local slot with the
  ! independent Random123 zero block (#363), then the scalar host stream.
  Subroutine philox_case()
    Use field_state_mod, only: field_view_t, Fields_init, Fields
    Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, rng_state_t, RNG_PHILOX
    Use philox_mod, only: Philox_window
    Use gpu_update_mod, only: gpu_group_uniforms, gpu_vertex_uniforms, gpu_group_uniform_count
    Use gpu_vxb_mod, only: Vxb_prepare
    Integer(int64), parameter :: zero_block(4)=[int(z'6627E8D5',int64),int(z'E169C58D',int64), &
         & int(z'BC57AC4C',int64),int(z'9B00DBD8',int64)]
    Integer, parameter :: proposals(7)=[0,1,1,2,2,1,1]
    Type(legacy_rng_t), target :: stream(4)
    Type(legacy_rng_t) :: ref(4),probe(4)
    Type(legacy_draw_t) :: tickets(2,4),other
    Type(Fields), target :: field(4)
    Type(field_view_t) :: lanes(4)
    Type(rng_state_t) :: a,b
    Integer(int64) :: raw(8,4),words(8),request(8,4),scratch(8),saved
    Integer :: demand(4),step,k,w,n,op,slot
    Logical :: ok,active,control
    Real(Kind=Kind(0.d0)) :: x,y,prob
    Complex(Kind=Kind(0.d0)) :: u,v
    width=1
    If (mode=='philox-two') width=2
    If (mode=='philox-four') width=4
    s=resident_shape_t(n=1,nfl=1,nfe=1,nop=1,ltrot=1,nstm=1,owners=4,width=width,with_philox=.true.)
    Call Resident_plan(s,plan)
    Call require(plan%total_bytes==4*(16*(1+1+2+3*4)+16)+3*16+width*160,'Philox budget')
    Call map_philox()
    ids=[0,1,2,3]
    Call Fields_init()
    Do k=1,4
       Call field(k)%make(7,1)
       field(k)%local_type=[1,2,3,4,4,4,4]
       field(k)%local_protocol=[1,1,1,1,2,3,4]
       field(k)%f=1
       Call stream(k)%seed(RNG_PHILOX,0,0,k-1,ok)
       Call require(ok,'seed')
       Call ref(k)%seed(RNG_PHILOX,0,0,k-1,ok)
       Call require(ok,'reference seed')
       lanes(k)=field_view_t(field(k),stream(k),logical_id=k-1)
       Call Dev_resident_publish(owner(k)%range,k-1,0)
    Enddo
    Call Sync_sweep()
    Do step=0,8
       Do slot=1,4/width
          lo=1+(slot-1)*width
          If (mod(step,2)/=0) lo=5-slot*width
          hi=lo+width-1
          Call Dev_resident_begin(owner(lo:hi)%range,ids(lo:hi),0,first)
          If (width>1) Then
             demand=1
             Call gpu_group_uniforms(lanes(hi:lo:-1),first,demand(:width),ok)
             Call require(.not.ok,'swapped owners')
          Endif
          Do k=lo,hi
             w=k-lo+1
             op=1+mod(k+step,7)
             n=proposals(op)+1+mod(k+step,2)
             If (step==0) n=merge(2,0,k==1)
             If (step==8) n=4
             demand(w)=n
             Call stream(k)%snapshot(a,ok)
             Call require(ok,'snapshot')
             Call probe(k)%install(a,0,k-1,ok)
             Call require(ok,'probe owner')
             Call stream(k)%request(n,request(:,w),ok)
             Call require(ok,'checked request')
          Enddo
          Call gpu_group_uniforms(lanes(lo:hi),first,demand(:width),ok,raw(:,:width))
          Call require(ok,'generation')
          Do k=lo,hi
             w=k-lo+1
             n=demand(w)
             words=0
             Call probe(k)%raw(words(:2*n),ok)
             Call require(ok.and.all(raw(:,w)==words),'raw words')
             If (n==0) Then
                Call require(stream(k)%idle().and.stream(k)%position()==0,'skipped request')
                cycle
             Endif
             If (step==0) Call require(all(raw(:4,w)==zero_block),'Random123')
             Call ref(k)%snapshot(b,ok)
             Call require(ok,'reference state')
             Call stream(k)%snapshot(a,ok)
             Call require(.not.ok,'premature snapshot')
             Call stream(k)%install(b,0,k-1,ok)
             Call require(.not.ok,'premature install')
             Call stream(k)%raw(scratch,ok)
             Call require(.not.ok,'premature raw draw')
             x=stream(k)%gaussian(ok)
             Call require(.not.ok,'interleaved Gaussian')
             Call stream(k)%request(1,scratch,ok)
             Call require(.not.ok,'window reuse')
             If (step==0) Then
                Do j=1,2
                   x=stream(k)%uniform()
                   y=ref(k)%uniform()
                   Call require(x==y,'uniform bits')
                Enddo
             Else if (step==8) Then
                Do j=1,2
                   active=Vxb_prepare(stream(k),1.5d0,tickets(j,k))
                   control=Vxb_prepare(ref(k),1.5d0,other)
                   Call require(active.and.control.and.tickets(j,k)%value()==other%value(),'queued decision')
                   Call ref(k)%consume(other)
                Enddo
                Call require(.not.stream(k)%next(tickets(2,k)),'out of order')
                Call stream(k)%snapshot(a,ok)
                Call require(.not.ok,'pending tickets')
                Do j=1,2
                   Call require(.not.stream(1+mod(k,4))%next(tickets(j,k)),'stolen ticket')
                   Call stream(k)%consume(tickets(j,k))
                   Call require(.not.stream(k)%next(tickets(j,k)),'duplicate ticket')
                Enddo
             Else
                op=1+mod(k+step,7)
                u=field(k)%flip(op,1,stream(k))
                v=field(k)%flip(op,1,ref(k))
                Call require(u==v,'field proposal')
                prob=merge(1.5d0,0.d0,mod(k+step,2)==1)
                active=Vxb_prepare(stream(k),prob,tickets(1,k))
                control=Vxb_prepare(ref(k),prob,other)
                Call require(active.eqv.control,'proposal gate')
                If (active) Then
                   Call stream(k)%consume(tickets(1,k),x)
                   Call ref(k)%consume(other,y)
                   Call require(x==y,'decision')
                Endif
             Endif
             Call stream(k)%stage(request(:,w),[ (0.5d0,j=1,n) ],ok)
             Call require(.not.ok,'stale window')
             Call stream(k)%snapshot(a,ok)
             Call require(ok,'completed request')
             Call ref(k)%snapshot(b,ok)
             Call require(ok.and.a%position==b%position.and.all(a%philox%counter==b%philox%counter).and. &
                  & a%philox%p==b%philox%p,'export cursor')
             If (step==1) Then
                Call stream(k)%raw(words(:k-1),ok)
                Call require(ok,'partial block')
                Call ref(k)%raw(words(:k-1),ok)
                Call require(ok,'reference partial block')
             Endif
          Enddo
          Call Dev_resident_end(owner(lo:hi)%range)
       Enddo
    Enddo
    Call require(Sync_bytes(SYNC_RUN,'resident Philox requests')==9*4*64,'request bytes')
    Call require(Sync_bytes(SYNC_RUN,'resident Philox words')==9*4*64,'raw bytes')
    Call require(Sync_bytes(SYNC_RUN,'resident Philox draws')==9*4*32,'draw bytes')
    ! Failure at the final owner must leave every earlier stream idle.
    lo=5-width
    Call Dev_resident_begin(owner(lo:4)%range,ids(lo:4),0,first)
    ! Exercise the same demand selection as the grouped wrap. An Ising
    ! flip is deterministic. Only T0 and the decision consume uniforms.
    saved=gpu_group_uniform_count
    Call gpu_vertex_uniforms(lanes(lo:4),first,1)
    Call require(gpu_group_uniform_count-saved==2_int64*width,'Ising uniform count')
    Do k=lo,4
       u=field(k)%flip(1,1,stream(k))
       Call require(u==-field(k)%f(1,1),'Ising flip')
       Do j=1,2
          x=stream(k)%uniform()
          y=ref(k)%uniform()
          Call require(x==y,'Ising decision stream')
       Enddo
       Call require(stream(k)%idle(),'Ising window')
    Enddo
    Call stream(4)%snapshot(a,ok)
    Call require(ok,'pre-exhaustion')
    a%philox%counter(1:2)=4294967295_int64
    a%philox%p=3
    Call stream(4)%install(a,0,3,ok)
    Call require(ok,'near exhaustion')
    demand=1
    saved=stream(lo)%position()
    Call gpu_group_uniforms(lanes(lo:),first,demand(:width),ok)
    Call require(.not.ok.and.stream(lo)%idle().and.stream(lo)%position()==saved,'partial exhaustion')
    Call Dev_resident_end(owner(lo:4)%range)
    Call Dev_resident_unmap(owner%range)
    scratch=0
    scratch(7:8)=[4,1]
    Call Philox_window(scratch,words,ok)
    Call require(.not.ok,'bad window cursor')
    scratch(7:8)=[0,5]
    Call Philox_window(scratch,words,ok)
    Call require(.not.ok,'oversize window')
    Call philox_carry(field)
    Write(*,'(a,i0)') 'Philox PASS 36 requests, 4 IDs, 7 flip protocols, delayed decisions, width=',width
  End Subroutine philox_case
  Subroutine map_philox()
    Call Sync_reset()
    Call Dev_resident_map(s)
    G_d=1
    phase_d=1
    nsigma_d=1
    prepared_d=0
    udv_U=1
    udv_V=1
    udv_D=1
    udv_det=1
    udw_U=1
    udw_V=1
    udw_D=1
    udw_det=1
  End Subroutine map_philox

  ! Cross the low-word carry in the last legal parameter group. The
  ! last owner's two blocks come from Random123 (#363, philox_reference.py).
  Subroutine philox_carry(field)
    Use field_state_mod, only: field_view_t, Fields
    Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, rng_state_t, RNG_PHILOX
    Use gpu_update_mod, only: gpu_group_uniforms
    Type(Fields), target, intent(inout) :: field(4)
    Integer, parameter :: group=2147483647
    Integer(int64), parameter :: answer(4)=[int(z'7E150F25',int64),int(z'89672387',int64), &
         & int(z'32DC383A',int64),int(z'B47FF863',int64)]
    Type(legacy_rng_t), target :: stream(4)
    Type(legacy_draw_t) :: decision(4)
    Type(field_view_t) :: lanes(4)
    Type(rng_state_t) :: state
    Integer(int64) :: raw(8,4),request(8),before
    Integer :: demand(4),k,w
    Real(Kind=Kind(0.d0)) :: gate(4),draw
    Logical :: ok
    s%first_id=group-3
    s%parameter_group=group
    Call map_philox()
    Do k=1,4
       ids(k)=s%first_id+(k-1)
       Call stream(k)%seed(RNG_PHILOX,0,group,ids(k),ok)
       Call require(ok,'carry owner')
       Call stream(k)%snapshot(state,ok)
       Call require(ok,'carry start')
       state%philox%key(1)=2147483648_int64
       state%philox%counter(1)=4294967295_int64
       state%philox%p=2
       state%position=8589934591_int64
       Call stream(k)%install(state,group,ids(k),ok)
       Call require(ok,'carry install')
       lanes(k)=field_view_t(field(k),stream(k),logical_id=ids(k),parameter_group=group)
       Call Dev_resident_publish(owner(k)%range,ids(k),group)
    Enddo
    Call Sync_sweep()
    demand=2
    Do lo=1,4,width
       hi=lo+width-1
       Call Dev_resident_begin(owner(lo:hi)%range,ids(lo:hi),group,first)
       Call stream(lo)%request(2,request,ok)
       Call require(ok.and.request(6)==group,'request namespace')
       request(5)=ieor(request(5),1_int64)
       Call stream(lo)%stage(request,[0.25d0,0.75d0],ok)
       Call require(.not.ok,'foreign window')
       Call gpu_group_uniforms(lanes(lo:hi),first,demand(:width),ok,raw(:,:width))
       Call require(ok,'carry generation')
       If (hi==4) Call require(all(raw(:4,width)==answer),'carry raw words')
       Do k=lo,hi
          gate(k)=stream(k)%uniform()
          Call stream(k)%prepare(decision(k))
       Enddo
       ! Every queue has been drained, but decisions are still pending.
       ! Check that no upload occurred and no ticket changed owners.
       before=Sync_bytes(SYNC_RUN,'')
       Call gpu_group_uniforms(lanes(lo:hi),first,demand(:width),ok)
       Call require(.not.ok.and.Sync_bytes(SYNC_RUN,'')==before,'early window reuse')
       Do k=lo,hi
          w=lo+mod(k-lo+1,width)
          Call require(stream(k)%next(decision(k)),'own pending ticket')
          If (width>1) Call require(.not.stream(k)%next(decision(w)),'foreign pending ticket')
       Enddo
       Do k=lo,hi
          Call stream(k)%consume(decision(k),draw)
          Call stream(k)%snapshot(state,ok)
          Call require(ok.and.state%position==8589934593_int64.and.state%philox%p==2.and. &
               & all(state%philox%counter==[0,1,ids(k),group]),'carry export')
          If (k==4) Then
             Call require(transfer(gate(k),0_int64)==int(z'3FDF8543C96259CA',int64),'carry uniform')
             Call require(transfer(draw,0_int64)==int(z'3FC96E1C1D5A3FFC',int64),'carry decision')
             draw=stream(k)%uniform()
             Call require(transfer(draw,0_int64)==int(z'3FD0A7D07DBDF9BE',int64),'carry next draw')
          Endif
       Enddo
       Call Dev_resident_end(owner(lo:hi)%range)
    Enddo
    Call require(Sync_bytes(SYNC_RUN,'')==4*160,'carry transfers')
    Call Dev_resident_unmap(owner%range)
    Write(*,'(a,i0)') 'Philox carry PASS 4 IDs, width=',width
  End Subroutine philox_carry

  Subroutine minimum()
    s=resident_shape_t(n=1,nfl=2,nfe=1,nop=1,ltrot=1,nstm=1,owners=2,width=2)
    Call Resident_plan(s,plan)
    ! Two owners with one effective flavour, no tau and one padding
    ! element in each empty observable array.
    Call require(plan%total_bytes==2*(16*(2+1+3+3*4)+16)+3*16,'empty slots')
    Call Dev_resident_map(s)
    Call require(.not.allocated(GT0_d) .and. .not.allocated(tacc),'tau off')
    G_d=1
    phase_d=1
    nsigma_d=1
    prepared_d=0
    udv_U=1
    udv_V=1
    udv_D=1
    udv_det=1
    udw_U=1
    udw_V=1
    udw_D=1
    udw_det=1
    Call Dev_resident_publish(owner(1)%range,0,0)
    Call Dev_resident_publish(owner(2)%range,1,0)
    Call Dev_resident_begin(owner(:2)%range,[0,1],0,first)
    Call Dev_resident_end(owner(:2)%range)
    Call Dev_resident_unmap(owner(:2)%range)
    Write(*,'(a)') 'resident PASS minimum'
  End Subroutine
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,*) 'Wrong result ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine
  Subroutine enqueue(start,nw,delta)
    Integer, intent(in) :: start,nw,delta
    Integer :: k,u
    !$omp target teams distribute parallel do OMP_TARGET_TL nowait firstprivate(start,nw,delta) private(u)
    Do k=start,start+nw-1
       u=2*k
       G_d(3,3,u)=G_d(3,3,u)+delta
       nsigma_d(5,7*k)=nsigma_d(5,7*k)+delta
       phase_d(3,k)=phase_d(3,k)+delta
       prepared_d(2,k)=prepared_d(2,k)+delta
       udv_U(3,3,3,u)=udv_U(3,3,3,u)+delta
       udv_V(3,3,3,u)=udv_V(3,3,3,u)+delta
       udv_D(3,3,u)=udv_D(3,3,u)+delta
       udv_det(3,u)=udv_det(3,u)+delta
       udw_U(3,3,2,u)=udw_U(3,3,2,u)+delta
       udw_V(3,3,2,u)=udw_V(3,3,2,u)+delta
       udw_D(3,2,u)=udw_D(3,2,u)+delta
       udw_det(2,u)=udw_det(2,u)+delta
       acc(3,1,2,2,u)=acc(3,1,2,2,u)+delta*k
       acc0(2,u)=acc0(2,u)+delta*k
       ob_vacc(5*k)=ob_vacc(5*k)+delta*k
       tacc(3,4,2,2,3*k)=tacc(3,4,2,2,3*k)+delta*k
       tacc0(2,3*k)=tacc0(2,3*k)+delta*k
    Enddo
  End Subroutine
End Program
