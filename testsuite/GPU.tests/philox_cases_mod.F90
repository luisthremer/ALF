! Cross-backend Philox cases of B13 (issue #375), driven by the fixed manifest of philox_manifest.py.
! The driver only reports what the code under test produced; philox_cases.py judges it against the
! independent reference. Record layout: header of philox_cases.py.
#include "omp_capabilities.inc"
Module philox_cases_mod
  Use iso_fortran_env, only: int64, output_unit
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use field_state_mod, only: field_view_t, Fields, Fields_init
  Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, rng_state_t, RNG_PHILOX, Philox_uniform
  Use philox_mod, only: Philox_window
  Use gpu_update_mod, only: gpu_group_uniforms, gpu_vertex_uniforms
  Use resident_layout_mod, only: resident_shape_t
  Use device_memory_mod, only: Device_workspace, Dev_resident_map, Dev_resident_publish, Dev_resident_begin, &
       & Dev_resident_end, Dev_resident_unmap, G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udv_det, &
       & udw_U, udw_V, udw_D, udw_det, philox_request_d, Sync_bytes, Sync_sweep, SYNC_RUN
  Implicit none
  Private
  Public :: philox_cases

  Integer(int64), parameter :: top = 4294967295_int64
  Integer, parameter :: chain_seed = 4711, chain_group = 7
  Type(resident_shape_t) :: shape_now
  Type(Device_workspace) :: owner(4)
  Type(Fields), target :: field(4)
  ! Handles of one owner: the host side, the device side and the host side after the return.
  Type(legacy_rng_t), target :: stream(4,3)
  Integer :: mapped_owners = 0
  ! Arguments of the window kernel of this test.
  Integer(int64) :: req(8,4), out(14,4)

Contains

  !> @brief Run one section of the manifest at one width.
  subroutine philox_cases()
    Character(1024) :: path, line
    Character(32) :: section, text, fault
    Character(16) :: spare_hex
    Integer(int64) :: spare_bits
    Integer :: width, k, unit, ios, number

    Call get_command_argument(2,path)
    Call get_command_argument(3,section)
    Call get_command_argument(4,text)
    Read(text,*) width
    Call get_command_argument(5,fault)
    Call get_command_argument(6,spare_hex)
    Read(spare_hex,'(z16)') spare_bits
    Call Fields_init()
    Do k=1,4
       Call field(k)%make(7,1)
       field(k)%local_type=[1,2,3,4,4,4,4]
       field(k)%local_protocol=[1,1,1,1,2,3,4]
       field(k)%f=1
    Enddo
    Select Case (section)
    Case ('X')
       Call chain()
    Case ('T')
       Call terminating(width,fault)
    Case ('W')
       Call windows(path,width,fault)
    Case ('S','H','R','Q')
       Open(newunit=unit,file=path,status='old',action='read')
       number=-1
       Do
          Read(unit,'(a)',iostat=ios) line
          If (ios/=0) exit
          number=number+1
          If (line(1:1)/=section(1:1)) cycle
          Select Case (section)
          Case ('S')
             Call s_line(line,number,width)
          Case ('H')
             Call h_line(line,number,width,spare_bits,fault)
          Case ('R')
             Call r_line(line,number,width)
          Case ('Q')
             Call q_line(line,number,width)
          End Select
       Enddo
       Close(unit)
    Case Default
       Call require(.false.,'unknown section')
    End Select
    Call unmap()
    Write(output_unit,'(3a,i0)') 'philox cases done ',trim(section),' width ',width
  end subroutine philox_cases

  subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) return
    Write(output_unit,'(2a)') 'philox cases failed: ',where
    Flush(output_unit)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine require

  subroutine unmap()
    If (mapped_owners==0) return
    Call Dev_resident_unmap(owner(:mapped_owners)%range)
    mapped_owners=0
  end subroutine unmap

  !> @brief Map the one-site residence with these owners; keep a matching one.
  subroutine ensure_map(owners,width,first_id,group)
    Integer, intent(in) :: owners,width,first_id,group
    Integer :: k
    If (mapped_owners==owners) then
       If (shape_now%width==width .and. shape_now%first_id==first_id .and. shape_now%parameter_group==group) return
    Endif
    Call unmap()
    shape_now=resident_shape_t(n=1,nfl=1,nfe=1,nop=1,ltrot=1,nstm=1,owners=owners,width=width,with_philox=.true.)
    shape_now%first_id=first_id
    shape_now%parameter_group=group
    Call Dev_resident_map(shape_now)
    mapped_owners=owners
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
    Do k=1,owners
       Call Dev_resident_publish(owner(k)%range,first_id+(k-1),group)
    Enddo
    Call Sync_sweep()
  end subroutine ensure_map

  ! An intent(out) handle is a new one: no generation, ticket or queued draw survives.
  subroutine fresh(h,seed,group,id)
    Type(legacy_rng_t), intent(out) :: h
    Integer, intent(in) :: seed,group,id
    Logical :: ok
    Call h%seed(RNG_PHILOX,seed,group,id,ok)
    Call require(ok,'seed')
  end subroutine fresh

  subroutine cursor(h,key,counter,p,position,has_spare,spare)
    Type(legacy_rng_t), intent(out) :: h
    Integer(int64), intent(in) :: key(2),counter(4),position
    Integer, intent(in) :: p
    Logical, intent(in) :: has_spare
    Real(Kind=Kind(0.d0)), intent(in) :: spare
    Type(legacy_rng_t) :: first
    Type(rng_state_t) :: state
    Integer :: group,id
    Logical :: ok
    id=int(counter(3))
    group=int(counter(4))
    Call fresh(first,0,group,id)
    Call first%snapshot(state,ok)
    Call require(ok,'cursor template')
    state%philox%key=key
    state%philox%counter=counter
    state%philox%p=p
    state%philox%has_spare=has_spare
    state%philox%spare=spare
    state%position=position
    Call h%install(state,group,id,ok)
    Call require(ok,'cursor install')
  end subroutine cursor

  ! Export from one handle and install into a new one. flip: control h2, one bit of the saved Gaussian
  ! changes on the way.
  subroutine handoff(from,to,group,id,flip)
    Type(legacy_rng_t), intent(in) :: from
    Type(legacy_rng_t), intent(out) :: to
    Integer, intent(in) :: group,id
    Logical, intent(in), optional :: flip
    Type(rng_state_t) :: state
    Integer(int64) :: bits
    Logical :: ok
    Call from%snapshot(state,ok)
    Call require(ok,'export')
    If (present(flip)) then
       If (flip .and. state%philox%has_spare) then
          bits=ieor(transfer(state%philox%spare,0_int64),1_int64)
          state%philox%spare=transfer(bits,0.d0)
       Endif
    Endif
    Call to%install(state,group,id,ok)
    Call require(ok,'install')
  end subroutine handoff

  ! An install starts a new ticket generation, a copied handle keeps it: a decision prepared on a copy
  ! of b must not be the next one of a copy of a. verdict: 1 new generation, 0 shared, 2 not probeable
  ! (no two words left); the checker knows from the reference which one is due.
  subroutine apart(a,b,verdict)
    Type(legacy_rng_t), intent(in) :: a,b
    Integer, intent(out) :: verdict
    Type(legacy_rng_t) :: x,y
    Type(legacy_draw_t) :: tx,ty
    Logical :: okx,oky
    verdict=2
    x=a
    y=b
    Call x%prepare(tx,okx)
    Call y%prepare(ty,oky)
    If (.not.(okx.and.oky)) return
    verdict=merge(0,1,x%next(ty))
  end subroutine apart

  function view(k,h,id,group) result(lane)
    Integer, intent(in) :: k,h,id,group
    Type(field_view_t) :: lane
    lane=field_view_t(field(k),stream(k,h),logical_id=id,parameter_group=group)
  end function view

  ! One production generation for owners lo..lo+width-1.
  subroutine generate(lanes,lo,width,first_id,group,demand,raw)
    Type(field_view_t), intent(in) :: lanes(4)
    Integer, intent(in) :: lo,width,first_id,group,demand(4)
    Integer(int64), intent(inout) :: raw(8,4)
    Integer :: ids(4),k,first,hi
    Logical :: ok
    hi=lo+width-1
    Do k=1,4
       ids(k)=0
       If (k<=mapped_owners) ids(k)=first_id+(k-1)
    Enddo
    Call Dev_resident_begin(owner(lo:hi)%range,ids(lo:hi),group,first)
    Call gpu_group_uniforms(lanes(lo:hi),first,demand(lo:hi),ok,raw(:,lo:hi))
    Call require(ok,'generation')
    Call Dev_resident_end(owner(lo:hi)%range)
  end subroutine generate

  character(16) function hex(x)
    Real(Kind=Kind(0.d0)), intent(in) :: x
    Write(hex,'(z16.16)') transfer(x,0_int64)
  end function hex

  ! The window kernel of this test: arbitrary keys and counters through Philox_window.
  subroutine philox_window_case(width,fault)
    Integer, intent(in) :: width,fault
    Integer(int64) :: words(8)
    Integer :: l,j
    Logical :: ok
    !$omp target teams distribute parallel do private(words,ok,j) firstprivate(fault) &
    !$omp & map(to:req(:,1:width)) map(from:out(:,1:width))
    Do l=1,width
       Call Philox_window(req(:,l),words,ok)
       ! Control c2: one of the 12 low bits of word 2, before the uniforms are computed from it.
       If (fault==2) words(2)=ieor(words(2),1_int64)
       out(1:8,l)=words
       out(9,l)=merge(1_int64,0_int64,ok)
       out(10,l)=merge(1_int64,0_int64,omp_is_initial_device())
       Do j=1,4
          out(10+j,l)=0
          If (ok .and. j<=req(8,l)) out(10+j,l)=transfer(Philox_uniform(words(2*j-1:2*j)),0_int64)
       Enddo
    Enddo
  end subroutine philox_window_case

  subroutine windows(path,width,fault)
    Character(*), intent(in) :: path,fault
    Integer, intent(in) :: width
    Character(1024) :: line
    Character(4) :: tag
    Integer(int64) :: v(8),swap(14)
    Integer :: unit,ios,number,n,l,inject
    Logical :: first_chunk,more
    inject=0
    If (fault=='c1') inject=1
    If (fault=='c2') inject=2
    If (fault=='c3') inject=3
    Call require(inject/=1 .and. inject/=3 .or. width>1,'control needs two lanes')
    ! This kernel maps its own requests and results. It needs no resident
    ! workspace, so we can test it even on a backend without a capacity query.
    Open(newunit=unit,file=path,status='old',action='read')
    number=0
    first_chunk=.true.
    more=.true.
    Do while (more)
       req=0
       n=0
       Do while (n<width)
          Read(unit,'(a)',iostat=ios) line
          more=ios==0
          If (more) more=line(1:1)=='W'
          If (.not.more) exit
          Read(line,*) tag,v
          n=n+1
          req(:,n)=v
       Enddo
       If (n==0) exit
       If (inject==1 .and. first_chunk) then
          swap(1:2)=req(3:4,1)
          req(3:4,1)=req(3:4,2)
          req(3:4,2)=swap(1:2)
       Endif
       Call philox_window_case(width,merge(2,0,inject==2 .and. first_chunk))
       If (inject==3 .and. first_chunk) then
          swap=out(:,1)
          out(:,1)=out(:,2)
          out(:,2)=swap
       Endif
       Do l=1,n
          Write(output_unit,'(a,12(1x,i0),4(1x,z16.16))') 'PC W',width,number,out(9,l),out(10,l),out(1:8,l), &
               & out(11:14,l)
          number=number+1
       Enddo
       first_chunk=.false.
    Enddo
    Close(unit)
  end subroutine windows

  ! Consume n queued uniforms and report the device words, uniforms and cursor.
  subroutine s_record(number,width,j,h,n,words)
    Integer, intent(in) :: number,width,j,h,n
    Integer(int64), intent(in) :: words(8)
    Type(rng_state_t) :: state
    Character(16) :: u(4)
    Integer(int64) :: c(4),position
    Integer :: k,p
    Logical :: ok
    u=repeat('0',16)
    Do k=1,n
       u(k)=hex(stream(j,h)%uniform())
    Enddo
    Call stream(j,h)%snapshot(state,ok)
    Call require(ok,'completed request')
    c=state%philox%counter
    p=state%philox%p
    position=state%position
    Write(output_unit,'(a,11(1x,i0),4(1x,a),6(1x,i0))') 'PC S',number,width,j-1,words,u,c,p,position
  end subroutine s_record

  subroutine s_line(line,number,width)
    Character(*), intent(in) :: line
    Integer, intent(in) :: number,width
    Character(4) :: tag
    Integer(int64) :: v(9),key(2),counter(4),raw(8,4),skip(4)
    Integer :: w,demand(4),lanes_used,target_id,group,first_id,position_of,advance,j,k,n,slot,lo,step,order
    Integer :: perturbed
    Type(field_view_t) :: lanes(4)
    Logical :: ok
    raw=0
    demand=0
    Read(line,*) tag,w
    If (w/=width) return
    Select Case (tag)
    Case ('S1','S2')
       If (tag=='S1') then
          Read(line,*) tag,w,v(1:8)
          target_id=int(v(5))
          group=int(v(6))
          n=int(v(8))
       Else
          Read(line,*) tag,w,v(1:5)
          group=int(v(2))
          target_id=int(v(3))
          advance=int(v(4))
          n=int(v(5))
       Endif
       position_of=0
       If (target_id>huge(0)-(width-1)) position_of=width-1
       first_id=target_id-position_of
       Call ensure_map(width,width,first_id,group)
       demand(position_of+1)=n
       Do j=1,width
          If (tag=='S1') then
             key=v(1:2)
             counter=[v(3),v(4),int(first_id+(j-1),int64),int(group,int64)]
             Call cursor(stream(j,1),key,counter,int(v(7)),0_int64,.false.,0.d0)
          Else
             Call fresh(stream(j,1),int(v(1)),group,first_id+(j-1))
             Call stream(j,1)%raw(skip(1:advance),ok)
             Call require(ok,'advance')
          Endif
          lanes(j)=view(j,1,first_id+(j-1),group)
       Enddo
       Call generate(lanes,1,width,first_id,group,demand,raw)
       Do j=1,width
          Call s_record(number,width,j,1,demand(j),raw(:,j))
       Enddo
       return
    Case ('S3')
       Read(line,*) tag,w,step,order,demand
       k=0
    Case ('S4')
       Read(line,*) tag,w,perturbed,step,order
       demand=1+mod(step,4)
       k=perturbed+1
    End Select
    Call ensure_map(4,width,0,chain_group)
    Do j=1,4
       If (step==0) then
          Call fresh(stream(j,1),chain_seed,chain_group,j-1)
          If (j==k) then
             Call stream(j,1)%raw(skip(1:1),ok)
             Call require(ok,'perturbation')
          Endif
       Endif
       lanes(j)=view(j,1,j-1,chain_group)
    Enddo
    Do slot=1,4/width
       lo=1+(slot-1)*width
       If (order==1) lo=5-slot*width
       Call generate(lanes,lo,width,0,chain_group,demand,raw)
       Do j=lo,lo+width-1
          Call s_record(number,width,j,1,demand(j),raw(:,j))
       Enddo
    Enddo
  end subroutine s_line

  integer function words_left(h,j)
    Integer, intent(in) :: j,h
    Type(rng_state_t) :: state
    Logical :: ok
    Call stream(j,h)%snapshot(state,ok)
    Call require(ok,'cursor')
    words_left=8-state%philox%p
    If (all(state%philox%counter(1:2)==top)) words_left=4-state%philox%p
  end function words_left

  logical function last_block(h,j)
    Integer, intent(in) :: j,h
    Type(rng_state_t) :: state
    Logical :: ok
    Call stream(j,h)%snapshot(state,ok)
    Call require(ok,'cursor')
    last_block=all(state%philox%counter(1:2)==top)
  end function last_block

  ! All draws from the current cursor to the end of the following block: m queued or host uniforms,
  ! the odd word, the saved Gaussian and, on the last block, the refusal of one more uniform.
  subroutine drain(h,j,m,left,u,odd,drawn,refused,returned)
    Integer, intent(in) :: h,j,m,left
    Character(16), intent(inout) :: u(4),drawn
    Integer(int64), intent(inout) :: odd
    Integer, intent(inout) :: refused
    Character(16), intent(out) :: returned
    Type(rng_state_t) :: state
    Integer(int64) :: word(1)
    Real(Kind=Kind(0.d0)) :: x
    Integer :: k
    Logical :: ok
    Do k=1,m
       u(k)=hex(stream(j,h)%uniform())
    Enddo
    If (mod(left,2)==1) then
       Call stream(j,h)%raw(word,ok)
       Call require(ok,'odd word')
       odd=word(1)
    Endif
    Call stream(j,h)%snapshot(state,ok)
    Call require(ok,'before spare')
    If (state%philox%has_spare) drawn=hex(stream(j,h)%gaussian())
    ! A refused uniform returns zero; -1 stays if no call was made.
    x=-1.d0
    If (last_block(h,j)) then
       x=stream(j,h)%uniform(ok)
       refused=merge(1,0,.not.ok)
    Endif
    returned=hex(x)
  end subroutine drain

  subroutine h_record(tag,head,gcos,saved,ndev,words,du,nh,hu,odd,drawn,refused,returned,moved1,moved2,h,j)
    Character(*), intent(in) :: tag,head,gcos,saved,drawn,returned
    Integer, intent(in) :: ndev,nh,refused,moved1,moved2,h,j
    Integer(int64), intent(in) :: words(8),odd
    Character(16), intent(in) :: du(4),hu(4)
    Type(rng_state_t) :: state
    Integer(int64) :: c(4),position
    Integer :: p,k
    Logical :: ok
    Call stream(j,h)%snapshot(state,ok)
    Call require(ok,'final state')
    c=state%philox%counter
    p=state%philox%p
    position=state%position
    Write(output_unit,'(2a,2(1x,a),9(1x,i0),4(1x,a),1x,i0,4(1x,a),1x,i0,1x,a,7(1x,i0),1x,a,2(1x,i0))') tag,head, &
         & gcos,saved,ndev,words,(du(k),k=1,4),nh,(hu(k),k=1,4),odd,drawn,refused,c,p,position,returned,moved1,moved2
  end subroutine h_record

  ! Control h1: the first owner is one word too far after the exchange. (h2 is applied by handoff.)
  subroutine disturb(fault)
    Character(*), intent(in) :: fault
    Integer(int64) :: word(1)
    Logical :: ok
    If (fault=='h1') Call stream(1,2)%raw(word,ok)
  end subroutine disturb

  subroutine h_line(line,number,width,spare_bits,fault)
    Character(*), intent(in) :: line,fault
    Integer, intent(in) :: number,width
    Integer(int64), intent(in) :: spare_bits
    Character(4) :: tag
    Character(8) :: kind_of
    Character(64) :: head
    Character(3) :: leg
    Character(16) :: gcos(4),saved(4),du(4,4),hu(4,4),drawn(4),returned(4)
    Integer(int64) :: key(2),counter(4),c0,c1,raw(8,4),odd(4)
    Integer :: w,p,spare,j,m,demand(4),lo,slot,left(4),nh(4),refused(4),moved1(4),moved2(4),final,pass
    Type(field_view_t) :: lanes(4)
    Type(rng_state_t) :: state
    Logical :: ok
    Read(line,*) tag,w,kind_of,key,c0,c1,p,spare
    If (w/=width) return
    Call ensure_map(4,width,0,chain_group)
    Do pass=1,2
       leg=merge('h2d','d2h',pass==1)
       du=repeat('0',16)
       hu=du
       gcos=repeat('0',16)
       saved=gcos
       drawn=gcos
       odd=-1
       nh=0
       refused=0
       moved1=-1
       moved2=-1
       raw=0
       Do j=1,4
          counter=[c0,c1,int(j-1,int64),int(chain_group,int64)]
          If (spare==0) then
             Call cursor(stream(j,1),key,counter,p,0_int64,.false.,0.d0)
          Else if (kind_of=='start') then
             ! No block precedes counter zero: the frozen constant of philox_cases.py.
             Call cursor(stream(j,1),key,counter,p,0_int64,.true.,transfer(spare_bits,0.d0))
          Else
             ! An odd Gaussian request one block earlier ends at the wanted cursor.
             If (p<4) counter(1)=counter(1)-1
             Call cursor(stream(j,1),key,counter,mod(p,4),0_int64,.false.,0.d0)
             gcos(j)=hex(stream(j,1)%gaussian())
          Endif
          Call stream(j,1)%snapshot(state,ok)
          Call require(ok,'exchange state')
          Call require(state%philox%p==p .and. state%philox%counter(1)==c0 .and. state%philox%counter(2)==c1, &
               & 'exchange cursor')
          If (state%philox%has_spare) saved(j)=hex(state%philox%spare)
          Call handoff(stream(j,1),stream(j,2),chain_group,j-1,fault=='h2'.and.j==1)
          Call apart(stream(j,1),stream(j,2),moved1(j))
          If (j==1) Call disturb(fault)
          lanes(j)=view(j,2,j-1,chain_group)
          left(j)=words_left(2,j)
          demand(j)=left(j)/2
          ! The device leg takes one uniform at the exchange cursor if the stream still has two words.
          If (pass==2) demand(j)=merge(0,1,last_block(2,j) .and. left(j)<2)
       Enddo
       Do slot=1,4/width
          lo=1+(slot-1)*width
          Call generate(lanes,lo,width,0,chain_group,demand,raw)
       Enddo
       Do j=1,4
          If (pass==1) then
             final=2
             Call drain(2,j,demand(j),left(j),du(:,j),odd(j),drawn(j),refused(j),returned(j))
          Else
             final=3
             Do m=1,demand(j)
                du(m,j)=hex(stream(j,2)%uniform())
             Enddo
             Call handoff(stream(j,2),stream(j,3),chain_group,j-1)
             Call apart(stream(j,2),stream(j,3),moved2(j))
             nh(j)=words_left(3,j)/2
             Call drain(3,j,nh(j),words_left(3,j),hu(:,j),odd(j),drawn(j),refused(j),returned(j))
          Endif
          Write(head,'(2(1x,i0),1x,a,1x,i0)') number,width,leg,j-1
          Call h_record('PC H',trim(head),gcos(j),saved(j),demand(j),raw(:,j),du(:,j),nh(j),hu(:,j),odd(j), &
               & drawn(j),refused(j),returned(j),moved1(j),moved2(j),final,j)
       Enddo
    Enddo
  end subroutine h_line

  ! Not a manifest case: one chain over widths 1, 2 and 4 with the same four owners.
  subroutine chain()
    Integer, parameter :: widths(3)=[1,2,4]
    Character(64) :: head
    Character(16) :: gcos(4),saved,first(4),du(4),hu(4),drawn,zero,returned,untried
    Integer(int64) :: raw(8,4),word(1),odd
    Integer :: stage,width,j,k,lo,slot,demand(4),m,left,refused,moved(4)
    Type(field_view_t) :: lanes(4)
    Type(rng_state_t) :: state
    Logical :: ok
    zero=repeat('0',16)
    untried=hex(-1.d0)
    moved=-1
    Do j=1,4
       Call fresh(stream(j,1),chain_seed,chain_group,j-1)
       gcos(j)=hex(stream(j,1)%gaussian())
       ! The spare before any export; every later value is a restored one and must have these bits.
       Call stream(j,1)%snapshot(state,ok)
       Call require(ok,'first state')
       first(j)=hex(state%philox%spare)
    Enddo
    Do stage=1,3
       width=widths(stage)
       Call ensure_map(4,width,0,chain_group)
       raw=0
       demand=stage
       Do j=1,4
          If (stage==2) then
             Call stream(j,1)%raw(word,ok)
             Call require(ok,'odd position')
          Endif
          Call handoff(stream(j,1),stream(j,2),chain_group,j-1)
          Call apart(stream(j,1),stream(j,2),moved(j))
          lanes(j)=view(j,2,j-1,chain_group)
       Enddo
       Do slot=1,4/width
          lo=1+(slot-1)*width
          Call generate(lanes,lo,width,0,chain_group,demand,raw)
       Enddo
       Do j=1,4
          du=zero
          hu=zero
          Do k=1,demand(j)
             du(k)=hex(stream(j,2)%uniform())
          Enddo
          Call stream(j,2)%snapshot(state,ok)
          Call require(ok,'stage state')
          saved=hex(state%philox%spare)
          If (stage==1) saved=first(j)
          Write(head,'(3(1x,i0))') stage,width,j-1
          Call h_record('PC X',trim(head),gcos(j),saved,demand(j),raw(:,j),du,0,hu,-1_int64,zero,0,untried, &
               & moved(j),-1,2,j)
          Call handoff(stream(j,2),stream(j,1),chain_group,j-1)
       Enddo
    Enddo
    raw=0
    du=zero
    Do j=1,4
       Call handoff(stream(j,1),stream(j,2),chain_group,j-1)
       Call apart(stream(j,1),stream(j,2),moved(j))
       Call stream(j,2)%snapshot(state,ok)
       Call require(ok,'tail state')
       saved=hex(state%philox%spare)
       hu=zero
       drawn=zero
       odd=-1
       refused=0
       left=words_left(2,j)
       m=left/2
       Call drain(2,j,m,left,hu,odd,drawn,refused,returned)
       Write(head,'(3(1x,i0))') 4,0,j-1
       Call h_record('PC X',trim(head),gcos(j),saved,0,raw(:,j),du,m,hu,odd,drawn,refused,returned,moved(j),-1,2,j)
    Enddo
  end subroutine chain

  ! Empty regions that delimit one call in a trace.
  subroutine philox_mark_begin()
    Integer :: m
    m=0
    !$omp target map(from:m)
    m=1
    !$omp end target
    Call require(m==1,'begin marker')
  end subroutine philox_mark_begin

  subroutine philox_mark_end()
    Integer :: m
    m=0
    !$omp target map(from:m)
    m=2
    !$omp end target
    Call require(m==2,'end marker')
  end subroutine philox_mark_end

  subroutine spoil(j,h,fault,ticket)
    Integer, intent(in) :: j,h
    Character(*), intent(in) :: fault
    Type(legacy_draw_t), intent(inout) :: ticket
    Integer(int64) :: key(2),counter(4),request(8)
    Logical :: ok
    key=[int(chain_seed,int64),0_int64]
    counter=[0_int64,0_int64,int(j-1,int64),int(chain_group,int64)]
    Select Case (fault)
    Case ('exhausted')
       counter(1:2)=top
       Call cursor(stream(j,h),key,counter,3,0_int64,.false.,0.d0)
    Case ('event-overflow')
       Call cursor(stream(j,h),key,counter,0,huge(0_int64),.false.,0.d0)
    Case ('pending-ticket')
       Call stream(j,h)%prepare(ticket)
    Case ('open-window')
       Call stream(j,h)%request(1,request,ok)
       Call require(ok,'window request')
       Call stream(j,h)%stage(request,[0.5d0],ok)
       Call require(ok,'window stage')
    End Select
  end subroutine spoil

  subroutine retire(j,h,fault,ticket)
    Integer, intent(in) :: j,h
    Character(*), intent(in) :: fault
    Type(legacy_draw_t), intent(in) :: ticket
    Real(Kind=Kind(0.d0)) :: x
    If (fault=='pending-ticket') Call stream(j,h)%consume(ticket)
    If (fault=='open-window') x=stream(j,h)%uniform()
  end subroutine retire

  ! Key, counter, position in the block, event position and spare flag of one owner.
  function stream_record(j) result(v)
    Integer, intent(in) :: j
    Integer(int64) :: v(9)
    Type(rng_state_t) :: state
    Logical :: ok
    Call stream(j,1)%snapshot(state,ok)
    Call require(ok,'state after refusal')
    v=[state%philox%key,state%philox%counter,int(state%philox%p,int64),state%position, &
         & merge(1_int64,0_int64,state%philox%has_spare)]
  end function stream_record

  subroutine r_line(line,number,width)
    Character(*), intent(in) :: line
    Integer, intent(in) :: number,width
    Character(4) :: tag
    Character(16) :: fault
    Type(field_view_t) :: lanes(4),bad(4),swapped
    Type(legacy_draw_t) :: ticket
    Integer(int64) :: raw(8,4),before,delta,held(9,4)
    Integer :: w,j,lo,first,demand(4),ids(4),k,asked
    Logical :: ok,refused,control
    Read(line,*) tag,w,fault
    If (w/=width) return
    Call ensure_map(4,width,0,chain_group)
    lo=5-width
    Do j=1,4
       ids(j)=j-1
       Call fresh(stream(j,1),chain_seed,chain_group,j-1)
       lanes(j)=view(j,1,j-1,chain_group)
    Enddo
    Call spoil(4,1,fault,ticket)
    demand=1
    bad=lanes
    Select Case (fault)
    Case ('swapped-owners')
       If (width>1) then
          swapped=bad(4)
          bad(4)=bad(3)
          bad(3)=swapped
       Else
          bad(4)=lanes(1)
       Endif
    Case ('wrong-group')
       bad(4)%parameter_group=chain_group+1
    Case ('demand-5')
       demand(4)=5
    Case ('demand-negative')
       demand(4)=-1
    End Select
    Call Dev_resident_begin(owner(lo:4)%range,ids(lo:4),chain_group,first)
    before=Sync_bytes(SYNC_RUN,'')
    ! The call's own trace: it fills one request column for every lane it accepts before the refused one.
    philox_request_d=-7
    ok=.true.
    Call philox_mark_begin()
    Call gpu_group_uniforms(bad(lo:4),first,demand(lo:4),ok,raw(:,lo:4))
    Call philox_mark_end()
    refused=.not.ok
    asked=count(any(philox_request_d/=-7,1))
    delta=Sync_bytes(SYNC_RUN,'')-before
    Call retire(4,1,fault,ticket)
    Do k=1,4
       held(:,k)=stream_record(k)
    Enddo
    ! The same call without the fault generates and transfers.
    Call fresh(stream(4,1),chain_seed,chain_group,3)
    demand=1
    Call philox_mark_begin()
    Call gpu_group_uniforms(lanes(lo:4),first,demand(lo:4),control,raw(:,lo:4))
    Call philox_mark_end()
    Do k=lo,4
       If (control) Call require(stream(k,1)%uniform()>0.d0,'control draw')
    Enddo
    Call Dev_resident_end(owner(lo:4)%range)
    Write(output_unit,'(a,42(1x,i0))') 'PC R',number,width,merge(1,0,refused),delta,merge(1,0,control),asked,held
  end subroutine r_line

  ! Supplement: nothing held by a stream crosses an export, and a window is staged only by its own cursor.
  subroutine q_line(line,number,width)
    Character(*), intent(in) :: line
    Integer, intent(in) :: number,width
    Character(4) :: tag
    Character(16) :: kind_of,u(3)
    Type(field_view_t) :: lanes(4)
    Type(legacy_draw_t) :: ticket(4)
    Type(rng_state_t) :: state,idle(4)
    Integer(int64) :: raw(8,4),window(8,4),again(8),word(1),c(4),position
    Real(Kind=Kind(0.d0)) :: x
    Integer :: w,j,lo,slot,demand(4),held(2),p,moved
    Logical :: ok
    Read(line,*) tag,w,kind_of
    If (w/=width) return
    Call ensure_map(4,width,0,chain_group)
    Do j=1,4
       Call fresh(stream(j,1),chain_seed,chain_group,j-1)
       Call stream(j,1)%snapshot(idle(j),ok)
       Call require(ok,'idle state')
       lanes(j)=view(j,1,j-1,chain_group)
    Enddo
    Select Case (kind_of)
    Case ('queued-window')
       demand=2
       raw=0
       Do slot=1,4/width
          lo=1+(slot-1)*width
          Call generate(lanes,lo,width,0,chain_group,demand,raw)
       Enddo
    Case ('prepared-ticket')
       Do j=1,4
          Call stream(j,1)%prepare(ticket(j))
       Enddo
    Case ('foreign-window')
       Do j=1,4
          Call stream(j,1)%request(2,window(:,j),ok)
          Call require(ok,'window request')
       Enddo
    Case Default
       Call require(.false.,'unknown supplement case')
    End Select
    Do j=1,4
       u=repeat('0',16)
       If (kind_of=='foreign-window') then
          ! The window of another owner, then the own window after the cursor moved.
          Call stream(j,1)%stage(window(:,1+mod(j,4)),[0.5d0,0.25d0],ok)
          held(1)=merge(0,1,ok)
          Call stream(j,1)%raw(word,ok)
          held(2)=0
          If (ok) then
             Call stream(j,1)%stage(window(:,j),[0.5d0,0.25d0],ok)
             held(2)=merge(0,1,ok)
             Call stream(j,1)%request(2,again,ok)
             If (ok) Call stream(j,1)%stage(again,[0.5d0,0.25d0],ok)
          Endif
       Else
          Call stream(j,1)%snapshot(state,ok)
          held(1)=merge(0,1,ok)
          Call stream(j,1)%install(idle(j),chain_group,j-1,ok)
          held(2)=merge(0,1,ok)
       Endif
       If (kind_of=='prepared-ticket') then
          If (stream(j,1)%next(ticket(j))) then
             Call stream(j,1)%consume(ticket(j),x)
             u(1)=hex(x)
          Endif
       Else
          u(1)=hex(stream(j,1)%uniform())
          u(2)=hex(stream(j,1)%uniform())
       Endif
       Call handoff(stream(j,1),stream(j,2),chain_group,j-1)
       Call apart(stream(j,1),stream(j,2),moved)
       u(3)=hex(stream(j,2)%uniform())
       Call stream(j,2)%snapshot(state,ok)
       Call require(ok,'after the export')
       c=state%philox%counter
       p=state%philox%p
       position=state%position
       Write(output_unit,'(a,5(1x,i0),3(1x,a),7(1x,i0))') 'PC Q',number,width,j-1,held,u,c,p,position,moved
    Enddo
  end subroutine q_line

  ! The route of a grouped wrap: a refusal ends the run.
  subroutine terminating(width,fault)
    Integer, intent(in) :: width
    Character(*), intent(in) :: fault
    Type(field_view_t) :: lanes(4)
    Type(legacy_draw_t) :: ticket
    Integer :: j,first,ids(4),lo
    Call ensure_map(4,width,0,chain_group)
    lo=5-width
    Do j=1,4
       ids(j)=j-1
       Call fresh(stream(j,1),chain_seed,chain_group,j-1)
       lanes(j)=view(j,1,j-1,chain_group)
    Enddo
    Call spoil(4,1,fault,ticket)
    Call Dev_resident_begin(owner(lo:4)%range,ids(lo:4),chain_group,first)
    Flush(output_unit)
    Call gpu_vertex_uniforms(lanes(lo:4),first,1)
    Call require(.false.,'refused group accepted')
  end subroutine terminating
End Module philox_cases_mod
