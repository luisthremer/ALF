!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

! B15 (#377): kernel-only comparison of the two generators on one request schedule, four owners.
!
!   91-rng-bench <schedule file> <raw|uniform|gaussian|scalar|grouped|e2e> <host|device> <1|2|4> <FP|P>
!                <repetitions> <dump|sum> <none|skip|swap|word>
!
! One process runs all repetitions of one declared cell. Records go to stdout, everything else to stderr. Only
! the loop between the two clock reads is timed. After each measurement the answers are compared with a second
! stream that draws owner after owner through the scalar interface; testsuite/walkers/rng_bench.py checks them
! against its own reference. The last argument plants a fault for the checker.
#include "omp_capabilities.inc"
Program rng_bench
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use, intrinsic :: iso_c_binding, only: c_int, c_long
  Use comm_mod, only: comm_init, comm_finalize
  Use accelerate_mod, only: Accel_init
  Use linalg_mod, only: la_device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use philox_mod, only: Philox_window
  Use Random_Wrap, only: legacy_rng_t, RNG_PHILOX, RNG_FORTRAN, Philox_uniform, Philox_pair
  Use field_state_mod, only: field_view_t, Fields_init, Fields
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan
  Use device_memory_mod, only: Device_workspace, Dev_resident_map, Dev_resident_publish, Dev_resident_begin, &
       & Dev_resident_end, Dev_resident_unmap, G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udv_det, &
       & udw_U, udw_V, udw_D, udw_det, Sync_reset, Sync_sweep, Sync_bytes, SYNC_RUN
  Use gpu_update_mod, only: gpu_group_uniforms, gpu_group_uniform_count
  Implicit none

  Type, bind(c) :: timespec_t
     Integer(c_long) :: sec, nsec
  End Type timespec_t
  Interface
     Integer(c_int) Function clock_gettime(id, time) bind(c, name='clock_gettime')
       Import :: c_int, timespec_t
       Integer(c_int), value :: id
       Type(timespec_t), intent(out) :: time
     End Function clock_gettime
  End Interface

  Integer, parameter :: seeds(4) = [814342, 1048, 452938, 790789]
  Integer(int64), parameter :: modulus = 2147483647_int64

  Character(512) :: path
  Character(32) :: mode, width_arg, target, gens, reps_arg, output, fault, label
  Type(legacy_rng_t), target :: stream(4)
  Type(legacy_rng_t) :: ref(4), blank(4)
  Type(resident_shape_t) :: shape_
  Type(resident_plan_t) :: plan
  Type(Device_workspace) :: owner(4)
  Type(Fields), target :: field(4)
  Integer, allocatable :: demand(:,:)
  Integer(int64), allocatable :: answer(:,:), request(:,:,:), block8(:,:,:), pairs(:,:,:)
  Real(Kind=Kind(0.d0)), allocatable :: value(:,:,:)
  Integer :: ncalls, width, filled(4), k, unit, reps, index_, a, skip_call
  Integer(int64) :: started, ended, groups, words_generated, words_used, group_uniforms, bytes_up, bytes_down
  Character(1) :: gen
  Logical :: initial, expect_initial, philox, device, spare, ok

  If (command_argument_count() /= 8) Call stop_usage('eight arguments')
  Call get_command_argument(1,path)
  Call get_command_argument(2,mode)
  Call get_command_argument(3,target)
  Call get_command_argument(4,width_arg)
  Call get_command_argument(5,gens)
  Call get_command_argument(6,reps_arg)
  Call get_command_argument(7,output)
  Call get_command_argument(8,fault)
  Read(width_arg,*) width
  Read(reps_arg,*) reps
  device = target == 'device'
  skip_call = merge(3,-1,fault == 'skip')
  If (width /= 1 .and. width /= 2 .and. width /= 4) Call stop_usage('width')
  If (gens /= 'FP' .and. gens /= 'P') Call stop_usage('generators')
  Select Case (mode)
  Case ('raw', 'uniform', 'gaussian')
     If (gens /= 'P') Call stop_usage('Philox only')
     If (device .and. mode == 'gaussian') Call stop_usage('no device Gaussian')
  Case ('scalar', 'grouped')
     If (device) Call stop_usage('host mode')
  Case ('e2e')
     If (.not.device) Call stop_usage('device mode')
  Case default
     Call stop_usage('mode')
  End Select

  Open(newunit=unit,file=trim(path),status='old',action='read')
  Read(unit,*) label, ncalls
  Allocate(demand(4,ncalls))
  Read(unit,*) demand
  Close(unit)
  spare = label == 'spare'
  If (spare .and. (mode /= 'scalar' .or. gens /= 'P')) Call stop_usage('spare is Philox scalar host consumption')

  Call comm_init()
  Call Accel_init()
  Call Test_debug_from_env()
  !$omp target map(from:initial)
  initial = omp_is_initial_device()
  !$omp end target
  expect_initial = initial .or. .not.device
  Write(*,'(a,l1)') 'initial device=', initial
  Write(*,'(9a,i0,3a,i0,3a,i0)') 'run mode=', trim(mode), ' target=', trim(target), ' schedule=', trim(label), &
       & ' gens=', trim(gens), ' width=', width, ' calls=', trim(number(int(ncalls,int64))), ' reps=', reps
  Allocate(answer(8*ncalls,4))
  If (mode == 'e2e') Call resident_setup()

  ! One process holds all repetitions of both generators, alternating their order. Each measurement uses
  ! fresh streams with the same seeds. The declaration says which repetitions are warm-ups.
  Do index_ = 0, reps-1
     Do a = 1, len_trim(gens)
        gen = gens(a:a)
        If (mod(index_,2) == 1) gen = gens(len_trim(gens)+1-a:len_trim(gens)+1-a)
        Call measure()
     Enddo
  Enddo
  Write(*,'(a)') 'end'
  If (mode == 'e2e') Call Dev_resident_unmap(owner%range)
  Call la_device_finalize()
  Call comm_finalize()

Contains

  Subroutine stop_usage(why)
    Character(*), intent(in) :: why
    Write(error_unit,'(2a)') '91-rng-bench: ', why
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine stop_usage

  Subroutine require(condition, what)
    Logical, intent(in) :: condition
    Character(*), intent(in) :: what
    If (.not.condition) Call stop_usage('failed: '//what)
  End Subroutine require

  ! A count, or "-" for a quantity this arm does not have.
  Character(24) Function number(x)
    Integer(int64), intent(in) :: x
    number = '-'
    If (x >= 0) Write(number,'(i0)') x
  End Function number

  ! Monotonic nanoseconds. Clock 1 is CLOCK_MONOTONIC on Linux, 6 on macOS.
  Integer(int64) Function now()
    Type(timespec_t) :: t
    If (clock_gettime(1_c_int,t) /= 0) Then
       Call require(clock_gettime(6_c_int,t) == 0,'monotonic clock')
    Endif
    now = int(t%sec,int64)*1000000000_int64 + int(t%nsec,int64)
  End Function now

  Subroutine measure()
    philox = gen == 'P'
    stream = blank
    ref = blank
    Do k = 1, 4
       Call stream(k)%seed(merge(RNG_PHILOX,RNG_FORTRAN,philox),seeds(k),0,k-1,ok)
       Call require(ok,'seed')
       Call ref(k)%seed(merge(RNG_PHILOX,RNG_FORTRAN,philox),seeds(k),0,k-1,ok)
       Call require(ok,'reference seed')
    Enddo
    answer = 0
    filled = 0
    groups = 0
    words_generated = -1
    words_used = -1
    group_uniforms = 0
    bytes_up = 0
    bytes_down = 0
    Select Case (mode)
    Case ('raw')
       Call raw_words()
    Case ('uniform', 'gaussian')
       Call conversion()
    Case ('scalar', 'grouped')
       Call consume_host(mode == 'grouped' .and. philox)
    Case ('e2e')
       If (philox) Then
          Call consume_device()
       Else
          Call assist()
       Endif
    End Select
    Call report()
  End Subroutine measure

  Subroutine keep_real(k, x)
    Integer, intent(in) :: k
    Real(Kind=Kind(0.d0)), intent(in) :: x
    filled(k) = filled(k)+1
    answer(filled(k),k) = transfer(x,0_int64)
  End Subroutine keep_real

  ! One window of eight words per request and owner. The requests are built before the clock starts.
  Subroutine raw_words()
    Integer :: call_no, k, lo, w
    Integer(int64) :: words(8)
    Logical :: valid, wanted
    Allocate(request(8,4,ncalls), block8(8,4,ncalls))
    Do call_no = 1, ncalls
       Do k = 1, 4
          request(:,k,call_no) = [int(seeds(k),int64), 0_int64, 2_int64*(call_no-1), 0_int64, int(k-1,int64), &
               & 0_int64, 0_int64, 4_int64]
       Enddo
    Enddo
    block8 = -1
    wanted = expect_initial
    If (device) Then
       !$omp target enter data map(to:request) map(to:block8)
       started = now()
       Do call_no = 1, ncalls
          Do lo = 1, 4, width
             groups = groups+1
             !$omp target teams distribute parallel do private(words,valid) firstprivate(call_no,lo,wanted) &
             !$omp& map(to:request) map(tofrom:block8) OMP_TARGET_TL
             Do w = lo, lo+width-1
                Call Philox_window(request(:,w,call_no),words,valid)
                If (valid .and. (omp_is_initial_device() .eqv. wanted)) block8(:,w,call_no) = words
             Enddo
          Enddo
       Enddo
       ended = now()
       !$omp target exit data map(from:block8) map(delete:request)
    Else
       started = now()
       Do call_no = 1, ncalls
          Do lo = 1, 4, width
             groups = groups+1
             Do w = lo, lo+width-1
                Call Philox_window(request(:,w,call_no),words,valid)
                If (valid) block8(:,w,call_no) = words
             Enddo
          Enddo
       Enddo
       ended = now()
    Endif
    Call require(all(block8 >= 0),'invalid window or wrong execution target')
    Do k = 1, 4
       answer(:,k) = reshape(block8(:,k,:),[8*ncalls])
       filled(k) = 8*ncalls
    Enddo
    words_generated = count(block8 >= 0,kind=int64)
    words_used = words_generated
    Deallocate(request,block8)
  End Subroutine raw_words

  ! Words are drawn before the clock starts; only the conversion is timed.
  Subroutine conversion()
    Integer :: call_no, k, j, lo, w, per
    Logical :: gauss, wanted
    Integer(int64), allocatable :: flat(:)
    gauss = mode == 'gaussian'
    per = merge(1,4,gauss)
    Allocate(pairs(merge(4,8,gauss),4,ncalls), value(per+1,4,ncalls))
    pairs = 0
    value = -huge(1.d0)
    Do k = 1, 4
       Do call_no = 1, ncalls
          j = merge(4,2*demand(k,call_no),gauss)
          If (j == 0) Cycle
          Allocate(flat(j))
          Call stream(k)%raw(flat,ok)
          Call require(ok,'words')
          pairs(1:j,k,call_no) = flat
          Deallocate(flat)
       Enddo
    Enddo
    wanted = expect_initial
    If (device) Then
       !$omp target enter data map(to:pairs,demand) map(to:value)
       started = now()
       Do call_no = 1, ncalls
          Do lo = 1, 4, width
             groups = groups+1
             !$omp target teams distribute parallel do private(j) firstprivate(call_no,lo,wanted) &
             !$omp& map(to:pairs,demand) map(tofrom:value) OMP_TARGET_TL
             Do w = lo, lo+width-1
                If (omp_is_initial_device() .eqv. wanted) Then
                   value(5,w,call_no) = 1.d0
                   Do j = 1, demand(w,call_no)
                      value(j,w,call_no) = Philox_uniform(pairs(2*j-1:2*j,w,call_no))
                   Enddo
                Endif
             Enddo
          Enddo
       Enddo
       ended = now()
       !$omp target exit data map(from:value) map(delete:pairs,demand)
       Call require(all(value(5,:,:) == 1.d0),'wrong execution target')
    Else
       started = now()
       Do call_no = 1, ncalls
          Do lo = 1, 4, width
             groups = groups+1
             Do w = lo, lo+width-1
                If (gauss) Then
                   Call Philox_pair(pairs(:,w,call_no),value(1,w,call_no),value(2,w,call_no))
                Else
                   Do j = 1, demand(w,call_no)
                      value(j,w,call_no) = Philox_uniform(pairs(2*j-1:2*j,w,call_no))
                   Enddo
                Endif
             Enddo
          Enddo
       Enddo
       ended = now()
    Endif
    Do k = 1, 4
       Do call_no = 1, ncalls
          Do j = 1, merge(2,demand(k,call_no),gauss)
             Call keep_real(k,value(j,k,call_no))
          Enddo
       Enddo
    Enddo
    words_used = 2_int64*sum(filled)
    Deallocate(pairs,value)
  End Subroutine conversion

  Subroutine planted_skip(k, call_no)
    Integer, intent(in) :: k, call_no
    Real(Kind=Kind(0.d0)) :: unused
    If (call_no == skip_call .and. k == 2) unused = stream(k)%uniform()
  End Subroutine planted_skip

  ! Host consumption of the four owners in groups of `width`. Without `protocol` every owner draws one number
  ! after the other, as ALF does with Fortran and on its Philox host path. With `protocol` each request goes
  ! through request, window, stage and then retires its draws; on the host the group is a loop over its owners.
  Subroutine consume_host(protocol)
    Logical, intent(in) :: protocol
    Integer :: call_no, k, j, lo, n
    Integer(int64) :: req(8), words(8), windows
    Real(Kind=Kind(0.d0)) :: draws(4)
    Logical :: valid
    windows = 0
    started = now()
    Do lo = 1, 4, width
       Do call_no = 1, ncalls
          groups = groups+1
          Do k = lo, lo+width-1
             Call planted_skip(k,call_no)
             n = demand(k,call_no)
             If (spare) Then
                Do j = 1, n
                   Call keep_real(k,stream(k)%gaussian())
                Enddo
                Cycle
             Endif
             If (protocol) Then
                Call stream(k)%request(n,req,valid)
                Call require(valid,'request')
                Call Philox_window(req,words,valid)
                Call require(valid,'window')
                windows = windows+1
                Do j = 1, n
                   draws(j) = Philox_uniform(words(2*j-1:2*j))
                Enddo
                Call stream(k)%stage(req,draws(1:n),valid)
                Call require(valid,'stage')
             Endif
             Do j = 1, n
                Call keep_real(k,stream(k)%uniform())
             Enddo
          Enddo
       Enddo
    Enddo
    ended = now()
    If (protocol) words_generated = 8*windows
    If (philox .and. .not.spare) words_used = 2_int64*sum(filled)
    If (spare) words_used = 4_int64*sum((filled+1)/2)
  End Subroutine consume_host

  Subroutine resident_setup()
    Integer :: k
    shape_ = resident_shape_t(n=1,nfl=1,nfe=1,nop=1,ltrot=1,nstm=1,owners=4,width=width,with_philox=.true.)
    Call Resident_plan(shape_,plan)
    Call Sync_reset()
    Call Dev_resident_map(shape_)
    G_d = 1
    phase_d = 1
    nsigma_d = 1
    prepared_d = 0
    udv_U = 1
    udv_V = 1
    udv_D = 1
    udv_det = 1
    udw_U = 1
    udw_V = 1
    udw_D = 1
    udw_det = 1
    !$omp target update to(G_d,phase_d,nsigma_d,prepared_d,udv_U,udv_V,udv_D,udv_det,udw_U,udw_V,udw_D,udw_det)
    Call Fields_init()
    Do k = 1, 4
       Call field(k)%make(7,1)
       field(k)%local_type = [1,2,3,4,4,4,4]
       field(k)%local_protocol = [1,1,1,1,2,3,4]
       field(k)%f = 1
       Call Dev_resident_publish(owner(k)%range,k-1,0)
    Enddo
    Call Sync_sweep()
  End Subroutine resident_setup

  ! The production grouped generation: gpu_group_uniforms on a resident group, with its counted transfers.
  Subroutine consume_device()
    Type(field_view_t) :: lanes(4)
    Integer :: ids(4), call_no, k, j, lo, hi, first, want(4)
    Integer(int64) :: up, down, drawn
    Logical :: valid
    ids = [0,1,2,3]
    Do k = 1, 4
       lanes(k) = field_view_t(field(k),stream(k),logical_id=k-1)
    Enddo
    up = Sync_bytes(SYNC_RUN,'resident Philox requests')
    down = Sync_bytes(SYNC_RUN,'resident Philox draws') + Sync_bytes(SYNC_RUN,'resident Philox words')
    drawn = gpu_group_uniform_count
    started = now()
    Do lo = 1, 4, width
       hi = lo+width-1
       Call Dev_resident_begin(owner(lo:hi)%range,ids(lo:hi),0,first)
       Do call_no = 1, ncalls
          groups = groups+1
          Do k = lo, hi
             Call planted_skip(k,call_no)
             want(k-lo+1) = demand(k,call_no)
          Enddo
          Call gpu_group_uniforms(lanes(lo:hi),first,want(:width),valid)
          Call require(valid,'grouped generation')
          Do k = lo, hi
             Do j = 1, demand(k,call_no)
                Call keep_real(k,stream(k)%uniform())
             Enddo
          Enddo
       Enddo
       Call Dev_resident_end(owner(lo:hi)%range)
    Enddo
    ended = now()
    bytes_up = Sync_bytes(SYNC_RUN,'resident Philox requests') - up
    bytes_down = Sync_bytes(SYNC_RUN,'resident Philox draws') + Sync_bytes(SYNC_RUN,'resident Philox words') - down
    group_uniforms = gpu_group_uniform_count - drawn
    ! The production kernel computes a full window of eight words for every lane of every launch.
    words_generated = 8_int64*width*groups
    words_used = 2_int64*sum(filled)
  End Subroutine consume_device

  ! Fortran end to end: host draws one after the other, then the upload a device consumer needs. The buffer is
  ! test owned, the update is synchronous.
  Subroutine assist()
    Integer :: call_no, k, j, lo
    Real(Kind=Kind(0.d0)) :: buffer(4,4)
    buffer = 0
    !$omp target enter data map(to:buffer)
    started = now()
    Do lo = 1, 4, width
       Do call_no = 1, ncalls
          groups = groups+1
          Do k = lo, lo+width-1
             Call planted_skip(k,call_no)
             Do j = 1, demand(k,call_no)
                buffer(j,k) = stream(k)%uniform()
                Call keep_real(k,buffer(j,k))
             Enddo
          Enddo
          !$omp target update to(buffer(:,lo:lo+width-1))
          bytes_up = bytes_up + 32_int64*width
       Enddo
    Enddo
    ended = now()
    !$omp target exit data map(delete:buffer)
  End Subroutine assist

  Integer(int64) Function digest(x)
    Integer(int64), intent(in) :: x(:)
    Integer(int64) :: i
    digest = 0
    Do i = 1, size(x,kind=int64)
       digest = mod(digest*1000003_int64 + modulo(x(i),modulus), modulus)
    Enddo
  End Function digest

  ! The same answers from a second stream, owner after owner, one scalar call at a time.
  Subroutine second_stream(k, x)
    Integer, intent(in) :: k
    Integer(int64), intent(out) :: x(:)
    Integer :: i
    Integer(int64) :: word(1)
    Do i = 1, size(x)
       If (mode == 'raw') Then
          Call ref(k)%raw(word,ok)
          Call require(ok,'reference words')
          x(i) = word(1)
       Else If (mode == 'gaussian' .or. spare) Then
          x(i) = transfer(ref(k)%gaussian(),0_int64)
       Else
          x(i) = transfer(ref(k)%uniform(),0_int64)
       Endif
    Enddo
  End Subroutine second_stream

  ! Requests whose answers are all there, counted from the results.
  Integer(int64) Function completed()
    Integer :: call_no, k, have, need
    completed = 0
    Do k = 1, 4
       have = 0
       Do call_no = 1, ncalls
          need = demand(k,call_no)
          If (mode == 'raw') need = 8
          If (mode == 'gaussian') need = 2
          have = have+need
          If (have <= filled(k)) completed = completed+1
       Enddo
    Enddo
  End Function completed

  Subroutine report()
    Integer(int64), allocatable :: again(:), swap(:)
    Integer(int64) :: uniforms, gaussians
    Character(24) :: next, nextref
    Integer :: k, i
    If (fault == 'word') answer(1,3) = ieor(answer(1,3),1_int64)
    If (fault == 'swap') Then
       swap = answer(:,1)
       answer(:,1) = answer(:,2)
       answer(:,2) = swap
    Endif
    uniforms = sum(filled)
    gaussians = -1
    If (mode == 'gaussian' .or. spare) Then
       gaussians = uniforms
       uniforms = -1
    Endif
    If (mode == 'raw') uniforms = -1
    Write(*,'(a,i0,4a)',advance='no') 'rep index=', index_, ' gen=', gen, ' rng=', &
         & trim(merge('philox ','fortran',stream(1)%uses_philox()))
    Write(*,'(22a)') ' ns=', trim(number(ended-started)), ' requests=', trim(number(4_int64*ncalls)), &
         & ' completed=', trim(number(completed())), ' groups=', trim(number(groups)), &
         & ' uniforms=', trim(number(uniforms)), ' gaussians=', trim(number(gaussians)), &
         & ' words_generated=', trim(number(words_generated)), ' words_used=', trim(number(words_used)), &
         & ' group_uniforms=', trim(number(group_uniforms)), ' bytes_up=', trim(number(bytes_up)), &
         & ' bytes_down=', trim(number(bytes_down))
    Do k = 1, 4
       If (allocated(again)) Deallocate(again)
       Allocate(again(filled(k)))
       Call second_stream(k,again)
       next = '-'
       nextref = '-'
       ! Continuation: only the modes that consume a stream have one.
       If (mode == 'scalar' .or. mode == 'grouped' .or. mode == 'e2e') Then
          Write(next,'(i0)') transfer(stream(k)%uniform(),0_int64)
          Write(nextref,'(i0)') transfer(ref(k)%uniform(),0_int64)
       Endif
       Write(*,'(a,i0,2a,a,i0,a,i0,a,i0,a,i0,4a)') 'digest index=', index_, ' gen=', gen, ' owner=', k-1, &
            & ' count=', filled(k), ' value=', digest(answer(:filled(k),k)), ' reference=', digest(again), &
            & ' next=', trim(next), ' nextref=', trim(nextref)
       If (output == 'dump') Then
          Do i = 1, filled(k)
             Write(*,'(a,i0,2a,a,i0,a,i0)') 'value index=', index_, ' gen=', gen, ' owner=', k-1, ' bits=', answer(i,k)
          Enddo
       Endif
    Enddo
  End Subroutine report
End Program rng_bench
