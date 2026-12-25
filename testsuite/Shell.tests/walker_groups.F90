!> @brief Walker groups and their context (luisthremer/ALF#501).
!> @details Usage: walker_groups <case>, one ctest per case:
!>   storage  Groups of 1, 2 and 4 walkers. Every element of every Green function gets a number of its own, written
!>            alternately through walker%GR and through the array of the group and read through the other one. The numbers
!>            come from the index, not from the code. Two groups must not share memory, and a walker without a group must
!>            own its array.
!>   update   The same four walkers (fields, streams) go through one sweep up and down, local updates and
!>            stabilisation, as four groups of one, two groups of two and one group of four, the last two with one slot
!>            call per group and with one call per walker (a variant without groups). Green functions, phases, fields and stream states must
!>            be byte-identical. Also with groups of strided and reversed sections of the walkers, and with two groups
!>            that take turns at every step.
!>            Controls: the walkers differ, and every walker changed some of its fields but not all.
!>   taken    A walker cannot join a second group: Group_make must stop.
!>   owned    A walker with a Green function of its own cannot join a group: Group_make must stop.
!>   released A walker of a group that was released cannot be allocated again: Walker_alloc must stop.
!>   gone     A walker of a group was released and not allocated again: the slot call must stop and name the walker.
!>   variants The slot walker_sync takes more variants than its first table holds, and a variant states its kind.
!>   detached The Green function of a walker is no longer the plane of its lane: the slot call must stop.
!>   rebound  A lane holds the view of another walker: the slot call must stop.
!> Model as 83-walker-group: 4-site ring, two flavours, complex hopping, four bond and two on-site vertices, type 2.
Program walker_groups
  Use, intrinsic :: iso_c_binding, only: c_loc, c_intptr_t
  Use iso_fortran_env, only: error_unit
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Set_Group_Comm, ham, ham_base
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_Nt_sequential_start, set_Nt_sequential_end, &
       &                     set_N_Global_tau_MALA
  Use Control, only: Control_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use Lowrank_update_mod, only: Lowrank_declare_settings
  Use accelerate_mod, only: Local_update_pick, Propagate_slice_pick
  Use householder_qr_mod, only: Householder_qr_declare_settings
  Use stabilisation_mod, only: Stab_pick
  Use slot_walker_sync_mod, only: Walker_sync_declare_settings, Walker_sync_pick, Walker_sync_add, Walker_sync_declare, &
       &                          Walker_to_host, Walker_sync_on_device
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR
  Use qmc_group_mod, only: walker_group_t, Group_make, Group_free, Group_begin, Group_end
  Use slice_update_mod, only: Wrap_slice, Plan_updates
  Use visit_mod, only: update_plan_t
  Use accel_config_mod, only: Accel_variant_kind, ACCEL_STABLE, VK_CPU, VK_VENDOR
  Use slice_stabilise_mod, only: Stab_begin_group, Stabilise_group
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), NS = 4, NOP = 6, L = 4, NFL = 2, NB = 4, NW = 4, NWRAP = 2, NRNG = 6
  Integer, parameter :: bond(2,NB) = Reshape([1,2, 2,3, 3,4, 4,1], [2,NB])
  Character (len=16) :: arg

  Type :: result_t
     Complex (dp) :: G(NS,NS,NFL,NW), phase(NW), f(NOP,L,NW)
     Real (dp) :: draw(NRNG,NW)
  End Type result_t

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, arg)
  Call setup()
  Select Case (trim(arg))
  Case ('storage')
     Call check_storage(1)
     Call check_storage(2)
     Call check_storage(4)
     Call check_own()
  Case ('update')
     Call check_update()
  Case ('variants')
     Call check_variants()
  Case ('taken', 'owned', 'released', 'gone', 'detached', 'rebound')
     Call check_refusal()
     Call fail('NOT STOPPED')
  Case default
     Call fail('usage: walker_groups storage|update|variants|taken|owned|released|gone|detached|rebound')
  End Select
  Write (*,'(3A)') 'walker_groups ', trim(arg), ': OK'
  Call comm_finalize()

Contains

  Subroutine fail(reason)
    Character (len=*), intent(in) :: reason
    Write (error_unit,'(2A)') 'walker_groups rejected: ', reason
    Error stop 1
  End Subroutine fail

  Subroutine setup()
    Type (Operator), allocatable :: Op_T(:,:), Op_Vin(:,:)
    Real (dp), parameter :: g(NOP,NFL) = Reshape([0.20d0, 0.12d0, 0.18d0, 0.15d0, 0.25d0, 0.22d0, &
         &                                       -0.12d0, 0.15d0,-0.10d0, 0.18d0, 0.15d0,-0.20d0], [NOP,NFL])
    Integer :: i, j, k, n, nf
    Complex (dp) :: z

    Call set_QMC_runtime_default_var()
    Call set_Nt_sequential_start(1)
    Call set_Nt_sequential_end(NOP)
    Call set_N_Global_tau_MALA(0)     ! as the set-up of a run without these moves (the bare default is 1)
    Call Control_init(comm_world())
    Call Fields_init(1.d0)
    Call Lowrank_declare_settings()
    Call Local_update_pick('standard')
    Call Hop_declare_settings()
    Call Propagate_slice_pick('host')
    Call Householder_qr_declare_settings()
    Call Stab_pick('householder_qr','host')
    Call Walker_sync_declare_settings()
    Call Walker_sync_pick('host')
    Allocate (Op_T(1,NFL), Op_Vin(NOP,NFL))
    Do nf = 1, NFL
       Call Op_make(Op_T(1,nf), NS)
       Op_T(1,nf)%P = [(i, i=1,NS)]
       Op_T(1,nf)%O = (0.d0,0.d0)
       Do k = 1, NB
          i = bond(1,k); j = bond(2,k)
          z = -(0.8d0+0.1d0*k) * exp(cmplx(0.d0, merge(0.3d0*(3-2*nf),0.d0,k==1), dp))
          Op_T(1,nf)%O(i,j) = z
          Op_T(1,nf)%O(j,i) = conjg(z)
       Enddo
       Op_T(1,nf)%g = cmplx(-0.2d0, 0.d0, dp)
       Call Op_set(Op_T(1,nf))
       Do n = 1, NOP
          If (n <= NB) then
             Call Op_make(Op_Vin(n,nf), 2)
             Op_Vin(n,nf)%P = bond(:,n)
             Op_Vin(n,nf)%O(1,1) = (0.3d0,0.d0)
             Op_Vin(n,nf)%O(2,2) = (-0.2d0,0.d0)
             Op_Vin(n,nf)%O(1,2) = (1.d0,-0.4d0)
             Op_Vin(n,nf)%O(2,1) = (1.d0,0.4d0)
          Else
             Call Op_make(Op_Vin(n,nf), 1)
             Op_Vin(n,nf)%P = merge(1,3,n==5)
             Op_Vin(n,nf)%O = (1.d0,0.d0)
          Endif
          Op_Vin(n,nf)%g = cmplx(g(n,nf), 0.d0, dp)
          Op_Vin(n,nf)%type = 2
          Call Op_set(Op_Vin(n,nf))
       Enddo
    Enddo
    Call Set_model_for_testing(NS, NFL, 2, L, 0, .false., .false., Op_T, Op_Vin)
    Call Setup_flavor_map()
    Call Hop_mod_init()
    Allocate (ham_base :: ham)      ! S0 = 1 for type-2 fields
  End Subroutine setup

  !> Identity, stream, fields and layout of walker w, all that a group needs and Walker_alloc reads.
  Subroutine prepare(walker, w)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: w
    Real (dp), parameter :: value(0:3) = [-2.d0, -1.d0, 1.d0, 2.d0]
    Integer :: n, t

    walker%logical_id = w-1
    walker%report%logical_id = w-1
    walker%report%parameter_group = 0
    Call walker%rng%fresh(4711+13*w, 0, w-1)
    Call walker%sigma%make(NOP, L)
    walker%sigma%local_type = 2
    walker%sigma%local_protocol = 1
    Do t = 1, L
       Do n = 1, NOP
          walker%sigma%f(n,t) = cmplx(value(mod(3*n+5*t+w,4)), 0.d0, dp)
       Enddo
    Enddo
    Call Walker_layout(walker, L, NWRAP)
  End Subroutine prepare

  !> A number for element (i,j,nf) of walker w, exact in double precision and different for every element.
  Pure Complex (dp) Function mark(i, j, nf, w, round)
    Integer, intent(in) :: i, j, nf, w, round
    mark = cmplx(i+10*(j+10*(nf+10*w)), round, dp)
  End Function mark

  Integer (c_intptr_t) Function address(x)
    Complex (dp), target, intent(in) :: x
    address = transfer(c_loc(x), 0_c_intptr_t)
  End Function address

  Subroutine check_storage(width)
    Integer, intent(in) :: width
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t), allocatable :: groups(:)
    Integer (c_intptr_t) :: lo(NW), hi(NW)
    Integer :: ig, iw, w, i, j, nf, ng

    ng = NW/width
    Allocate (walkers(NW), groups(ng))
    Do w = 1, NW
       Call prepare(walkers(w), w)
    Enddo
    Do ig = 1, ng
       Call Group_make(groups(ig), (ig-1)*width+1, walkers((ig-1)*width+1:ig*width))
    Enddo
    Do w = 1, NW
       Call Walker_alloc(walkers(w))
    Enddo
    Do ig = 1, ng
       If (any(shape(groups(ig)%ctx%G) /= [NS,NS,NFL,width])) Call fail('shape of the group array')
       If (groups(ig)%ctx%nw /= width .or. size(groups(ig)%walkers) /= width) Call fail('width')
    Enddo
    ! write through the walkers, read through the groups
    Do w = 1, NW
       If (any(shape(walkers(w)%GR) /= [NS,NS,NFL])) Call fail('shape of walker%GR')
       Do nf = 1, NFL
          Do j = 1, NS
             Do i = 1, NS
                walkers(w)%GR(i,j,nf) = mark(i,j,nf,w,1)
             Enddo
          Enddo
       Enddo
    Enddo
    Do w = 1, NW
       ig = (w-1)/width+1
       iw = w-(ig-1)*width
       Do nf = 1, NFL
          Do j = 1, NS
             Do i = 1, NS
                If (groups(ig)%ctx%G(i,j,nf,iw) /= mark(i,j,nf,w,1)) Call fail('a write through walker%GR is not in the group')
                groups(ig)%ctx%G(i,j,nf,iw) = mark(i,j,nf,w,2)
             Enddo
          Enddo
       Enddo
    Enddo
    ! every element was written through the groups: read it through the walkers
    Do w = 1, NW
       Do nf = 1, NFL
          Do j = 1, NS
             Do i = 1, NS
                If (walkers(w)%GR(i,j,nf) /= mark(i,j,nf,w,2)) Call fail('a write through the group is not in walker%GR')
             Enddo
          Enddo
       Enddo
    Enddo
    ! address ranges of the groups are disjoint
    Do ig = 1, ng
       lo(ig) = address(groups(ig)%ctx%G(1,1,1,1))
       hi(ig) = address(groups(ig)%ctx%G(NS,NS,NFL,width))
       If (hi(ig)-lo(ig) /= 16*(NS*NS*NFL*width-1)) Call fail('group array not contiguous')
       Do i = 1, ig-1
          If (lo(ig) <= hi(i) .and. lo(i) <= hi(ig)) Call fail('two groups share memory')
       Enddo
    Enddo
    ! the group keeps its array when a walker goes
    Do w = 1, NW
       Call Walker_dealloc(walkers(w))
       If (associated(walkers(w)%GR)) Call fail('Walker_dealloc leaves walker%GR')
    Enddo
    Do ig = 1, ng
       If (groups(ig)%ctx%G(1,1,1,1) /= mark(1,1,1,(ig-1)*width+1,2)) Call fail('Walker_dealloc changed the group')
       Call Group_free(groups(ig))
       If (associated(groups(ig)%ctx%G)) Call fail('Group_free leaves G')
    Enddo
  End Subroutine check_storage

  !> A walker without a group, next to a group.
  Subroutine check_own()
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t) :: group
    Integer :: w

    Allocate (walkers(4))
    Do w = 1, 4
       Call prepare(walkers(w), w)
    Enddo
    Call Group_make(group, 1, walkers(1:2))
    Do w = 1, 4
       Call Walker_alloc(walkers(w))
       If (walkers(w)%grouped .neqv. w <= 2) Call fail('owner of GR')
       walkers(w)%GR = cmplx(w, 0, dp)
    Enddo
    Do w = 1, 4
       If (any(walkers(w)%GR /= cmplx(w, 0, dp))) Call fail('walkers share a Green function')
    Enddo
    Do w = 1, 2
       If (any(group%ctx%G(:,:,:,w) /= cmplx(w, 0, dp))) Call fail('group next to walkers of their own')
    Enddo
    Call Walker_dealloc(walkers(3))
    If (associated(walkers(3)%GR)) Call fail('Walker_dealloc leaves an own GR')
    If (any(walkers(4)%GR /= (4.d0,0.d0)) .or. any(group%ctx%G(:,:,:,2) /= (2.d0,0.d0))) Call fail('wrong array released')
    Call Walker_dealloc(walkers(4))
    Call Walker_dealloc(walkers(1))
    Call Walker_dealloc(walkers(2))
    Call Group_free(group)
  End Subroutine check_own

  Subroutine check_refusal()
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t) :: a, b
    Complex (dp), pointer, contiguous :: other(:,:,:)
    Integer :: w

    Allocate (walkers(3))
    Do w = 1, 3
       Call prepare(walkers(w), w)
    Enddo
    Select Case (trim(arg))
    Case ('taken')
       Call Group_make(a, 1, walkers(1:2))
       Call Group_make(b, 2, walkers(2:3))
    Case ('owned')
       Call Walker_alloc(walkers(2))
       Call Group_make(b, 2, walkers(2:3))
    Case default
       Call Group_make(a, 1, walkers(1:2))
       Call Walker_alloc(walkers(1))
       Call Walker_alloc(walkers(2))
       Call Group_begin(a)             ! an intact group passes
       Call Group_end(a, updated=.false.)
       If (arg == 'released') then
          Call Walker_dealloc(walkers(2))
          Call Walker_layout(walkers(2), L, NWRAP)
          Call Walker_alloc(walkers(2))
       Else if (arg == 'gone') then
          Call Walker_dealloc(walkers(2))
          Call Group_begin(a)
       Else if (arg == 'detached') then
          Allocate (other(NS,NS,NFL))
          walkers(2)%GR => other
          Call Group_begin(a)
       Else
          a%ctx%lanes(2)%sigma => walkers(3)%sigma
          Call Group_begin(a)
       Endif
    End Select
  End Subroutine check_refusal

  !> Twenty more variants beside host; the last one, a vendor kernel, is found, called and declared with its kind.
  Subroutine check_variants()
    Type (qmc_walker_t) :: walker
    Character (len=16) :: name
    Integer :: i
    Do i = 1, 20
       Write (name,'(A,I0)') 'v', i
       If (i < 20) Call Walker_sync_add(trim(name), other_sync, other_sync, other_sweep, other_sync_g, ACCEL_STABLE, .false.)
       If (i == 20) Call Walker_sync_add(trim(name), last_sync, other_sync, other_sweep, other_sync_g, ACCEL_STABLE, .true., &
            &                            kind=VK_VENDOR)
    Enddo
    Call Walker_sync_declare()
    If (Accel_variant_kind('walker_sync', 'v20') /= VK_VENDOR) Call fail('kind of a vendor variant')
    If (Accel_variant_kind('walker_sync', 'v1') /= VK_CPU) Call fail('kind of a host variant')
    Call Walker_sync_pick('v20')
    If (.not. Walker_sync_on_device()) Call fail('place of variant 21')
    walker%logical_id = 0
    Call Walker_to_host(walker)
    If (walker%logical_id /= 20) Call fail('procedure of variant 21')
    Call Walker_sync_pick('v7')
    walker%logical_id = 0
    Call Walker_to_host(walker)
    If (walker%logical_id /= 1) Call fail('procedure of variant 8')
  End Subroutine check_variants

  Subroutine last_sync(walker)
    Type (qmc_walker_t), intent(inout) :: walker
    walker%logical_id = 20
  End Subroutine last_sync

  Subroutine other_sync(walker)
    Type (qmc_walker_t), intent(inout) :: walker
    walker%logical_id = 1
  End Subroutine other_sync

  Subroutine other_sweep(walker, on)
    Type (qmc_walker_t), intent(inout) :: walker
    Logical, intent(in) :: on
    walker%grouped = on
  End Subroutine other_sweep

  Subroutine other_sync_g(walker, point, on_dev)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: point
    Logical, intent(out) :: on_dev
    walker%logical_id = point
    on_dev = .false.
  End Subroutine other_sync_g

  !> One sweep up and down of the four walkers in groups of the given width, the groups one after the other.
  !> strided: groups (1,3) and (4,2) of width two. turns: all groups do a step before the first does its next one.
  Subroutine run(width, one_call, res, strided, turns)
    Integer, intent(in) :: width
    Logical, intent(in) :: one_call, strided, turns
    Type (result_t), intent(out) :: res
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t), allocatable :: groups(:)
    Integer :: ig, w, i, step

    Allocate (walkers(NW), groups(NW/width))
    Do w = 1, NW
       Call prepare(walkers(w), w)
    Enddo
    If (strided) then
       Call Group_make(groups(1), 1, walkers(1:3:2))
       Call Group_make(groups(2), 4, walkers(4:2:-2))
    Else
       Do ig = 1, size(groups)
          Call Group_make(groups(ig), (ig-1)*width+1, walkers((ig-1)*width+1:ig*width))
       Enddo
    Endif
    Do w = 1, NW
       Call Walker_alloc(walkers(w))
       Call Walker_init_stack(walkers(w))
       Call Walker_init_GR(walkers(w))
    Enddo
    If (turns) then
       Do step = 1, 2*L
          Do ig = 1, size(groups)
             Call advance(groups(ig), step, one_call)
          Enddo
       Enddo
    Else
       Do ig = 1, size(groups)
          Do step = 1, 2*L
             Call advance(groups(ig), step, one_call)
          Enddo
       Enddo
    Endif
    Do w = 1, NW
       res%G(:,:,:,w) = walkers(w)%GR
       res%phase(w) = walkers(w)%Phase
       res%f(:,:,w) = walkers(w)%sigma%f
       ! the next numbers of the stream stand for its state
       Do i = 1, NRNG
          res%draw(i,w) = walkers(w)%rng%uniform()
       Enddo
       Call Walker_dealloc(walkers(w))
    Enddo
    Do ig = 1, size(groups)
       Call Group_free(groups(ig))
    Enddo
  End Subroutine run

  !> Step 1..L: slice step-1 to step of the sweep up; step L+1..2L: slice 2L+1-step to the one below, down.
  Subroutine advance(group, step, one_call)
    Type (walker_group_t), intent(inout) :: group
    Integer, intent(in) :: step
    Logical, intent(in) :: one_call
    Integer :: dir, slice, nst
    Type (update_plan_t) :: plan

    dir = merge(1, -1, step <= L)
    If (step == 1 .or. step == L+1) Call Stab_begin_group(group, dir)
    Call Plan_updates(plan, group%ctx%nw)
    If (.not. one_call) plan%batch = 1       ! as for a variant that serves one walker per call
    Call Wrap_slice(group, plan, merge(step-1, 2*L+1-step, dir == 1), dir)
    slice = merge(step, 2*L-step, dir == 1)
    Do nst = 0, group%walkers(1)%NSTM
       If (dir == 1 .and. nst == 0) cycle
       If (dir == -1 .and. nst == group%walkers(1)%NSTM) cycle
       If (group%walkers(1)%Stab_nt(nst) == slice) Call Stabilise_group(group, nst, dir)
    Enddo
  End Subroutine advance

  Subroutine check_update()
    Type (result_t), allocatable :: ref, res
    Type (qmc_walker_t), allocatable :: start(:)
    Integer :: w, moved(NW)

    Allocate (ref, res, start(NW))
    Call run(1, .false., ref, .false., .false.)
    Do w = 1, NW
       Call prepare(start(w), w)
       moved(w) = count(ref%f(:,:,w) /= start(w)%sigma%f)
       If (moved(w) == 0 .or. moved(w) == NOP*L) Call fail('control: a walker accepted nothing or everything')
       If (w == 1) cycle
       If (all(ref%G(:,:,:,w) == ref%G(:,:,:,1))) Call fail('control: two walkers are equal')
    Enddo
    Call run(2, .false., res, .false., .false.); Call compare(ref, res, '2 groups of 2, one call per walker')
    Call run(2, .true., res, .false., .false.);  Call compare(ref, res, '2 groups of 2, one slot call')
    Call run(4, .false., res, .false., .false.); Call compare(ref, res, '1 group of 4, one call per walker')
    Call run(4, .true., res, .false., .false.);  Call compare(ref, res, '1 group of 4, one slot call')
    Call run(2, .true., res, .true., .false.);  Call compare(ref, res, 'strided groups, one slot call')
    Call run(2, .false., res, .true., .true.);  Call compare(ref, res, 'strided groups in turns, one call per walker')
    Call run(2, .true., res, .false., .true.);  Call compare(ref, res, '2 groups in turns, one slot call')
    Call run(1, .false., res, .false., .true.); Call compare(ref, res, '4 groups in turns, one call per walker')
    Write (*,'(A,4(1X,I0),A,I0)') 'fields changed per walker:', moved, ' of ', NOP*L
  End Subroutine check_update

  Subroutine compare(ref, res, what)
    Type (result_t), intent(in) :: ref, res
    Character (len=*), intent(in) :: what
    If (any(transfer(res%G,[0]) /= transfer(ref%G,[0]))) Call fail('Green functions: '//what)
    If (any(transfer(res%phase,[0]) /= transfer(ref%phase,[0]))) Call fail('phases: '//what)
    If (any(res%f /= ref%f)) Call fail('fields: '//what)
    If (any(res%draw /= ref%draw)) Call fail('streams: '//what)
  End Subroutine compare

End Program walker_groups
