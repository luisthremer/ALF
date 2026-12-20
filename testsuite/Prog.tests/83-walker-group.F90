! One slot call per walker group (luisthremer/ALF#327): the host variant standard of the slot local_update and the
! vertex loop of a group (Wrapgr_group) against the single-walker code, walker by walker and bit for bit.
! The reference is the code a group of one runs: the slot called with nw = 1, WRAPGRUP and WRAPGRDO, each walker with
! its own Green function, phase, fields (nsigma%f) and random number state. The group gets the same walkers in one
! call with nw > 1, with an explicit view of each walker's fields and stream.
! Usage: 83-walker-group <case>, one ctest per case:
!   standard, delayed, submatrix: interleave proposals and compare with separate standard updates.
!   rollback, committed, unflushed: restore each owner, reject stale restore and omitted flush.
!   ops     Local_wrap, Local_ratio, Local_accept with nw = 2: a diagonal on-site vertex and a bond vertex (rank 2), the
!           accept masks TF, FT, TT, FF. Compared: ratio, G, the fields of both walkers.
!           Control: walker 1 accepted with the Delta of walker 2's ratio (what one shared proposal cache would do)
!           must give another G than the reference.
!   slice   Wrapgr_group over a sweep up and down (L slices each) with 3 walkers against WRAPGRUP / WRAPGRDO per
!           walker. Compared: G, phase, fields and the random number state of every walker after the sweeps.
!           Controls: the walkers must not all take the same decisions, and walker 1 of the group must differ from the
!           reference of walker 2 (the comparison sees which walker is which).
!   stop    a slot call with nw = 2 and a single view must stop in upgrade_mod (ctest: PASS_REGULAR_EXPRESSION).
! Model as 71-wrap-dense (4-site ring, N_FL = 2, complex hopping, four bond vertices and two on-site vertices, fields
! of type 2); the Green functions are well-conditioned test matrices, not Green functions of the fields: the test
! compares two orders of the same arithmetic, not physics.
Program Test_walker_group
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
  Use Hamiltonian_main, only: Set_Group_Comm
#endif
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, ham, ham_base
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO, Wrapgr_group
  Use Lowrank_update_mod, only: Lowrank_declare_settings, Lowrank_init, Lowrank_finalize, Lowrank_current_G, Lowrank_assert_flushed
  Use accelerate_mod, only: Local_flush, LOCAL_SLICE_END, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT, LOCAL_FLUSH_NOW, Local_update_pick, Propagate_slice_pick, Local_wrap, Local_ratio, Local_accept, &
       &                    Local_update_takes_group, Propagate_slice_takes_group
  Use Random_Wrap, only: Ranset, legacy_rng_t
  Use walker_report_mod, only: walker_report_t
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type(Fields), target :: trial
  Type(local_update_t), target :: work_local

  Integer, parameter :: dp = Kind(0.d0), NS = 4, NOP = 6, L = 4, NFL = 2, NB = 4, NW = 3
  Type(local_update_t), allocatable, target :: work_group(:)
  Real (Kind=dp), parameter :: dtau = 0.2d0, mu = 0.3d0
  Integer, parameter :: bond(2, NB) = Reshape([1, 2, 2, 3, 3, 4, 4, 1], [2, NB])
  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_Vin
  Type(Fields), allocatable, target :: wk(:)
  Type(legacy_rng_t), allocatable, target :: streams(:)
  Type(walker_report_t), target :: reports(NW)
  Complex (Kind=dp) :: Tb(NS, NS, NB, NFL), Ov(NS, NS, NOP)
  Complex (Kind=dp) :: G0(NS, NS, NFL, NW), Gg(NS, NS, NFL, NW), Gref(NS, NS, NFL, NW), ph0(NW), phg(NW), phref(NW)
  Complex (Kind=dp) :: f0(NOP, L, NW), fref(NOP, L, NW)
  Complex (Kind=dp), allocatable :: Gs(:, :, :)
  Integer, allocatable :: rng0(:,:), rngref(:,:)
  Real (Kind=dp) :: gv(NOP, NFL), thop(NB)
  Integer :: i, j, k, n, nf, t, w, nfail, ksize
  Character (len=16) :: arg
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#endif

  nfail = 0
  Call get_command_argument(1, arg)
  If (all(trim(arg) /= [Character(len=10) :: 'ops', 'slice', 'stop', 'standard', 'delayed', 'submatrix', 'rollback', 'unflushed', 'committed'])) then
     Write(error_unit, *) 'usage: 83-walker-group ops|slice|stop|standard|delayed|submatrix|rollback'
     error stop 2
  endif

  ! ---- the model (as 71-wrap-dense, dense hopping)
  thop = [1.d0, 0.8d0, 1.2d0, 0.9d0]
  Tb = (0.d0, 0.d0)
  Do nf = 1, NFL
     Do k = 1, NB
        i = bond(1, k); j = bond(2, k)
        Tb(i, j, k, nf) = -thop(k) * Merge(exp(cmplx(0.d0, 0.3d0 * (3 - 2*nf), dp)), (1.d0, 0.d0), k == 1)
        Tb(j, i, k, nf) = conjg(Tb(i, j, k, nf))
        Tb(i, i, k, nf) = cmplx(-mu / 2.d0, 0.d0, dp)
        Tb(j, j, k, nf) = cmplx(-mu / 2.d0, 0.d0, dp)
     Enddo
  Enddo
  Ov = (0.d0, 0.d0)
  Do n = 1, NB
     i = bond(1, n); j = bond(2, n)
     Ov(i, i, n) = (0.3d0, 0.d0); Ov(j, j, n) = (-0.2d0, 0.d0)
     Ov(i, j, n) = (1.d0, -0.4d0); Ov(j, i, n) = (1.d0, 0.4d0)
  Enddo
  Ov(1, 1, 5) = (1.d0, 0.d0)
  Ov(3, 3, 6) = (1.d0, 0.d0)
  gv(:, 1) = [0.20d0, 0.12d0, 0.18d0, 0.15d0, 0.25d0, 0.22d0]
  gv(:, 2) = [-0.12d0, 0.15d0, -0.10d0, 0.18d0, 0.15d0, -0.20d0]
  Call Fields_init(1.d0)
  Call Lowrank_declare_settings()
  Call Local_update_pick('standard')
  Call Hop_declare_settings()
  Call Propagate_slice_pick('host')
  If (.not. Local_update_takes_group() .or. .not. Propagate_slice_takes_group()) &
       & Call fail('the variants standard and host are not declared as taking a walker group')
  Allocate(Op_T(1, NFL))
  Do nf = 1, NFL
     Call Op_make(Op_T(1, nf), NS)
     Op_T(1, nf)%P = [(i, i = 1, NS)]
     Op_T(1, nf)%O = sum(Tb(:, :, :, nf), dim=3)
     Op_T(1, nf)%g = cmplx(-dtau, 0.d0, dp)
     Call Op_set(Op_T(1, nf))
  Enddo
  Allocate(Op_Vin(NOP, NFL))
  Do nf = 1, NFL
     Do n = 1, NOP
        If (n <= NB) then
           Call Op_make(Op_Vin(n, nf), 2)
           Op_Vin(n, nf)%P = bond(:, n)
           Op_Vin(n, nf)%O = Ov(bond(:, n), bond(:, n), n)
        else
           Call Op_make(Op_Vin(n, nf), 1)
           Op_Vin(n, nf)%P = Merge(1, 3, n == 5)
           Op_Vin(n, nf)%O = (1.d0, 0.d0)
        endif
        Op_Vin(n, nf)%g = cmplx(gv(n, nf), 0.d0, dp)
        Op_Vin(n, nf)%type = 2
        Call Op_set(Op_Vin(n, nf))
     Enddo
  Enddo
  Call Set_model_for_testing(NS, NFL, 2, L, 0, .false., .false., Op_T, Op_Vin)
  Call Setup_flavor_map()
  Call Hop_mod_init
  Allocate(ham_base :: ham)         ! S0 = 1 for type-2 fields
  ! Allocate all view targets together (checked builds, KNOWN_ISSUES T343-4).
  allocate(wk(NW), streams(NW), work_group(NW))
  Call trial%make(NOP, L)
  Do n = 1, NOP
     trial%local_type(n) = 2
     trial%local_protocol(n) = 1
  Enddo

  ! ---- the walkers: Green function, phase, fields and random number state of each
  Call random_seed(size=ksize)
  Allocate(rng0(ksize, NW), rngref(ksize, NW), Gs(NS, NS, NFL))
  Do w = 1, NW
     Do nf = 1, NFL
        Do j = 1, NS
           Do i = 1, NS
              G0(i, j, nf, w) = cmplx(0.11d0 * cos(real(3*i + 5*j + 7*nf + 11*w, dp)), &
                   &                  0.07d0 * sin(real(2*i - 3*j + nf + 5*w, dp)), dp)
           Enddo
           G0(j, j, nf, w) = G0(j, j, nf, w) + cmplx(0.5d0, 0.d0, dp)
        Enddo
     Enddo
     ph0(w) = exp(cmplx(0.d0, 0.4d0 * w, dp))
     Do n = 1, NOP
        Do t = 1, L
           Select Case (Mod(3*n + 5*t + w, 4))
           Case (0); f0(n, t, w) = (-2.d0, 0.d0)
           Case (1); f0(n, t, w) = (-1.d0, 0.d0)
           Case (2); f0(n, t, w) = (1.d0, 0.d0)
           Case default; f0(n, t, w) = (2.d0, 0.d0)
           End Select
        Enddo
     Enddo
     Call Ranset([4711 + 13*w])
     Call random_seed(get=rng0(:, w))
  Enddo

  Select case (trim(arg))
  case ('standard','delayed','submatrix')
     Call interleave(trim(arg))
     If (arg /= 'standard') Call scheduled_sweep(trim(arg))
  case ('unflushed')
     Call interleave('delayed')
     Call fail('NOT STOPPED: unflushed')
  case ('rollback','committed')
     Call prepare(2, f0)
     Gg = G0
     Do w = 1, 2
        Call Local_flush([field_view_t(wk(w),updates=work_group(w))], Gg(:,:,:,w), NS, NFL, 1, LOCAL_G_SAVE)
        Gg(:,:,:,w) = -Gg(:,:,:,w)
     Enddo
     If (arg == 'committed') then
        Call Local_flush([field_view_t(wk(1),updates=work_group(1))], Gg(:,:,:,1), NS, NFL, 1, LOCAL_G_COMMIT)
        Call Local_flush([field_view_t(wk(1),updates=work_group(1))], Gg(:,:,:,1), NS, NFL, 1, LOCAL_G_RESTORE)
        Call fail('NOT STOPPED: committed')
     Endif
     Do w = 1, 2
        Call Local_flush([field_view_t(wk(w),updates=work_group(w))], Gg(:,:,:,w), NS, NFL, 1, LOCAL_G_RESTORE)
        If (any(Gg(:,:,:,w) /= G0(:,:,:,w))) Call fail('crossed rollback')
     Enddo
  case ('ops');   Call case_ops()
  case ('slice'); Call case_slice()
  case ('stop')
     ! Only one view for two walkers. The variant must stop before making any change.
     Gg = G0
     Call Local_ratio([field_view_t(trial,updates=work_local)], Gg, NS, NFL, 2, 5, 1, [(2.d0, 0.d0), (2.d0, 0.d0)], [(1.d0, 0.d0), (1.d0, 0.d0)], phg(1:2), .false.)
     Write(*,'(A)') 'NOT STOPPED: stop'
     error stop 1
  end select

#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  If (nfail == 0) then
     Write(*,'(A)') 'walker-group test passed: '//trim(arg)
  else
     Write(*,'(A,I0,A)') 'walker-group test FAILED (', nfail, ' checks)'
     error stop 1
  endif

contains

  Subroutine fail(what)
    Character (len=*), intent(in) :: what
    nfail = nfail + 1
    Write(*,'(A)') 'FAIL: '//what
  End Subroutine fail

  ! Keep a distinct group for the candidate and a single walker for the reference.
  Subroutine prepare(nw_, fin)
    Integer, intent(in) :: nw_
    Complex (Kind=dp), intent(in) :: fin(NOP, L, NW)
    Integer :: v
    Do v = 1, nw_
       wk(v) = trial
       wk(v)%f = fin(:, :, v)
       Call streams(v)%restore(rng0(:,v),0,v)
    Enddo
  End Subroutine prepare

  Subroutine collect(nw_, fout, rout)
    Integer, intent(in) :: nw_
    Complex (Kind=dp), intent(out) :: fout(NOP, L, NW)
    Integer, intent(out) :: rout(ksize, NW)
    Integer :: v
    fout = (0.d0, 0.d0); rout = 0
    Do v = 1, nw_
       fout(:, :, v) = wk(v)%f
       Call streams(v)%export(rout(:,v))
    Enddo
  End Subroutine collect

  ! Compare two outstanding proposals with separate standard updates. Walkers
  ! hold simultaneous corrections. Flush owner two early, then fill owner one.
  Subroutine interleave(scheme)
    Character(*), intent(in) :: scheme
    Complex(Kind=dp) :: hs(2), r(2), expected(2), prev(1)
    Integer :: v, nv, step, fl, direction
    Complex(Kind=dp) :: current(NS,NS)
    Type(field_view_t) :: view(2)
    Logical :: take(2)

    prev = (1.d0,0.d0)
    Call prepare(2, f0)
    Gg = G0
    Gref = G0
    fref = f0
    Call Lowrank_init(scheme, 2, file_info='info-'//trim(arg))
    view = [(field_view_t(wk(v),logical_id=v,updates=work_group(v)),v=1,2)]
    Do step = 1, 3
       nv = merge(6,5,step == 2)
       take = step /= 3
       hs = -fref(nv,1,1:2)
       Call Local_update_pick('standard')
       Do v = 1, 2
          trial%f = fref(:,:,v)
          Call Local_ratio([field_view_t(trial,updates=work_local)], Gref(:,:,:,v), NS,NFL,1,nv,1,hs(v:v),prev,expected(v:v),.false.)
          Call Local_accept([field_view_t(trial,updates=work_local)], Gref(:,:,:,v), NS,NFL,1,nv,1,hs(v:v),take(v:v),.false.)
          fref(:,:,v) = trial%f
       Enddo
       Call Local_update_pick(scheme)
       Do v = 1, 2
          Call Local_ratio([field_view_t(wk(v),updates=work_group(v))], Gg(:,:,:,v), NS,NFL,1,nv,1,hs(v:v),prev,r(v:v),.false.)
       Enddo
       If (maxval(abs(r-expected)) > 1.d-13) Call fail('crossed ratio')
       Do v = 2, 1, -1
          Call Local_accept(view(v:v), Gg(:,:,:,v), NS,NFL,1,nv,1,hs(v:v),take(v:v),.false.)
          If (any(wk(v)%f /= fref(:,:,v))) Call fail('crossed fields')
          If (scheme /= 'standard') then
             If (work_group(v)%pending%n_pend /= merge(1,0,step == 1 .or. v == 2)) Call fail('wrong pending count')
             If (work_group(v)%pending%prop_valid) Call fail('decision left a live proposal')
             Do fl = 1, NFL
                Call Lowrank_current_G(work_group(v)%pending,Gg(:,:,:,v),fl,current)
                If (maxval(abs(current-Gref(:,:,fl,v))) > 1.d-13) Call fail('wrong corrected G')
             Enddo
          Endif
       Enddo
       If (step /= 1 .or. scheme == 'standard') cycle
       If (arg == 'unflushed') Call Lowrank_assert_flushed('planted omission',work_group(1)%pending)
       If (all(Gg(:,:,:,2) == Gref(:,:,:,2))) Call fail('missing flush invisible')
       Do direction = 1,-1,-2
          Call Local_wrap(view(1:1),Gg(:,:,:,1),NS,NFL,1,nv,1,hs(1:1),1,direction,.false.)
       Enddo
       Call Local_flush(view(2:2),Gg(:,:,:,2),NS,NFL,1,LOCAL_FLUSH_NOW)
       If (work_group(1)%pending%n_pend /= 1 .or. work_group(2)%pending%n_pend /= 0) Call fail('crossed early flush')
       If (maxval(abs(Gg(:,:,:,2)-Gref(:,:,:,2))) > 1.d-13) Call fail('early flush lost update')
    Enddo
    Do v = 2, 1, -1
       Call Local_flush([field_view_t(wk(v),updates=work_group(v))], Gg(:,:,:,v), NS,NFL,1,LOCAL_SLICE_END)
       If (maxval(abs(Gg(:,:,:,v)-Gref(:,:,:,v))) > 1.d-13) Call fail('crossed proposal or flush')
    Enddo
    Call Lowrank_finalize()
  End Subroutine interleave

  Subroutine case_ops()
    Integer, parameter :: verts(2) = [5, 1]
    Logical, parameter :: masks(2, 4) = Reshape([.true., .false., .false., .true., .true., .true., .false., .false.], [2, 4])
    Complex (Kind=dp) :: hs(2), prev(2), rg(2), rref(2), r1(1), fg(NOP, L, NW), Gx(NS, NS, NFL)
    Integer :: rdummy(ksize, NW), iv, im, v, nv
    Logical :: acc(2)

    prev = [(1.d0, 0.d0), (0.7d0, 0.2d0)]
    Do iv = 1, 2
       nv = verts(iv)
       ! proposals: another value of the type-2 field for each walker, different for the two walkers
       Do v = 1, 2
          hs(v) = cmplx(Merge(2.d0, -1.d0, v == 1), 0.d0, dp)
          If (hs(v) == f0(nv, 1, v)) hs(v) = -hs(v)
       Enddo
       Do im = 1, 4
          acc = masks(:, im)
          ! reference: the slot with a group of one, walker by walker
          Do v = 1, 2
             trial%f = f0(:, :, v)
             Gs = G0(:, :, :, v)
             Call Local_wrap([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, [f0(nv, 1, v)], 1, +1, .false.)
             Call Local_ratio([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, hs(v:v), prev(v:v), r1, .false.)
             rref(v) = r1(1)
             Call Local_accept([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, hs(v:v), acc(v:v), .false.)
             Gref(:, :, :, v) = Gs
             fref(:, :, v) = trial%f
          Enddo
          ! the group
          Gg = G0
          Call prepare(2, f0)
          Call Local_wrap([field_view_t(wk(1),updates=work_group(1)), field_view_t(wk(2),updates=work_group(2))], Gg, NS, NFL, 2, nv, 1, f0(nv, 1, 1:2), 1, +1, .false.)
          Call Local_ratio([field_view_t(wk(1),updates=work_group(1)), field_view_t(wk(2),updates=work_group(2))], Gg, NS, NFL, 2, nv, 1, hs, prev, rg, .false.)
          Call Local_accept([field_view_t(wk(1),updates=work_group(1)), field_view_t(wk(2),updates=work_group(2))], Gg, NS, NFL, 2, nv, 1, hs, acc, .false.)
          Call collect(2, fg, rdummy)
          If (any(rg /= rref)) Call fail('ops: ratio of the group')
          If (any(Gg(:, :, :, 1:2) /= Gref(:, :, :, 1:2))) Call fail('ops: G of the group')
          If (any(fg(:, :, 1:2) /= fref(:, :, 1:2))) Call fail('ops: fields of the group')
          Do v = 1, 2
             If (acc(v) .and. fref(nv, 1, v) /= hs(v)) Call fail('ops: an accepted field was not written')
             If (.not. acc(v) .and. any(Gref(:, :, :, v) /= wrapped(v, nv))) Call fail('ops: a rejected walker changed')
          Enddo
       Enddo
       ! control: walker 1 accepted with the Delta of walker 2's ratio must differ from the reference of mask TF
       trial%f = f0(:, :, 1)
       Gs = G0(:, :, :, 1)
       Call Local_wrap([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, [f0(nv, 1, 1)], 1, +1, .false.)
       Call Local_ratio([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, hs(1:1), prev(1:1), r1, .false.)
       Gref(:, :, :, 1) = Gs
       Call Local_accept([field_view_t(trial,updates=work_local)], Gref(:, :, :, 1), NS, NFL, 1, nv, 1, hs(1:1), [.true.], .false.)   ! the right update of walker 1
       trial%f = f0(:, :, 2)
       Gx = G0(:, :, :, 2)
       Call Local_wrap([field_view_t(trial,updates=work_local)], Gx, NS, NFL, 1, nv, 1, [f0(nv, 1, 2)], 1, +1, .false.)
       Call Local_ratio([field_view_t(trial,updates=work_local)], Gx, NS, NFL, 1, nv, 1, hs(2:2), prev(2:2), r1, .false.)              ! the cache is walker 2's now
       trial%f = f0(:, :, 1)
       ! Plant the wrong Delta with otherwise matching proposal metadata.
       work_local%proposed = hs(1)
       Call Local_accept([field_view_t(trial,updates=work_local)], Gs, NS, NFL, 1, nv, 1, hs(1:1), [.true.], .false.)
       If (all(Gs == Gref(:, :, :, 1))) Call fail('ops control: a shared Delta is not told apart')
    Enddo
    Write(*,'(A)') 'ops: 2 vertices x 4 accept masks, ratio, G and fields of 2 walkers bit for bit; control detected'
  End Subroutine case_ops

  ! G of walker v after the first wrap of vertex nv only (what a rejected walker must keep)
  Function wrapped(v, nv) result(A)
    Integer, intent(in) :: v, nv
    Complex (Kind=dp) :: A(NS, NS, NFL)
    A = G0(:, :, :, v)
    Call Local_wrap([field_view_t(trial,updates=work_local)], A, NS, NFL, 1, nv, 1, [f0(nv, 1, v)], 1, +1, .false.)
  End Function wrapped

  ! Compare each low-rank walker run alone with alternating owner order
  ! at every slice. Keep the stream position across the sweep reversal.
  Subroutine scheduled_sweep(scheme)
    Character(*), intent(in) :: scheme
    Integer :: pass, outer, inner, v, step, slice, order(2), rg(ksize,NW)
    Type(field_view_t) :: lane(1)

    Call Local_update_pick(scheme)
    Call Lowrank_init(scheme, 3, file_info='info-'//scheme)
    Do pass = 1, 2
       Call prepare(2, f0)
       Gg = G0
       phg = ph0
       Do outer = 1, merge(2,2*L,pass == 1)
          Do inner = 1, merge(2*L,2,pass == 1)
             step = merge(inner,outer,pass == 1)
             order = [1,2]
             If (mod(step,2) == 1) order = [2,1]
             v = outer
             If (pass == 2) v = order(inner)
             lane(1) = field_view_t(wk(v),streams(v),logical_id=v,updates=work_group(v),report=reports(v))
             Gs = Gg(:,:,:,v)
             If (step <= L) then
                Call WRAPGRUP(lane, Gs, step-1, phg(v), .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
             Else
                slice = 2*L-step+1
                Call WRAPGRDO(lane, Gs, slice, phg(v), .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
             Endif
             Gg(:,:,:,v) = Gs
             If (work_group(v)%pending%n_pend /= 0) Call fail('pending after slice')
          Enddo
       Enddo
       If (pass == 1) then
          Gref = Gg
          phref = phg
          Call collect(2,fref,rngref)
       Else
          Do v = 1,2
             If (any(Gg(:,:,:,v) /= Gref(:,:,:,v)) .or. phg(v) /= phref(v)) Call fail('scheduled G or phase')
             Call streams(v)%export(rg(:,v))
             If (any(wk(v)%f /= fref(:,:,v)) .or. any(rg(:,v) /= rngref(:,v))) Call fail('scheduled fields or RNG')
          Enddo
       Endif
    Enddo
    Call Lowrank_finalize()
  End Subroutine scheduled_sweep

  Subroutine case_slice()
    Complex (Kind=dp) :: fg(NOP, L, NW), Phase
    Integer :: rg(ksize, NW), v, nflip(NW)
    ! reference: every walker alone through WRAPGRUP (slices 1..L) and WRAPGRDO (L..1)
    Do v = 1, NW
       trial%f = f0(:, :, v)
       Call streams(v)%restore(rng0(:,v),0,v)
       Gs = G0(:, :, :, v)
       Phase = ph0(v)
       Do t = 1, L
          Call WRAPGRUP([field_view_t(trial,streams(v),v,updates=work_local,report=reports(v))], Gs, t - 1, Phase, .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
       Enddo
       Do t = L, 1, -1
          Call WRAPGRDO([field_view_t(trial,streams(v),v,updates=work_local,report=reports(v))], Gs, t, Phase, .false., 1, NOP, 0, .false., 0.d0, 0.d0, 0, 0.d0, 0.d0)
       Enddo
       Gref(:, :, :, v) = Gs
       phref(v) = Phase
       fref(:, :, v) = trial%f
       Call streams(v)%export(rngref(:,v))
       nflip(v) = count(fref(:, :, v) /= f0(:, :, v))
    Enddo
    ! A group of one uses its own fields and the current intrinsic stream.
    trial%f = f0(:, :, 1)
    Call streams(1)%restore(rng0(:,1),0,1)
    Gg = G0
    phg = ph0
    Do t = 1, L
       Call Wrapgr_group([field_view_t(trial,streams(1),1,updates=work_local,report=reports(1))], Gg(:, :, :, 1:1), 1, t - 1, phg(1:1), +1)
    Enddo
    Do t = L, 1, -1
       Call Wrapgr_group([field_view_t(trial,streams(1),1,updates=work_local,report=reports(1))], Gg(:, :, :, 1:1), 1, t, phg(1:1), -1)
    Enddo
    Call streams(1)%export(rg(:,1))
    If (any(Gg(:, :, :, 1) /= Gref(:, :, :, 1)) .or. phg(1) /= phref(1) .or. &
         & any(trial%f /= fref(:, :, 1)) .or. any(rg(:, 1) /= rngref(:, 1))) Call fail('slice: group of one')
    ! the group: one call per slice
    Gg = G0
    phg = ph0
    Call prepare(NW, f0)
    Do t = 1, L
       Call Wrapgr_group([(field_view_t(wk(v), streams(v),v,updates=work_group(v),report=reports(v)),v=1,NW)], Gg, NW, t - 1, phg, +1)
    Enddo
    Do t = L, 1, -1
       Call Wrapgr_group([(field_view_t(wk(v), streams(v),v,updates=work_group(v),report=reports(v)),v=1,NW)], Gg, NW, t, phg, -1)
    Enddo
    Call collect(NW, fg, rg)
    Do v = 1, NW
       If (any(Gg(:, :, :, v) /= Gref(:, :, :, v))) Call fail('slice: G of a walker')
       If (phg(v) /= phref(v)) Call fail('slice: phase of a walker')
       If (any(fg(:, :, v) /= fref(:, :, v))) Call fail('slice: fields of a walker')
       If (any(rg(:, v) /= rngref(:, v))) Call fail('slice: random number state of a walker')
       If (all(rngref(:, v) == rng0(:, v))) Call fail('slice: the reference drew no random number')
    Enddo
    ! controls
    If (all(Gg(:, :, :, 1) == Gref(:, :, :, 2))) Call fail('slice control: walker 1 equals the reference of walker 2')
    If (all(fref(:, :, 1) - f0(:, :, 1) == fref(:, :, 2) - f0(:, :, 2)) .and. &
         & all(fref(:, :, 2) - f0(:, :, 2) == fref(:, :, 3) - f0(:, :, 3))) &
         & Call fail('slice control: all walkers took the same decisions')
    If (any(nflip == 0)) Call fail('slice control: a walker accepted nothing')
    Write(*,'(A,3(1X,I0),A)') 'slice: sweep up and down, 3 walkers; fields changed per walker:', nflip, ' of 24'
  End Subroutine case_slice

End Program Test_walker_group
