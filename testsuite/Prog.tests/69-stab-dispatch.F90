! Ticket #24 of spec ALF#2: the stabilisation dispatcher (Prog/montecarlo/stabilisation/stabilisation_mod.F90).
! Usage: 69-stab-dispatch <case>
!   nwrap   Nwrap changed between sweeps (Walker_set_nwrap, 2 -> 3 -> 5 on Ltrot = 12): the walker is bit for bit the
!           walker started with the new Nwrap, and so are the stabilisation steps after it (through the slot); an
!           unchanged Nwrap changes nothing. Prints "PASS: stab-dispatch nwrap".
!   layout  seam S4: acceleration file stab_scheme = a scheme that does not support this build's STAB storage layout:
!           the dispatcher stops with "does not support the stabilisation storage of this build".
!   abort   the precision guard watches every scheme: a variant that returns a G off by 50 stops the run
!           ("is exceeding the threshold", Unstable_threshold default 10).
!   warn    a variant that returns a G off by 1e-2 runs, Control_Print warns ("Warning: Precision Green Max").
!   clean   control for abort/warn: the same steps without the error give no warning.
!   In abort/warn/clean the wrapped G handed to the variant is the exact one: a reference walker runs the host variant
!   one step ahead.
! Model: ring of 4 sites, SU(2) Hubbard with the imaginary HS coupling of exact-fixed-config (non-trivial phase),
! Ltrot = 12, fixed fields.
! The perturbed variant is a module procedure: nvfortran 24.9 segfaults when an internal procedure is the target of the
! slot's procedure pointer (CI PGI jobs, ticket #30).
Module stab_dispatch_perturbed
  Use qmc_walker_mod, only: qmc_walker_t
  Use qmc_group_mod, only: walker_group_t
  Use stabilisation_mod, only: g_check_t, stab_op_t, STAB_GREEN
  Use householder_qr_mod, only: Householder_qr_apply_host
  Use Control, only: Control_G_deviation
  Implicit none
  Integer, parameter, private :: dp = Kind(0.d0)
  Real (Kind=dp) :: perturb = 0.d0

contains

  !> Host variant of householder_qr, then G moved by perturb in one element (a scheme that breaks the accuracy).
  Subroutine perturbed_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    Type (qmc_walker_t), pointer :: w
    Call Householder_qr_apply_host(group, ops, chk)
    If (all(ops%what /= STAB_GREEN)) return
    w => group%walkers(1)
    w%GR(2, 3, 1) = w%GR(2, 3, 1) + cmplx(perturb, 0.d0, dp)
    Call Control_G_deviation(w%GR(:, :, 1), w%Test, size(w%GR, 1), chk(1,1)%xmax, chk(1,1)%xsum, chk(1,1)%n_bad_new, &
         &                   chk(1,1)%n_bad_old)
  end Subroutine perturbed_apply

  !> A variant of its own for the case many; never run.
  Subroutine unused_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    error stop 'unused_apply called'
  end Subroutine unused_apply
end Module stab_dispatch_perturbed

Program Test_stab_dispatch
  Use Fields_mod, only: Fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Op_V
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use Predefined_Int, only: Predefined_Int_U_SUN
  Use Hop_mod, only: Hop_mod_init
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, &
       &                    Walker_init_GR, Walker_set_nwrap
  Use qmc_group_mod, only: walker_group_t, Group_make, Group_free
  Use slice_stabilise_mod, only: Stab_begin_group, Stabilise_group
  Use Langevin_HMC_mod, only: Langevin_declare_settings
  Use slot_forces_mod, only: Forces_pick
  Use UDV_State_mod, only: UDV_State
  Use stabilisation_mod, only: g_check_t, stab_op_t, Stab_scheme_add, Stab_variant_add, Stab_declare, Stab_pick, &
       &                       Stab_run, Stab_step_ops, Stab_apply
  Use householder_qr_mod, only: Householder_qr_declare_settings, Householder_qr_apply_host
  Use Control, only: control_init, Control_Print
  Use stab_dispatch_perturbed, only: perturb, perturbed_apply, unused_apply
  Use accel_config_mod, only: Accel_load, Accel_check, ACCEL_STABLE, Accel_variant_kind, VK_VENDOR
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none
  Type(Fields) :: nsigma

  Integer, parameter :: dp = Kind(0.d0), NS = 4, L = 12
  Real (Kind=dp), parameter :: dtau = 0.25d0, U = 4.d0, mu = 0.3d0, tt = 1.d0
  ! one walker per group; a released walker of a group cannot start again, so the restart with Nwrap 5 takes w(4)
  Type (qmc_walker_t), target :: w(4)
  Type (walker_group_t), target :: g(4)
  Type (qmc_walker_t), pointer :: a, b, c
  Type (g_check_t) :: chk(1,1)
  Type (stab_op_t), allocatable :: ops(:)
  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_Vin
  Character (len=32) :: mode
  Character (len=64) :: scheme_name
  Character (len=32) :: many_name
  Integer :: n, t, i, j, n_fail, group_comm
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  group_comm = MPI_COMM_WORLD
#else
  group_comm = 0
#endif
  n_fail = 0
  perturb = 0.d0
  Call get_command_argument(1, mode)
  Call control_init(group_comm)

  ! model: hopping ring, SU(2) Hubbard vertices, fields with values -2, -1, 1, 2
  Call Fields_init(1.d0)
  Allocate(Op_T(1, 1), Op_Vin(NS, 1))
  Call Op_make(Op_T(1, 1), NS)
  Op_T(1, 1)%O = (0.d0, 0.d0)
  Do i = 1, NS
     Op_T(1, 1)%P(i) = i
     Op_T(1, 1)%O(i, i) = cmplx(-mu, 0.d0, dp)
     j = Mod(i, NS) + 1
     Op_T(1, 1)%O(i, j) = cmplx(-tt, 0.d0, dp); Op_T(1, 1)%O(j, i) = cmplx(-tt, 0.d0, dp)
  Enddo
  Op_T(1, 1)%g = cmplx(-dtau, 0.d0, dp)
  Op_T(1, 1)%alpha = (0.d0, 0.d0)
  Call Op_set(Op_T(1, 1))
  Do i = 1, NS
     Call Predefined_Int_U_SUN(Op_Vin(i, 1), i, 2, dtau, U)
  Enddo
  Call Set_model_for_testing(NS, 1, 2, L, 0, .false., .false., Op_T, Op_Vin)
  Call Setup_flavor_map()
  Call Hop_mod_init
  Call nsigma%make(NS, L)
  Do n = 1, NS
     nsigma%local_type(n) = Op_V(n, 1)%type
     nsigma%local_protocol(n) = Op_V(n, 1)%flip_protocol
     Do t = 1, L
        nsigma%f(n, t) = cmplx(real(Merge(-2, 0, Mod(3*n + 5*t, 4) == 0) + Merge(-1, 0, Mod(3*n + 5*t, 4) == 1) &
             &                   + Merge(1, 0, Mod(3*n + 5*t, 4) == 2) + Merge(2, 0, Mod(3*n + 5*t, 4) == 3), dp), 0.d0, dp)
     Enddo
  Enddo

  Call Householder_qr_declare_settings()
  Call Langevin_declare_settings()    ! the host variant that builds the stack (Walker_init_GR)
  Call Forces_pick('host')
  a => w(1); b => w(2); c => w(3)
  Select Case (trim(mode))
  Case ('nwrap')
     Call Stab_pick('householder_qr', 'host')
     Call start(1, 2)
     Call Walker_set_nwrap(a, L, 3)
     Call start(2, 3)
     Call same(a, b, 'Nwrap 2 -> 3 against a start with Nwrap 3', .false.)
     Call sweep(g(1)); Call sweep(g(2))
     Call same(a, b, 'one sweep of stabilisation steps after the change', .true.)
     Call Walker_set_nwrap(b, L, 3)
     Call same(a, b, 'unchanged Nwrap changes nothing', .true.)
     Call Walker_set_nwrap(a, L, 5)
     Call Walker_dealloc(b)
     b => w(4)
     Call start(4, 5)
     Call same(a, b, 'Nwrap 3 -> 5 (last interval shorter) against a start with Nwrap 5', .false.)
     If (a%NSTM /= 3 .or. any(a%Stab_nt /= [0, 5, 10, 12])) Call fail('layout of Nwrap 5')
     Call sweep(g(1)); Call sweep(g(4))
     Call same(a, b, 'one sweep of stabilisation steps after the change', .true.)
     Call Walker_dealloc(a)
     Call Walker_dealloc(b)
  Case ('layout')
     Call Stab_scheme_add('test_other_layout', ACCEL_STABLE, 'NO_SUCH_LAYOUT')
     Call Stab_variant_add('test_other_layout', 'host', Householder_qr_apply_host, .false.)
     Call Stab_declare()
     Call Accel_load('&ACCEL'//new_line('a')//'stab_scheme = "test_other_layout"'//new_line('a')//'/', 'accel')
     Call Accel_check()
     Call Stab_pick()
     Call fail('the dispatcher accepted a scheme without the storage layout of this build')
  Case ('dup-scheme')
     Call Stab_scheme_add('householder_qr', ACCEL_STABLE, 'default')
     Call fail('a stabilisation scheme registered twice was accepted')
  Case ('dup-variant')
     Call Stab_variant_add('householder_qr', 'host', Householder_qr_apply_host, .false.)
     Call fail('a stabilisation variant registered twice was accepted')
  Case ('many')                                 ! the tables grow past their first size of 8
     Do n = 1, 12
        Write(many_name, '(A,I0)') 'test_many_', n
        Call Stab_scheme_add(trim(many_name), ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')
        Call Stab_variant_add(trim(many_name), 'host', unused_apply, .false.)
     Enddo
     Call Stab_scheme_add('test_vendor', ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')    ! only declared, never picked
     Call Stab_variant_add('test_vendor', 'kernel', Householder_qr_apply_host, .true., kind=VK_VENDOR)
     Call Stab_declare()
     If (Accel_variant_kind('stab_scheme', 'test_vendor') /= VK_VENDOR) Call fail('kind of a vendor stabilisation variant')
     Call Stab_pick('test_many_12')
     If (.not. associated(Stab_apply, unused_apply)) Call fail('Stab_apply of the picked variant')
     Call Stab_pick('householder_qr', 'host')
     If (.not. associated(Stab_apply, Householder_qr_apply_host)) Call fail('Stab_apply of the host variant')
     Call Stab_pick('test_many_12')
     If (.not. associated(Stab_apply, unused_apply)) Call fail('Stab_apply stays after another choice')
     Call Stab_pick('householder_qr', 'host')
  Case ('abort', 'warn', 'clean')
     If (trim(mode) == 'abort') perturb = 50.d0
     If (trim(mode) == 'warn') perturb = 1.d-2
     Call Stab_scheme_add('test_error', ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')
     Call Stab_variant_add('test_error', 'host', perturbed_apply, .false.)
     Call start(1, 3)
     Call start(3, 3)
     Call Stab_pick('householder_qr')
     Call Stab_begin_group(g(1), +1)
     Call Stab_begin_group(g(3), +1)
     Do n = 1, a%NSTM
        Call Stab_pick('householder_qr')
        ops = Stab_step_ops(c%Stab_nt, n, +1)
        Call Stab_run(g(3), ops, chk)         ! c%GR: the exact G of slice Stab_nt(n) (no guard)
        a%GR = c%GR
        Call Stab_pick('test_error')
        Call Stabilise_group(g(1), n, +1)
     Enddo
     scheme_name = 'None'
     Call Control_Print(a%report%stats, group_comm, scheme_name, .false., .false., .false.)
     Call Walker_dealloc(a)
     Call Walker_dealloc(c)
  Case default
     Call fail('unknown case '//trim(mode))
  End Select

  Do i = 1, size(g)
     Call Group_free(g(i))
  Enddo
  Call nsigma%clear()
  Call Clear_Ham_state()
  If (n_fail > 0) then
     Write(error_unit, *) 'stab-dispatch test (', trim(mode), '): ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*, *) 'PASS: stab-dispatch ', trim(mode)

contains

  !> A walker as a run starts it: layout, storage from the fields, G on slice 0.
  Subroutine start(k, nwrap)
    Integer, intent(in) :: k, nwrap
    Type (qmc_walker_t), pointer :: walkers(:)
    walkers => w(k:k)
    walkers(1)%sigma = nsigma
    Call walkers(1)%rng%fresh(k, 0, 0)    ! a slot call wants a stream and report owner; nothing is drawn
    walkers(1)%report%parameter_group = 0; walkers(1)%report%logical_id = 0
    Call Group_make(g(k), 1, walkers)
    Call Walker_layout(w(k), L, nwrap)
    Call Walker_alloc(w(k))
    Call Walker_init_GR(walkers(1))
  end Subroutine start

  !> The stabilisation steps of an upward and a downward sweep, through the slot (no local updates in between).
  Subroutine sweep(group)
    Type (walker_group_t), intent(inout) :: group
    Integer :: nst, nstm
    nstm = group%walkers(1)%NSTM
    Call Stab_begin_group(group, +1)
    Do nst = 1, nstm
       Call Stabilise_group(group, nst, +1)
    Enddo
    Call Stab_begin_group(group, -1)
    Do nst = nstm - 1, 1, -1
       Call Stabilise_group(group, nst, -1)
    Enddo
    Call Stabilise_group(group, 0, -1)
  end Subroutine sweep

  !> Layout, storage and current propagations of x and y bit for bit; with_g: also G and the phase.
  Subroutine same(x, y, label, with_g)
    Type (qmc_walker_t), intent(in) :: x, y
    Character (len=*), intent(in) :: label
    Logical, intent(in) :: with_g
    Logical :: ok
    Integer :: k
    ok = x%NSTM == y%NSTM
    If (ok) ok = all(x%Stab_nt == y%Stab_nt)
    If (ok) then
       Do k = 1, x%NSTM
          ok = ok .and. same_udv(x%udvst(k, 1), y%udvst(k, 1))
       Enddo
       ok = ok .and. same_udv(x%udvl(1), y%udvl(1)) .and. same_udv(x%udvr(1), y%udvr(1))
    endif
    If (with_g) ok = ok .and. all(x%GR == y%GR) .and. x%Phase == y%Phase
    If (.not. ok) Call fail(label)
    Write(*, '(A,A,A,L1)') ' ', label, ': ', ok
  end Subroutine same

  Logical Function same_udv(p, q)
    Type (UDV_State), intent(in) :: p, q
    same_udv = all(p%U == q%U) .and. all(p%V == q%V) .and. p%side == q%side
#if defined(STABLOG)
    same_udv = same_udv .and. all(p%L == q%L)
#else
    same_udv = same_udv .and. all(p%D == q%D)
#endif
  end Function same_udv

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit, *) 'FAILED: ', msg
    n_fail = n_fail + 1
  end Subroutine fail

end Program Test_stab_dispatch
