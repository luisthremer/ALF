!> @brief One time-displaced walk for both algorithms and every group (luisthremer/ALF#506).
!> @details Usage: tau_walk finite|projector [late|repaired|swapped], one ctest per case.
!> Four walkers with different fields, phases and time steps go through the walk (Tau_run) as four groups of one, two
!> groups of two and one group of four. Expected: what the two separate routines did before they became one walk, for each
!> walker alone. These routines are kept here (old_tau_m, old_tau_p, commit d0b5d9f5). Compared exactly: every
!> measurement in its order (kind, displacement, slice, weight, phase, the four Green functions), the forces, the
!> precision report and the sample counters.
!> Settings: no forces, Langevin, HMC; Nwrap above and below Thtrot+1; start on slice 0 and on the last stabilisation
!> slice up to Thtrot+1. Thtrot = 2 and Ltrot = 8, so the reference slice is 3 and the slices 3..7 are measured:
!>   Nwrap 2      recomputation on 4 and 6
!>   Nwrap 3      a stabilisation slice on the reference slice: with start 1 the equal-time measurement there is missing
!>                (known defect luisthremer/ALF#491, kept)
!>   Nwrap 5      no stabilisation slice before the reference slice
!>   Nwrap 7, 8   none among the measured ones: the precision check on slice 7 or 8
!> Controls change the expected side; the program then succeeds only if the comparison fails:
!>   late      the functions recomputed at a stabilisation slice are used one slice late
!>   repaired  the missing measurement of #491 is made
!>   swapped   the functions of walker 3 are expected for walker 2
!> Model: 4-site ring, two flavours, complex hopping, six vertices with continuous fields.
Module tau_walk_fixture
  Use Hamiltonian_main, only: ham_base, Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Thtrot, Op_V
  Implicit none
  Integer, parameter :: dp = Kind(0.d0), NS = 4, NFL = 2, NW = 4, MAXEV = 40, EQUAL = 1, DISPLACED = 2

  Type :: event_t
     Integer :: kind = 0, nt = 0
     Real (dp) :: weight = 0.d0
     Complex (dp) :: phase = 0.d0, G(NS,NS,NFL,4) = 0.d0
  End Type event_t

  Type, extends(ham_base) :: fixture_ham
   contains
     procedure, nopass :: Obser => log_equal
     procedure, nopass :: ObserT => log_displaced
  End Type fixture_ham

  Type (event_t) :: ev(MAXEV,NW)
  Integer :: nev(NW) = 0
  Logical :: late = .false., repaired = .false.

contains

  ! The fields say which walker is measured (prepare puts its number into restart_cache).
  Subroutine log_event(w, kind, nt, weight, phase, G1, G2, G3, G4)
    Integer, intent(in) :: w, kind, nt
    Real (dp), intent(in) :: weight
    Complex (dp), intent(in) :: phase, G1(:,:,:), G2(:,:,:), G3(:,:,:), G4(:,:,:)
    nev(w) = nev(w)+1
    If (nev(w) > MAXEV) error stop 'too many measurements'
    Associate (e => ev(nev(w),w))
      e%kind = kind
      e%nt = nt
      e%weight = weight
      e%phase = phase
      e%G(:,:,:,1) = G1
      e%G(:,:,:,2) = G2
      e%G(:,:,:,3) = G3
      e%G(:,:,:,4) = G4
    End Associate
  End Subroutine log_event

  Subroutine log_equal(nsigma, dest_scal, dest_local, dest_eq, GR, Phase, Ntau, Mc_step_weight)
    Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local
    Use Fields_mod, only: Fields
    Type (Fields), intent(in) :: nsigma
    Type (Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
    Type (Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
    Type (Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
    Complex (dp), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    Integer, intent(in) :: Ntau
    Real (dp), intent(in) :: Mc_step_weight
    Call log_event(nint(nsigma%restart_cache(1)), EQUAL, Ntau, Mc_step_weight, Phase, GR, GR, GR, GR)
  End Subroutine log_equal

  Subroutine log_displaced(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
    Use Observables, only: Obser_Latt
    Use Fields_mod, only: Fields
    Type (Fields), intent(in) :: nsigma
    Type (Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    Integer, intent(in) :: NT
    Complex (dp), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), PHASE
    Real (dp), intent(in) :: Mc_step_weight
    Call log_event(nint(nsigma%restart_cache(1)), DISPLACED, NT, Mc_step_weight, PHASE, GT0, G0T, G00, GTT)
  End Subroutine log_displaced

  ! ---- the propagation steps of the old routines
  Subroutine propr(nsigma, A, nt)
    Use Fields_mod, only: Fields
    Use Hop_mod, only: Hop_mod_mmthR
    Use Operator_mod, only: Op_mmultR
    Type (Fields), intent(in) :: nsigma
    Complex (dp), intent(inout) :: A(NS,NS,NFL)
    Integer, intent(in) :: nt
    Integer :: nf, n
    Do nf = 1, NFL
       Call Hop_mod_mmthR(A(:,:,nf), nf, nt)
       Do n = 1, size(Op_V,1)
          Call Op_mmultR(A(:,:,nf), Op_V(n,nf), nsigma%f(n,nt), 'n', nt)
       Enddo
    Enddo
  End Subroutine propr

  Subroutine proprm1(nsigma, A, nt)
    Use Fields_mod, only: Fields
    Use Hop_mod, only: Hop_mod_mmthl_m1
    Use Operator_mod, only: Op_mmultL
    Type (Fields), intent(in) :: nsigma
    Complex (dp), intent(inout) :: A(NS,NS,NFL)
    Integer, intent(in) :: nt
    Integer :: nf, n
    Do nf = 1, NFL
       Call Hop_mod_mmthl_m1(A(:,:,nf), nf, nt)
       Do n = 1, size(Op_V,1)
          Call Op_mmultL(A(:,:,nf), Op_V(n,nf), nsigma%f(n,nt), 'n', nt, -1)
       Enddo
    Enddo
  End Subroutine proprm1

  ! Control late: the functions before the recomputation (old) advance one more slice and are measured there.
  Subroutine advance_all(nsigma, G, nt)
    Use Fields_mod, only: Fields
    Type (Fields), intent(in) :: nsigma
    Complex (dp), intent(inout) :: G(NS,NS,NFL,4)
    Integer, intent(in) :: nt
    Call propr  (nsigma, G(:,:,:,1), nt)
    Call proprm1(nsigma, G(:,:,:,2), nt)
    Call proprm1(nsigma, G(:,:,:,4), nt)
    Call propr  (nsigma, G(:,:,:,4), nt)
  End Subroutine advance_all

  ! ---- finite temperature before the one walk (TAU_M and Tau_m_samples)
  Subroutine old_tau_m(w, lo, hi)
    Use qmc_walker_mod, only: qmc_walker_t, Walker_view
    Use field_state_mod, only: field_view_t
    Use accelerate_mod, only: Measure_tau
    Use Control, only: Control_Precision_tau_vals
    Use time_displaced_mod, only: tau_check_t, tau_spec_t, TAU_SOLVE, Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end
    Use Tau_m_mod, only: tau_pass_t, Tau_bind
    Use Langevin_HMC_mod, only: langevin_ref_t, Wrapgrup_Forces
    Type (qmc_walker_t), pointer, intent(in) :: w
    Integer, intent(in) :: lo, hi
    Complex (dp), pointer, contiguous :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    Type (tau_pass_t) :: pass
    Type (tau_spec_t) :: spec
    Complex (dp) :: old(NS,NS,NFL,4), new(NS,NS,NFL,4)
    Type (field_view_t) :: lanes(1)
    Type (tau_check_t) :: chk(4,NFL,1)
    Real (dp) :: weight
    Logical :: forces, pending
    Integer :: t, nst, nf, k

    lanes(1) = Walker_view(w)
    weight = 1.d0
    If (trim(w%Langevin_HMC%get_Update_scheme()) == 'Langevin') weight = w%Langevin_HMC%get_Delta_t_running()
    forces = trim(w%Langevin_HMC%get_Update_scheme()) == 'Langevin' .or. trim(w%Langevin_HMC%get_Update_scheme()) == 'HMC'
    pending = .false.
    spec%refresh = TAU_SOLVE
    Call Tau_bind(pass, w)
    Call Tau_step_begin(pass, spec)
    GT0 => pass%GT0(:,:,:,1); G0T => pass%G0T(:,:,:,1); G00 => pass%G00(:,:,:,1); GTT => pass%GTT(:,:,:,1)
    nst = 1
    Do t = 0, Ltrot
       If (t > 0) then
          Call Tau_step_slice(pass, t, .true., .not. forces)
          If (forces) Call Wrapgrup_Forces([langevin_ref_t(w%Langevin_HMC)], lanes, GTT, t)
       Endif
       If (pending) then
          Call advance_all(w%sigma, old, t)
          new(:,:,:,1) = GT0; new(:,:,:,2) = G0T; new(:,:,:,3) = G00; new(:,:,:,4) = GTT
          GT0 = old(:,:,:,1); G0T = old(:,:,:,2); G00 = old(:,:,:,3); GTT = old(:,:,:,4)
       Endif
       Call Measure_tau(w%measure, lanes, GT0, G0T, G00, GTT, Ndim, N_FL, 1, [w%Phase], t, t, 0, [weight], &
            &           forces .and. t > 0 .and. t >= lo .and. t <= hi)
       If (pending) then
          GT0 = new(:,:,:,1); G0T = new(:,:,:,2); G00 = new(:,:,:,3); GTT = new(:,:,:,4)
          pending = .false.
       Endif
       If (t == 0) Cycle
       If (w%Stab_nt(nst) /= t) Cycle
       old(:,:,:,1) = GT0; old(:,:,:,2) = G0T; old(:,:,:,3) = G00; old(:,:,:,4) = GTT
       pending = late
       Call Tau_step_stab(pass, spec, w%Stab_nt, nst, chk)
       Do nf = 1, NFL
          Do k = 1, 4
             Call Control_Precision_tau_vals(w%report%stats, chk(k,nf,1)%xmax, chk(k,nf,1)%xmean)
          Enddo
       Enddo
       nst = nst+1
    Enddo
    Call Tau_step_end(pass, spec)
  End Subroutine old_tau_m

  ! ---- projector before the one walk (Tau_p), with its four copies of the recomputation
  Subroutine old_tau_p(w, nst_in, lo, hi)
    Use Langevin_HMC_mod, only: langevin_ref_t, Wrapgrup_Forces
    Use qmc_walker_mod, only: qmc_walker_t, Walker_view
    Use field_state_mod, only: field_view_t
    Use accelerate_mod, only: Measure_eq, Measure_tau
    Use Control, only: Control_Precision_tau
    Use cgr1_mod, only: cgrp
    Use MyMats, only: MMULT
    Use wrapur_mod, only: WRAPUR
    Type (qmc_walker_t), pointer, intent(in) :: w
    Integer, intent(in) :: nst_in, lo, hi
    Type (field_view_t) :: lanes(1)
    Complex (dp) :: DetZ, old(NS,NS,NFL,4), new(NS,NS,NFL,4)
    Real (dp) :: weight
    Logical :: forces, with_eq, pending
    Integer :: I, nf, nt, nt1, nt_st, ntau, ncheck

    lanes(1) = Walker_view(w)
    weight = 1.d0
    If (trim(w%Langevin_HMC%get_Update_scheme()) == 'Langevin') weight = w%Langevin_HMC%get_Delta_t_running()
    forces = trim(w%Langevin_HMC%get_Update_scheme()) == 'Langevin' .or. trim(w%Langevin_HMC%get_Update_scheme()) == 'HMC'
    pending = .false.
    Associate (work => w%tau, sigma => w%sigma, Stab_nt => w%Stab_nt)
      Call work%reset(Ndim, N_FL, N_FL_eff, .true.)
      Do nf = 1, NFL
         Call work%right(nf)%assign(w%udvr(nf))
      Enddo
      work%GTT = w%GR
      nt_st = nst_in
      If (repaired .and. forces .and. Stab_nt(nst_in) == Thtrot+1) &
           & Call Measure_eq(w%measure, lanes, work%GTT, Ndim, N_FL, 1, [w%Phase], Thtrot+1, [weight])
      Do nt = Stab_nt(nt_st)+1, Thtrot+1
         If (forces) then
            Call Wrapgrup_Forces([langevin_ref_t(w%Langevin_HMC)], lanes, work%GTT, nt)
         Else
            Call proprm1(sigma, work%GTT, nt)
            Call propr  (sigma, work%GTT, nt)
         Endif
         If (forces .and. nt >= lo .and. nt <= hi) &
              & Call Measure_eq(w%measure, lanes, work%GTT, Ndim, N_FL, 1, [w%Phase], nt, [weight])
         If (nt == Stab_nt(nt_st+1)) then
            Call WRAPUR(sigma, Stab_nt(nt_st), Stab_nt(nt_st+1), work%right)
            Do nf = 1, NFL
               Call cgrp(DetZ, work%GRUP(:,:,nf), work%right(nf), w%udvst(nt_st+1,nf), w%cgr)
            Enddo
            Do nf = 1, NFL
               Call Control_Precision_tau(w%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
            Enddo
            work%GTT = work%GRUP
            nt_st = nt_st+1
         Endif
      Enddo

      work%GRUPB = work%GTT
      Do nf = 1, NFL
         Do I = 1, Ndim
            work%GRUPB(I,I,nf) = work%GRUPB(I,I,nf)-1.d0
         Enddo
      Enddo
      work%G00 = work%GTT
      work%GT0 = work%GTT
      work%G0T = work%GRUPB
      ntau = 0
      Call Measure_tau(w%measure, lanes, work%GT0, work%G0T, work%G00, work%GTT, Ndim, N_FL, 1, [w%Phase], ntau, &
           &           Thtrot+1, Thtrot+1, [weight], .false.)
      ncheck = 0
      Do nt = Thtrot+1, Ltrot-Thtrot
         ntau = nt-Thtrot-1
         If (nt == Stab_nt(nt_st+1) .and. ntau /= 0) then
            old(:,:,:,1) = work%GT0; old(:,:,:,2) = work%G0T; old(:,:,:,3) = work%G00; old(:,:,:,4) = work%GTT
            pending = late
            Call WRAPUR(sigma, Stab_nt(nt_st), Stab_nt(nt_st+1), work%right)
            Do nf = 1, NFL
               Call cgrp(DetZ, work%GRUP(:,:,nf), work%right(nf), w%udvst(nt_st+1,nf), w%cgr)
            Enddo
            nt_st = nt_st+1
            Do nf = 1, NFL
               Call Control_Precision_tau(w%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
            Enddo
            ncheck = ncheck+1
            work%GTT = work%GRUP
            work%GRUPB = -work%GRUP
            Do nf = 1, NFL
               Do I = 1, Ndim
                  work%GRUPB(I,I,nf) = work%GRUPB(I,I,nf)+1.d0
               Enddo
            Enddo
            Do nf = 1, NFL
               Call MMULT(work%TEMP, work%GRUP(:,:,nf), work%GT0(:,:,nf))
               work%GT0(:,:,nf) = work%TEMP
               Call MMULT(work%TEMP, work%G0T(:,:,nf), work%GRUPB(:,:,nf))
               work%G0T(:,:,nf) = work%TEMP
            Enddo
         Endif
         nt1 = nt+1
         Call propr  (sigma, work%GT0, nt1)
         Call proprm1(sigma, work%G0T, nt1)
         If (forces) then
            Call Wrapgrup_Forces([langevin_ref_t(w%Langevin_HMC)], lanes, work%GTT, nt1)
         Else
            Call proprm1(sigma, work%GTT, nt1)
            Call propr  (sigma, work%GTT, nt1)
         Endif
         If (pending) then
            Call advance_all(sigma, old, nt1)
            new(:,:,:,1) = work%GT0; new(:,:,:,2) = work%G0T; new(:,:,:,3) = work%G00; new(:,:,:,4) = work%GTT
            work%GT0 = old(:,:,:,1); work%G0T = old(:,:,:,2); work%G00 = old(:,:,:,3); work%GTT = old(:,:,:,4)
         Endif
         with_eq = forces .and. nt1 >= lo .and. nt1 <= hi
         Call Measure_tau(w%measure, lanes, work%GT0, work%G0T, work%G00, work%GTT, Ndim, N_FL, 1, [w%Phase], ntau+1, &
              &           nt1, Thtrot+1, [weight], with_eq)
         If (pending) then
            work%GT0 = new(:,:,:,1); work%G0T = new(:,:,:,2); work%G00 = new(:,:,:,3); work%GTT = new(:,:,:,4)
            pending = .false.
         Endif
      Enddo

      If (ncheck == 0 .and. .not. forces) then
         Do nt = Ltrot-Thtrot+2, Stab_nt(nt_st+1)
            Call proprm1(sigma, work%GTT, nt)
            Call propr  (sigma, work%GTT, nt)
         Enddo
         Call WRAPUR(sigma, Stab_nt(nt_st), Stab_nt(nt_st+1), work%right)
         Do nf = 1, NFL
            Call cgrp(DetZ, work%GRUP(:,:,nf), work%right(nf), w%udvst(nt_st+1,nf), w%cgr)
         Enddo
         nt_st = nt_st+1
         Do nf = 1, NFL
            Call Control_Precision_tau(w%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
         Enddo
      Endif

      If (forces) then
         Do nt = Ltrot-Thtrot+1, Ltrot-1
            If (nt == Stab_nt(nt_st+1)) then
               Call WRAPUR(sigma, Stab_nt(nt_st), Stab_nt(nt_st+1), work%right)
               Do nf = 1, NFL
                  Call cgrp(DetZ, work%GRUP(:,:,nf), work%right(nf), w%udvst(nt_st+1,nf), w%cgr)
               Enddo
               nt_st = nt_st+1
               Do nf = 1, NFL
                  Call Control_Precision_tau(w%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
               Enddo
               work%GTT = work%GRUP
            Endif
            nt1 = nt+1
            Call Wrapgrup_Forces([langevin_ref_t(w%Langevin_HMC)], lanes, work%GTT, nt1)
            If (nt1 >= lo .and. nt1 <= hi) &
                 & Call Measure_eq(w%measure, lanes, work%GTT, Ndim, N_FL, 1, [w%Phase], nt1, [weight])
         Enddo
      Endif
      Call work%complete()
    End Associate
  End Subroutine old_tau_p
End Module tau_walk_fixture

Program tau_walk
  Use tau_walk_fixture
  Use iso_fortran_env, only: error_unit
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Set_Group_Comm, ham
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use Fields_mod, only: Fields_init
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_Ltau
  Use Control, only: Control_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use accelerate_mod, only: Propagate_slice_pick, Measure_pick
  Use measure_mod, only: Measure_declare_settings
  Use time_displaced_mod, only: Tau_step_pick
  Use Tau_m_mod, only: Tau_m_declare_settings, tau_pass_t, Tau_bind, Tau_run
  Use Langevin_HMC_mod, only: Langevin_HMC_cache_pack, Langevin_history_select, Langevin_declare_settings
  Use slot_forces_mod, only: Forces_pick
  Use wrapur_mod, only: WRAPUR
  Use cgr1_mod, only: cgrp
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_dealloc
  Use wrapul_mod, only: WRAPUL
  Implicit none

  Integer, parameter :: NOP = 6, NB = 4, L = 8, THT = 2, NPART = 2
  Integer, parameter :: NONE = 0, LANGEVIN = 1, HMC = 2, LO = 2, HI = 8
  Integer, parameter :: bond(2,NB) = Reshape([1,2, 2,3, 3,4, 4,1], [2,NB])
  Character (len=8), parameter :: SCHEMES(0:2) = ['none    ', 'Langevin', 'HMC     ']

  Type :: result_t
     Type (event_t) :: ev(MAXEV,NW)
     Integer :: nev(NW) = 0, checks(NW) = 0, equal(NW) = 0, tau(NW) = 0
     Real (dp) :: xmax(NW) = 0.d0, xmean(NW) = 0.d0
     Real (dp) :: forces(200,NW) = 0.d0
  End Type result_t

  Character (len=16) :: algorithm, fault
  Type (result_t), allocatable :: want, got
  Integer :: width, scheme, start, i, nwrap, ndiff, ncompared
  Integer, allocatable :: nwraps(:)
  Logical :: proj

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, algorithm)
  Call get_command_argument(2, fault)
  If (algorithm /= 'finite' .and. algorithm /= 'projector') Call fail('usage: tau_walk finite|projector [control]')
  proj = algorithm == 'projector'
  Select Case (fault)
  Case ('', 'swapped')
     continue
  Case ('late')
     late = .true.
  Case ('repaired')
     repaired = .true.
  Case default
     Call fail('unknown control')
  End Select
  Call setup()
  Allocate (want, got)
  ndiff = 0; ncompared = 0
  nwraps = [2, 3, 5, 7, 8]
  Do i = 1, size(nwraps)
     nwrap = nwraps(i)
     Do scheme = NONE, HMC
        If (late .and. scheme /= NONE) cycle
        Do start = 0, merge((THT+1)/nwrap, 0, proj)
           If (start*nwrap <= THT .and. (start+1)*nwrap <= THT+1 .and. start > 0) cycle   ! the sweep starts on the last one
           Call run(want, nwrap, scheme, start, 0)
           If (fault == '') Call check_expectation(want, nwrap, scheme, start)
           If (fault == 'swapped') want%ev(:,2) = want%ev(:,3)
           Do width = 1, 4
              If (width == 3) cycle
              Call run(got, nwrap, scheme, start, width)
              Call compare(want, got)
           Enddo
        Enddo
     Enddo
  Enddo
  If (fault == '') then
     If (ndiff > 0) Call fail('the one walk differs from the old routines')
     Write (*,'(3A,I0,A)') 'tau_walk ', trim(algorithm), ': OK, ', ncompared, ' walks compared'
  Else
     If (ndiff == 0) Call fail('control '//trim(fault)//' not detected')
     Write (*,'(5A,I0,A,I0,A)') 'tau_walk ', trim(algorithm), ' control ', trim(fault), ': detected in ', ndiff, &
          & ' of ', ncompared, ' walks'
  Endif
  Call comm_finalize()

Contains

  Subroutine fail(reason)
    Character (len=*), intent(in) :: reason
    Write (error_unit,'(2A)') 'tau_walk rejected: ', reason
    Error stop 1
  End Subroutine fail

  Subroutine setup()
    Type (Operator), allocatable :: Op_T(:,:), Op_Vin(:,:)
    Real (dp), parameter :: g(NOP,NFL) = Reshape([0.20d0, 0.12d0, 0.18d0, 0.15d0, 0.25d0, 0.22d0, &
         &                                       -0.12d0, 0.15d0,-0.10d0, 0.18d0, 0.15d0,-0.20d0], [NOP,NFL])
    Integer :: j, k, n, nf, m
    Complex (dp) :: z

    Call set_QMC_runtime_default_var()
    Call set_Ltau(1)
    Call Control_init(comm_world())
    Call Fields_init(1.d0)
    Call Hop_declare_settings()
    Call Propagate_slice_pick('host')
    Call Measure_declare_settings()
    Call Measure_pick('host')
    Call Tau_m_declare_settings()
    Call Tau_step_pick('host')
    Call Langevin_declare_settings()      ! Wrap_Forces goes through slot langevin_forces
    Call Forces_pick('host')
    ! No file Langevin_time_steps: a step read from it would replace the different steps of the walkers.
    Call Langevin_history_select(.false., write_history=.false.)
    Allocate (Op_T(1,NFL), Op_Vin(NOP,NFL))
    Do nf = 1, NFL
       Call Op_make(Op_T(1,nf), NS)
       Op_T(1,nf)%P = [(m, m=1,NS)]
       Op_T(1,nf)%O = (0.d0,0.d0)
       Do k = 1, NB
          m = bond(1,k); j = bond(2,k)
          z = -(0.8d0+0.1d0*k) * exp(cmplx(0.d0, merge(0.3d0*(3-2*nf),0.d0,k==1), dp))
          Op_T(1,nf)%O(m,j) = z
          Op_T(1,nf)%O(j,m) = conjg(z)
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
          Op_Vin(n,nf)%type = 3
          Call Op_set(Op_Vin(n,nf))
       Enddo
    Enddo
    Call Set_model_for_testing(NS, NFL, 2, L, merge(THT,0,proj), proj, .false., Op_T, Op_Vin)
    Call Setup_flavor_map()
    Call Hop_mod_init()
    Allocate (fixture_ham :: ham)
  End Subroutine setup

  !> Trial wave function: the two lowest plane waves of the ring, twisted by flavour, orthonormal.
  Function trial(nf) Result(P)
    Integer, intent(in) :: nf
    Complex (dp) :: P(NS,NPART)
    Integer :: j, k
    Do k = 1, NPART
       Do j = 1, NS
          P(j,k) = 0.5d0 * exp(cmplx(0.d0, 2.d0*acos(-1.d0)*(k-1)*j/NS + 0.1d0*nf*j, dp))
       Enddo
    Enddo
  End Function trial

  !> Walker w as the sweep hands it to the walk: G on slice Stab_nt(start), udvr there, udvst full above it.
  !> The pieces are those of Walker_alloc; the trial wave functions are not in Hamiltonian_main here.
  Subroutine prepare(walker, w, nwrap_, scheme_, start_)
    Type (qmc_walker_t), pointer, intent(in) :: walker
    Integer, intent(in) :: w, nwrap_, scheme_, start_
    Integer :: n, t, nf
    Complex (dp) :: z
    Complex (dp), allocatable :: P(:,:)

    walker%logical_id = w-1
    walker%report%logical_id = w-1
    walker%report%parameter_group = 0
    Call walker%rng%fresh(4711+13*w, 0, w-1)
    Call walker%sigma%make(NOP, L)
    walker%sigma%local_type = 3
    walker%sigma%local_protocol = 1
    walker%sigma%restart_cache = [real(w,dp)]
    Do t = 1, L
       Do n = 1, NOP
          walker%sigma%f(n,t) = cmplx(1.5d0*sin(1.d0*(n+2*t+5*w)), 0.d0, dp)
       Enddo
    Enddo
    Call Walker_layout(walker, L, nwrap_)
    Allocate (walker%Phase_array(NFL), walker%Test(NS,NS), walker%GR(NS,NS,NFL))
    Call walker%cgr%alloc(NS)
    Call walker%measure%alloc(NS, NFL, .false., .true.)
    Allocate (walker%udvl(NFL), walker%udvr(NFL), walker%udvst(walker%NSTM,NFL))
    Do nf = 1, NFL
       Do n = 1, walker%NSTM
          Call walker%udvst(n,nf)%alloc(NS)
       Enddo
       If (proj) then
          ! A copy, not trial(nf) as the argument: nvfortran 24.9 passes a wrong shape for a function result given
          ! directly to the assumed-shape dummy P (luisthremer/ALF#543; same class as KNOWN_ISSUES MG8).
          P = trial(nf)
          Call walker%udvl(nf)%init(NS, 'l', P)
          Call walker%udvr(nf)%init(NS, 'r', P)
          Call walker%udvst(walker%NSTM,nf)%reset('l', P)
       Else
          Call walker%udvl(nf)%init(NS, 'l')
          Call walker%udvr(nf)%init(NS, 'r')
          Call walker%udvst(walker%NSTM,nf)%reset('l')
       Endif
    Enddo
    If (proj) then
       Call walker%tau%alloc(NS, NFL, NFL, walker%udvr)
    Else
       Call walker%tau%alloc(NS, NFL, NFL)
    Endif
    Do n = walker%NSTM-1, 1, -1          ! the storage above the start, from the trial states (no reset: not in ham)
       Call WRAPUL(walker%sigma, walker%Stab_nt(n+1), walker%Stab_nt(n), walker%udvl)
       Do nf = 1, NFL
          Call walker%udvst(n,nf)%assign(walker%udvl(nf))
       Enddo
    Enddo
    Call WRAPUL(walker%sigma, walker%Stab_nt(1), 0, walker%udvl)
    Call initial_green(walker, start_)
    z = exp(cmplx(0.d0, 0.3d0*w, dp))
    walker%Phase = z
    walker%Phase_array = z
    Call walker%Langevin_HMC%make(walker%sigma, scheme_ == LANGEVIN, scheme_ == HMC, .false., 0.01d0*w, 5.d0, 2)
  End Subroutine prepare

  Subroutine initial_green(walker, start_)
    Use cgr1_mod, only: CGR
    Type (qmc_walker_t), pointer, intent(in) :: walker
    Integer, intent(in) :: start_
    Integer :: n, nf
    Complex (dp) :: z
    Do n = 1, start_
       Call WRAPUR(walker%sigma, walker%Stab_nt(n-1), walker%Stab_nt(n), walker%udvr)
    Enddo
    Do nf = 1, NFL
       If (start_ > 0) then
          Call cgrp(z, walker%GR(:,:,nf), walker%udvr(nf), walker%udvst(start_,nf), walker%cgr)
       Elseif (proj) then
          Call cgrp(z, walker%GR(:,:,nf), walker%udvr(nf), walker%udvl(nf), walker%cgr)
       Else
          Call CGR(z, 1, walker%GR(:,:,nf), walker%udvr(nf), walker%udvl(nf), walker%cgr)
       Endif
    Enddo
  End Subroutine initial_green

  !> All four walkers through the old routines (width 0) or through the one walk in groups of the given width.
  Subroutine run(r, nwrap_, scheme_, start_, width_)
    Type (result_t), intent(out) :: r
    Integer, intent(in) :: nwrap_, scheme_, start_, width_
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (qmc_walker_t), pointer :: walker
    Type (tau_pass_t), allocatable :: passes(:)
    Real (dp), allocatable :: cache(:)
    Integer :: w, first

    Allocate (walkers(NW))
    Do w = 1, NW
       walker => walkers(w)
       Call prepare(walker, w, nwrap_, scheme_, start_)
    Enddo
    nev = 0
    ev = event_t()
    If (width_ == 0) then
       Do w = 1, NW
          walker => walkers(w)
          If (proj) then
             Call old_tau_p(walker, start_, LO, HI)
          Else
             Call old_tau_m(walker, LO, HI)
          Endif
       Enddo
    Else
       Do first = 1, NW, width_
          Allocate (passes(width_))
          Do w = 1, width_
             walker => walkers(first+w-1)
             Call Tau_bind(passes(w), walker)
          Enddo
          Call Tau_run(passes, walkers(first)%Stab_nt, start_, LO, HI)
          Deallocate (passes)
       Enddo
    Endif
    r%ev = ev
    r%nev = nev
    Do w = 1, NW
       r%checks(w) = int(walkers(w)%report%stats%NCG_tau)
       r%xmax(w) = walkers(w)%report%stats%XMAX_tau
       r%xmean(w) = walkers(w)%report%stats%XMEAN_tau
       r%equal(w) = int(walkers(w)%report%equal_count)
       r%tau(w) = int(walkers(w)%report%tau_count)
       If (scheme_ /= NONE .and. start_ == 0) then
          Call walkers(w)%Langevin_HMC%remember(walkers(w)%sigma%f, walkers(w)%Phase)
          Call Langevin_HMC_cache_pack(walkers(w)%Langevin_HMC, walkers(w)%Metropolis_Langevin, walkers(w)%sigma%f, &
               &                       cache, .true., 1)
          If (size(cache) > size(r%forces,1)) Call fail('size of the force record')
          r%forces(:size(cache),w) = cache
          Deallocate (cache)
       Endif
       If (scheme_ /= NONE) Call walkers(w)%Langevin_HMC%clean()
       Call Walker_dealloc(walkers(w))
       Call walkers(w)%sigma%clear()
    Enddo
  End Subroutine run

  !> What the settings must give, counted by hand: the old routines run the route that the header names.
  Subroutine check_expectation(r, nwrap_, scheme_, start_)
    Type (result_t), intent(in) :: r
    Integer, intent(in) :: nwrap_, scheme_, start_
    Integer :: w, n, k, t, slices(L), nchecks
    Logical :: missing

    missing = proj .and. scheme_ /= NONE .and. start_*nwrap_ == THT+1    ! #491
    Do w = 1, NW
       slices = 0
       n = 0
       Do k = 1, r%nev(w)
          Associate (e => r%ev(k,w))
             If (e%weight /= merge(0.01d0*w, 1.d0, scheme_ == LANGEVIN)) Call fail('weight')
             If (e%kind == EQUAL) slices(e%nt) = slices(e%nt)+1
             If (e%kind == DISPLACED) then
                If (e%nt /= n) Call fail('displacements not in order')
                n = n+1
             Endif
             If (.not. maxval(abs(e%G)) < 10.d0 .or. .not. maxval(abs(e%G)) > 1.d-3) Call fail('Green function out of range')
          End Associate
       Enddo
       If (n /= merge(L-2*THT+1, L+1, proj)) Call fail('number of displacements')
       Do t = 1, L
          k = merge(1, 0, scheme_ /= NONE .and. t >= LO .and. t <= HI .and. t > start_*nwrap_)
          If (slices(t) /= k) Call fail('equal-time samples')
       Enddo
       If (missing) then
          If (slices(THT+1) /= 0) Call fail('the sample of #491 is there')
       Endif
       If (proj) then
          nchecks = 0
          Do t = start_*nwrap_+1, L-1
             If (mod(t,nwrap_) == 0 .and. (scheme_ /= NONE .or. t <= L-THT)) nchecks = nchecks+1
          Enddo
          If (scheme_ == NONE .and. nwrap_ >= 7) nchecks = 1     ! the check behind the measured slices
          nchecks = NFL*nchecks
       Else
          nchecks = 4*NFL*((L+nwrap_-1)/nwrap_)
       Endif
       If (r%checks(w) /= nchecks) Call fail('number of precision checks')
       If (r%xmax(w) > 1.d-10) Call fail('precision')
       If (w > 1) then
          If (all(r%ev(1:r%nev(w),w)%G(1,1,1,1) == r%ev(1:r%nev(w),1)%G(1,1,1,1))) Call fail('equal walkers')
       Endif
    Enddo
    If (scheme_ /= NONE .and. start_ == 0) then
       If (all(r%forces(:,1) == r%forces(:,2)) .or. all(r%forces == 0.d0)) Call fail('forces')
    Endif
  End Subroutine check_expectation

  Subroutine compare(a, b)
    Type (result_t), intent(in) :: a, b
    Integer :: w, k
    Real (dp) :: dev
    Logical :: same

    Do w = 1, NW
       ncompared = ncompared+1
       same = a%nev(w) == b%nev(w) .and. a%checks(w) == b%checks(w) .and. a%equal(w) == b%equal(w) .and. &
            & a%tau(w) == b%tau(w) .and. a%xmax(w) == b%xmax(w) .and. a%xmean(w) == b%xmean(w) .and. &
            & all(a%forces(:,w) == b%forces(:,w))
       Do k = 1, min(a%nev(w), b%nev(w))
          Associate (x => a%ev(k,w), y => b%ev(k,w))
             same = same .and. x%kind == y%kind .and. x%nt == y%nt .and. x%weight == y%weight .and. x%phase == y%phase &
                  & .and. all(x%G == y%G)
          End Associate
       Enddo
       If (same) cycle
       ndiff = ndiff+1
       If (fault /= '') cycle
       ! What differs and by how much: a compiler that is only reachable through CI is judged from this output.
       dev = 0.d0
       Do k = 1, min(a%nev(w), b%nev(w))
          dev = max(dev, maxval(abs(a%ev(k,w)%G-b%ev(k,w)%G)))
       Enddo
       Write (error_unit,'(3A,4(A,I0))') 'DIFFERENT ', trim(algorithm), ' '//trim(SCHEMES(scheme)), &
            & ' Nwrap ', nwrap, ' start ', start, ' group of ', width, ' walker ', w
       Write (error_unit,'(A,2(1X,I0),A,2(1X,I0),2(A,ES10.2))') '   samples', a%nev(w), b%nev(w), ' checks', a%checks(w), &
            & b%checks(w), ' largest difference: G', dev, ' forces', maxval(abs(a%forces(:,w)-b%forces(:,w)))
    Enddo
  End Subroutine compare

End Program tau_walk
