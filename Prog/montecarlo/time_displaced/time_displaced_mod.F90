!  Copyright (C) 2026 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.

!--------------------------------------------------------------------
!> @brief
!> Slot time_displaced: the steps of the finite-temperature time-displaced pass (TAU_M) that touch the four Green
!> functions G00, GT0, GTT, G0T.  TAU_M (tau_m_mod) holds the control flow once; a variant holds the arrays and computes.
!>
!> @details
!> Four operations, chosen together (acceleration key time_displaced):
!>  * Tau_step_begin(work, device, GR, GT0, G0T, G00, GTT): G00 = GT0 = GTT = G, G0T = -(1 - G) of every computed flavour, fresh right
!>    propagation; the four pointers are set to the variant's arrays (TAU_M hands them to the slot measure, whose device
!>    variant recognises device arrays by their address).
!>  * Tau_step_slice(work, nt1, gtt): GT0 = B(nt1) GT0, G0T = G0T B(nt1)^-1 and, if gtt, GTT = B(nt1) GTT B(nt1)^-1
!>    (Langevin/HMC propagate GTT with the forces instead).
!>  * Tau_step_stab(work, GR, udvst, nst, ntst, nt1, chk): stabilisation point: right propagation from ntst to nt1, CGR2_2 with
!>    the stored left state udvst(nst, :), and chk(k, nf) = (max, mean) of |old - new| for the pairs k = (GR, G00), (GTT),
!>    (GT0), (G0T) as Control_Precision_tau compares them (GR = the G that begin received). TAU_M books chk
!>    (Control_Precision_tau_vals).
!>  * Tau_step_end(work): releases what begin set up.
!> Host variant: tau_m_mod (host). Device variant: gpu_tau_mod (openmp_offload, GPU builds), on device arrays.
!> The slot sits in Prog (not Libraries/accelerate/slots): its arguments are UDV_State objects.
!--------------------------------------------------------------------
module time_displaced_mod
  Use device_memory_mod, only: Device_workspace
  Use UDV_State_mod, only: UDV_State
  Use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  Use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  use accel_coverage_mod, only: WATCH_VARIANT
  Implicit none
  private

  public :: tau_check_t, tau_begin_if, tau_slice_if, tau_stab_if, tau_end_if
  public :: Tau_step_add, Tau_step_declare, Tau_step_pick, Tau_step_on_device
  public :: Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end
  public :: Tau_resident_slice, Tau_resident_stab
  public :: Tau_spec

  !> Kinds of the recomputation at a stabilisation slice (tau_spec_t%refresh).
  !> TAU_SOLVE: all four functions from the right and left states (slot Tau_step_stab, finite temperature).
  !> TAU_GREEN: the Green function of the slice, which then multiplies GT0 and G0T (Tau_p_refresh, projector).
  Integer, parameter, public :: TAU_SOLVE = 1, TAU_GREEN = 2

  Integer, parameter :: unallocated_work=0, idle=1, active=2

  !> @brief Exclusive storage for one time-displaced pass.
  !> @details Both schemes use four matrices and a private right propagation.
  !> Only the selected scheme allocates its other temporaries. The device
  !> variant still uses the mapped arrays of device_memory_mod.
  Type, public :: Tau_workspace
     Integer, private :: state = unallocated_work
     Class(UDV_State), allocatable :: right(:)
     Complex(Kind=Kind(0.d0)), allocatable :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
     Complex(Kind=Kind(0.d0)), allocatable :: temp(:,:), hlp5(:,:), hlp6(:,:), GRUP(:,:,:), GRUPB(:,:,:)
   contains
     procedure :: alloc => tau_alloc
     procedure :: reset => tau_reset
     procedure :: require_active => tau_require
     procedure :: complete => tau_complete
     procedure :: dealloc => tau_dealloc
  End type Tau_workspace

  !> @brief Non-owning access to a member of one locked pass.
  !> @details Bind once for all slices. Passing a whole section of the
  !> walkers' device workspaces can cause a temporary on each slot call.
  Type, public :: tau_member_t
     Type(Device_workspace), pointer :: device=>null()
  End Type

  !> @brief What one time-displaced walk does; the order of its steps is written once, in Tau_walk (tau_m_mod).
  !> @details The walk starts with G on slice Stab_nt(start) and visits every slice up to last. On origin all four
  !> functions are set to their equal-time values (displacement 0). On origin+1..last_tau they are propagated and
  !> measured. On the other slices only GTT moves: to reach origin, to finish the forces, or to reach a slice where the
  !> precision can be checked. The recomputation takes place at the stabilisation slices up to last_refresh.
  Type, public :: tau_spec_t
     Integer :: start = 0            !< index of the stabilisation slice where the walk starts
     Integer :: origin = 0           !< reference slice t0 of the time displacement
     Integer :: last_tau = 0         !< last slice with a time-displaced measurement
     Integer :: last = 0             !< last slice of the walk
     Integer :: last_refresh = 0     !< last slice where the recomputation may take place
     Integer :: refresh = TAU_SOLVE  !< kind of the recomputation
     Logical :: has_forces = .false. !< Langevin, HMC: GTT moves with the forces and is measured at equal time too
  End Type tau_spec_t

  !> Precision numbers of one pair at a stabilisation point (Control_Precision_tau_vals).
  type :: tau_check_t
     Real (Kind=Kind(0.d0)) :: xmax = 0.d0, xmean = 0.d0
  end type tau_check_t

  abstract interface
     subroutine tau_begin_if(work, device, GR, GT0, G0T, G00, GTT)
       Use device_memory_mod, only: Device_workspace
       import :: Tau_workspace
       Type(Device_workspace), intent(inout) :: device
       Type(Tau_workspace), target, intent(inout) :: work
       Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
       Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(out) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
     end subroutine tau_begin_if
     subroutine tau_slice_if(work, device, nsigma, nt1, gtt)
       Use device_memory_mod, only: Device_workspace
       Use Fields_mod, only: Fields
       import :: Tau_workspace
       Type(Device_workspace), intent(inout) :: device
       Type(Tau_workspace), target, intent(inout) :: work
       Type(Fields), intent(in) :: nsigma
       Integer, intent(in) :: nt1
       Logical, intent(in) :: gtt
     end subroutine tau_slice_if
     subroutine tau_stab_if(work, device, nsigma, GR, udvst, nst, ntst, nt1, chk)
       Use device_memory_mod, only: Device_workspace
       Use Fields_mod, only: Fields
       import :: Tau_workspace, UDV_State, tau_check_t
       Type(Device_workspace), intent(inout) :: device
       Type(Tau_workspace), target, intent(inout) :: work
       Type(Fields), intent(in) :: nsigma
       Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
       Class (UDV_State), intent(in) :: udvst(:,:)
       Integer, intent(in) :: nst, ntst, nt1
       Type (tau_check_t), intent(out) :: chk(:,:)
     end subroutine tau_stab_if
     subroutine tau_end_if(work, device)
       Use device_memory_mod, only: Device_workspace
       import :: Tau_workspace
       Type(Device_workspace), intent(inout) :: device
       Type(Tau_workspace), target, intent(inout) :: work
     end subroutine tau_end_if
     subroutine tau_resident_slice_if(members,first,t,interval)
       import :: tau_member_t
       Type(tau_member_t), intent(in) :: members(:)
       Integer, intent(in) :: first,t,interval
     end subroutine
     subroutine tau_resident_stab_if(members,first,nst,chk)
       import :: tau_check_t, tau_member_t
       Type(tau_member_t), intent(in) :: members(:)
       Integer, intent(in) :: first,nst
       Type(tau_check_t), intent(out) :: chk(:,:,:)
     end subroutine
  end interface

  procedure(tau_begin_if), pointer, protected :: Tau_step_begin => null()
  procedure(tau_slice_if), pointer, protected :: Tau_step_slice => null()
  procedure(tau_stab_if),  pointer, protected :: Tau_step_stab  => null()
  procedure(tau_end_if),   pointer, protected :: Tau_step_end   => null()
  procedure(tau_resident_slice_if), pointer, protected :: Tau_resident_slice => null()
  procedure(tau_resident_stab_if), pointer, protected :: Tau_resident_stab => null()

  type :: proc_t
     procedure(tau_begin_if), pointer, nopass :: begin => null()
     procedure(tau_slice_if), pointer, nopass :: slice => null()
     procedure(tau_stab_if),  pointer, nopass :: stab  => null()
     procedure(tau_end_if),   pointer, nopass :: end   => null()
     procedure(tau_resident_slice_if), pointer, nopass :: group_slice => null()
     procedure(tau_resident_stab_if), pointer, nopass :: group_stab => null()
  end type proc_t
  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  !> @brief The walk for the settings of the run.
  !> @param[in] start  index of the stabilisation slice where G is given. Finite temperature: 0. Projector: 0, or in the
  !>                   downward sweep the last one with Stab_nt(start) <= Thtrot+1.
  !> @details Known defect, kept because a fix changes results: the time-displaced output of the projector depends on
  !> Nwrap, for identical fields (luisthremer/ALF#425). Nwrap enters the projector walk here, through start and the
  !> slices stab_nt of the recomputation.
  Pure Function Tau_spec(projector, start, stab_nt, ltrot, thtrot, has_forces) Result(spec)
    Logical, intent(in) :: projector, has_forces
    Integer, intent(in) :: start, stab_nt(0:), ltrot, thtrot
    Type(tau_spec_t) :: spec
    Integer :: next

    spec%start = start
    spec%has_forces = has_forces
    spec%last = ltrot
    If (.not. projector) then
       spec%refresh = TAU_SOLVE
       spec%origin = 0
       spec%last_tau = ltrot
       spec%last_refresh = ltrot
       Return
    Endif
    spec%refresh = TAU_GREEN
    spec%origin = thtrot+1
    spec%last_tau = ltrot-thtrot+1
    ! The forces need every slice up to Ltrot. Nothing follows Ltrot, so nothing is recomputed there.
    spec%last_refresh = ltrot-1
    If (has_forces) Return
    spec%last = spec%last_tau
    spec%last_refresh = spec%last_tau-1
    ! No stabilisation slice among the measured ones: go on to the next one, only to check the precision of GTT.
    next = minval(stab_nt, mask=stab_nt > spec%origin)
    If (next > spec%last_refresh) then
       spec%last = next
       spec%last_refresh = next
    Endif
  End Function Tau_spec

  Subroutine tau_error(why)
    Use iso_fortran_env, only: error_unit
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Character(*), intent(in) :: why
    Write(error_unit,'(2A)') 'Tau workspace: ',trim(why)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine tau_error

  Subroutine transition(ctx,expected,next,why)
    Class(Tau_workspace), intent(inout) :: ctx
    Integer, intent(in) :: expected,next
    Character(*), intent(in) :: why
    Integer :: previous
    !$omp atomic capture seq_cst
    previous=ctx%state
    ctx%state=next
    !$omp end atomic
    If (previous/=expected) Call tau_error(why)
  End Subroutine transition

  !> @brief Allocate outside the sweep. Pass the trial states for a projector.
  !> @details N_part may differ between effective flavours.
  Subroutine tau_alloc(ctx,n,nfl,nfe,trial)
    Use iso_fortran_env, only: int64
    Class(Tau_workspace), intent(inout) :: ctx
    Integer, intent(in) :: n,nfl,nfe
    Class(UDV_State), optional, intent(in) :: trial(:)
    Integer :: f,stat
    Character(256) :: msg
    Call transition(ctx,unallocated_work,active,'already allocated')
    If (min(n,nfl,nfe)<1 .or. nfe>nfl) Call tau_error('invalid dimensions')
    If (int(n,int64)>huge(0_int64)/n/nfl/16) Call tau_error('matrix extent overflow')
    Allocate(ctx%GT0(n,n,nfl),ctx%G0T(n,n,nfl),ctx%G00(n,n,nfl),ctx%GTT(n,n,nfl), &
         & ctx%temp(n,n),ctx%right(nfe),stat=stat,errmsg=msg)
    If (stat/=0) Call tau_error(msg)
    If (present(trial)) then
       If (size(trial)/=nfe) Call tau_error('trial state count')
       Allocate(ctx%GRUP(n,n,nfl),ctx%GRUPB(n,n,nfl),stat=stat,errmsg=msg)
    Else
       Allocate(ctx%hlp5(n,n),ctx%hlp6(n,n),stat=stat,errmsg=msg)
    Endif
    If (stat/=0) Call tau_error(msg)
    Do f=1,nfe
       If (present(trial)) then
          Call ctx%right(f)%alloc(n,trial(f)%N_part)
       Else
          Call ctx%right(f)%alloc(n)
       Endif
    Enddo
    Call ctx%complete()
  End Subroutine tau_alloc

  !> @brief Acquire the workspace before writing any pass operand.
  !> @details The first writers reset the right propagation and computed G flavours.
  Subroutine tau_reset(ctx,n,nfl,nfe,projector)
    Class(Tau_workspace), intent(inout) :: ctx
    Integer, intent(in) :: n,nfl,nfe
    Logical, intent(in) :: projector
    Call transition(ctx,idle,active,'reuse before completion or missing allocation')
    If (any(shape(ctx%GT0)/=[n,n,nfl]) .or. size(ctx%right)/=nfe) Call tau_error('wrong dimensions')
    If (allocated(ctx%GRUP) .neqv. projector) Call tau_error('wrong scheme')
  End Subroutine tau_reset

  !> @brief Reject a stale slice or stabilisation call.
  !> @details The caller retains the exclusive reservation through all slices.
  Subroutine tau_require(ctx)
    Class(Tau_workspace), intent(in) :: ctx
    If (ctx%state/=active) Call tau_error('inactive pass')
  End Subroutine tau_require

  !> @brief Invalidate the pass after its last reader.
  !> @details The device variant waits for its backend before this call.
  Subroutine tau_complete(ctx)
    Class(Tau_workspace), intent(inout) :: ctx
    Call transition(ctx,active,idle,'completion outside a pass')
  End Subroutine tau_complete

  !> @brief Release the storage only after completion.
  !> @details Disabled time-displaced measurements need no teardown.
  Subroutine tau_dealloc(ctx)
    Class(Tau_workspace), intent(inout) :: ctx
    If (ctx%state==unallocated_work) Return
    Call transition(ctx,idle,active,'release before completion')
    Deallocate(ctx%GT0,ctx%G0T,ctx%G00,ctx%GTT,ctx%temp,ctx%right)
    If (allocated(ctx%GRUP)) Deallocate(ctx%GRUP,ctx%GRUPB)
    If (allocated(ctx%hlp5)) Deallocate(ctx%hlp5,ctx%hlp6)
    Call transition(ctx,active,unallocated_work,'release without reservation')
  End Subroutine tau_dealloc


  !> @brief Offers variant \p name (its four operations) to the slot.
  !> @details A variant may also advance and stabilise a locked group.
  subroutine Tau_step_add(name, begin, slice, stab, end, status, on_device, group_slice, group_stab, kind)
    Character (len=*), intent(in) :: name
    procedure(tau_begin_if) :: begin
    procedure(tau_slice_if) :: slice
    procedure(tau_stab_if)  :: stab
    procedure(tau_end_if)   :: end
    procedure(tau_resident_slice_if), optional :: group_slice
    procedure(tau_resident_stab_if), optional :: group_stab
    Integer, intent(in) :: status
    Logical, intent(in) :: on_device
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    Integer :: i
    if (present(group_slice) .neqv. present(group_stab)) call tau_error('incomplete grouped variant')
    i = variants%add('time_displaced', name, status, on_device, present(group_slice), grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    if (index(name, WATCH_VARIANT) == 1) procs(i) = procs(variants%chosen)   ! a watched variant keeps every operation of the one it wraps
    if (present(group_slice)) then
       procs(i)%group_slice => group_slice
       procs(i)%group_stab => group_stab
    endif
    procs(i)%begin => begin
    procs(i)%slice => slice
    procs(i)%stab  => stab
    procs(i)%end   => end
  end subroutine Tau_step_add

  !> @brief Declares the key time_displaced (default: the first variant offered that works on the device, else the first).
  subroutine Tau_step_declare()
    call Accel_declare_slot('time_displaced', trim(variants%default_name('time_displaced')))
    call variants%declare('time_displaced')
  end subroutine Tau_step_declare

  !> @brief Points the slot at the chosen variant (\p name for tests, else the acceleration file).
  subroutine Tau_step_pick(name)
    Character (len=*), intent(in), optional :: name
    Integer :: i
    if (present(name)) then
       i = variants%find('time_displaced', name)
    else
       i = variants%find('time_displaced', trim(Accel_get_str('time_displaced')))
    endif
    Tau_step_begin => procs(i)%begin
    Tau_step_slice => procs(i)%slice
    Tau_step_stab  => procs(i)%stab
    Tau_step_end   => procs(i)%end
    Tau_resident_slice => procs(i)%group_slice
    Tau_resident_stab  => procs(i)%group_stab
  end subroutine Tau_step_pick

  !> @brief .true. if the chosen variant works on the device.
  Logical function Tau_step_on_device()
    Tau_step_on_device = .false.
    if (variants%chosen > 0) Tau_step_on_device = variants%on_device(variants%chosen)
  end function Tau_step_on_device

end module time_displaced_mod
