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
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Slot measure: the measurements of a walker group on one time slice, equal time (Measure_eq) and time displaced
!> (Measure_tau).
!>
!> @details
!> The input is the Green function as the algorithm holds it (not symmetrised, the computed flavours only are current);
!> a variant prepares what the model's measurement interface expects (Symm half steps, reconstruction of the flavours
!> that are not computed) and evaluates the model's observables (ham%Obser / ham%ObserT). For every walker w:
!>   Measure_eq:  G(:,:,:,w) on slice ntau, sign/phase phase(w), weight (Mc_step_weight: 1, or the Langevin step).
!>   Measure_tau: GT0, G0T, G00, GTT of the time-displaced pass; nt = time displacement (the label of ObserT),
!>                t = slice of GTT, t0 = reference slice of G00 (0 in TAU_M, Thtrot+1 in TAU_P). At nt = 0 all four
!>                are taken at slice t. with_eq = .true.: also the equal-time measurements on GTT at slice t (Langevin
!>                and HMC measure equal time in the time-displaced pass; one preparation of GTT serves both).
!> The arrays are intent(inout): a variant may reconstruct the flavours that are not computed in place (the host
!> variant does, as the code before the slot did). One slot key (measure) chooses the variant of both entries.
!> Variants offer themselves with Measure_add (Setup_accel, before Accel_declare_slots); the dispatcher (Accel_dispatch)
!> points Measure_eq and Measure_tau at the variant named measure in the acceleration file. A slot call is one
!> indirect call. How to add a slot: docs/ai/DESIGN.md (Adding a variant or a slot).
!--------------------------------------------------------------------
module slot_measure_mod
  use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  use accel_coverage_mod, only: coverage_watched, Coverage_call
  use field_state_mod, only: field_view_t
  implicit none
  private
  public :: measure_eq_if, measure_tau_if, Measure_eq, Measure_tau, Measure_add, Measure_declare, Measure_pick, &
       &    Measure_on_device, Measure_takes_group

  !> @brief Exclusive scratch for one host measurement, including a group.
  !> @details Equal-time and time-displaced calls do not overlap. Each concurrent
  !> equal-time worker uses one matrix. The serial tau pass uses the first four
  !> until the last observer returns. No field or destination is stored here.
  integer, parameter :: empty=0, idle=1, active=2
  type, public :: Measure_workspace
     complex(kind=kind(0.d0)), allocatable :: prepared(:,:,:,:)
     logical :: g00_same=.false.  ! symmetrised G00 for this tau pass, cleared at every new G00
     integer :: workers=1
     integer, private :: state=empty, n=0, nfl=0
   contains
     procedure :: alloc => measure_alloc
     procedure :: prepare_group => measure_prepare_group
     procedure :: reset => measure_reset
     procedure :: complete => measure_complete
     procedure :: dealloc => measure_dealloc
  end type Measure_workspace

  abstract interface
     !> Equal-time measurements of nw walkers (G: n x n, nfl flavours each) on slice ntau.
     subroutine measure_eq_if(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
       import :: Measure_workspace, field_view_t
       type(Measure_workspace), intent(inout) :: measure
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, ntau
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: phase(nw)
       real(kind=kind(0.d0)), intent(in) :: weight
     end subroutine measure_eq_if
     !> Time-displaced measurements of nw walkers at displacement nt (GTT on slice t, G00 on slice t0); with_eq: also
     !> the equal-time ones on GTT.
     subroutine measure_tau_if(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
       import :: Measure_workspace, field_view_t
       type(Measure_workspace), intent(inout) :: measure
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, nt, t, t0
       logical, intent(in) :: with_eq
       complex(kind=kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
            &                                     GTT(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: phase(nw)
       real(kind=kind(0.d0)), intent(in) :: weight
     end subroutine measure_tau_if
  end interface

  !> The chosen variant's two entries (null until Measure_pick); Measure_eq and Measure_tau call them.
  procedure(measure_eq_if), pointer :: chosen_eq => null()
  procedure(measure_tau_if), pointer :: chosen_tau => null()

  type :: proc_t
     procedure(measure_eq_if), pointer, nopass :: eq => null()
     procedure(measure_tau_if), pointer, nopass :: tau => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  subroutine workspace_error(why)
    use iso_fortran_env, only: error_unit
    use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    character(*), intent(in) :: why
    write(error_unit,'(2A)') 'Measurement workspace: ',trim(why)
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine workspace_error

  subroutine transition(ctx,expected,next,why)
    class(Measure_workspace), intent(inout) :: ctx
    integer, intent(in) :: expected,next
    character(*), intent(in) :: why
    integer :: previous
    !$omp atomic capture seq_cst
    previous=ctx%state
    ctx%state=next
    !$omp end atomic
    if (previous/=expected) call workspace_error(why)
  end subroutine transition

  !> @brief Allocate before the sweep, only for a symmetric decomposition.
  subroutine measure_alloc(ctx,n,nfl,symm,with_tau)
    use iso_fortran_env, only: int64
    class(Measure_workspace), intent(inout) :: ctx
    integer, intent(in) :: n,nfl
    logical, intent(in) :: symm,with_tau
    integer :: count,status
    character(len=256) :: message

    call transition(ctx,empty,active,'already allocated')
    if (min(n,nfl)<1) call workspace_error('invalid dimensions')
    if (symm) then
       count=merge(4,1,with_tau)
       if (int(n,int64)>huge(0_int64)/n/nfl/count/16) call workspace_error('matrix extent overflow')
       allocate(ctx%prepared(n,n,nfl,count),stat=status,errmsg=message)
       if (status/=0) call workspace_error(message)
    endif
    ctx%n=n
    ctx%nfl=nfl
    call ctx%complete()
  end subroutine measure_alloc

  !> @brief Ensure disjoint Symm scratch for concurrent equal-time workers before the slice loop.
  !> @details Grow the group leader only. A larger tau reservation can be reused.
  subroutine measure_prepare_group(ctx,workers)
    use iso_fortran_env, only: int64
    class(Measure_workspace), intent(inout) :: ctx
    integer, intent(in) :: workers
    integer :: status
    character(len=256) :: message

    call transition(ctx,idle,active,'group setup while in use')
    if (workers<1) call workspace_error('invalid worker count')
    if (allocated(ctx%prepared)) then
       if (size(ctx%prepared,4)<workers) then
          if (int(ctx%n,int64)>huge(0_int64)/ctx%n/ctx%nfl/workers/16) call workspace_error('matrix extent overflow')
          deallocate(ctx%prepared)
          allocate(ctx%prepared(ctx%n,ctx%n,ctx%nfl,workers),stat=status,errmsg=message)
          if (status/=0) call workspace_error(message)
       endif
    endif
    ctx%workers=workers
    call ctx%complete()
  end subroutine measure_prepare_group

  !> @brief Reserve the scratch before touching the fields, RNG or observables.
  !> @details The first writer, Hop_mod_Symm, overwrites each needed matrix.
  subroutine measure_reset(ctx,n,nfl,symm,tau)
    class(Measure_workspace), intent(inout) :: ctx
    integer, intent(in) :: n,nfl
    logical, intent(in) :: symm,tau
    call transition(ctx,idle,active,'reuse before completion or missing allocation')
    if (ctx%n/=n .or. ctx%nfl/=nfl) call workspace_error('wrong shape')
    if (symm .neqv. allocated(ctx%prepared)) call workspace_error('wrong decomposition')
    if (symm) then
       if (tau .and. size(ctx%prepared,4)<4) call workspace_error('wrong shape for tau')
       if (.not.tau .and. size(ctx%prepared,4)<ctx%workers) call workspace_error('wrong shape for equal-time workers')
    endif
  end subroutine measure_reset

  !> @brief Invalidate host operands after all synchronous readers have returned.
  subroutine measure_complete(ctx)
    class(Measure_workspace), intent(inout) :: ctx
    call transition(ctx,active,idle,'completion outside a measurement')
  end subroutine measure_complete

  !> @brief Release an idle buffer before changing the model or walker layout.
  subroutine measure_dealloc(ctx)
    class(Measure_workspace), intent(inout) :: ctx
    call transition(ctx,idle,active,'release before completion')
    if (allocated(ctx%prepared)) deallocate(ctx%prepared)
    ctx%n=0
    ctx%nfl=0
    ctx%workers=1
    ctx%g00_same=.false.
    call transition(ctx,active,empty,'release without reservation')
  end subroutine measure_dealloc

  !> @brief Offers variant \p name with its two entries, status ACCEL_STABLE or ACCEL_EXPERIMENTAL, \p on_device = .true.
  !> if it works on device-resident Green functions.
  subroutine Measure_add(name, eq, tau, status, on_device, takes_group, kind)
    character(len=*), intent(in) :: name
    procedure(measure_eq_if) :: eq
    procedure(measure_tau_if) :: tau
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    logical, intent(in), optional :: takes_group   ! .true.: serves a walker group (nw > 1) in one call (default .false.)
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('measure', name, status, on_device, takes_group, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    procs(i)%eq => eq
    procs(i)%tau => tau
  end subroutine Measure_add

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check).
  subroutine Measure_declare()
    call Accel_declare_slot('measure', trim(variants%default_name('measure')))
    call variants%declare('measure')
  end subroutine Measure_declare

  !> @brief Fills the slot: with variant \p name if given (tests, tools), else with the acceleration file's choice
  !> (after Accel_check).
  subroutine Measure_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('measure', name)
    else
       i = variants%find('measure', trim(Accel_get_str('measure')))
    endif
    chosen_eq => procs(i)%eq
    chosen_tau => procs(i)%tau
  end subroutine Measure_pick

  !> @brief The slot's equal-time entry: counts one measurement per walker (#373), then calls the variant.
  subroutine Measure_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    integer, intent(in) :: n, nfl, nw, ntau
    complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    complex(kind=kind(0.d0)), intent(in) :: phase(nw)
    real(kind=kind(0.d0)), intent(in) :: weight
    integer :: iw

    ! min: a call with too few lanes is the variant's own guard to refuse
    do iw = 1, min(nw, size(lanes))
       if (associated(lanes(iw)%report)) lanes(iw)%report%equal_count = lanes(iw)%report%equal_count+1
    end do
    if (coverage_watched) call Coverage_call('measure', ntau, nw, size(lanes), lanes%logical_id)
    call chosen_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
  end subroutine Measure_eq

  !> @brief The slot's time-displaced entry; with_eq also counts the equal-time measurement.
  subroutine Measure_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    integer, intent(in) :: n, nfl, nw, nt, t, t0
    logical, intent(in) :: with_eq
    complex(kind=kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                     GTT(n, n, nfl, nw)
    complex(kind=kind(0.d0)), intent(in) :: phase(nw)
    real(kind=kind(0.d0)), intent(in) :: weight
    integer :: iw

    do iw = 1, min(nw, size(lanes))
       if (.not.associated(lanes(iw)%report)) cycle
       ! One event per pass: the callers hand out the displacements 0 .. Ltrot of a pass in turn.
       if (nt==0) lanes(iw)%report%tau_count = lanes(iw)%report%tau_count+1
       if (with_eq) lanes(iw)%report%equal_count = lanes(iw)%report%equal_count+1
    end do
    if (coverage_watched) call Coverage_call('measure', t, nw, size(lanes), lanes%logical_id)
    call chosen_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
  end subroutine Measure_tau

  !> @brief .true. if the chosen variant works on device-resident Green functions.
  logical function Measure_on_device()
    Measure_on_device = .false.
    if (variants%chosen > 0) Measure_on_device = variants%on_device(variants%chosen)
  end function Measure_on_device

  !> @brief .true. if the chosen variant serves a walker group (nw > 1) in one call.
  logical function Measure_takes_group()
    Measure_takes_group = variants%takes_group_chosen()
  end function Measure_takes_group

end module slot_measure_mod
