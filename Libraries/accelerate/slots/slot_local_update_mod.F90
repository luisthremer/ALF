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
!> Slot local_update (acceleration key Sequential_scheme): the hardware side of the local update of one vertex.
!>
!> @details
!> The algorithm (slice_update_mod and visit_mod: the visits, the proposal; upgrade_mod: Upgrade2, the decision) exists
!> once; a variant supplies four operations on the Green functions G of a walker group (G(n,n,nfl,nw), a single walker
!> is a group of one), chosen together:
!>   Local_wrap  (lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
!>        G <- the wrap of vertex n_op at slice nt with N_Type wkind (1 or 2), Op_Wrapup (dir = +1) or Op_Wrapdo
!>        (dir = -1), field(w) = the field of the wrap; any pending state of the variant follows the wrap.
!>   Local_ratio (lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
!>        ratio(w) = W(C')/W(C) * prev(w) for the proposal nsigma(n_op,nt) -> hs_new(w), N_SUN power and Gama included;
!>        prev(w) = the running product of a multi-flip move (Upgrade2's Prev_Ratiotot, 1 for a single flip). The product
!>        with prev is part of the variant: under -ffast-math the compiler reassociates it with the Gama factor, so
!>        moving it out would change the last bits of the standard ratio (KNOWN_ISSUES T22-1). Draws no random number,
!>        changes no G.
!>   Local_accept(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
!>        for every walker with acc(w): G and the field of vertex n_op take the accepted proposal of the last
!>        Local_ratio (same n_op, nt, hs_new).
!>   Local_flush (lanes, G, n, nfl, nw, point)
!>        point = LOCAL_FLUSH_NOW: G becomes the explicit Green function (no pending state); LOCAL_SLICE_BEGIN /
!>        LOCAL_SLICE_END / LOCAL_SWEEP_END bracket the vertex loop of a slice (the end also flushes; LOCAL_SWEEP_END
!>        after the last slice of a sweep, slice 1 on the way down); LOCAL_SLICE_ENTER (first call of
!>        a slice), LOCAL_G_SAVE, then LOCAL_G_RESTORE on rejection or LOCAL_G_COMMIT on acceptance.
!>   Local_place (lanes, G, n, nfl, nw, m, m1, nt)
!>        the explicit G of slice nt from behind vertex m to behind vertex m1 with the fields of the lanes. A variant without
!>        its own gets the row of Local_wrap calls.
!> explicit_g = .true.: G must stay the explicit Green function for this vertex (global tau moves, MALA vertices, the
!> placement Wrapgr_PlaceGR); a variant that keeps updates pending flushes first and takes the standard update.
!> The operations serve a group of any width.
!> Variants: standard (host, upgrade_mod), delayed, submatrix, auto (host, lowrank_update_mod), offered by
!> Lowrank_declare_settings. A slot call is one indirect call. How to add a slot: docs/ai/DESIGN.md (Adding a variant or a slot).
!--------------------------------------------------------------------
module slot_local_update_mod
  use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  use iso_fortran_env, only: error_unit
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  implicit none
  private
  public :: local_wrap_if, local_ratio_if, local_accept_if, local_flush_if
  public :: Local_wrap, Local_ratio, Local_accept, Local_flush, Local_force, Local_store, Local_recall, Local_gstore_host, Local_block, Local_block_ready
  public :: Local_place
  public :: Local_update_add, Local_update_declare, Local_update_pick, Local_update_on_device

  !> points of Local_flush
  integer, parameter, public :: LOCAL_FLUSH_NOW = 0, LOCAL_SLICE_BEGIN = 1, LOCAL_SLICE_END = 2, LOCAL_SWEEP_END = 3
  !> LOCAL_SLICE_ENTER: first call of a slice (Update_slice), before the hopping (a device variant makes G resident);
  !> LOCAL_G_SAVE opens a multi-flip move. LOCAL_G_RESTORE rolls it back, LOCAL_G_COMMIT discards its snapshot.
  integer, parameter, public :: LOCAL_SLICE_ENTER = 4, LOCAL_G_SAVE = 5, LOCAL_G_RESTORE = 6, LOCAL_G_COMMIT = 7

  abstract interface
     !> G <- wrap of vertex n_op at slice nt (N_Type wkind, dir = +1 Op_Wrapup, -1 Op_Wrapdo) with field(w).
     subroutine local_wrap_if(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
      Use field_state_mod, only: field_view_t
      Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: field(nw)
       logical, intent(in) :: explicit_g
     end subroutine local_wrap_if
     !> ratio(w) = W(C')/W(C) * prev(w) of the proposal nsigma(n_op,nt) -> hs_new(w).
     subroutine local_ratio_if(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, n_op, nt
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
       complex(kind=kind(0.d0)), intent(out) :: ratio(nw)
       logical, intent(in) :: explicit_g
     end subroutine local_ratio_if
     !> G and field of vertex n_op take the proposal hs_new(w) where acc(w).
     subroutine local_accept_if(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, n_op, nt
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: hs_new(nw)
       logical, intent(in) :: acc(nw), explicit_g
     end subroutine local_accept_if
     !> Flush (LOCAL_FLUSH_NOW) or slice bracket (LOCAL_SLICE_BEGIN / _END, LOCAL_SWEEP_END).
     subroutine local_flush_if(lanes, G, n, nfl, nw, point)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, point
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
     end subroutine local_flush_if
     !> Optional coarser operation (device vertex blocks): the whole vertex loop n1..n2 (step dir) of slice nt, with the
     !> proposal, the decision and the accounting. done = .false. (nothing was done): the caller runs the per-vertex loop.
     subroutine local_force_if(lanes, G, n, nfl, nw, n_op, Z)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, n_op
       complex(kind=kind(0.d0)), intent(in) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(out) :: Z(nfl,nw)
     end subroutine local_force_if
     subroutine local_store_if(lanes, G, n, nfl, nw, GS)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw
       complex(kind=kind(0.d0)), intent(in) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), pointer, contiguous, intent(out) :: GS(:,:,:,:)
     end subroutine local_store_if
     subroutine local_recall_if(lanes, G, n, nfl, nw, which)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       logical, intent(in) :: which(nw)
     end subroutine local_recall_if
     subroutine local_place_if(lanes, G, n, nfl, nw, m, m1, nt)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, m, m1, nt
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
     end subroutine local_place_if
     !> Optional: the visits 1..nv (vertices vert, in this order) of slice nt with proposals made by the caller: field, bare
     !> ratios s0, t0 and the number of the decision; a walker that is not active in a visit only wraps. Out: G with all
     !> wraps and accepted updates, and for every visit ratio, weight, phase behind the visit and decision. The caller books
     !> the fields, the phase and the statistics.
     subroutine local_block_if(lanes, G, n, nfl, nw, nt, dir, nv, vert, hs_new, s0, t0, draw, active, phase, &
          & ratio, weight, phase_after, accept)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, nt, dir, nv, vert(nv)
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: hs_new(nw,nv), phase(nw)
       real(kind=kind(0.d0)), intent(in) :: s0(nw,nv), t0(nw,nv), draw(nw,nv)
       logical, intent(in) :: active(nw,nv)
       complex(kind=kind(0.d0)), intent(out) :: ratio(nw,nv), phase_after(nw,nv)
       real(kind=kind(0.d0)), intent(out) :: weight(nw,nv)
       logical, intent(out) :: accept(nw,nv)
     end subroutine local_block_if
     !> .true. if the variant takes the visits of this run in blocks (fixed at set-up).
     logical function local_ready_if()
     end function local_ready_if
  end interface

  !> The slot: the four operations of the chosen variant (null until Local_update_pick).
  procedure(local_wrap_if),   pointer, protected :: Local_wrap   => null()
  procedure(local_ratio_if),  pointer, protected :: Local_ratio  => null()
  procedure(local_accept_if), pointer, protected :: Local_accept => null()
  procedure(local_flush_if),  pointer, protected :: Local_flush  => null()
  procedure(local_force_if),  pointer, protected :: Local_force  => null()      !< sum O_ij (delta_ij - G_ji) of one vertex, every flavour
  procedure(local_store_if),  pointer, protected :: Local_store  => null()      !< a second copy of G; GS points to it and may be wrapped
  procedure(local_recall_if), pointer, protected :: Local_recall => null()      !< G of some walkers back from that copy (same lanes)
  procedure(local_place_if),  pointer, protected :: Local_place  => null()      !< G from behind vertex m to behind vertex m1
  procedure(local_block_if),  pointer, protected :: Local_block  => null()      ! only if Local_block_ready()
  procedure(local_ready_if),  pointer, protected :: Local_block_ready => null()
  type :: proc_t
     procedure(local_wrap_if),   pointer, nopass :: wrap   => null()
     procedure(local_ratio_if),  pointer, nopass :: ratio  => null()
     procedure(local_accept_if), pointer, nopass :: accept => null()
     procedure(local_flush_if),  pointer, nopass :: flush  => null()
     procedure(local_force_if),  pointer, nopass :: force  => null()
     procedure(local_store_if),  pointer, nopass :: store  => null()
     procedure(local_recall_if), pointer, nopass :: recall => null()
     procedure(local_place_if),  pointer, nopass :: place  => null()
     procedure(local_block_if),  pointer, nopass :: block  => null()
     procedure(local_ready_if),  pointer, nopass :: ready  => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  !> @brief Offers variant \p name with its four operations, status ACCEL_STABLE or ACCEL_EXPERIMENTAL, \p on_device =
  !> .true. if it works on device-resident G.
  subroutine Local_update_add(name, wrap, ratio, accept, flush, force, store, recall, status, on_device, kind, block, ready, place)
    character(len=*), intent(in) :: name
    procedure(local_wrap_if) :: wrap
    procedure(local_ratio_if) :: ratio
    procedure(local_accept_if) :: accept
    procedure(local_flush_if) :: flush
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    procedure(local_force_if) :: force
    procedure(local_store_if) :: store
    procedure(local_recall_if) :: recall
    procedure(local_block_if), optional :: block     ! with ready
    procedure(local_ready_if), optional :: ready
    procedure(local_place_if), optional :: place
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('Sequential_scheme', name, status, on_device, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    procs(i)%wrap   => wrap
    procs(i)%ratio  => ratio
    procs(i)%accept => accept
    procs(i)%flush  => flush
    procs(i)%force  => force
    procs(i)%store  => store
    procs(i)%recall => recall
    procs(i)%place => place_by_wraps
    if (present(place)) procs(i)%place => place
    procs(i)%block => null()
    procs(i)%ready => never_ready
    if (present(block) .and. present(ready)) then
       procs(i)%block => block
       procs(i)%ready => ready
    endif
  end subroutine Local_update_add

  !> @brief The answer of a variant without the operation block.
  logical function never_ready()
    never_ready = .false.
  end function never_ready

  !> @brief Local_place of a variant without its own: the wraps of the vertices one by one.
  subroutine place_by_wraps(lanes, G, n, nfl, nw, m, m1, nt)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    integer, intent(in) :: n, nfl, nw, m, m1, nt
    complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    complex(kind=kind(0.d0)) :: field(nw)
    integer :: v, first, last, dir
    dir = merge(+1, -1, m1 > m)
    first = merge(m+1, m, dir > 0)
    last = merge(m1, m1+1, dir > 0)
    do v = first, last, dir
       call take_fields()
       call Local_wrap(lanes, G, n, nfl, nw, v, nt, field, merge(1, 2, dir > 0), dir, .true.)
       call Local_wrap(lanes, G, n, nfl, nw, v, nt, field, merge(2, 1, dir > 0), dir, .true.)
    enddo
  contains
    subroutine take_fields()
      integer :: w
      do w = 1, nw
         field(w) = lanes(w)%sigma%f(v,nt)
      enddo
    end subroutine take_fields
  end subroutine place_by_wraps

  !> @brief Save or restore the explicit Green function of one walker.
  !> @details The caller restores the fields and phase. A restore consumes the snapshot.
  subroutine Local_gstore_host(lanes, G, n, nfl, nw, point)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    integer, intent(in) :: n, nfl, nw, point
    complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    if (point /= LOCAL_G_SAVE .and. point /= LOCAL_G_RESTORE .and. point /= LOCAL_G_COMMIT) return
    if (nw /= 1 .or. size(lanes) /= 1) then
       write(error_unit,*) 'Local_gstore_host requires one walker'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    if (.not.associated(lanes(1)%updates)) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    associate (work => lanes(1)%updates)
       work%valid = .false.
       if (point == LOCAL_G_SAVE) then
          if (work%saved) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
          work%gstore = G(:,:,:,1)
          work%saved = .true.
       else
          if (.not.work%saved) then
             write(error_unit,*) 'Local_gstore_host: no live rollback snapshot'
             call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
          endif
          if (any(shape(work%gstore) /= [n,n,nfl])) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
          if (point == LOCAL_G_RESTORE) G(:,:,:,1) = work%gstore
          work%saved = .false.
       endif
    end associate
  end subroutine Local_gstore_host

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check; a second call
  !> does nothing new: Lowrank_declare_settings calls it early because its setting N_delay needs the variants declared).
  subroutine Local_update_declare()
    call Accel_declare_slot('Sequential_scheme', trim(variants%default_name('Sequential_scheme')))
    call variants%declare('Sequential_scheme')
  end subroutine Local_update_declare

  !> @brief Fills the slot: with variant \p name if given (tests, tools), else with the acceleration file's choice
  !> (after Accel_check).
  subroutine Local_update_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('Sequential_scheme', name)
    else
       i = variants%find('Sequential_scheme', trim(Accel_get_str('Sequential_scheme')))
    endif
    Local_wrap   => procs(i)%wrap
    Local_ratio  => procs(i)%ratio
    Local_accept => procs(i)%accept
    Local_flush  => procs(i)%flush
    Local_force  => procs(i)%force
    Local_store  => procs(i)%store
    Local_recall => procs(i)%recall
    Local_place  => procs(i)%place
    Local_block  => procs(i)%block
    Local_block_ready => procs(i)%ready
  end subroutine Local_update_pick

  !> @brief .true. if the chosen variant works on device-resident G.
  logical function Local_update_on_device()
    Local_update_on_device = .false.
    if (variants%chosen > 0) Local_update_on_device = variants%on_device(variants%chosen)
  end function Local_update_on_device


end module slot_local_update_mod
