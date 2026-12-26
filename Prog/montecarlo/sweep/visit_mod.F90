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

Module visit_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> What the update step of a slice does, and in which order: the visit list, the proposal of a visit and the settings.
  !>
  !> @details
  !> The shell (slice_update_mod) walks through a visit list. A visit is one vertex, updated in every walker of the group;
  !> the walkers never share a field, a stream or a Green function, so the group gives the numbers of the single walkers.
  !> - visit_list_t: the vertices in the order of the direction, and the kind of wrap (N_Type of Op_Wrapup / Op_Wrapdo)
  !>   before and after the update. Up 1 and 2, both with the old field; down 2 with the old and 1 with the new field.
  !>   This list is the only place of the update order.
  !> - proposal_t: one visit of nw walkers, from the proposed fields to the decisions. A walker whose proposal was
  !>   dropped by the bare action (Propose_S0) is not active: it draws no decision and keeps its field.
  !> - update_plan_t: the two lists, the settings of the moves and the work arrays of a group. Made once per sweep
  !>   (Plan_updates of slice_update_mod), or by a test with Plan_make.
  !--------------------------------------------------------------------

  Use, intrinsic :: iso_fortran_env, only: int64
  Use model_turn_mod, only: Model_enter, Model_leave
  Use field_state_mod, only: field_view_t
  Use Hamiltonian_main, only: ham, Op_V, host_parallel_safe

  Implicit none
  private

  Type, public :: visit_list_t
     Integer :: kind_before = 0, kind_after = 0
     Integer, allocatable :: vert(:)   !< vertex of visit 1, 2, ...
     Logical, allocatable :: mala(:)   !< the visit is a sequential MALA move (continuous field)
  End Type visit_list_t

  Type, public :: proposal_t
     Complex (Kind=Kind(0.d0)), allocatable :: hs_old(:), hs_new(:)   !< field of the wrap, proposed field
     Complex (Kind=Kind(0.d0)), allocatable :: prev(:)                !< running ratio of a move of several fields
     Complex (Kind=Kind(0.d0)), allocatable :: ratio(:)               !< fermion ratio times prev
     Real    (Kind=Kind(0.d0)), allocatable :: s0(:), t0(:)           !< ratio of the bare action, of the proposal probabilities
     Real    (Kind=Kind(0.d0)), allocatable :: weight(:), draw(:)
     Logical, allocatable :: active(:), accept(:)
   contains
     procedure :: alloc => proposal_alloc
  End Type proposal_t

  !> The visits of one slice in one walker.
  Type, private :: stream_proposal_t
     Complex (Kind=Kind(0.d0)), allocatable :: hs_new(:)
     Real    (Kind=Kind(0.d0)), allocatable :: s0(:), t0(:), draw(:)
     Integer (int64), allocatable :: position(:)                      !< of the stream behind the draw
     Logical, allocatable :: active(:)
  End Type stream_proposal_t

  !> All visits of one slice for a variant that takes them in blocks: element (w,v) is walker w in visit v.
  Type, public :: slice_proposal_t
     Complex (Kind=Kind(0.d0)), allocatable :: hs_new(:,:), ratio(:,:), phase(:,:)   !< phase behind the visit
     Real    (Kind=Kind(0.d0)), allocatable :: s0(:,:), t0(:,:), weight(:,:)
     Real    (Kind=Kind(0.d0)), allocatable :: draw(:,:), compare(:,:)               !< compare: draw, or forced by a replay
     Logical, allocatable :: active(:,:), accept(:,:)
     Type (stream_proposal_t), allocatable :: own(:)                                 !< (w): what walker w draws, in the order of its visits
   contains
     procedure :: alloc => slice_alloc
  End Type slice_proposal_t

  Type, public :: update_plan_t
     Integer :: lo = 1, hi = 0        !< sequential range of vertices, empty for hi < lo
     Logical :: propose_s0 = .false.
     Integer :: n_global_tau = 0, n_global_tau_mala = 0
     Real (Kind=Kind(0.d0)) :: dt_mala_seq = 0.d0, force_mala_seq = 0.d0      !< step and largest force, sequential MALA
     Real (Kind=Kind(0.d0)) :: dt_mala_tau = 0.d0, force_mala_tau = 0.d0      !< the same for global-tau MALA
     Type (visit_list_t) :: up, down
     Type (proposal_t) :: prop
     Logical :: block = .false.       !< the variant takes the visits of a slice in blocks (Local_block)
     Type (slice_proposal_t) :: slice
     Integer, allocatable :: place(:)      !< G of walker w stands behind vertex place(w)
  End Type update_plan_t

  public :: Plan_make, Propose_visit, Propose_slice

  contains

    !> @brief The plan of a group of nw walkers for the sequential range lo..hi. The caller sets the other moves.
    Subroutine Plan_make(plan, nw, lo, hi, propose_s0, sequential_mala)
      Type (update_plan_t), intent(out) :: plan
      Integer, intent(in) :: nw, lo, hi
      Logical, intent(in) :: propose_s0, sequential_mala

      plan%lo = lo
      plan%hi = hi
      plan%propose_s0 = propose_s0
      Call Build_visits(plan%up, lo, hi, +1, sequential_mala)
      Call Build_visits(plan%down, lo, hi, -1, sequential_mala)
      Call plan%prop%alloc(nw)
      Allocate (plan%place(nw))
    End Subroutine Plan_make

    ! The vertices lo..hi in the order of the direction.
    Subroutine Build_visits(list, lo, hi, dir, sequential_mala)
      Type (visit_list_t), intent(inout) :: list
      Integer, intent(in) :: lo, hi, dir
      Logical, intent(in) :: sequential_mala
      Integer :: v, n

      n = max(hi-lo+1, 0)
      Allocate (list%vert(n), list%mala(n))
      Do v = 1, n
         list%vert(v) = merge(lo+v-1, hi-v+1, dir == 1)
         list%mala(v) = sequential_mala .and. Op_V(list%vert(v),1)%type == 3
      Enddo
      list%kind_before = merge(1, 2, dir == 1)
      list%kind_after  = merge(2, 1, dir == 1)
    End Subroutine Build_visits

    Subroutine proposal_alloc(this, nw)
      Class (proposal_t), intent(inout) :: this
      Integer, intent(in) :: nw

      Allocate (this%hs_old(nw), this%hs_new(nw), this%prev(nw), this%ratio(nw), this%s0(nw), this%t0(nw), &
           &    this%weight(nw), this%draw(nw), this%active(nw), this%accept(nw))
      this%active = .true.
      this%accept = .false.
      this%prev = cmplx(1.d0, 0.d0, kind(0.d0))
    End Subroutine proposal_alloc

    !> @brief The single flip of vertex n on slice nt, for every walker from its own fields and stream.
    !> @details Order of the draws of a walker: the flip, then one number for the proposal. The decision draws the next
    !> one (Upgrade2). Without propose_s0 every proposal is made; its number is drawn all the same.
    Subroutine Propose_visit(lanes, n, nt, propose_s0, prop)
      Type (field_view_t), intent(in) :: lanes(:)
      Integer, intent(in) :: n, nt
      Logical, intent(in) :: propose_s0
      Type (proposal_t), intent(inout) :: prop
      Real (Kind=Kind(0.d0)) :: u
      Integer :: w

      Do w = 1, size(lanes)
         Call draw_proposal(lanes(w), n, nt, prop%hs_new(w), u)
         prop%s0(w) = bare_ratio(lanes(w), n, nt, prop%hs_new(w))
         Call judge_proposal(propose_s0, n, prop%s0(w), u, prop%active(w), prop%t0(w))
         prop%prev(w) = cmplx(1.d0, 0.d0, kind(0.d0))
      Enddo
    End Subroutine Propose_visit

    !> @brief The two draws of a proposal: the new field and the number that Propose_S0 compares.
    Subroutine draw_proposal(lane, n, nt, hs_new, u)
      Type (field_view_t), intent(in) :: lane
      Integer, intent(in) :: n, nt
      Complex (Kind=Kind(0.d0)), intent(out) :: hs_new
      Real (Kind=Kind(0.d0)), intent(out) :: u
      hs_new = lane%sigma%flip(n, nt, lane%rng)
      u = lane%rng%uniform()
    End Subroutine draw_proposal

    !> @brief The ratio of the bare action.
    Real (Kind=Kind(0.d0)) Function bare_ratio(lane, n, nt, hs_new)
      Type (field_view_t), intent(in) :: lane
      Integer, intent(in) :: n, nt
      Complex (Kind=Kind(0.d0)), intent(in) :: hs_new
      Call Model_enter()
      bare_ratio = ham%S0(lane%sigma, n, nt, hs_new)
      Call Model_leave()
    End Function bare_ratio

    !> @brief Is the proposal made, and with which ratio of the proposal probabilities?
    Subroutine judge_proposal(propose_s0, n, s0, u, active, t0)
      Logical, intent(in) :: propose_s0
      Integer, intent(in) :: n
      Real (Kind=Kind(0.d0)), intent(in) :: s0, u
      Logical, intent(out) :: active
      Real (Kind=Kind(0.d0)), intent(out) :: t0
      Real (Kind=Kind(0.d0)) :: T0_proposal
      T0_proposal = 1.5D0
      t0 = 1.D0
      If (propose_s0 .and. Op_V(n,1)%type == 1) then
         T0_proposal = 1.d0 - 1.d0/(1.d0+s0)
         t0 = 1.d0/s0
      Endif
      active = T0_proposal > u
    End Subroutine judge_proposal

    Subroutine slice_alloc(this, nw, nv)
      Class (slice_proposal_t), intent(inout) :: this
      Integer, intent(in) :: nw, nv
      Integer :: w

      Allocate (this%hs_new(nw,nv), this%ratio(nw,nv), this%phase(nw,nv), this%s0(nw,nv), this%t0(nw,nv), &
           &    this%weight(nw,nv), this%draw(nw,nv), this%compare(nw,nv), this%active(nw,nv), this%accept(nw,nv))
      this%draw = 0.d0
      this%compare = 0.d0
      Allocate (this%own(nw))
      Do w = 1, nw
         Allocate (this%own(w)%hs_new(nv), this%own(w)%s0(nv), this%own(w)%t0(nv), this%own(w)%draw(nv), this%own(w)%active(nv), &
              & this%own(w)%position(nv))
      Enddo
    End Subroutine slice_alloc

    !> @brief The proposals of all visits of a slice before the first decision.
    !> @details Each walker draws in the order of the single visits: proposal of visit v, its decision, proposal of v+1.
    !> The proposals are those of the single visits only if the bare action of a vertex does not see the other fields of
    !> the slice (S0_slice_local); the variant checks this before it asks for blocks. The walkers draw in parallel, each
    !> from its own stream. S0 is a procedure of the model: in parallel only if the model allows it (host_parallel_safe).
    Subroutine Propose_slice(lanes, list, nt, propose_s0, slice)
      Use replay_mod, only: replay_mode, Replay_force, REPLAY_LOCAL
      Type (field_view_t), intent(in) :: lanes(:)
      Type (visit_list_t), intent(in) :: list
      Integer, intent(in) :: nt
      Logical, intent(in) :: propose_s0
      Type (slice_proposal_t), intent(inout) :: slice
      Integer :: v, w, nw

      nw = size(lanes)
      If (host_parallel_safe .or. propose_s0) then
         !$omp parallel do schedule(static) if(host_parallel_safe .and. nw > 1)
         Do w = 1, nw
            Call walker(w, .true., .true.)
         Enddo
         !$omp end parallel do
      else                                            ! what is drawn does not depend on S0: every proposal is made
         !$omp parallel do schedule(static) if(nw > 1)
         Do w = 1, nw
            Call walker(w, .true., .false.)
         Enddo
         !$omp end parallel do
         Do w = 1, nw
            Call walker(w, .false., .true.)
         Enddo
      Endif
      Do v = 1, size(list%vert)
         Do w = 1, nw
            slice%hs_new(w,v) = slice%own(w)%hs_new(v)
            slice%s0(w,v) = slice%own(w)%s0(v)
            slice%t0(w,v) = slice%own(w)%t0(v)
            slice%active(w,v) = slice%own(w)%active(v)
            If (.not. slice%active(w,v)) cycle
            slice%draw(w,v) = slice%own(w)%draw(v)
            slice%compare(w,v) = slice%draw(w,v)
         Enddo
      Enddo
      If (replay_mode == 0) Return
      Do w = 1, nw
         Do v = 1, size(list%vert)
            If (slice%active(w,v)) Call Replay_force(lanes(w)%report, REPLAY_LOCAL, slice%compare(w,v), slice%own(w)%position(v))
         Enddo
      Enddo
    Contains
      Subroutine walker(w, draws, action)
        Integer, intent(in) :: w
        Logical, intent(in) :: draws, action
        Real (Kind=Kind(0.d0)) :: u
        Integer :: v
        Associate (p => slice%own(w), lane => lanes(w))
          Do v = 1, size(list%vert)
             u = 0.d0
             If (draws) Call draw_proposal(lane, list%vert(v), nt, p%hs_new(v), u)
             If (action) p%s0(v) = bare_ratio(lane, list%vert(v), nt, p%hs_new(v))
             If (.not. draws) cycle
             Call judge_proposal(propose_s0, list%vert(v), p%s0(v), u, p%active(v), p%t0(v))
             If (.not. p%active(v)) cycle
             p%draw(v) = lane%rng%uniform()
             p%position(v) = lane%rng%position()
          Enddo
        End associate
      End Subroutine walker
    End Subroutine Propose_slice

End Module visit_mod
