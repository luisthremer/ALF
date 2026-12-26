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
!> @brief
!> Device variants of the slots local_update, propagate_slice and langevin_forces for a walker group.
!> @details
!> The visits of the sequential range go through the block update (dev_tile_mod). A visit with an explicit G (global tau moves, MALA)
!> is done here on G itself: gather K = 1 + D (1 - G) on the sites of the vertex, its determinant gives the ratio; an accepted visit
!> solves for the correction and adds it. Nothing stays pending between two calls, so a flush has nothing to do.
!> The decision, the random numbers and the phases stay in the shell (upgrade_mod). Matrices never leave the device here.
#ifdef ALF_GPU
Module dev_update_mod
  Use Hamiltonian_main, only: Op_V, Ltrot
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Field_Phi
  Use slot_forces_mod, only: stack_t
  Use weight_phase_mod, only: g_check_t
  Use upgrade_mod, only: Ratio_assemble
  Use vertex_rules_mod, only: Rule_flavour_factor
  Use accelerate_mod, only: LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_SLICE_BEGIN
  Use dev_kernels_mod, only: Ker_visit_scale, Ker_visit_gather, Ker_visit_det, Ker_visit_solve, Ker_visit_columns, Ker_visit_update, Ker_force, Ker_copy, Ker_copy_some
  Use dev_group_mod, only: dev_group_t, model, Dev_find, Dev_begin, Dev_end, Dev_error, Dev_one_vertex, Dev_need, Dev_get_z, Dev_slice_fields, &
       &                   Dev_hop, SL, SR, HOP, HOP_INV, Dev_stage, AT_HOP, AT_WRAP, AT_NONE
  Use dev_stack_mod, only: Dev_reset, Dev_advance, Dev_rebuild_left, Dev_green
  Use dev_tile_mod, only: Dev_wrap_row, Dev_tile_visit, Dev_tile_ratio, Dev_tile_accept, Dev_tile_close
  Implicit none
  Private
  Public :: Dev_wrap, Dev_ratio, Dev_accept, Dev_flush, Dev_force, Dev_store, Dev_recall, Dev_place, Dev_propagate
  Public :: Dev_stack_fill, Dev_stack_rebuild, Dev_stack_start, Dev_stack_refresh, Dev_stack_det, Dev_force_slice

  Integer, parameter :: dp = kind(0.d0)

Contains

  Subroutine Dev_wrap(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: field(nw)
    Logical, intent(in) :: explicit_g
    ! kinds of Dev_one_vertex: 4 e^x U^H, 5 U e^-x, 6 U, 7 U^H
    Integer, parameter :: left(2,2) = reshape([5, 7, 4, 6], [2,2]), right(2,2) = reshape([4, 6, 5, 7], [2,2])   ! (wkind, dir)
    Type (dev_group_t), pointer :: d
    Complex (dp) :: phi(nw)
    Integer :: w0, fe, k, w
    Call Dev_find(lanes, d, w0)
    If (.not. explicit_g) then                     ! the wraps of a sequential visit are made for a whole run of vertices
       If (wkind == merge(1, 2, dir > 0)) Call Dev_tile_visit(d, lanes, G, n_op, nt, dir)
       Return
    Endif
    Call pending(d, w0, G)
    k = merge(2, 1, dir > 0)
    Do w = 1, nw
       phi(w) = Field_Phi(Op_V(n_op,1)%type, field(w))
    Enddo
    If (all(model%vdiag(n_op,:))) then
       If (wkind == 2) Return
       Call Ker_visit_scale(n, nfl, model%nfe, nw, G, model%qmax, model%fl, model%nop, n_op, model%vnp, model%vps, model%ves, &
            & model%vg(1,1,nt), real(dir,dp), phi, size(model%sites), model%sites, size(model%eval), model%eval)
       d%launches = d%launches+1
       Return
    Endif
    Do fe = 1, model%nfe
       If (wkind == 2 .and. model%vdiag(n_op,fe)) cycle
       Call Dev_one_vertex(d, .true., nw, fe, n_op, nt, left(wkind,k), phi, nfl, G(1,1,model%fl(fe),1))
       Call Dev_one_vertex(d, .false., nw, fe, n_op, nt, right(wkind,k), phi, nfl, G(1,1,model%fl(fe),1))
    Enddo
  End Subroutine Dev_wrap

  !> A move that needs the explicit G ends the open run of the block update; G is that of lane w0 of the group.
  Subroutine pending(d, w0, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0
    Complex (dp), intent(inout) :: G(*)
    If (d%tile%run == 0) Return
    If (w0 /= 1) Call Dev_error('a run of visits is open at a call for a part of the group')
    Call Dev_tile_close(d, G)
  End Subroutine pending

  Subroutine Dev_ratio(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: hs_new(nw), prev(nw)
    Complex (dp), intent(out) :: ratio(nw)
    Logical, intent(in) :: explicit_g
    Type (dev_group_t), pointer :: d
    Complex (dp) :: dphi(nw), fl(nfl), z
    Real (dp) :: fl_re, fl_im
    Integer :: w0, w, fe, nfe, q
    Call Dev_find(lanes, d, w0)
    If (.not. explicit_g) then
       Do w = 1, nw
          dphi(w) = Field_Phi(Op_V(n_op,1)%type, hs_new(w)) - lanes(w)%sigma%Phi(n_op,nt)
          fl = 1.d0
          Call Dev_tile_ratio(d, w0+w-1, n_op, nt, dphi(w), fl)
          Call Ratio_assemble(lanes(w)%sigma, n_op, nt, hs_new(w), prev(w), fl, ratio(w))
          Call proposed(lanes(w), n_op, nt, hs_new(w))
       Enddo
       Return
    Endif
    Call pending(d, w0, G)
    Call Dev_begin(d)
    nfe = model%nfe
    q = model%qmax
    Do w = 1, nw
       dphi(w) = Field_Phi(Op_V(n_op,1)%type, hs_new(w)) - lanes(w)%sigma%Phi(n_op,nt)
    Enddo
    Call Ker_visit_gather(n, nfl, nfe, nw, G, q, model%fl, model%nop, n_op, model%vnz, model%vps, model%ves, &
         & model%vg(1,1,nt), dphi, size(model%sites), model%sites, size(model%eval), model%eval, d%K, d%D2)
    Call Ker_visit_det(nfe, nw, q, model%nop, n_op, model%vnz, d%K, d%W, d%vdet)
    Call Dev_get_z(nfe*nw, d%vdet)
    d%launches = d%launches+2
    d%visits = d%visits+1
    Do w = 1, nw
       fl = 1.d0
       Do fe = 1, nfe
          z = exp(dphi(w)*model%vg(n_op,fe,nt)*Op_V(n_op,model%fl(fe))%alpha)
          Call Rule_flavour_factor(real(d%vdet(fe,w),dp), aimag(d%vdet(fe,w)), real(z,dp), aimag(z), fl_re, fl_im)
          fl(model%fl(fe)) = cmplx(fl_re, fl_im, dp)
       Enddo
       Call Ratio_assemble(lanes(w)%sigma, n_op, nt, hs_new(w), prev(w), fl, ratio(w))
       Call proposed(lanes(w), n_op, nt, hs_new(w))
    Enddo
    Call Dev_end()
  End Subroutine Dev_ratio

  !> The proposal that the next Dev_accept may take.
  Subroutine proposed(lane, n_op, nt, hs_new)
    Type (field_view_t), intent(in) :: lane
    Integer, intent(in) :: n_op, nt
    Complex (dp), intent(in) :: hs_new
    lane%updates%vertex = n_op
    lane%updates%slice = nt
    lane%updates%proposed = hs_new
    lane%updates%valid = .true.
  End Subroutine proposed

  Subroutine Dev_accept(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: hs_new(nw)
    Logical, intent(in) :: acc(nw), explicit_g
    Type (dev_group_t), pointer :: d
    Integer :: w0, w, nfe, q, yes(nw)
    Do w = 1, nw
       Associate (work => lanes(w)%updates)
         If (.not. work%valid .or. work%vertex /= n_op .or. work%slice /= nt .or. work%proposed /= hs_new(w)) &
              & Call Dev_error('decision without its proposal')
         work%valid = .false.
       End associate
       yes(w) = merge(1, 0, acc(w))
       If (acc(w)) lanes(w)%sigma%f(n_op,nt) = hs_new(w)
    Enddo
    If (.not. any(acc)) Return
    Call Dev_find(lanes, d, w0)
    If (.not. explicit_g) then
       Do w = 1, nw
          If (acc(w)) Call Dev_tile_accept(d, w0+w-1, n_op)
       Enddo
       Return
    Endif
    Call Dev_begin(d)
    nfe = model%nfe
    q = model%qmax
    Call Ker_visit_solve(nfe, nw, q, model%nop, n_op, model%vnz, d%D2, d%K, d%W, d%C2)
    Call Ker_visit_columns(n, nfl, nfe, nw, G, q, model%fl, model%nop, n_op, model%vnz, model%vps, size(model%sites), &
         & model%sites, d%C2, d%X, d%Y)
    Call Ker_visit_update(n, nfl, nfe, nw, yes, G, q, model%fl, model%nop, n_op, model%vnz, d%X, d%Y)
    d%launches = d%launches+3
    Call Dev_end()
  End Subroutine Dev_accept

  Subroutine Dev_flush(lanes, G, n, nfl, nw, point)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, point
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), pointer, contiguous :: GS(:,:,:,:)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    If (point /= LOCAL_SLICE_BEGIN) Call pending(d, w0, G)
    If (point == LOCAL_G_SAVE) Call Dev_store(lanes, G, n, nfl, nw, GS)
    If (point == LOCAL_G_RESTORE) Call Dev_recall(lanes, G, n, nfl, nw, spread(.true., 1, nw))
  End Subroutine Dev_flush

  Subroutine Dev_store(lanes, G, n, nfl, nw, GS)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw
    Complex (dp), intent(in) :: G(n, n, nfl, nw)
    Complex (dp), pointer, contiguous, intent(out) :: GS(:,:,:,:)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    Call Dev_need(d, 'store')
    GS => d%Gst(:,:,:,w0:w0+nw-1)
    Call Ker_copy(size(G), G, GS)
    d%launches = d%launches+1
  End Subroutine Dev_store

  Subroutine Dev_recall(lanes, G, n, nfl, nw, which)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Logical, intent(in) :: which(nw)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    If (.not. allocated(d%Gst)) Call Dev_error('G is called back before it was stored')
    Call Ker_copy_some(n*n*nfl, nw, merge(1, 0, which), d%Gst(1,1,1,w0), G)
    d%launches = d%launches+1
  End Subroutine Dev_recall

  Subroutine Dev_force(lanes, G, n, nfl, nw, n_op, Z)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op
    Complex (dp), intent(in) :: G(n, n, nfl, nw)
    Complex (dp), intent(out) :: Z(nfl,nw)
    Type (dev_group_t), pointer :: d
    Integer :: w0, fe
    Call Dev_find(lanes, d, w0)
    Call Ker_force(n, nfl, model%nfe, nw, G, model%fl, model%nop, n_op, n_op, n_op, n_op, model%vnp, model%vps, model%vus, size(model%sites), &
         & model%sites, size(model%omat), model%omat, d%force)
    d%launches = d%launches+1
    Z = 0.d0
    Call hand_out(model%nfe, nw, d%force, nfl, Z)
  End Subroutine Dev_force

  !> The forces of one vertex, stored without gaps, from the device to their flavours.
  Subroutine hand_out(nfe, nw, F_, nfl, Z)
    Integer, intent(in) :: nfe, nw, nfl
    Complex (dp), intent(inout) :: F_(nfe,nw), Z(nfl,nw)
    Integer :: fe
    Call Dev_get_z(nfe*nw, F_)
    Do fe = 1, nfe
       Z(model%fl(fe),:) = F_(fe,:)
    Enddo
  End Subroutine hand_out

  !> @brief G from behind vertex m to behind vertex m1 of slice nt, in one step.
  Subroutine Dev_place(lanes, G, n, nfl, nw, m, m1, nt)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, m, m1, nt
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Type (dev_group_t), pointer :: d
    Integer :: w0, n1, n2
    If (m == m1) Return
    Call Dev_find(lanes, d, w0)
    Call pending(d, w0, G)
    n1 = min(m, m1)+1
    n2 = max(m, m1)
    Call Dev_begin(d)
    Call Dev_stage(d, AT_WRAP)
    Call Dev_slice_fields(d, w0, lanes, nt)
    Call Dev_wrap_row(d, w0, nw, G, n1, n2, model%apart(n2) <= n1 .and. all(model%vdiag(n1:n2,:)), nt, m1 > m)
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_place

  Subroutine Dev_propagate(lanes, G, n, nfl, nw, t, dir)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, t, dir
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Type (dev_group_t), pointer :: d
    Integer :: w0, fe
    Call Dev_find(lanes, d, w0)
    Call Dev_begin(d)
    Call Dev_stage(d, AT_HOP)
    Do fe = 1, model%nfe
       If (dir > 0) then
          Call Dev_hop(d, nw, fe, HOP, t, HOP_INV, t, n, nfl, G(1,1,model%fl(fe),1), d%a)
       else
          Call Dev_hop(d, nw, fe, HOP_INV, t, HOP, t, n, nfl, G(1,1,model%fl(fe),1), d%a)
       Endif
    Enddo
    d%slices = d%slices+1
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_propagate

  ! ---- the whole stack ------------------------------------------------------------------------------------------------------

  !> @brief The left stack of all lanes of a group at once, at the start of a run. The first Dev_stack_rebuild of a lane uses it.
  Subroutine Dev_stack_fill(lanes)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    Call Dev_rebuild_left(d, w0, lanes)
    d%filled(w0:w0+size(lanes)-1) = .true.
  End Subroutine Dev_stack_fill

  Subroutine Dev_stack_rebuild(lanes, stacks, G, n, nfl, nw, keep_left, phase_array)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (stack_t), intent(inout) :: stacks(:)
    Integer, intent(in) :: n, nfl, nw
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Logical, intent(in) :: keep_left
    Complex (dp), intent(inout) :: phase_array(nfl,nw)
    Type (dev_group_t), pointer :: d
    Type (g_check_t) :: chk(nfl,nw)
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    If (.not. (keep_left .or. all(d%filled(w0:w0+nw-1)))) Call Dev_rebuild_left(d, w0, lanes)
    d%filled(w0:w0+nw-1) = .false.
    Call Dev_reset(d, w0, nw, SR)
    Call new_green(d, w0, 0, G, nfl, nw, phase_array, chk)
  End Subroutine Dev_stack_rebuild

  Subroutine new_green(d, w0, stored, G, nfl, nw, phase_array, chk)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, stored, nfl, nw
    Complex (dp), intent(inout) :: G(model%n,model%n,nfl,nw)
    Complex (dp), intent(inout) :: phase_array(nfl,nw)
    Type (g_check_t), intent(inout) :: chk(nfl,nw)
    Complex (dp) :: phase(model%nfe,nw)
    Real (dp) :: logdet(model%nfe,nw), check(4,model%nfe,nw)
    Integer :: fe, nf, w
    Call Dev_green(d, w0, nw, SR, stored, .true., G, phase, logdet, check)
    phase_array = 1.d0
    Do w = 1, nw
       Do fe = 1, model%nfe
          nf = model%fl(fe)
          phase_array(nf,w) = phase(fe,w)
          chk(nf,w) = g_check_t(check(1,fe,w), check(2,fe,w), nint(check(3,fe,w)), nint(check(4,fe,w)))
       Enddo
    Enddo
  End Subroutine new_green

  Subroutine Dev_stack_start(lanes, stacks)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (stack_t), intent(inout) :: stacks(:)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    Call Dev_reset(d, w0, size(lanes), SR)
  End Subroutine Dev_stack_start

  Subroutine Dev_stack_refresh(lanes, stacks, nst, G, n, nfl, nw, phase_array, chk)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (stack_t), intent(inout) :: stacks(:)
    Integer, intent(in) :: nst, n, nfl, nw
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(inout) :: phase_array(nfl,nw)
    Type (g_check_t), intent(inout) :: chk(nfl,nw)
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    Call Dev_advance(d, w0, lanes, SR, d%stab_nt(nst-1), d%stab_nt(nst))
    Call new_green(d, w0, nst, G, nfl, nw, phase_array, chk)
  End Subroutine Dev_stack_refresh

  !> The right side is at its start here: G at slice 0 has the determinant of the configuration.
  Subroutine Dev_stack_det(lanes, stacks, rebuild, phase_det, det_vec)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (stack_t), intent(inout) :: stacks(:)
    Logical, intent(in) :: rebuild
    Complex (dp), intent(inout) :: phase_det(:,:)
    Real (dp), intent(inout) :: det_vec(:,:,:)
    Type (dev_group_t), pointer :: d
    Complex (dp) :: phase(model%nfe,size(lanes)), none(1)
    Real (dp) :: logdet(model%nfe,size(lanes)), check(4,model%nfe,size(lanes))
    Integer :: w0, nw, w, fe
    nw = size(lanes)
    Call Dev_find(lanes, d, w0)
    If (rebuild) Call Dev_rebuild_left(d, w0, lanes)
    Call Dev_reset(d, w0, nw, SR)
    Call Dev_green(d, w0, nw, SR, 0, .false., none, phase, logdet, check)
    Do w = 1, nw
       Do fe = 1, model%nfe
          phase_det(fe,w) = phase(fe,w)
          det_vec(:,fe,w) = 0.d0
          det_vec(1,fe,w) = logdet(fe,w)
       Enddo
    Enddo
  End Subroutine Dev_stack_det

  Subroutine Dev_force_slice(lanes, G, n, nfl, nw, nt, nop, Z)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, nop
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(out) :: Z(nfl,nop,nw)
    Type (dev_group_t), pointer :: d
    Integer :: v1, v2, fe, w0, w
    Call Dev_propagate(lanes, G, n, nfl, nw, nt, +1)
    Z = 0.d0
    If (nop == 0) Return
    Call Dev_find(lanes, d, w0)
    Call Dev_begin(d)
    Call Dev_stage(d, AT_WRAP)
    ! A later vertex on other sites leaves the block of G that a force needs as it is: one kernel for a whole row of vertices.
    v1 = 1
    Do while (v1 <= nop)
       v2 = v1
       Do while (v2 < nop)
          If (model%apart(v2+1) > v1) exit
          v2 = v2+1
       Enddo
       Call Dev_slice_fields(d, w0, lanes, nt)
       Call Dev_wrap_row(d, w0, nw, G, v1, v2, all(model%vdiag(v1:v2,:)), nt, .true.)
       Call Ker_force(n, nfl, model%nfe, nw, G, model%fl, nop, v1, v2, 1, nop, model%vnp, model%vps, model%vus, size(model%sites), &
            & model%sites, size(model%omat), model%omat, d%force)
       d%launches = d%launches+1
       v1 = v2+1
    Enddo
    Call Dev_get_z(size(d%force,1)*nop*nw, d%force)
    Do w = 1, nw
       Do v1 = 1, nop
          If (Op_V(v1,1)%type /= 3) cycle
          Do fe = 1, model%nfe
             Z(model%fl(fe),v1,w) = d%force(fe,v1,w)
          Enddo
       Enddo
    Enddo
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_force_slice

End Module dev_update_mod
#endif
