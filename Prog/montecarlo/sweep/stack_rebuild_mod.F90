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
!> Host variants of the operations on the whole stack (slot langevin_forces, see slot_forces_mod).
module stack_rebuild_mod
  Use UDV_State_mod, only: UDV_State
  Use field_state_mod, only: field_view_t
  Use Hamiltonian_main, only: N_FL_eff, Calc_Fl_map, Projector, WF_L, WF_R, Ndim, Ltrot, Op_V
  Use Control, only: Control_G_deviation
  Use wrapul_mod, only: WRAPUL
  Use wrapur_mod, only: WRAPUR
  Use cgr1_mod, only: CGR
  Use weight_phase_mod, only: g_check_t
  Use slot_forces_mod, only: stack_t
  Use Operator_mod, only: Op_Wrapup
  Use accelerate_mod, only: Propagate_slice
  Implicit none
  private

  public :: Reset_udv, Rebuild_left, Stack_rebuild_host, Stack_start_host, Stack_refresh_host, Force_slice_host, Vertex_overlap

  contains

    !> @brief Back to the start of a side: the identity or the trial wave function.
    Subroutine Reset_udv(udv, side)
      Class (UDV_State), Dimension(:), intent(inout) :: udv
      Character (len=1),               intent(in)    :: side
      Integer :: nf, nf_eff
      do nf_eff = 1,N_FL_eff
         nf=Calc_Fl_map(nf_eff)
         if (Projector) then
            if (side == 'r') then
               CALL udv(nf_eff)%reset('r',WF_R(nf)%P)
            else
               CALL udv(nf_eff)%reset('l',WF_L(nf)%P)
            endif
         else
            CALL udv(nf_eff)%reset(side)
         endif
      enddo
    end Subroutine Reset_udv

    !> @brief The left stack from the fields: storage at every stabilisation slice, working state at slice 0.
    Subroutine Rebuild_left(lane, stack)
      Type (field_view_t), intent(in) :: lane
      Type (stack_t), intent(inout) :: stack
      Integer :: nst, nstm, nf_eff
      nstm = size(stack%udvst,1)
      Call Reset_udv(stack%udvl, 'l')
      Call Reset_udv(stack%udvst(nstm,:), 'l')
      Do nst = nstm-1, 1, -1
         Call WRAPUL(lane%sigma, stack%stab_nt(nst+1), stack%stab_nt(nst), stack%udvl)
         Do nf_eff = 1, N_FL_eff
            Call stack%udvst(nst, nf_eff)%assign(stack%udvl(nf_eff))
         Enddo
      Enddo
      Call WRAPUL(lane%sigma, stack%stab_nt(1), 0, stack%udvl)
    end Subroutine Rebuild_left

    Subroutine Stack_rebuild_host(lanes, stacks, G, n, nfl, nw, keep_left, phase_array)
      Type (field_view_t), intent(in) :: lanes(:)
      Type (stack_t), intent(inout) :: stacks(:)
      Integer, intent(in) :: n, nfl, nw
      Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
      Logical, intent(in) :: keep_left
      Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(nfl,nw)
      Integer :: nf, nf_eff, w

      phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
      Do w = 1, nw
         If (.not. keep_left) Call Rebuild_left(lanes(w), stacks(w))
         Call Reset_udv(stacks(w)%udvr, 'r')
         Do nf_eff = 1, N_FL_eff
            nf = Calc_Fl_map(nf_eff)
            Call CGR(phase_array(nf,w), 1, G(:,:,nf,w), stacks(w)%udvr(nf_eff), stacks(w)%udvl(nf_eff), stacks(w)%solver)
         Enddo
      Enddo
    end Subroutine Stack_rebuild_host

    Subroutine Stack_start_host(lanes, stacks)
      Type (field_view_t), intent(in) :: lanes(:)
      Type (stack_t), intent(inout) :: stacks(:)
      Integer :: w
      Do w = 1, size(lanes)
         Call Reset_udv(stacks(w)%udvr, 'r')
      Enddo
    end Subroutine Stack_start_host

    Subroutine Stack_refresh_host(lanes, stacks, nst, G, n, nfl, nw, phase_array, chk)
      Type (field_view_t), intent(in) :: lanes(:)
      Type (stack_t), intent(inout) :: stacks(:)
      Integer, intent(in) :: nst, n, nfl, nw
      Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
      Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(nfl,nw)
      Type (g_check_t), intent(inout) :: chk(nfl,nw)
      Complex (Kind=Kind(0.d0)), allocatable :: before(:,:)
      Integer :: nf, nf_eff, nvar, w

      Allocate (before(Ndim,Ndim))
      phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
      Do w = 1, nw
         Associate (stack => stacks(w))
         Call WRAPUR(lanes(w)%sigma, stack%stab_nt(nst-1), stack%stab_nt(nst), stack%udvr)
         nvar = merge(2, 1, stack%stab_nt(nst) > Ltrot/2)
         Do nf_eff = 1, N_FL_eff
            nf = Calc_Fl_map(nf_eff)
            Call stack%udvl(nf_eff)%assign(stack%udvst(nst, nf_eff))
            before(:,:) = G(:,:,nf,w)
            Call CGR(phase_array(nf,w), nvar, G(:,:,nf,w), stack%udvr(nf_eff), stack%udvl(nf_eff), stack%solver)
            Call Control_G_deviation(G(:,:,nf,w), before, Ndim, chk(nf,w)%xmax, chk(nf,w)%xsum, chk(nf,w)%n_bad_new, chk(nf,w)%n_bad_old)
         Enddo
         End associate
      Enddo
    end Subroutine Stack_refresh_host

    !> @brief sum_ij O_ij (delta_ij - G_ji) of vertex n for every computed flavour, on the sites of the vertex.
    Subroutine Vertex_overlap(G, n, Z)
      Complex (Kind=Kind(0.d0)), intent(in) :: G(:,:,:)
      Integer, intent(in) :: n
      Complex (Kind=Kind(0.d0)), intent(out) :: Z(:)
      Complex (Kind=Kind(0.d0)) :: Z1
      Integer :: nf, nf_eff, i, j
      Z = cmplx(0.d0,0.d0,Kind(0.d0))
      Do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         do I = 1,size(OP_V(n,nf)%P,1)
            do J = 1,size(OP_V(n,nf)%P,1)
               Z1 =  cmplx(0.d0,0.d0,Kind(0.d0))
               if ( I == J ) Z1 = cmplx(1.d0,0.d0,Kind(0.d0))
               Z(nf)  = Z(nf) +  Op_V(n,nf)%O(I,J) * ( Z1 - G(Op_V(n,nf)%P(J),Op_V(n,nf)%P(I), nf) )
            Enddo
         Enddo
      Enddo
    End Subroutine Vertex_overlap

    Subroutine Force_slice_host(lanes, G, n, nfl, nw, nt, nop, Z)
      Type (field_view_t), intent(in) :: lanes(:)
      Integer, intent(in) :: n, nfl, nw, nt, nop
      Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
      Complex (Kind=Kind(0.d0)), intent(out) :: Z(nfl,nop,nw)
      Integer :: w, v, nf, nf_eff

      Call Propagate_slice(lanes, G, n, nfl, nw, nt, +1)
      Do w = 1, nw
         Do v = 1, nop
            Do nf_eff = 1, N_FL_eff
               nf = Calc_Fl_map(nf_eff)
               Call Op_Wrapup(G(:,:,nf,w), Op_V(v,nf), lanes(w)%sigma%f(v,nt), n, 1, nt)
               Call Op_Wrapup(G(:,:,nf,w), Op_V(v,nf), lanes(w)%sigma%f(v,nt), n, 2, nt)
            Enddo
            Z(:,v,w) = cmplx(0.d0,0.d0,Kind(0.d0))
            If (Op_V(v,1)%type == 3) Call Vertex_overlap(G(:,:,:,w), v, Z(:,v,w))
         Enddo
      Enddo
    End Subroutine Force_slice_host

end Module stack_rebuild_mod
