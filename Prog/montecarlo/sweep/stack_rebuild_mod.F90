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

Module stack_rebuild_mod

  !--------------------------------------------------------------------
  !> @brief The UDV stack of a walker from scratch: left propagation from Ltrot down to 0 with a stored state at every
  !> stabilisation slice, and the Green function and phase on slice 0 that follow from it.
  !> @details Needed at the start of a run, after a change of Nwrap and after moves that change fields on all slices.
  !> Takes plain data of one walker and stands below qmc_walker_mod, so that the global moves, the continuous updates and
  !> tempering can call it instead of their own copies (luisthremer/ALF#465).
  !--------------------------------------------------------------------

  Use Fields_mod, only: Fields
  Use UDV_State_mod, only: UDV_State
  Use Hamiltonian_main, only: N_FL_eff, Calc_Fl_map, Projector, WF_L, WF_R
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR, CGR_workspace
  Use weight_phase_mod, only: Assemble_phase

  Implicit none
  private

  public :: Reset_udv, Rebuild_stack, Rebuild_green

  contains

    !--------------------------------------------------------------------
    !> @brief
    !> Resets the UDV states udv(1:N_FL_eff) of one side ('l' or 'r') to the
    !> start of a propagation: the identity, or the trial wave function
    !> (WF_L for 'l', WF_R for 'r') in the projector code.
    !> udv is walker%udvl, walker%udvr or a storage column walker%udvst(n,:).
    !--------------------------------------------------------------------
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

    !> @brief Left propagation from Ltrot down to slice 0, stored at every stabilisation slice.
    !> @param stab_nt  stabilisation slices, stab_nt(0) = 0 to stab_nt(NSTM) = Ltrot
    !> @param udvl     out: left propagation down to slice 0
    !> @param udvst    out: stored left propagations, udvst(NSTM,:) is the start of the propagation
    Subroutine Rebuild_stack(sigma, stab_nt, udvl, udvst)
      Type (Fields), intent(in) :: sigma
      Integer, allocatable, intent(in) :: stab_nt(:)      ! allocatable: keeps the lower bound 0
      Class (UDV_State), allocatable, intent(inout) :: udvl(:), udvst(:,:)
      Integer :: nst, nf_eff

      Call Reset_udv(udvl, 'l')
      Call Reset_udv(udvst(size(udvst,1),:), 'l')
      Do nst = size(udvst,1)-1, 1, -1
         Call WRAPUL(sigma, stab_nt(nst+1), stab_nt(nst), udvl)
         Do nf_eff = 1, N_FL_eff
            ! Invoke the defined assignment directly. Generic assignment of these
            ! class components can produce an invalid temporary on GNU 16.
            Call udvst(nst, nf_eff)%assign(udvl(nf_eff))
         Enddo
      Enddo
      Call WRAPUL(sigma, stab_nt(1), 0, udvl)
    end Subroutine Rebuild_stack

    !> @brief Green function and phase on slice 0 from udvr (at its start) and udvl of Rebuild_stack.
    !> @details No precision check: there is no propagated Green function to compare with.
    Subroutine Rebuild_green(sigma, udvr, udvl, cgr_work, gr, phase_array, phase)
      Type (Fields), intent(in) :: sigma
      Class (UDV_State), intent(in) :: udvr(:), udvl(:)
      Type (CGR_workspace), intent(inout) :: cgr_work
      Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: gr(:,:,:)
      Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(:)
      Complex (Kind=Kind(0.d0)), intent(out) :: phase
      Integer :: nf, nf_eff

      phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
      Do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         Call CGR(phase_array(nf), 1, gr(:,:,nf), udvr(nf_eff), udvl(nf_eff), cgr_work)
      Enddo
      Call Assemble_phase(sigma, phase_array, phase)
    end Subroutine Rebuild_green

end Module stack_rebuild_mod
