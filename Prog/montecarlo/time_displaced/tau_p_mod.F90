!  Copyright (C) 2016 - 2022 The ALF project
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
!> Host numerics of the time-displaced walk of the projector code: start, displacement zero, and the recomputation at a
!> stabilisation slice. The order of the walk is in Tau_walk (tau_m_mod).
!--------------------------------------------------------------------

     Module Tau_p_mod
       Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map
       Use UDV_State_mod, only: UDV_State
       Use time_displaced_mod, only: Tau_workspace, tau_check_t
       Use cgr1_mod, only: cgrp, CGR_workspace
       Use MyMats, only: MMULT, COMPARE
       Use wrapur_mod, only: WRAPUR
       Implicit none
       Private
       Public :: Tau_p_begin, Tau_p_open, Tau_p_refresh

     Contains

!> @brief Start of the walk: GTT = GR and the right propagation udvr, both on the first slice of the walk.
       SUBROUTINE Tau_p_begin(work, udvr, GR)
         Type(Tau_workspace), intent(inout) :: work
         Class(UDV_State), intent(in) :: udvr(:)
         Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
         Integer :: nf_eff

         Call work%reset(Ndim,N_FL,N_FL_eff,.true.)
         Do nf_eff=1,N_FL_eff
            Call work%right(nf_eff)%assign(udvr(nf_eff))
         enddo
         work%GTT = GR
       END SUBROUTINE Tau_p_begin

!> @brief Displacement zero: G00 = GT0 = GTT, G0T = GTT - 1.
       SUBROUTINE Tau_p_open(work)
         Type(Tau_workspace), intent(inout) :: work
         Integer :: nf_eff, nf, I

         work%GRUPB = work%GTT
         do nf_eff=1,N_FL_eff
            nf=Calc_Fl_map(nf_eff)
            do I=1,Ndim
               work%GRUPB(I,I,nf)=work%GRUPB(I,I,nf)-1.d0
            enddo
         enddo
         work%G00 = work%GTT
         work%GT0 = work%GTT
         work%G0T = work%GRUPB
       END SUBROUTINE Tau_p_open

!--------------------------------------------------------------------
!> @brief
!> Recomputation at a stabilisation slice: right propagation from slice ntst to nt1, Green function G of slice nt1 from
!> it and the stored left state udvst(nst), comparison with the propagated GTT, GTT = G.
!> @param[in]  displaced  GT0 and G0T are needed on later slices: GT0 = G GT0, G0T = G0T (1 - G)
!> @param[out] chk        chk(nf): difference of the propagated and the recomputed Green function
!--------------------------------------------------------------------
       SUBROUTINE Tau_p_refresh(work, solver, nsigma, udvst, nst, ntst, nt1, displaced, chk)
         Use Fields_mod, only: Fields
         Type(Tau_workspace), intent(inout) :: work
         Type(CGR_workspace), intent(inout) :: solver
         Type(Fields), intent(in) :: nsigma
         Class(UDV_State), intent(in) :: udvst(:,:)
         Integer, intent(in) :: nst, ntst, nt1
         Logical, intent(in) :: displaced
         Type(tau_check_t), intent(inout) :: chk(:)
         Complex (Kind=Kind(0.d0)) :: DetZ
         Integer :: nf_eff, nf, I

         Call work%require_active()
         Call Wrapur(nsigma, ntst, nt1, work%right)
         do nf_eff=1,N_FL_eff
            nf=Calc_Fl_map(nf_eff)
            CALL CGRP(DetZ, work%GRUP(:,:,nf), work%right(nf_eff), udvst(nst,nf_eff), solver)
         enddo
         do nf_eff=1,N_FL_eff
            nf=Calc_Fl_map(nf_eff)
            Call COMPARE(work%GTT(:,:,nf), work%GRUP(:,:,nf), chk(nf)%xmax, chk(nf)%xmean)
         enddo
         work%GTT = work%GRUP
         If (.not. displaced) Return

         work%GRUPB = -work%GRUP
         do nf_eff=1,N_FL_eff
            nf=Calc_Fl_map(nf_eff)
            do I=1,Ndim
               work%GRUPB(I,I,nf)=work%GRUPB(I,I,nf)+1.d0
            enddo
         enddo
         do nf_eff=1,N_FL_eff
            nf=Calc_Fl_map(nf_eff)
            CALL MMULT(work%TEMP,work%GRUP(:,:,nf),work%GT0(:,:,nf))
            work%GT0(:,:,nf) = work%TEMP
            CALL MMULT(work%TEMP,work%G0T(:,:,nf),work%GRUPB(:,:,nf))
            work%G0T(:,:,nf) = work%TEMP
         enddo
       END SUBROUTINE Tau_p_refresh

     End Module Tau_p_mod
