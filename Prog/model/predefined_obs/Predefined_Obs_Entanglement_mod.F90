!  Copyright (C) 2016 - 2023 The ALF project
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
!>
!> @brief
!> Predefined entanglement observables (Renyi entropy, mutual information).
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_Entanglement

      Use Observables, only: Obser_Vec
      Use entanglement_mod, only: Calc_Mutual_Inf_indep, Calc_Mutual_Inf_gen_fl, Calc_Mutual_Inf_gen_all, &
           &                      Calc_Renyi_Ent_indep,  Calc_Renyi_Ent_gen_fl,  Calc_Renyi_Ent_gen_all

      Implicit none

      
      INTERFACE Predefined_Obs_scal_Renyi_Ent
        MODULE PROCEDURE Predefined_Obs_scal_Renyi_Ent_gen_all, Predefined_Obs_scal_Renyi_Ent_indep, &
        & Predefined_Obs_scal_Renyi_Ent_gen_fl
      END INTERFACE
      INTERFACE Predefined_Obs_scal_Mutual_Inf
        MODULE PROCEDURE Predefined_Obs_scal_Mutual_Inf_indep, Predefined_Obs_scal_Mutual_Inf_gen_fl, &
        & Predefined_Obs_scal_Mutual_Inf_gen_all
      END INTERFACE


    contains
      Subroutine Predefined_Obs_scal_Renyi_Ent_indep(GRC, List, Nsites, N_SUN, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:), INTENT(IN)     :: List
        Integer, INTENT(IN)                   :: Nsites, N_SUN
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi

        Renyi = Calc_Renyi_Ent_indep(GRC, List, Nsites, N_SUN)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Renyi_Ent_indep
      
      Subroutine Predefined_Obs_scal_Renyi_Ent_gen_fl(GRC, List, Nsites, N_SUN, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:,:), INTENT(IN)   :: List
        Integer, Dimension(:), INTENT(IN)     :: Nsites, N_SUN
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi

        Renyi = Calc_Renyi_Ent_gen_fl(GRC, List, Nsites, N_SUN)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Renyi_Ent_gen_fl
      
      Subroutine Predefined_Obs_scal_Renyi_Ent_gen_all(GRC, List, Nsites, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:,:,:), INTENT(IN)   :: List
        Integer, Dimension(:,:), INTENT(IN)     :: Nsites
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi

        Renyi = Calc_Renyi_Ent_gen_all(GRC, List, Nsites)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Renyi_Ent_gen_all
      
      Subroutine Predefined_Obs_scal_Mutual_Inf_indep(GRC, List_A, Nsites_A, List_B, Nsites_B, N_SUN, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:), INTENT(IN)     :: List_A, List_B
        Integer, INTENT(IN)                   :: Nsites_A ,Nsites_B, N_SUN
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi_A, Renyi_B, Renyi_AB

        call Calc_Mutual_Inf_indep(GRC, List_A, Nsites_A, List_B, Nsites_B, N_SUN, Renyi_A, Renyi_B, Renyi_AB)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi_A* ZP*ZS
        Obs%Obs_vec(2)   = Obs%Obs_vec(2) + Renyi_B* ZP*ZS
        Obs%Obs_vec(3)   = Obs%Obs_vec(3) + Renyi_AB* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Mutual_Inf_indep
      
      Subroutine Predefined_Obs_scal_Mutual_Inf_gen_fl(GRC, List_A, Nsites_A, List_B, Nsites_B, N_SUN, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:,:), INTENT(IN)   :: List_A, List_B
        Integer, Dimension(:), INTENT(IN)     :: Nsites_A ,Nsites_B, N_SUN
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi_A, Renyi_B, Renyi_AB

        call Calc_Mutual_Inf_gen_fl(GRC, List_A, Nsites_A, List_B, Nsites_B, N_SUN, Renyi_A, Renyi_B, Renyi_AB)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi_A* ZP*ZS
        Obs%Obs_vec(2)   = Obs%Obs_vec(2) + Renyi_B* ZP*ZS
        Obs%Obs_vec(3)   = Obs%Obs_vec(3) + Renyi_AB* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Mutual_Inf_gen_fl
      
      Subroutine Predefined_Obs_scal_Mutual_Inf_gen_all(GRC, List_A, Nsites_A, List_B, Nsites_B, ZS, ZP, Obs )

        Implicit none
        Integer, Dimension(:,:,:), INTENT(IN)   :: List_A, List_B
        Integer, Dimension(:,:), INTENT(IN)     :: Nsites_A ,Nsites_B
        Complex (kind=kind(0.d0)), INTENT(IN) :: GRC(:,:,:), ZS, ZP
        Type (Obser_Vec),    Intent(inout)   :: Obs
        
        Complex (kind=kind(0.d0))  :: Renyi_A, Renyi_B, Renyi_AB

        call Calc_Mutual_Inf_gen_all(GRC, List_A, Nsites_A, List_B, Nsites_B, Renyi_A, Renyi_B, Renyi_AB)
        
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        Obs%Obs_vec(1)   = Obs%Obs_vec(1) + Renyi_A* ZP*ZS
        Obs%Obs_vec(2)   = Obs%Obs_vec(2) + Renyi_B* ZP*ZS
        Obs%Obs_vec(3)   = Obs%Obs_vec(3) + Renyi_AB* ZP*ZS
        
      end Subroutine Predefined_Obs_scal_Mutual_Inf_gen_all


      
    End Module Predefined_Obs_Entanglement
