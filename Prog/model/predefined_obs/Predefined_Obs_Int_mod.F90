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
!> Predefined interaction observable.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_Int

      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      use Operator_mod, only: Operator
      use iso_fortran_env, only: error_unit

      Implicit none

    contains
!-------------------------------------------------------------------
!> @Author
!> ALF-project
!
!>  @brief
!>  Let  OP_V  be  a  type  two  operator.  Then  this  function  returns:
!>  
!>  Routine returns:
!>        << ( \sum_{s=1}^{N_FL} \sum_{sigma=1}^{N_SUN} [\sum_{x,y}( c^dag_{x,s,sig} V^{s}_{x,y} c^dag_{y,s,sig} ) + \alpha_s] )^2 >>
!>
!--------------------------------------------------------------------
      Complex  (Kind=Kind(0.d0))  function  Predefined_Obs_V_Int(OP_Vint, GR, GRC, N_SUN )

        Implicit none
        type (Operator)          , Intent(In) :: OP_Vint(:) 
        Integer                  , Intent(In) :: N_SUN
        Complex (Kind=Kind(0.d0)), Intent(In) :: GR(:,:,:), GRC(:,:,:)

        ! Local
        Complex  (Kind=Kind(0.d0))  ::  Z,  Z_tmp,  ZC  
        Integer  ::  N_FL, N,  I, J,  I1,  J1, nf
        Real     (Kind=Kind(0.d0)), parameter :: Zero=1.0D-16

        If ( OP_Vint(1)%type  .ne. 2 )   then
           Write(error_unit,*) 'Predefined_Obs_V_Int  routine is   defined  fro  tpye  2  vertices.  '
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
        
        N_FL  =   Size(GR,3)
        N     =   Size(OP_Vint(1)%O,1)

        Z    =  cmplx(0.d0,0.d0,kind(0.d0))
        do  nf  =  1,N_FL 
           Z_tmp     =   cmplx(0.d0,0.d0,kind(0.d0))
           do  J =  1,N 
              do  I  =  1,N
                 Z_tmp  =  Z_tmp  +   OP_Vint(nf)%O(i,j)  * GRC(OP_Vint(nf)%P(I), OP_Vint(nf)%P(J), nf)
              enddo
           enddo
           Z =   Z   +  Z_tmp   +   OP_Vint(nf)%alpha
        enddo
        Z  =  Z*dble(N_SUN)

        ZC  =  cmplx(0.d0,0.d0,kind(0.d0))
        Do nf = 1, N_FL
           Do  J =  1,N
              Do I =  1,N
                 Z_tmp  =   OP_Vint(nf)%O(I,J)
                 If  (  real(Z_tmp*conjg(Z_tmp),  kind(0.d0)) >  Zero )  then
                    Do J1 = 1,N
                       Do I1  = 1,N
                          ZC  =  ZC  +  Z_tmp*OP_Vint(nf)%O(I1,J1)* &
                               &        GRC(OP_Vint(nf)%P(I),OP_Vint(nf)%P(J1),nf)*&
                               &         GR(OP_Vint(nf)%P(J),OP_Vint(nf)%P(I1),nf)
                       Enddo
                    Enddo
                 Endif
              Enddo
           Enddo
        Enddo
        ZC =  ZC * dble(N_SUN)
        Predefined_Obs_V_Int =   Z*Z   + ZC 
        
      end function Predefined_Obs_V_Int

      
    End Module Predefined_Obs_Int
