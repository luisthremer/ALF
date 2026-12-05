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
!> Predefined density-density observable: equal time and time displaced.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_Den

      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      Use Observables, only: Obser_Latt
      Use Lattices_v3, only: Lattice, Unit_cell
      use iso_fortran_env, only: error_unit

      Implicit none

    contains
!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!>  @brief
!>  Measure density-density.
!>  Let N_i = \sum_{s=1}^{N_SUN} \sum_{nf=1}^{N_FL}  c^{dag}_{i,s,nf} c_{i,s,nf}
!>  Routine returns:
!>  <N_i  N_j >  -  <N_i> < N_j>
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_eq_Den_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:)
        Complex (Kind=Kind(0.d0)), Intent(In) :: GR(:,:,:), GRC(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj,nf
        Complex (Kind=Kind(0.d0)) :: ZI, ZJ, Z


        If ( Size(List,1) .ne. Size(GR,1) .or. Size(List,2) .ne. 2 )   then
           Write(error_unit,*) 'List in  Predefined_Obs_eq_Den_measure  has  wrong  dim.'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        If ( Obs%File_Latt .ne. "Den" )   then
           Write(error_unit,*) 'Predefined_Obs_eq_Den_measure: Wrong filename'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
        ! Count and average sign
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))

        ! Measure

        N_FL = Size(GR,3)
        Do I1 = 1,Size(List,1)
           I    = List(I1,1)
           If (I > 0 )  then 
              no_I = List(I1,2)
              ZI = cmplx(0.d0,0.d0,Kind(0.d0))
              Do nf = 1,N_FL
                 ZI  = ZI + GRC(I1,I1,nf)
              enddo
              ZI  = ZI * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
              Do J1 = 1,Size(List,1)
                 J    = List(J1,1)
                 If  (J > 0 ) then 
                    no_J = List(J1,2)
                    imj  = latt%imj(I,J)
                    ZJ = cmplx(0.d0,0.d0,Kind(0.d0))
                    Do nf = 1,N_FL
                       ZJ  = ZJ + GRC(J1,J1,nf)
                    enddo
                    ZJ  = ZJ * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
                    Z   = cmplx(0.d0,0.d0,Kind(0.d0))
                    Do nf = 1,N_FL
                       Z = Z + GRC(I1,J1,nf) * GR(I1,J1,nf)
                    Enddo
                    Z   =  Z * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
                    Obs%Obs_Latt(imj,1,no_I,no_J) =  Obs%Obs_Latt(imj,1,no_I,no_J) + (ZI*ZJ + Z)*ZP*ZS
                 endif
              enddo
              Obs%Obs_Latt0(no_I) =  Obs%Obs_Latt0(no_I) +  ZI * ZP*ZS
           endif
        enddo
      end Subroutine Predefined_Obs_eq_Den_measure


!-------------------------------------------------------------------
!> @Author
!> ALF-project
!
!>  @brief
!>  Measure time displaced Den-Den correlations  for general  SU(N) models
!>  Let N_i = \sum_{s=1}^{N_SUN} \sum_{nf=1}^{N_FL}  c^{dag}_{i,s,nf} c_{i,s,nf}
!>  Routine returns:
!>        <N_i (tau)  N_j >  -  <N_i> < N_j>
!>
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_tau_Den_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:), NT
        Complex (Kind=Kind(0.d0)), Intent(In) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj,nf
        Complex (Kind=Kind(0.d0)) :: Z, ZI, ZJ
        
        If ( Size(List,1) .ne. Size(GT0,1) .or. Size(List,2) .ne. 2 )   then
           Write(error_unit,*) 'List in Predefined_Obs_tau_Den_measure has  wrong  dim.'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        
        If ( Obs%File_Latt .ne. "Den" )   then
           Write(error_unit,*) 'Predefined_Obs_tau_Den_measure: Wrong filename'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        ! Count and average sign
        If (NT == 0 ) then
           Obs%N        = Obs%N + 1
           Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
        endif
        N_FL = Size(GT0,3)
        !Measure
        Do I1 = 1,Size(List,1)
           I    = List(I1,1)
           If ( I > 0 )  then 
              no_I = List(I1,2)
              ZI = cmplx(0.d0,0.d0,Kind(0.d0))
              Do nf = 1,N_FL
                 ZI  = ZI  + cmplx(1.d0,0.d0,kind(0.d0)) -  GTT(I1,I1,nf)
              enddo
              ZI  = ZI * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
              Do J1 = 1,Size(List,1)
                 J    = List(J1,1)
                 If  ( J > 0 ) then
                    no_J = List(J1,2)
                    imj  = latt%imj(I,J)
                    ZJ = cmplx(0.d0,0.d0,Kind(0.d0))
                    Do nf = 1,N_FL
                       ZJ  = ZJ + cmplx(1.d0,0.d0,kind(0.d0)) -  G00(J1,J1,nf)
                    enddo
                    ZJ  = ZJ * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
                    Z   = cmplx(0.d0,0.d0,Kind(0.d0))
                    Do nf = 1,N_FL
                       Z = Z - G0T(J1,I1,nf) * GT0(I1,J1,nf)
                    Enddo
                    Z   =  Z * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
                    Obs%Obs_Latt(imj,NT+1,no_I,no_J) =  Obs%Obs_Latt(imj,NT+1,no_I,no_J) + (ZI*ZJ + Z)*ZP*ZS
                 endif
              enddo
              Obs%Obs_Latt0(no_I) =  Obs%Obs_Latt0(no_I) +  ZI * ZP*ZS
           endif
        enddo

      end Subroutine Predefined_Obs_tau_Den_measure
      
    End Module Predefined_Obs_Den
