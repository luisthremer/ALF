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
!> Predefined SU(N) spin-spin observable: equal time and time displaced.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_SpinSUN

      Use Observables, only: Obser_Latt
      Use Lattices_v3, only: Lattice, Unit_cell
      Use Predefined_Obs_device, only: obs_mode, OBS_HOST, OBS_SPINSUN, Obs_dev_corr, Obs_dev_tcorr
      Use Predefined_Obs_common, only: Obs_check_list, Obs_check_file, Obs_count_sign

      Use runtime_error_mod, only: Terminate_on_error, ERROR_MISSING_OBS
      Use iso_fortran_env, only: error_unit

      Implicit none
      Private
      Public :: Predefined_Obs_eq_SpinSUN_measure, Predefined_Obs_tau_SpinSUN_measure

    contains
!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!>  @brief
!>  Measure SU(N) spin-spin coorelations
!>       If N_FL = 1 then  this routine returns
!>       \frac{2N}{N^2-1}\sum_{a=1}{N^2 - 1 }  <c^{dag}_i T^a c_i  c^{dag}_j T^a  c_j>  where  T^a are th generators of SU(N)
!>       satisfying the normalization condition:  Tr [ T^a  T^b ]= \delta_{a,b}/2
!>       Note that for SU(N) symmetry:
!>       \sum_{a=1}{N^2 - 1 }  <c^{dag}_i T^a c_i  c^{dag}_j T^a  c_j>   = \sum_{a} Tr{T^a T^a} < c^{dag}_i c_j> < c_i c^{dag}_j> =
!>       (N^2 -1)/2 < c^{dag}_i c_j> < c_i c^{dag}_j>
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_eq_SpinSUN_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:)
        Complex (Kind=Kind(0.d0)), Intent(In) :: GR(:,:,:), GRC(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj
        Complex (Kind=Kind(0.d0)) :: ZZ

        Call Obs_check_list( 'Predefined_Obs_eq_SpinSUN_measure', List, Size(GR,1) )
        Call Obs_check_file( 'Predefined_Obs_eq_SpinSUN_measure', Obs, "SpinZ" )
        Call Check_flavours( 'Predefined_Obs_eq_SpinSUN_measure', Size(GR,3) )
        Call Obs_count_sign( Obs, ZS )

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_corr(OBS_SPINSUN, Latt, List, N_SUN, ZS, ZP, GR, Obs)
           Return
        endif

        N_FL = Size(GR,3)
        If (N_FL == 1)   then
           Do I1 = 1,Size(List,1)
              I    = List(I1,1)
              If ( I <= 0 ) cycle
              no_I = List(I1,2)
              Do J1 = 1,Size(List,1)
                 J    = List(J1,1)
                 If ( J <= 0 ) cycle
                 no_J = List(J1,2)
                 imj  = latt%imj(I,J)
                 ZZ   = GRC(I1,J1,1) * GR(I1,J1,1) * cmplx(dble(N_SUN), 0.d0, kind(0.D0))
                 Obs%Obs_Latt(imj,1,no_I,no_J) =  Obs%Obs_Latt(imj,1,no_I,no_J) + ZZ*ZP*ZS
              enddo
           enddo
        endif

      end Subroutine Predefined_Obs_eq_SpinSUN_measure

!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!>  @brief
!>  Measure time displaced Spin-Spin correlations  for SU(N) models (N_FL = 1)
!>
!>  Returns:  \frac{2N}{N^2-1}\sum_{a=1}{N^2 - 1 }  <c^{dag}_i(tau) T^a c_i (tau)  c^{dag}_j T^a  c_j>  where  T^a are th generators of SU(N)
!>
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_tau_SpinSUN_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:), NT
        Complex (Kind=Kind(0.d0)), Intent(In) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj
        Complex (Kind=Kind(0.d0)) :: Z

        Call Obs_check_file( 'Predefined_Obs_tau_SpinSUN_measure', Obs, "SpinZ" )
        Call Obs_check_list( 'Predefined_Obs_tau_SpinSUN_measure', List, Size(GT0,1) )
        Call Check_flavours( 'Predefined_Obs_tau_SpinSUN_measure', Size(GT0,3) )
        Call Obs_count_sign( Obs, ZS, NT )

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_tcorr(OBS_SPINSUN, Latt, List, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs)
           Return
        endif

        N_FL = Size(GT0,3)
        Z =  cmplx(dble(N_SUN),0.d0, kind(0.D0))
        Do I1 = 1,Size(List,1)
           I    = List(I1,1)
           If ( I <= 0 ) cycle
           no_I = List(I1,2)
           Do J1 = 1,Size(List,1)
              J    = List(J1,1)
              If ( J <= 0 ) cycle
              no_J = List(J1,2)
              imj  = latt%imj(I,J)
              Obs%Obs_Latt(imj,NT+1,no_I,no_J) =  Obs%Obs_Latt(imj,NT+1,no_I,no_J) &
                   &  -  Z*G0T(J1,I1,1) * GT0(I1,J1,1) *ZP*ZS
           enddo
        enddo

      end Subroutine Predefined_Obs_tau_SpinSUN_measure

!--------------------------------------------------------------------
!> @brief The SU(N) formula is for one flavour. Stops otherwise.
!--------------------------------------------------------------------
      Subroutine Check_flavours(name, N_FL)
        Character (len=*), Intent(in) :: name
        Integer,           Intent(in) :: N_FL
        If (N_FL == 1) return
        Write(error_unit,*) name, ': the SU(N) spin observable needs N_FL = 1, got N_FL = ', N_FL
        Call Terminate_on_error(ERROR_MISSING_OBS,__FILE__,__LINE__)
      End Subroutine Check_flavours

    End Module Predefined_Obs_SpinSUN
