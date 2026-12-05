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
!> Predefined spin Mz/XY observable: equal time and time displaced.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_SpinMz

      Use Observables, only: Obser_Latt
      Use Lattices_v3, only: Lattice, Unit_cell
      Use Predefined_Obs_device, only: obs_mode, OBS_HOST, OBS_SPINMZ, Obs_dev_corr, Obs_dev_tcorr
      Use Predefined_Obs_common, only: Obs_check_list, Obs_check_file, Obs_file_error, Obs_count_sign

      Implicit none

    contains
!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!>  Measure spin-spin coorelations.  SpinXY correlations.
!>   a)  If N_FL = 2 and N_SUN = 1  the routine returns:
!>
!>     SpinZ =  4 * <c^{dag}_i S^z c_i  c^{dag}_j S^z  c_j>
!>     SpinXY=  2 ( <c^{dag}_i S^x c_i  c^{dag}_j S^x  c_j> +   <c^{dag}_i S^y c_i  c^{dag}_j S^y  c_j>)
!>     SpinT =  (2 * SpinXY  +  SpinZ)/3
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_eq_SpinMz_measure( Latt, Latt_unit, List,  GR, GRC, N_SUN, ZS, ZP, ObsZ, ObsXY, ObsXYZ )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:)
        Complex (Kind=Kind(0.d0)), Intent(In) :: GR(:,:,:), GRC(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: ObsZ, ObsXY, ObsXYZ

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj
        Complex (Kind=Kind(0.d0)) :: ZXY, ZZ

        Call Obs_check_list( 'Predefined_Obs_eq_SpinMz_measure', List, Size(GR,1) )
        ! Only an error if none of the three names fits (as before this ticket).
        If ( ObsZ%File_Latt .ne. "SpinZ" .and. ObsXY%File_Latt .ne. "SpinXY" .and.  &
           & ObsXYZ%File_Latt .ne. "SpinT"  )   then
           Call Obs_file_error( 'Predefined_Obs_eq_SpinMz_measure' )
        endif
        Call Obs_count_sign( ObsZ, ZS )
        Call Obs_count_sign( ObsXY, ZS )
        Call Obs_count_sign( ObsXYZ, ZS )

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_corr(OBS_SPINMZ, Latt, List, N_SUN, ZS, ZP, GR, ObsZ, ObsXY, ObsXYZ)
           Return
        endif

        N_FL = Size(GR,3)
        If (N_FL == 2 .and. N_SUN == 1 ) Then
           Do I1 = 1,Size(List,1)
              I    = List(I1,1)
              If ( I <= 0 ) cycle
              no_I = List(I1,2)
              Do J1 = 1,Size(List,1)
                 J    = List(J1,1)
                 If ( J <= 0 ) cycle
                 no_J = List(J1,2)
                 imj  = latt%imj(I,J)
                 ZXY  = GRC(I1,J1,1) * GR(I1,J1,2) +  GRC(I1,J1,2) * GR(I1,J1,1)
                 ZZ   = GRC(I1,J1,1) * GR(I1,J1,1) +  GRC(I1,J1,2) * GR(I1,J1,2)    + &
                      (GRC(I1,I1,2) - GRC(I1,I1,1))*(GRC(J1,J1,2) - GRC(J1,J1,1))

                 ObsZ  %Obs_Latt(imj,1,no_I,no_J) =  ObsZ  %Obs_Latt(imj,1,no_I,no_J) +  ZZ  *ZP*ZS
                 ObsXY %Obs_Latt(imj,1,no_I,no_J) =  ObsXY %Obs_Latt(imj,1,no_I,no_J) +  ZXY *ZP*ZS
                 ObsXYZ%Obs_Latt(imj,1,no_I,no_J) =  ObsXYZ%Obs_Latt(imj,1,no_I,no_J) + (2.d0*ZXY + ZZ)*ZP*ZS/3.d0
              enddo
              ObsZ  %Obs_Latt0(no_I) =  ObsZ  %Obs_Latt0(no_I) +   (GRC(I1,I1,2) - GRC(I1,I1,1)) * ZP*ZS
              ObsXYZ%Obs_Latt0(no_I) =  ObsXYZ%Obs_Latt0(no_I) +   (GRC(I1,I1,2) - GRC(I1,I1,1)) * ZP*ZS/sqrt(3.d0)
           enddo
        endif

      End Subroutine Predefined_Obs_eq_SpinMz_measure


!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!>  @brief
!>  Measure time displaced Spin-Spin correlations  for Mz models (N_FL = 2, N_SUN = 1)
!>  Returns:
!>     SpinZ =  4 * <c^{dag}_i(tau) S^z c_i(tau)  c^{dag}_j S^z  c_j >
!>     SpinXY=  2 ( <c^{dag}_i(tau) S^x c_i(tau)  c^{dag}_j S^x  c_j > +   <c^{dag}_i(tau) S^y c_i(tau)  c^{dag}_j S^y  c_j>)
!>     SpinT =  (2 * SpinXY  +  SpinZ)/3
!>
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_tau_SpinMz_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT,  N_SUN, ZS, ZP, ObsZ, ObsXY, ObsXYZ )

        Type (Lattice),       Intent(in)      :: Latt
        Type (Unit_cell),     Intent(in)      :: Latt_unit
        Integer,              Intent(In)      :: N_SUN, LIST(:,:), NT
        Complex (Kind=Kind(0.d0)), Intent(In) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: ObsZ, ObsXY, ObsXYZ

        ! Local
        Integer :: N_FL, I, I1, J, J1, no_I, no_J, imj
        Complex (Kind=Kind(0.d0)) :: ZZ, ZXY

        Call Obs_check_list( 'Predefined_Obs_tau_SpinMz_measure', List, Size(GT0,1) )
        ! Only an error if none of the three names fits (as before this ticket).
        If ( ObsZ%File_Latt .ne. "SpinZ" .and. ObsXY%File_Latt .ne. "SpinXY" .and.  &
           & ObsXYZ%File_Latt .ne. "SpinT"  )   then
           Call Obs_file_error( 'Predefined_Obs_tau_SpinMz_measure' )
        endif
        Call Obs_count_sign( ObsZ, ZS, NT )
        Call Obs_count_sign( ObsXY, ZS, NT )
        Call Obs_count_sign( ObsXYZ, ZS, NT )

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_tcorr(OBS_SPINMZ, Latt, List, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, ObsZ, ObsXY, ObsXYZ)
           Return
        endif

        N_FL = Size(GT0,3)
        Do I1 = 1,Size(List,1)
           I    = List(I1,1)
           If ( I <= 0 ) cycle
           no_I = List(I1,2)
           Do J1 = 1,Size(List,1)
              J    = List(J1,1)
              If ( J <= 0 ) cycle
              no_J = List(J1,2)
              imj  = latt%imj(I,J)
              ZZ   =      (GTT(I1,I1,1) -  GTT(I1,I1,2) ) * ( G00(J1,J1,1)  -  G00(J1,J1,2) )   &
                   &    -  G0T(J1,I1,1) * GT0(I1,J1,1)  -  G0T(J1,I1,2) * GT0(I1,J1,2) 
              ZXY  =    -  G0T(J1,I1,1) * GT0(I1,J1,2)  -  G0T(J1,I1,2) * GT0(I1,J1,1) 
              ObsZ  %Obs_Latt(imj,NT+1,no_I,no_J) =  ObsZ %Obs_Latt(imj,NT+1,no_I,no_J)  +  ZZ*ZP*ZS
              ObsXY %Obs_Latt(imj,NT+1,no_I,no_J) =  ObsXY%Obs_Latt(imj,NT+1,no_I,no_J)  +  ZXY*ZP*ZS
              ObsXYZ%Obs_Latt(imj,NT+1,no_I,no_J) =  ObsXYZ%Obs_Latt(imj,NT+1,no_I,no_J) + (2.d0*ZXY + ZZ)*ZP*ZS/3.d0
           enddo
           ObsZ  %Obs_Latt0(no_I) =  ObsZ  %Obs_Latt0(no_I) +   (GTT(I1,I1,2) - GTT(I1,I1,1)) * ZP*ZS
           ObsXYZ%Obs_Latt0(no_I) =  ObsXYZ%Obs_Latt0(no_I) +   (GTT(I1,I1,2) - GTT(I1,I1,1)) * ZP*ZS/sqrt(3.d0)
        enddo

      end Subroutine Predefined_Obs_tau_SpinMz_measure


    End Module Predefined_Obs_SpinMz
