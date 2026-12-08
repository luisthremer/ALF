!  Copyright (C) 2026The ALF project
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
!> Dimer and cotunneling correlations of the bonds of a lattice (ticket luisthremer/ALF#28): the loops models wrote
!> inline over the pair functions of Predefined_Obs_Dimer. The model counts the measurement.
!--------------------------------------------------------------------
    Module Predefined_Obs_Dimer_lattice

      Use Observables, only: Obser_Latt
      Use Lattices_v3, only: Lattice
      Use Predefined_Obs_Dimer, only: Predefined_Obs_dimer0_eq, Predefined_Obs_dimer_eq, Predefined_Obs_dimer_tau, &
           &                          Predefined_Obs_Cotunneling
      Use Predefined_Obs_device, only: obs_mode, OBS_HOST, Obs_dev_dimer, Obs_dev_tbond, OBS_TDIMER, OBS_COTUN

      Implicit none

    contains

!-------------------------------------------------------------------
!> @brief
!> Equal-time dimer-dimer correlation of the bonds of a lattice: Obs%Obs_Latt(imj,1,nb_I,nb_J) +=
!> Predefined_Obs_dimer_eq of bond nb_I of unit cell I and bond nb_J of unit cell J, Obs%Obs_Latt0(nb_I) +=
!> Predefined_Obs_dimer0_eq, times ZP ZS.
!> bonds(I, nb, 1:2): the Ndim indices of the two ends of bond nb of unit cell I. The model counts the measurement.
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_eq_Dimer_measure( Latt, bonds, GR, GRC, N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Integer,              Intent(In)      :: bonds(:,:,:), N_SUN
        Complex (Kind=Kind(0.d0)), Intent(In) :: GR(:,:,:), GRC(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        Integer :: I, J, nb_I, nb_J, imj, N_FL
        Complex (Kind=Kind(0.d0)) :: Z

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_dimer(Latt, bonds, N_SUN, ZS, ZP, GR, Obs)
           Return
        endif
        N_FL = Size(GR,3)
        Do I = 1, Size(bonds,1)
           Do nb_I = 1, Size(bonds,2)
              Do J = 1, Size(bonds,1)
                 imj = latt%imj(I,J)
                 Do nb_J = 1, Size(bonds,2)
                    Z = Predefined_Obs_dimer_eq(bonds(I,nb_I,1), bonds(I,nb_I,2), bonds(J,nb_J,1), bonds(J,nb_J,2), &
                         &                      GR, GRC, N_SUN, N_FL)
                    Obs%Obs_Latt(imj,1,nb_I,nb_J) = Obs%Obs_Latt(imj,1,nb_I,nb_J) + Z*ZP*ZS
                 enddo
              enddo
              Obs%Obs_Latt0(nb_I) = Obs%Obs_Latt0(nb_I) + &
                   &  Predefined_Obs_dimer0_eq(bonds(I,nb_I,1), bonds(I,nb_I,2), GR, N_SUN, N_FL) * ZP*ZS
           enddo
        enddo

      end Subroutine Predefined_Obs_eq_Dimer_measure

!-------------------------------------------------------------------
!> @brief
!> Time-displaced dimer-dimer correlation of the bonds (see Predefined_Obs_eq_Dimer_measure): Obs_Latt(imj,NT+1,..)
!> += Predefined_Obs_dimer_tau, Obs_Latt0 += Predefined_Obs_dimer0_eq of GTT, times ZP ZS. Device form: step TBOND
!> (on the device for N_FL = 1 with N_SUN = 2, 4, 6, 8 and for N_FL = 2; other cases make the plan a host one).
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_tau_Dimer_measure( Latt, bonds, NT, GT0, G0T, G00, GTT, N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Integer,              Intent(In)      :: bonds(:,:,:), NT, N_SUN
        Complex (Kind=Kind(0.d0)), Intent(In) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        Integer :: I, J, nb_I, nb_J, imj, N_FL
        Complex (Kind=Kind(0.d0)) :: Z

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_tbond(OBS_TDIMER, Latt, bonds, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs, .true.)
           Return
        endif
        N_FL = Size(GT0,3)
        Do I = 1, Size(bonds,1)
           Do nb_I = 1, Size(bonds,2)
              Do J = 1, Size(bonds,1)
                 imj = latt%imj(I,J)
                 Do nb_J = 1, Size(bonds,2)
                    Z = Predefined_Obs_dimer_tau(bonds(I,nb_I,1), bonds(I,nb_I,2), bonds(J,nb_J,1), bonds(J,nb_J,2), &
                         &                       GT0, G0T, G00, GTT, N_SUN, N_FL)
                    Obs%Obs_Latt(imj,NT+1,nb_I,nb_J) = Obs%Obs_Latt(imj,NT+1,nb_I,nb_J) + Z*ZP*ZS
                 enddo
              enddo
              Z = Predefined_Obs_dimer0_eq(bonds(I,nb_I,1), bonds(I,nb_I,2), GTT, N_SUN, N_FL)
              Obs%Obs_Latt0(nb_I) = Obs%Obs_Latt0(nb_I) + Z*ZP*ZS
           enddo
        enddo

      end Subroutine Predefined_Obs_tau_Dimer_measure

!-------------------------------------------------------------------
!> @brief
!> Time-displaced cotunneling correlation of the bonds (c, f) = bonds(I, nb, 1:2) (see Predefined_Obs_Cotunneling):
!> Obs_Latt(imj,NT+1,nb_I,nb_J) += Predefined_Obs_Cotunneling times ZP ZS. Device form: step TBOND (as the dimer).
!--------------------------------------------------------------------
      Subroutine Predefined_Obs_tau_Cotunneling_measure( Latt, bonds, NT, GT0, G0T, G00, GTT, N_SUN, ZS, ZP, Obs )

        Type (Lattice),       Intent(in)      :: Latt
        Integer,              Intent(In)      :: bonds(:,:,:), NT, N_SUN
        Complex (Kind=Kind(0.d0)), Intent(In) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:), ZS, ZP
        Type (Obser_Latt),    Intent(inout)   :: Obs

        Integer :: I, J, nb_I, nb_J, imj, N_FL
        Complex (Kind=Kind(0.d0)) :: Z

        If (obs_mode /= OBS_HOST) Then
           Call Obs_dev_tbond(OBS_COTUN, Latt, bonds, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs, .false.)
           Return
        endif
        N_FL = Size(GT0,3)
        Do I = 1, Size(bonds,1)
           Do nb_I = 1, Size(bonds,2)
              Do J = 1, Size(bonds,1)
                 imj = latt%imj(I,J)
                 Do nb_J = 1, Size(bonds,2)
                    Z = Predefined_Obs_Cotunneling(bonds(I,nb_I,1), bonds(I,nb_I,2), bonds(J,nb_J,1), bonds(J,nb_J,2), &
                         &                         GT0, G0T, G00, GTT, N_SUN, N_FL)
                    Obs%Obs_Latt(imj,NT+1,nb_I,nb_J) = Obs%Obs_Latt(imj,NT+1,nb_I,nb_J) + Z*ZP*ZS
                 enddo
              enddo
           enddo
        enddo

      end Subroutine Predefined_Obs_tau_Cotunneling_measure

    End Module Predefined_Obs_Dimer_lattice
