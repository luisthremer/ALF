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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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
!> Green, spin and density correlations of a one-orbital lattice with two flavours (spin up, down; N_SUN = 1), sites
!> i = 1..Latt%N, all five in one pass (ticket luisthremer/ALF#28: the loops of the Plain_Vanilla model).
!> Green = sum_s <c^dag_{i,s} c_{j,s}>, SpinZ, SpinXY, SpinT = (2 SpinXY + SpinZ)/3, Den with background <n_i>.
!> Device form: the predefined Green (tau: times N_FL), SpinMz (no background term) and Den correlations on the device.
!> The model counts the measurement.
!--------------------------------------------------------------------
module Predefined_Obs_SpinDen
  use Observables, only: Obser_Latt
  use Lattices_v3, only: Lattice
  use Predefined_Obs_device, only: obs_mode, OBS_HOST, Obs_dev_corr, Obs_dev_tcorr, OBS_GREEN, OBS_SPINMZ, OBS_DEN
  implicit none
  private
  public :: Predefined_Obs_eq_SpinDen_measure, Predefined_Obs_tau_SpinDen_measure

contains

  !> equal time; Obs(1:5) = Green, SpinZ, SpinXY, SpinT, Den
  subroutine Predefined_Obs_eq_SpinDen_measure(Latt, GR, GRC, ZS, ZP, Obs)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    type(Obser_Latt), intent(inout) :: Obs(:)
    complex(kind=kind(0.d0)) :: ZZ, ZXY, ZDen
    integer :: I, J, imj

    if (obs_mode /= OBS_HOST) then
       ! device form: the predefined Green, SpinMz (without its background term) and Den correlations, one row per site
       call Obs_dev_corr(OBS_GREEN, Latt, site_list(Latt), 1, ZS, ZP, GR, Obs(1))
       call Obs_dev_corr(OBS_SPINMZ, Latt, site_list(Latt), 1, ZS, ZP, GR, Obs(2), Obs(3), Obs(4), latt0=.false.)
       call Obs_dev_corr(OBS_DEN, Latt, site_list(Latt), 1, ZS, ZP, GR, Obs(5))
       return
    endif
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj  = latt%imj(I,J)
                ZXY  = GRC(I,J,1) * GR(I,J,2) +  GRC(I,J,2) * GR(I,J,1)
                ZZ   = GRC(I,J,1) * GR(I,J,1) +  GRC(I,J,2) * GR(I,J,2)    + &
                       (GRC(I,I,2) - GRC(I,I,1))*(GRC(J,J,2) - GRC(J,J,1))

                ZDen = (GRC(I,I,1) + GRC(I,I,2)) * (GRC(J,J,1) + GRC(J,J,2)) + &
                     &  GRC(I,J,1) * GR(I,J,1)   +  GRC(I,J,2) * GR(I,J,2)

                Obs(1)%Obs_Latt(imj,1,1,1) =  Obs(1)%Obs_Latt(imj,1,1,1) + (GRC(I,J,1) + GRC(I,J,2))*ZP*ZS
                Obs(2)%Obs_Latt(imj,1,1,1) =  Obs(2)%Obs_Latt(imj,1,1,1) +  ZZ  *ZP*ZS
                Obs(3)%Obs_Latt(imj,1,1,1) =  Obs(3)%Obs_Latt(imj,1,1,1) +  ZXY *ZP*ZS
                Obs(4)%Obs_Latt(imj,1,1,1) =  Obs(4)%Obs_Latt(imj,1,1,1) + (2.d0*ZXY + ZZ)*ZP*ZS/3.d0
                Obs(5)%Obs_Latt(imj,1,1,1) =  Obs(5)%Obs_Latt(imj,1,1,1) +  ZDen * ZP * ZS


             enddo
             Obs(5)%Obs_Latt0(1) = Obs(5)%Obs_Latt0(1) + (GRC(I,I,1) + GRC(I,I,2)) *  ZP*ZS
          enddo
  end subroutine Predefined_Obs_eq_SpinDen_measure

  !> time displaced at NT; Obs(1:5) = Green, SpinZ, SpinXY, SpinT, Den
  subroutine Predefined_Obs_tau_SpinDen_measure(Latt, NT, GT0, G0T, G00, GTT, ZS, ZP, Obs)
    type(Lattice), intent(in) :: Latt
    integer, intent(in) :: NT
    complex(kind=kind(0.d0)), intent(in), contiguous :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    type(Obser_Latt), intent(inout) :: Obs(:)
    complex(kind=kind(0.d0)) :: ZZ, ZXY, ZDen
    integer :: I, J, imj

    if (obs_mode /= OBS_HOST) then
       ! device form: the predefined tau correlations (Green without its 1/N_FL, SpinMz without background, Den)
       call Obs_dev_tcorr(OBS_GREEN, Latt, site_list(Latt), 1, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs(1), &
            &             scale=dble(size(GT0, 3)))
       call Obs_dev_tcorr(OBS_SPINMZ, Latt, site_list(Latt), 1, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs(2), Obs(3), Obs(4), &
            &             latt0=.false.)
       call Obs_dev_tcorr(OBS_DEN, Latt, site_list(Latt), 1, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs(5))
       return
    endif
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj  = latt%imj(I,J)

                ZZ   =      (GTT(I,I,1) -  GTT(I,I,2) ) * ( G00(J,J,1)  -  G00(J,J,2) )   &
                     &    -  G0T(J,I,1) * GT0(I,J,1)  -  G0T(J,I,2) * GT0(I,J,2)
                ZXY  =    -  G0T(J,I,1) * GT0(I,J,2)  -  G0T(J,I,2) * GT0(I,J,1)


                ZDen =   (cmplx(2.d0,0.d0,kind(0.d0)) -  GTT(I,I,1) - GTT(I,I,2) ) * &
                     &   (cmplx(2.d0,0.d0,kind(0.d0)) -  G00(J,J,1) - G00(J,J,2) )   &
                     &   -G0T(J,I,1) * GT0(I,J,1)  -  G0T(J,I,2) * GT0(I,J,2)

                Obs(1)%Obs_Latt(imj,NT+1,1,1) =  Obs(1)%Obs_Latt(imj,NT+1,1,1) + (GT0(I,J,1) + GT0(I,J,2))*ZP*ZS
                Obs(2)%Obs_Latt(imj,NT+1,1,1) =  Obs(2)%Obs_Latt(imj,NT+1,1,1) +  ZZ  *ZP*ZS
                Obs(3)%Obs_Latt(imj,NT+1,1,1) =  Obs(3)%Obs_Latt(imj,NT+1,1,1) +  ZXY *ZP*ZS
                Obs(4)%Obs_Latt(imj,NT+1,1,1) =  Obs(4)%Obs_Latt(imj,NT+1,1,1) + (2.d0*ZXY + ZZ)*ZP*ZS/3.d0
                Obs(5)%Obs_Latt(imj,NT+1,1,1) =  Obs(5)%Obs_Latt(imj,NT+1,1,1) +  ZDen * ZP * ZS


             enddo
             Obs(5)%Obs_Latt0(1) = Obs(5)%Obs_Latt0(1) + &
                  &                   (cmplx(2.d0,0.d0,kind(0.d0)) -  GTT(I,I,1) - GTT(I,I,2))  *  ZP*ZS
          enddo
  end subroutine Predefined_Obs_tau_SpinDen_measure

  !> List of the predefined correlations for one orbital per unit cell: row I = (unit cell I, orbital 1)
  function site_list(Latt) result(List)
    type(Lattice), intent(in) :: Latt
    integer :: List(Latt%N, 2), I
    do I = 1, Latt%N
       List(I, 1) = I
       List(I, 2) = 1
    enddo
  end function site_list

end module Predefined_Obs_SpinDen
