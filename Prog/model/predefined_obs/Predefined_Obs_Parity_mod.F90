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
!> Site parity (1 - 2 n_i)^N_SUN of a one-orbital lattice (flavour 1, sites i = 1..Latt%N) times factors of bosonic
!> fields, and the Green function times a sign per site (ticket luisthremer/ALF#28: the loops of the Z2_Matter model).
!> The field factors are computed by the model. Device form: the factors are handed to the device per measurement
!> (Predefined_Obs_device steps WSUM, WCORR); in device mode GRC is not formed and the device reads its own G.
!> The model counts the measurement.
!--------------------------------------------------------------------
module Predefined_Obs_Parity
  use Observables, only: Obser_Latt
  use Lattices_v3, only: Lattice
  use Predefined_Obs_device, only: obs_mode, OBS_HOST, Obs_dev_wsum, Obs_dev_wcorr, OBS_PARITY, OBS_GSIGN
  implicit none
  private
  public :: Predefined_Obs_parity_sum, Predefined_Obs_eq_parity_measure, Predefined_Obs_eq_Green_sign_measure

contains

  !> Z += sum_i (1 - 2 GRC(i,i,1))^N_SUN fac(i) ZP ZS, one addition per site
  subroutine Predefined_Obs_parity_sum(Latt, GRC, N_SUN, fac, ZS, ZP, Z)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    integer, intent(in) :: N_SUN
    real(kind=kind(0.d0)), intent(in) :: fac(:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    complex(kind=kind(0.d0)), intent(inout) :: Z
    complex(kind=kind(0.d0)) :: Z1
    integer :: I

    if (obs_mode /= OBS_HOST) then
       ! device form: the sum on the device (RUN), one complex number back
       if (Obs_dev_wsum('site parity', Latt, N_SUN, GRC, fac, Z1)) Z = Z + Z1*ZP*ZS
       return
    endif
          do I  = 1, Latt%N
             Z1 = cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)
             Z1 = Z1**(N_SUN)
             Z1 = Z1 * cmplx( fac(I) ,0.d0,Kind(0.d0))
             Z  =  Z + Z1*ZP*ZS
          enddo
  end subroutine Predefined_Obs_parity_sum

  !> Obs(imj) += parity correlation of sites i /= j times facc(i,j) (1 for i = j), Obs_Latt0 += parity of i times fac(i)
  subroutine Predefined_Obs_eq_parity_measure(Latt, GR, GRC, N_SUN, facc, fac, ZS, ZP, Obs)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    integer, intent(in) :: N_SUN
    real(kind=kind(0.d0)), intent(in) :: facc(:,:), fac(:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    type(Obser_Latt), intent(inout) :: Obs
    complex(kind=kind(0.d0)) :: Z1
    integer :: I, J, imj

    if (obs_mode /= OBS_HOST) then
       ! device form: weights facc (N x N) then fac (N), uploaded per measurement; other sizes: no device form
       if (size(facc,1) == Latt%N .and. size(facc,2) == Latt%N .and. size(fac) == Latt%N) then
          call Obs_dev_wcorr(OBS_PARITY, Latt, N_SUN, ZS, ZP, GR, [reshape(facc, [size(facc)]), fac], Obs)
       else
          call Obs_dev_wcorr(OBS_PARITY, Latt, N_SUN, ZS, ZP, GR, [0.d0], Obs, w_ok=.false.)
       endif
       return
    endif
          Do I = 1,Latt%N
             Do J = 1,Latt%N
                imj = latt%imj(I,J)
                if ( i == j ) then
                   Z1 = cmplx(1.d0,0.d0,kind(0.d0))
                else
                   Z1 =   (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)) *  &
                        & (cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(J,J,1)) +  &
                        &  cmplx(4.d0,0.d0,kind(0.d0)) * GRC(I,J,1)*GR(I,J,1)
                   Z1 = Z1**(N_SUN)
                   Z1 = Z1 * cmplx(facc(I,J) ,0.d0,kind(0.d0))
                endif
                Obs%Obs_Latt(imj,1,1,1) =  Obs%Obs_Latt(imj,1,1,1) + Z1*ZP*ZS
             Enddo
             Z1 = cmplx(1.d0,0.d0,kind(0.d0)) - cmplx(2.d0,0.d0,kind(0.d0))*GRC(I,I,1)
             Z1 = Z1**(N_SUN)
             Z1 = Z1 * cmplx(fac(I),0.d0,kind(0.d0))
             Obs%Obs_Latt0(1)  = Obs%Obs_Latt0(1)  + Z1*ZP*ZS
          Enddo
  end subroutine Predefined_Obs_eq_parity_measure

  !> Obs(imj) += N_SUN isign(i) isign(j) GRC(i,j,1) ZP ZS
  subroutine Predefined_Obs_eq_Green_sign_measure(Latt, GRC, N_SUN, isign, ZS, ZP, Obs)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    integer, intent(in) :: N_SUN, isign(:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    type(Obser_Latt), intent(inout) :: Obs
    complex(kind=kind(0.d0)) :: Z, Z1
    integer :: I1, J1, imj

    if (obs_mode /= OBS_HOST) then
       if (size(isign) == Latt%N) then
          call Obs_dev_wcorr(OBS_GSIGN, Latt, N_SUN, ZS, ZP, GRC, real(isign, kind(0.d0)), Obs)
       else
          call Obs_dev_wcorr(OBS_GSIGN, Latt, N_SUN, ZS, ZP, GRC, [0.d0], Obs, w_ok=.false.)
       endif
       return
    endif
             Z =  cmplx(dble(N_SUN), 0.d0, kind(0.D0))
             Do I1 = 1,Latt%N
                Do J1 = 1,Latt%N
                   imj = latt%imj(I1,J1)
                   ! Green_fermion
                   Z1 = cmplx(real(isign(I1)*isign(J1), kind(0.d0)), 0.d0,kind(0.d0))
                   Obs%Obs_Latt(imj,1,1,1) =  Obs%Obs_Latt(imj,1,1,1) + &
                        &               Z * Z1*GRC(I1,J1,1) *  ZP*ZS
                enddo
             enddo
  end subroutine Predefined_Obs_eq_Green_sign_measure

end module Predefined_Obs_Parity
