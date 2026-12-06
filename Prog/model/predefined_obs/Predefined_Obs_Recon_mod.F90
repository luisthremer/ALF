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
!> Flavour reconstruction (Calc_Fl) of the Green functions in the two forms models use: a copy (G_r = op(G_c)) and the
!> particle-hole form with a sign table X (G_r = delta - X o op(G_c)^T). A model's GR_reconstruction / GRT_reconstruction
!> calls these helpers; then a device variant of the slot measure can reconstruct on the device (Predefined_Obs_device).
!>
!> @details
!> Equal time, Predefined_Obs_reconstruct: without X, G(i,j,nf_r) = op(G(i,j,nf_c)); with X,
!> G(i,j,nf_r) = delta_ij - X(i,j) op(G(j,i,nf_c)), i, j = 1..size(G,1); op = conjg if conj.
!> Time displaced, Predefined_Obs_reconstruct_tau: without X, GT0_r = op(GT0_c), G0T_r = op(G0T_c) on i, j = 1..size(GT0,1);
!> with X, G0T(i,j,nf_r) = -X(i,j) op(GT0(j,i,nf_c)) and GT0(i,j,nf_r) = -X(i,j) op(G0T(j,i,nf_c)) on i, j = 1..size(X,1).
!>
!> Contract for a device variant: X is recorded once with the plan and must be the same in every call of the run (a
!> different X stops the run). A GR_reconstruction / GRT_reconstruction must do all its work through these helpers: a loop
!> of its own would write the host copy, not the device G; the recording sees such a write and the host variant measures.
!--------------------------------------------------------------------
module Predefined_Obs_Recon
  use Predefined_Obs_device, only: Obs_dev_recon, Obs_dev_trecon, OBS_RC_COPY, OBS_RC_PH
  implicit none
  private
  public :: Predefined_Obs_reconstruct, Predefined_Obs_reconstruct_tau

contains

  subroutine Predefined_Obs_reconstruct(GR, nf_r, nf_c, conj, X)
    complex(kind=kind(0.d0)), intent(inout) :: GR(:,:,:)
    integer, intent(in) :: nf_r, nf_c
    logical, intent(in) :: conj
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    integer :: I, J
    real(kind=kind(0.d0)) :: ZZ

    if (present(X)) then
       if (Obs_dev_recon(OBS_RC_PH, nf_r, nf_c, conj, GR, X)) return
       Do J = 1, size(GR, 1)
          Do I = 1, size(GR, 1)
             ZZ = 0.d0
             if (I == J) ZZ = 1.d0
             if (conj) then
                GR(I,J,nf_r) = ZZ - X(I,J)*Conjg(GR(J,I,nf_c))
             else
                GR(I,J,nf_r) = ZZ - X(I,J)*GR(J,I,nf_c)
             endif
          Enddo
       Enddo
    else
       if (Obs_dev_recon(OBS_RC_COPY, nf_r, nf_c, conj, GR)) return
       Do J = 1, size(GR, 1)
          Do I = 1, size(GR, 1)
             if (conj) then
                GR(I,J,nf_r) = Conjg(GR(I,J,nf_c))
             else
                GR(I,J,nf_r) = GR(I,J,nf_c)
             endif
          Enddo
       Enddo
    endif
  end subroutine Predefined_Obs_reconstruct

  subroutine Predefined_Obs_reconstruct_tau(GT0, G0T, nf_r, nf_c, conj, X)
    complex(kind=kind(0.d0)), intent(inout) :: GT0(:,:,:), G0T(:,:,:)
    integer, intent(in) :: nf_r, nf_c
    logical, intent(in) :: conj
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    integer :: I, J

    if (present(X)) then
       if (Obs_dev_trecon(OBS_RC_PH, nf_r, nf_c, conj, GT0, G0T, X)) return
       Do J = 1, size(X, 1)
          Do I = 1, size(X, 1)
             if (conj) then
                G0T(I,J,nf_r) = -X(I,J)*conjg(GT0(J,I,nf_c))
                GT0(I,J,nf_r) = -X(I,J)*conjg(G0T(J,I,nf_c))
             else
                G0T(I,J,nf_r) = -X(I,J)*GT0(J,I,nf_c)
                GT0(I,J,nf_r) = -X(I,J)*G0T(J,I,nf_c)
             endif
          enddo
       enddo
    else
       if (Obs_dev_trecon(OBS_RC_COPY, nf_r, nf_c, conj, GT0, G0T)) return
       Do J = 1, size(GT0, 1)
          Do I = 1, size(GT0, 1)
             if (conj) then
                G0T(I,J,nf_r) = conjg(G0T(I,J,nf_c))
                GT0(I,J,nf_r) = conjg(GT0(I,J,nf_c))
             else
                G0T(I,J,nf_r) = G0T(I,J,nf_c)
                GT0(I,J,nf_r) = GT0(I,J,nf_c)
             endif
          enddo
       enddo
    endif
  end subroutine Predefined_Obs_reconstruct_tau

end module Predefined_Obs_Recon
