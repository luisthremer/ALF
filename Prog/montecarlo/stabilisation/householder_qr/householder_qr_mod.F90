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
!> Stabilisation scheme householder_qr: UDV propagation with Householder QR decompositions (WRAPUR, WRAPUL) and the
!> Green function from a UDV pair (CGR). Its host variant is the reference of every other variant.
!>
!> @details
!> Supports every storage layout (default, STAB1, STAB2, STAB3, LOG). Householder_qr_declare_settings offers the scheme
!> and its host variant to the dispatcher (stabilisation_mod); Setup_accel calls it. The host variant is the code the
!> sweep ran inline before ticket #24, in the same order (bitwise identical).
!--------------------------------------------------------------------
module householder_qr_mod
  Use stabilisation_mod, only: g_check_t, Stab_scheme_add, Stab_variant_add
  Use qmc_walker_mod, only: qmc_walker_t, Reset_udv
  Use Hamiltonian_main, only: Ndim, N_FL_eff, Calc_Fl_map, Ltrot
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR
  Use Control, only: Control_G_deviation
  Use accel_config_mod, only: ACCEL_STABLE
  Implicit none
  private

  public :: Householder_qr_declare_settings, Householder_qr_begin_host, Householder_qr_step_host

contains

  !> @brief Offers the scheme householder_qr and its host variant to the stabilisation dispatcher (Setup_accel).
  subroutine Householder_qr_declare_settings()
    call Stab_scheme_add('householder_qr', ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')
    call Stab_variant_add('householder_qr', 'host', Householder_qr_begin_host, Householder_qr_step_host, .false.)
  end subroutine Householder_qr_declare_settings

  !> @brief Host variant, start of a sweep (stab_begin_if): udvr (dir = +1) or udvl (dir = -1) back to the identity or
  !> the trial wave function.
  subroutine Householder_qr_begin_host(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    If (dir > 0) then
       call Reset_udv(walker%udvr, 'r')
    else
       call Reset_udv(walker%udvl, 'l')
    endif
  end subroutine Householder_qr_begin_host

  !> @brief Host variant, stabilisation slice Stab_nt(nst) (stab_step_if). CGR variant NVAR = 2 above Ltrot/2.
  subroutine Householder_qr_step_host(walker, nst, dir, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t), intent(inout) :: chk(:)
    Integer :: nt, nf, nf_eff, nvar

    nt = walker%Stab_nt(nst)
    If (dir > 0) then
       call WRAPUR(walker%sigma, walker%Stab_nt(nst-1), nt, walker%udvr)
       Do nf_eff = 1, N_FL_eff
          Call walker%udvl(nf_eff)%assign(walker%udvst(nst, nf_eff))      ! left propagation from Ltrot down to nt, from storage
          Call walker%udvst(nst, nf_eff)%assign(walker%udvr(nf_eff))      ! right propagation from 0 up to nt, into storage
       Enddo
    elseif (nst > 0) then
       call WRAPUL(walker%sigma, walker%Stab_nt(nst+1), nt, walker%udvl)
       Do nf_eff = 1, N_FL_eff
          Call walker%udvr(nf_eff)%assign(walker%udvst(nst, nf_eff))      ! right propagation from 0 up to nt, from storage
          Call walker%udvst(nst, nf_eff)%assign(walker%udvl(nf_eff))      ! left propagation from Ltrot down to nt, into storage
       Enddo
    else
       ! end of the downward sweep: udvl down to slice 0, udvr = 1; udvst(NSTM) = 1 for the next upward sweep
       call WRAPUL(walker%sigma, walker%Stab_nt(1), nt, walker%udvl)
       call Reset_udv(walker%udvr, 'r')
       call Reset_udv(walker%udvst(walker%NSTM,:), 'l')
    endif
    nvar = 1
    If (nt > Ltrot/2) nvar = 2
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       walker%Test(:,:) = walker%GR(:,:,nf)
       call CGR(walker%Phase_array(nf), nvar, walker%GR(:,:,nf), walker%udvr(nf_eff), walker%udvl(nf_eff), walker%cgr)
       call Control_G_deviation(walker%GR(:,:,nf), walker%Test, Ndim, chk(nf)%xmax, chk(nf)%xsum, &
            &                   chk(nf)%n_bad_new, chk(nf)%n_bad_old)
    Enddo
  end subroutine Householder_qr_step_host

end module householder_qr_mod
