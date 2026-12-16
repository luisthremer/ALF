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
!> Host variant of the slot measure (slot_measure_mod): prepares the Green functions the way the model's measurement
!> interface expects them and calls ham%Obser / ham%ObserT, walker by walker.
!>
!> @details
!> Equal time: with Symm the model gets Symm(G) = e^{-Dtau T/2} G e^{Dtau T/2} on slice ntau (Hop_mod_Symm into a work
!> array; G is not changed), the flavours that are not computed reconstructed in it; without Symm the reconstruction is
!> made in G itself. Time displaced: the same for GT0, G0T, G00, GTT; the half steps are taken at slice t (GTT), t0 (G00)
!> and between them (G0T: t0 to t, GT0: t to t0); at nt = 0 all four at slice t. Slice 0 is written as Ltrot at the ends
!> of G0T and GT0, as TAU_M always did (the same slice; a time-dependent hopping maps 0 to its last slice).
!> This is the sequence the sweeps, TAU_M, TAU_P and the Langevin force pass wrote out before the slot existed, so the
!> results are bitwise the same. The work arrays are allocated at the first measurement with Symm.
!> Walker groups (luisthremer/ALF#327): the model's measurement reads the fields of the active walker (nsigma). With
!> nw > 1 the routines make walker w the active one around its measurement (Group_select: its fields and random number
!> state, which the step has lent to group_fields_mod); a call with nw > 1 and no group lent stops there.
!--------------------------------------------------------------------
module measure_mod
  Use Hamiltonian_main, only: ham, Symm, reconstruction_needed, Ltrot
  Use Hop_mod, only: Hop_mod_Symm
  Use accelerate_mod, only: Measure_add
  Use accel_config_mod, only: ACCEL_STABLE
  Use group_fields_mod, only: Group_need, Group_select, Group_release
  Implicit none
  private
  public :: Measure_declare_settings, Measure_eq_host, Measure_tau_host

  ! work arrays of the Symm case: Symm(G) (equal time), Symm of GT0, G0T, G00, GTT (time displaced)
  Complex (Kind=Kind(0.d0)), allocatable, save :: Ge(:,:,:,:), St(:,:,:,:)

contains

!> @brief Offers the host variant of measure (called by Setup_accel; tests without Setup_accel call it and
!> Measure_pick('host')).
  Subroutine Measure_declare_settings()
    Call Measure_add('host', Measure_eq_host, Measure_tau_host, ACCEL_STABLE, .false., takes_group=.true.)
  end Subroutine Measure_declare_settings

!> @brief Equal-time measurements of nw walkers on slice ntau (interface measure_eq_if).
  Subroutine Measure_eq_host(G, n, nfl, nw, phase, ntau, weight)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: w

    ! the model's measurement reads the fields of the active walker (nsigma): for a group, walker w is made the active
    ! one around its measurement (its fields and random number state, lent to group_fields_mod; else the call stops)
    if (nw > 1) call Group_need(nw)
    Do w = 1, nw
       if (nw > 1) call Group_select(w)
       If (Symm) then
          Call work(Ge, n, nfl, 1)
          Call Hop_mod_Symm(Ge(:,:,:,1), G(:,:,:,w), ntau)
          If (reconstruction_needed) Call ham%GR_reconstruction(Ge(:,:,:,1))
          Call ham%Obser(Ge(:,:,:,1), phase(w), ntau, weight)
       else
          If (reconstruction_needed) Call ham%GR_reconstruction(G(:,:,:,w))
          Call ham%Obser(G(:,:,:,w), phase(w), ntau, weight)
       endif
       if (nw > 1) call Group_release(w)
    Enddo
  end Subroutine Measure_eq_host

!> @brief Time-displaced measurements of nw walkers at displacement nt, GTT on slice t, G00 on slice t0; with_eq: also
!> ham%Obser on the prepared GTT at slice t (interface measure_tau_if).
  Subroutine Measure_tau_host(GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                      GTT(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: w, te

    if (nw > 1) call Group_need(nw)   ! as Measure_eq_host: walker w is the active one around its measurement
    te = t0
    If (te == 0) te = Ltrot          ! end slice of G0T and GT0 (see the module header)
    Do w = 1, nw
       if (nw > 1) call Group_select(w)
       If (Symm) then
          Call work(St, n, nfl, 4)
          If (nt == 0) then
             Call Hop_mod_Symm(St(:,:,:,3), G00(:,:,:,w), t)
             Call Hop_mod_Symm(St(:,:,:,4), GTT(:,:,:,w), t)
             Call Hop_mod_Symm(St(:,:,:,2), G0T(:,:,:,w), t)
             Call Hop_mod_Symm(St(:,:,:,1), GT0(:,:,:,w), t)
          else
             Call Hop_mod_Symm(St(:,:,:,3), G00(:,:,:,w), t0)
             Call Hop_mod_Symm(St(:,:,:,4), GTT(:,:,:,w), t)
             Call Hop_mod_Symm(St(:,:,:,2), G0T(:,:,:,w), te, t)
             Call Hop_mod_Symm(St(:,:,:,1), GT0(:,:,:,w), t, te)
          endif
          If (reconstruction_needed) then
             Call ham%GR_reconstruction(St(:,:,:,3))
             Call ham%GR_reconstruction(St(:,:,:,4))
             Call ham%GRT_reconstruction(St(:,:,:,1), St(:,:,:,2))
          endif
          Call ham%ObserT(nt, St(:,:,:,1), St(:,:,:,2), St(:,:,:,3), St(:,:,:,4), phase(w), weight)
          If (with_eq) Call ham%Obser(St(:,:,:,4), phase(w), t, weight)
       else
          If (reconstruction_needed) then
             Call ham%GR_reconstruction(G00(:,:,:,w))
             Call ham%GR_reconstruction(GTT(:,:,:,w))
             Call ham%GRT_reconstruction(GT0(:,:,:,w), G0T(:,:,:,w))
          endif
          Call ham%ObserT(nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight)
          If (with_eq) Call ham%Obser(GTT(:,:,:,w), phase(w), t, weight)
       endif
       if (nw > 1) call Group_release(w)
    Enddo
  end Subroutine Measure_tau_host

!> @brief Allocates the work array A(n, n, nfl, k) unless it has that shape already.
  Subroutine work(A, n, nfl, k)
    Complex (Kind=Kind(0.d0)), allocatable, intent(inout) :: A(:,:,:,:)
    Integer, intent(in) :: n, nfl, k
    If (allocated(A)) then
       If (size(A,1) == n .and. size(A,3) == nfl .and. size(A,4) == k) return
       Deallocate(A)
    endif
    Allocate(A(n, n, nfl, k))
  end Subroutine work

end module measure_mod
