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
!> Each lane pairs its fields, Green functions and phase with the destination
!> selected by logical ID. Grouped measurements check stream ownership.
!> The measurement leaves every generator at its original position.
!--------------------------------------------------------------------
module measure_mod
  Use Observables, only: observable_set
  Use Hamiltonian_main, only: Observable_destination, ham, Obs_scal, Obs_local, Obs_eq, Obs_tau, Symm, reconstruction_needed, Ltrot
  Use Hop_mod, only: Hop_mod_Symm
  Use accelerate_mod, only: Measure_add
  Use slot_measure_mod, only: Measure_workspace
  Use accel_config_mod, only: ACCEL_STABLE
  Implicit none
  private
  public :: Measure_declare_settings, Measure_eq_host, Measure_tau_host

contains

!> @brief Offers the host variant of measure (called by Setup_accel; tests without Setup_accel call it and
!> Measure_pick('host')).
  Subroutine Measure_declare_settings()
    Call Measure_add('host', Measure_eq_host, Measure_tau_host, ACCEL_STABLE, .false., takes_group=.true.)
  end Subroutine Measure_declare_settings

!> @brief Equal-time measurements of nw walkers on slice ntau (interface measure_eq_if).
  Subroutine Measure_eq_host(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    !$ Use omp_lib, only: omp_get_thread_num
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: w, scratch, workers

    If (.not. Fields_views_valid(lanes, nw, need_rng=nw > 1)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Call measure%reset(n,nfl,Symm,.false.)
    workers = min(nw,measure%workers)
    If (workers > 1) then
       ! The single-walker destination is shared. Every parallel lane must own a set.
       Do w = 1, nw
          If (.not. associated(Observable_destination(lanes(w)%logical_id))) &
               & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Enddo
       !$omp parallel do default(none) shared(nw,measure,G,phase,lanes,ntau,weight) &
       !$omp& private(scratch) num_threads(workers) schedule(runtime)
       Do w = 1, nw
          ! The team index selects only temporary scratch. All results belong to the lane's ID.
          scratch = 1
          !$ scratch = 1 + omp_get_thread_num()
          Call Measure_one(w,scratch)
       Enddo
       !$omp end parallel do
    Else
       Do w = 1, nw
          Call Measure_one(w,1)
       Enddo
    Endif
    Call measure%complete()

  Contains
    Subroutine Measure_one(w,scratch)
       Integer, intent(in) :: w, scratch
       Type(observable_set), pointer :: dest
       dest => Observable_destination(lanes(w)%logical_id)
       If (Symm) then
          Call Hop_mod_Symm(measure%prepared(:,:,:,scratch), G(:,:,:,w), ntau)
          If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, measure%prepared(:,:,:,scratch))
          If (associated(dest)) then
             Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, measure%prepared(:,:,:,scratch), phase(w), ntau, weight)
          Else
             Call ham%Obser(lanes(w)%sigma, Obs_scal, Obs_local, Obs_eq, measure%prepared(:,:,:,scratch), phase(w), ntau, weight)
          Endif
       else
          If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, G(:,:,:,w))
          If (associated(dest)) then
             Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, G(:,:,:,w), phase(w), ntau, weight)
          Else
             Call ham%Obser(lanes(w)%sigma, Obs_scal, Obs_local, Obs_eq, G(:,:,:,w), phase(w), ntau, weight)
          Endif
       endif
    End Subroutine Measure_one
  end Subroutine Measure_eq_host

!> @brief Time-displaced measurements of nw walkers at displacement nt, GTT on slice t, G00 on slice t0; with_eq: also
!> ham%Obser on the prepared GTT at slice t (interface measure_tau_if).
  Subroutine Measure_tau_host(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Type(Measure_workspace), intent(inout) :: measure
    Type(observable_set), pointer :: dest
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                      GTT(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: w, te

    If (.not. Fields_views_valid(lanes, nw, need_rng=nw > 1)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Call measure%reset(n,nfl,Symm,.true.)
    te = t0
    If (te == 0) te = Ltrot          ! end slice of G0T and GT0 (see the module header)
    Do w = 1, nw
       dest => Observable_destination(lanes(w)%logical_id)
       If (Symm) then
          If (nt == 0) then
             Call Hop_mod_Symm(measure%prepared(:,:,:,3), G00(:,:,:,w), t)
             Call Hop_mod_Symm(measure%prepared(:,:,:,4), GTT(:,:,:,w), t)
             Call Hop_mod_Symm(measure%prepared(:,:,:,2), G0T(:,:,:,w), t)
             Call Hop_mod_Symm(measure%prepared(:,:,:,1), GT0(:,:,:,w), t)
          else
             Call Hop_mod_Symm(measure%prepared(:,:,:,3), G00(:,:,:,w), t0)
             Call Hop_mod_Symm(measure%prepared(:,:,:,4), GTT(:,:,:,w), t)
             Call Hop_mod_Symm(measure%prepared(:,:,:,2), G0T(:,:,:,w), te, t)
             Call Hop_mod_Symm(measure%prepared(:,:,:,1), GT0(:,:,:,w), t, te)
          endif
          If (reconstruction_needed) then
             Call ham%GR_reconstruction(lanes(w)%sigma, measure%prepared(:,:,:,3))
             Call ham%GR_reconstruction(lanes(w)%sigma, measure%prepared(:,:,:,4))
             Call ham%GRT_reconstruction(lanes(w)%sigma, measure%prepared(:,:,:,1), measure%prepared(:,:,:,2))
          endif
          If (associated(dest)) then
             Call ham%ObserT(lanes(w)%sigma, dest%tau, nt, measure%prepared(:,:,:,1), measure%prepared(:,:,:,2), measure%prepared(:,:,:,3), measure%prepared(:,:,:,4), phase(w), weight)
          Else
             Call ham%ObserT(lanes(w)%sigma, Obs_tau, nt, measure%prepared(:,:,:,1), measure%prepared(:,:,:,2), measure%prepared(:,:,:,3), measure%prepared(:,:,:,4), phase(w), weight)
          Endif
          If (with_eq) then
             If (associated(dest)) then
                Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, measure%prepared(:,:,:,4), phase(w), t, weight)
             Else
                Call ham%Obser(lanes(w)%sigma, Obs_scal, Obs_local, Obs_eq, measure%prepared(:,:,:,4), phase(w), t, weight)
             Endif
          Endif
       else
          If (reconstruction_needed) then
             Call ham%GR_reconstruction(lanes(w)%sigma, G00(:,:,:,w))
             Call ham%GR_reconstruction(lanes(w)%sigma, GTT(:,:,:,w))
             Call ham%GRT_reconstruction(lanes(w)%sigma, GT0(:,:,:,w), G0T(:,:,:,w))
          endif
          If (associated(dest)) then
             Call ham%ObserT(lanes(w)%sigma, dest%tau, nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight)
          Else
             Call ham%ObserT(lanes(w)%sigma, Obs_tau, nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight)
          Endif
          If (with_eq) then
             If (associated(dest)) then
                Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, GTT(:,:,:,w), phase(w), t, weight)
             Else
                Call ham%Obser(lanes(w)%sigma, Obs_scal, Obs_local, Obs_eq, GTT(:,:,:,w), phase(w), t, weight)
             Endif
          Endif
       endif
    Enddo
    Call measure%complete()
  end Subroutine Measure_tau_host

end module measure_mod
