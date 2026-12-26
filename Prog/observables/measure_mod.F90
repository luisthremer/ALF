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
!> The preparation is written once (Prepare_green, Prepare_green_tau), and so is the call of the model (Observe_eq,
!> Observe_tau); both serve every number of walkers.
!> Each lane pairs its fields, Green functions and phase with the destination
!> selected by logical ID. Grouped measurements check stream ownership.
!> The measurement leaves every generator at its original position.
!--------------------------------------------------------------------
module measure_mod
  Use model_turn_mod, only: Model_enter, Model_leave
  Use Observables, only: observable_set
  Use Hamiltonian_main, only: Observable_destination, ham, Obs_scal, Obs_local, Obs_eq, Obs_tau, Symm, reconstruction_needed, Ltrot
  Use Hop_mod, only: Hop_mod_Symm
  Use accelerate_mod, only: Measure_add
  Use slot_measure_mod, only: Measure_workspace
  Use accel_config_mod, only: ACCEL_STABLE
  Use field_state_mod, only: field_view_t, Fields_views_valid
  Implicit none
  private
  public :: Measure_declare_settings, Measure_eq_host, Measure_tau_host, Observe_eq, Observe_tau

contains

!> @brief Offers the host variant of measure (called by Setup_accel; tests without Setup_accel call it and
!> Measure_pick('host')).
  Subroutine Measure_declare_settings()
    Call Measure_add('host', Measure_eq_host, Measure_tau_host, ACCEL_STABLE, .false.)
  end Subroutine Measure_declare_settings

!> @brief Equal-time measurements of nw walkers on slice ntau (interface measure_eq_if).
  Subroutine Measure_eq_host(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    !$ Use omp_lib, only: omp_get_thread_num
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight(nw)
    Integer :: w, scratch, workers

    ! only a lane alone may come without a stream: isolated slot tests measure one set of fields
    If (.not. Fields_views_valid(lanes, nw, need_rng=nw > 1)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Call measure%reset(n,nfl,Symm,.false.)
    workers = min(nw,measure%workers)
    If (workers > 1) then
       ! The arrays of the model are shared (Observe_eq). Every parallel lane must own a set.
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
       Call Prepare_green(measure, scratch, lanes(w), G(:,:,:,w), ntau)
       If (Symm) then
          Call Observe_eq(lanes(w), measure%prepared(:,:,:,scratch), phase(w), ntau, weight(w))
       else
          Call Observe_eq(lanes(w), G(:,:,:,w), phase(w), ntau, weight(w))
       endif
    End Subroutine Measure_one
  end Subroutine Measure_eq_host

!> @brief Time-displaced measurements of nw walkers at displacement nt, GTT on slice t, G00 on slice t0; with_eq: also
!> ham%Obser on the prepared GTT at slice t (interface measure_tau_if).
  Subroutine Measure_tau_host(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                      GTT(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight(nw)
    Integer :: w, s0, te

    ! only a lane alone may come without a stream: isolated slot tests measure one set of fields
    If (.not. Fields_views_valid(lanes, nw, need_rng=nw > 1)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Call measure%reset(n,nfl,Symm,.true.)
    s0 = t0
    If (nt == 0) s0 = t              ! all four Green functions at slice t
    te = s0
    If (te == 0) te = Ltrot          ! end slice of G0T and GT0 (see the module header)
    Do w = 1, nw
       Call Prepare_green(measure, 3, lanes(w), G00(:,:,:,w), s0)
       Call Prepare_green(measure, 4, lanes(w), GTT(:,:,:,w), t)
       Call Prepare_green_tau(measure, lanes(w), GT0(:,:,:,w), G0T(:,:,:,w), t, te)
       If (Symm) then
          Call Observe_tau(lanes(w), nt, measure%prepared(:,:,:,1), measure%prepared(:,:,:,2), &
               & measure%prepared(:,:,:,3), measure%prepared(:,:,:,4), phase(w), weight(w))
          If (with_eq) Call Observe_eq(lanes(w), measure%prepared(:,:,:,4), phase(w), t, weight(w))
       else
          Call Observe_tau(lanes(w), nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight(w))
          If (with_eq) Call Observe_eq(lanes(w), GTT(:,:,:,w), phase(w), t, weight(w))
       endif
    Enddo
    Call measure%complete()
  end Subroutine Measure_tau_host

!> @brief What is done to a Green function at equal times on slice \p t before the model measures it: first the half
!> time step (Symm), then the flavours that are not computed.
!> @details With Symm the result is measure%prepared(:,:,:,k) and G is not changed; without Symm it is G itself. The
!> reconstruction comes last, because the half step acts on the computed flavours only.
  Subroutine Prepare_green(measure, k, lane, G, t)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lane
    Integer, intent(in) :: k, t
    Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: G(:,:,:)

    If (Symm) then
       Call Hop_mod_Symm(measure%prepared(:,:,:,k), G, t)
       Call Model_enter()
       If (reconstruction_needed) Call ham%GR_reconstruction(lane%sigma, measure%prepared(:,:,:,k))
       Call Model_leave()
    else
       Call Model_enter()
       If (reconstruction_needed) Call ham%GR_reconstruction(lane%sigma, G)
       Call Model_leave()
    endif
  end Subroutine Prepare_green

!> @brief The same for the pair GT0 (slice t to te) and G0T (te to t), into measure%prepared 1 and 2. The model
!> reconstructs a flavour of one from the other, so both half steps come first.
  Subroutine Prepare_green_tau(measure, lane, GT0, G0T, t, te)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lane
    Integer, intent(in) :: t, te
    Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: GT0(:,:,:), G0T(:,:,:)

    If (Symm) then
       Call Hop_mod_Symm(measure%prepared(:,:,:,2), G0T, te, t)
       Call Hop_mod_Symm(measure%prepared(:,:,:,1), GT0, t, te)
       Call Model_enter()
       If (reconstruction_needed) &
            & Call ham%GRT_reconstruction(lane%sigma, measure%prepared(:,:,:,1), measure%prepared(:,:,:,2))
       Call Model_leave()
    else
       Call Model_enter()
       If (reconstruction_needed) Call ham%GRT_reconstruction(lane%sigma, GT0, G0T)
       Call Model_leave()
    endif
  end Subroutine Prepare_green_tau

!> @brief The model's equal-time observables of one lane on prepared Green functions, into the set of its walker.
!> @details TEST-ONLY FALLBACK: without Setup_observable_owners (no directory allocated) the model's own arrays Obs_* are
!> the destination, here and in Observe_tau. A run cannot get here without owners: QMC_init sets them up for every
!> number of walkers, and Measure_slice stops without them. Callers without owners, all in testsuite/:
!> Prog.tests/69-slot-measure, 74-tau-dense, 85-walker-fields, GPU.tests/53-gpu-obs, MALA.tests/measurement_cache.
!> The fallback goes when these tests set up owners (#458).
  Subroutine Observe_eq(lane, G, phase, ntau, weight)
    Type(field_view_t), intent(in) :: lane
    Complex (Kind=Kind(0.d0)), contiguous, intent(in) :: G(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase
    Integer, intent(in) :: ntau
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Type(observable_set), pointer :: dest

    dest => Observable_destination(lane%logical_id)
    If (associated(dest)) then
       Call Model_enter()
       Call ham%Obser(lane%sigma, dest%scal, dest%local, dest%eq, G, phase, ntau, weight)
       Call Model_leave()
    else
       Call Model_enter()
       Call ham%Obser(lane%sigma, Obs_scal, Obs_local, Obs_eq, G, phase, ntau, weight)
       Call Model_leave()
    endif
  end Subroutine Observe_eq

!> @brief The same for the time-displaced observables, with the same test-only fallback.
  Subroutine Observe_tau(lane, nt, GT0, G0T, G00, GTT, phase, weight)
    Type(field_view_t), intent(in) :: lane
    Integer, intent(in) :: nt
    Complex (Kind=Kind(0.d0)), contiguous, intent(in) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Type(observable_set), pointer :: dest

    dest => Observable_destination(lane%logical_id)
    If (associated(dest)) then
       Call Model_enter()
       Call ham%ObserT(lane%sigma, dest%tau, nt, GT0, G0T, G00, GTT, phase, weight)
       Call Model_leave()
    else
       Call Model_enter()
       Call ham%ObserT(lane%sigma, Obs_tau, nt, GT0, G0T, G00, GTT, phase, weight)
       Call Model_leave()
    endif
  end Subroutine Observe_tau

end module measure_mod
