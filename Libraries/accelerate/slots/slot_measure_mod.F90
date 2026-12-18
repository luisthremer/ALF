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
!> Slot measure: the measurements of a walker group on one time slice, equal time (Measure_eq) and time displaced
!> (Measure_tau).
!>
!> @details
!> The input is the Green function as the algorithm holds it (not symmetrised, the computed flavours only are current);
!> a variant prepares what the model's measurement interface expects (Symm half steps, reconstruction of the flavours
!> that are not computed) and evaluates the model's observables (ham%Obser / ham%ObserT). For every walker w:
!>   Measure_eq:  G(:,:,:,w) on slice ntau, sign/phase phase(w), weight (Mc_step_weight: 1, or the Langevin step).
!>   Measure_tau: GT0, G0T, G00, GTT of the time-displaced pass; nt = time displacement (the label of ObserT),
!>                t = slice of GTT, t0 = reference slice of G00 (0 in TAU_M, Thtrot+1 in TAU_P). At nt = 0 all four
!>                are taken at slice t. with_eq = .true.: also the equal-time measurements on GTT at slice t (Langevin
!>                and HMC measure equal time in the time-displaced pass; one preparation of GTT serves both).
!> The arrays are intent(inout): a variant may reconstruct the flavours that are not computed in place (the host
!> variant does, as the code before the slot did). One slot key (measure) chooses the variant of both entries.
!> Variants offer themselves with Measure_add (Setup_accel, before Accel_declare_slots); the dispatcher (Accel_dispatch)
!> points Measure_eq and Measure_tau at the variant named measure in the acceleration file. A slot call is one
!> indirect call. How to add a slot: docs/ai/DESIGN.md (Adding a variant or a slot).
!--------------------------------------------------------------------
module slot_measure_mod
  use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  implicit none
  private
  public :: measure_eq_if, measure_tau_if, Measure_eq, Measure_tau, Measure_add, Measure_declare, Measure_pick, &
       &    Measure_on_device, Measure_takes_group

  abstract interface
     !> Equal-time measurements of nw walkers (G: n x n, nfl flavours each) on slice ntau.
     subroutine measure_eq_if(lanes, G, n, nfl, nw, phase, ntau, weight)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, ntau
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: phase(nw)
       real(kind=kind(0.d0)), intent(in) :: weight
     end subroutine measure_eq_if
     !> Time-displaced measurements of nw walkers at displacement nt (GTT on slice t, G00 on slice t0); with_eq: also
     !> the equal-time ones on GTT.
     subroutine measure_tau_if(lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
       Use field_state_mod, only: field_view_t
       Type(field_view_t), intent(in) :: lanes(:)
       integer, intent(in) :: n, nfl, nw, nt, t, t0
       logical, intent(in) :: with_eq
       complex(kind=kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
            &                                     GTT(n, n, nfl, nw)
       complex(kind=kind(0.d0)), intent(in) :: phase(nw)
       real(kind=kind(0.d0)), intent(in) :: weight
     end subroutine measure_tau_if
  end interface

  !> The slot: the chosen variant's two entries (null until Measure_pick).
  procedure(measure_eq_if), pointer, protected :: Measure_eq => null()
  procedure(measure_tau_if), pointer, protected :: Measure_tau => null()

  type :: proc_t
     procedure(measure_eq_if), pointer, nopass :: eq => null()
     procedure(measure_tau_if), pointer, nopass :: tau => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), save :: procs(ACCEL_MAX_VARIANTS)

contains

  !> @brief Offers variant \p name with its two entries, status ACCEL_STABLE or ACCEL_EXPERIMENTAL, \p on_device = .true.
  !> if it works on device-resident Green functions.
  subroutine Measure_add(name, eq, tau, status, on_device, takes_group)
    character(len=*), intent(in) :: name
    procedure(measure_eq_if) :: eq
    procedure(measure_tau_if) :: tau
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    logical, intent(in), optional :: takes_group   ! .true.: serves a walker group (nw > 1) in one call (default .false.)
    integer :: i
    i = variants%add('measure', name, status, on_device, takes_group)
    procs(i)%eq => eq
    procs(i)%tau => tau
  end subroutine Measure_add

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check).
  subroutine Measure_declare()
    call Accel_declare_slot('measure', trim(variants%default_name('measure')))
    call variants%declare('measure')
  end subroutine Measure_declare

  !> @brief Fills the slot: with variant \p name if given (tests, tools), else with the acceleration file's choice
  !> (after Accel_check).
  subroutine Measure_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('measure', name)
    else
       i = variants%find('measure', trim(Accel_get_str('measure')))
    endif
    Measure_eq => procs(i)%eq
    Measure_tau => procs(i)%tau
  end subroutine Measure_pick

  !> @brief .true. if the chosen variant works on device-resident Green functions.
  logical function Measure_on_device()
    Measure_on_device = .false.
    if (variants%chosen > 0) Measure_on_device = variants%on_device(variants%chosen)
  end function Measure_on_device

  !> @brief .true. if the chosen variant serves a walker group (nw > 1) in one call.
  logical function Measure_takes_group()
    Measure_takes_group = variants%takes_group_chosen()
  end function Measure_takes_group

end module slot_measure_mod
