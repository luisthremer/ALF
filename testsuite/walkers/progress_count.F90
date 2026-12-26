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

! #373: the measurement slot counts one equal-time or time-displaced event per walker and call, before the
! chosen variant runs; with_eq counts the equal-time measurements of a time-displaced call too. A
! time-displaced measurement is one pass, counted at its first call (displacement 0).
Module progress_probe
  Use field_state_mod, only: field_view_t
  Use slot_measure_mod, only: Measure_workspace
  Implicit none
  Integer :: eq_calls = 0, tau_calls = 0
Contains
  Subroutine Probe_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex(Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex(Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real(Kind=Kind(0.d0)), intent(in) :: weight(nw)
    eq_calls = eq_calls+1
  End Subroutine Probe_eq

  Subroutine Probe_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex(Kind=Kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         & GTT(n, n, nfl, nw)
    Complex(Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real(Kind=Kind(0.d0)), intent(in) :: weight(nw)
    tau_calls = tau_calls+1
  End Subroutine Probe_tau
End Module progress_probe

Program progress_count
  Use progress_probe
  Use slot_measure_mod, only: Measure_eq, Measure_tau, Measure_add, Measure_pick, Measure_workspace
  Use field_state_mod, only: field_view_t
  Use walker_report_mod, only: walker_report_t
  Implicit none
  Type(walker_report_t), target :: reports(2)
  Type(field_view_t) :: lanes(2)
  Type(Measure_workspace) :: measure
  Complex(Kind=Kind(0.d0)) :: g(1,1,1,2), phase(2)
  Integer :: i

  Do i = 1, 2
     lanes(i)%report => reports(i)
  Enddo
  g = 0.d0; phase = 1.d0
  Call Measure_add('probe', Probe_eq, Probe_tau, 1, .false.)
  Call Measure_pick('probe')
  Call Measure_eq(measure, lanes, g, 1, 1, 2, phase, 1, [1.d0, 1.d0])
  Call Measure_eq(measure, lanes(2:2), g(:,:,:,2:2), 1, 1, 1, phase(2:2), 1, [1.d0])
  Call Measure_tau(measure, lanes, g, g, g, g, 1, 1, 2, phase, 0, 1, 1, [1.d0, 1.d0], .false.)
  Call Measure_tau(measure, lanes(1:1), g(:,:,:,1:1), g(:,:,:,1:1), g(:,:,:,1:1), g(:,:,:,1:1), 1, 1, 1, &
       & phase(1:1), 0, 1, 1, [1.d0], .true.)
  ! The later displacements of a pass are not further measurements.
  Call Measure_tau(measure, lanes, g, g, g, g, 1, 1, 2, phase, 1, 1, 1, [1.d0, 1.d0], .false.)
  If (eq_calls/=2 .or. tau_calls/=3) Error stop 'the variant did not run'
  If (reports(1)%equal_count/=2 .or. reports(2)%equal_count/=2) Error stop 'equal-time count'
  If (reports(1)%tau_count/=2 .or. reports(2)%tau_count/=1) Error stop 'time-displaced count'
  Write(*,'(a)') 'PASS: progress count'
End Program progress_count
