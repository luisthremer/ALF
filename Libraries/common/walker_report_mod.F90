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

!> @brief Per-walker diagnostic sums and decision history.
!> @details Stored with the walker, addressed by parameter group and logical ID.
!> Rank file units and the run-wide debug configuration stay in the application.
Module walker_report_mod
  Use iso_fortran_env, only: int64
  Implicit none
  Private
  Public :: control_stats_t, decision_event_t, trace_event_t, walker_report_t
  Public :: Event_follows, Writes_complete

  ! Raw counters and sums. Averages are formed only in Control_Print.
  Type :: control_stats_t
     Real(Kind=Kind(0.d0)) :: XMEANG = 0.d0, XMAXG = 0.d0, XMAXP = 0.d0
     Real(Kind=Kind(0.d0)) :: Xmean_tau = 0.d0, Xmax_tau = 0.d0, XMAXP_Glob = 0.d0
     Real(Kind=Kind(0.d0)) :: XMEANP_Glob = 0.d0, XMAXP_HMC = 0.d0, XMEANP_HMC = 0.d0
     Real(Kind=Kind(0.d0)) :: XMAXP_MALA = 0.d0, XMEANP_MALA = 0.d0, size_clust_Glob_up = 0.d0
     Real(Kind=Kind(0.d0)) :: size_clust_Glob_ACC_up = 0.d0, Force_max = 0.d0, Force_mean = 0.d0
     Real(Kind=Kind(0.d0)) :: Force_max_MALA_seq = 0.d0, Force_mean_MALA_seq = 0.d0, Force_0_max_MALA_seq = 0.d0
     Real(Kind=Kind(0.d0)) :: Force_0_mean_MALA_seq = 0.d0, Force_max_MALA_gtau = 0.d0, Force_mean_MALA_gtau = 0.d0
     Real(Kind=Kind(0.d0)) :: Force_0_max_MALA_gtau = 0.d0, Force_0_mean_MALA_gtau = 0.d0, Force_max_MALA_global = 0.d0
     Real(Kind=Kind(0.d0)) :: Force_mean_MALA_global = 0.d0, Force_0_max_MALA_global = 0.d0, Force_0_mean_MALA_global = 0.d0
     Integer(int64) :: NC_up = 0, ACC_up = 0, NC_eff_up = 0
     Integer(int64) :: ACC_eff_up = 0, NC_Glob_up = 0, ACC_Glob_up = 0
     Integer(int64) :: NC_HMC_up = 0, ACC_HMC_up = 0, NC_Temp_up = 0
     Integer(int64) :: ACC_Temp_up = 0, NC_MALA_up = 0, ACC_MALA_up = 0
     Integer(int64) :: NC_Phase_GLob = 0, NC_Phase_HMC = 0, NC_Phase_MALA = 0
     Integer(int64) :: NCG = 0, NCG_tau = 0, Force_Count = 0
     Integer(int64) :: Force_Count_MALA_seq = 0, Force_Count_MALA_gtau = 0, Force_Count_MALA_global = 0
     Integer(int64) :: group_slices = 0, group_measurements = 0
  End Type control_stats_t

  ! The consumed scalar position need not be consecutive. The decision ordinal must be.
  Type :: decision_event_t
     Integer :: parameter_group = -1, logical_id = -1, site = 0
     Integer(int64) :: position = 0, ordinal = 0
     Real(Kind=Kind(0.d0)) :: weight = -1.d0, draw = 0.d0
     Integer :: forced = -1, natural = -1
  End Type decision_event_t

  Type :: trace_event_t
     Integer :: nt = 0, vertex = 0
     Complex(Kind=Kind(0.d0)) :: ratio = (0.d0,0.d0)
     Real(Kind=Kind(0.d0)) :: weight = 0.d0, draw = 0.d0
     Logical :: accepted = .false.
  End Type trace_event_t

  Type :: walker_report_t
     Integer :: parameter_group = -1, logical_id = -1
     Type(control_stats_t) :: stats
     Type(decision_event_t) :: last
     Type(trace_event_t) :: trace
     Integer(int64) :: written = 0, traced = 0, trace_written = 0
     ! Progress of the Markov chain (#373): completed bins and sweeps, measurements, published checkpoint
     ! sets. Never reset; a continuation adds to the saved values.
     Integer(int64) :: bins = 0, sweeps = 0, equal_count = 0, tau_count = 0, generation = 0
  End Type walker_report_t

Contains

  !> @brief Verify ownership, decision order and progress in the scalar stream.
  Pure Logical Function Event_follows(report, event)
    Type(walker_report_t), intent(in) :: report
    Type(decision_event_t), intent(in) :: event
    Event_follows = report%logical_id >= 0 .and. report%parameter_group >= 0 .and. &
         & event%logical_id == report%logical_id .and. event%parameter_group == report%parameter_group .and. &
         & event%ordinal == report%last%ordinal+1 .and. event%position > report%last%position .and. &
         & report%written == report%last%ordinal
  End Function Event_follows

  !> @brief Both synchronous writers must have consumed every event exactly once.
  Pure Logical Function Writes_complete(report)
    Type(walker_report_t), intent(in) :: report
    Writes_complete = report%written == report%last%ordinal .and. report%trace_written == report%traced
  End Function Writes_complete
End Module walker_report_mod
