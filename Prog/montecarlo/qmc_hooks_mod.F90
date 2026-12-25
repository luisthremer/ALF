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
!--------------------------------------------------------------------
!> @brief
!> Calls of main.F90 that depend on the build or on a debug switch: main.F90 itself has no #if.
!--------------------------------------------------------------------
module qmc_hooks_mod
  Use qmc_init_mod, only: file_info
  Use device_path_mod, only: Device_start, Device_bin, Device_finish
  Use qmc_walker_mod, only: qmc_walker_t
  Use qmc_group_mod, only: walker_group_t

  Implicit none
  private
  public :: Flush_diagnostics, Engine_begin, Engine_end
contains
  Subroutine Flush_diagnostics(walkers)
    Use replay_mod, only: Replay_flush
    Use Trace_updates_mod, only: Trace_flush
    Type(qmc_walker_t), intent(in) :: walkers(:)
    Call Device_bin()
    Call Replay_flush(walkers%report)
    Call Trace_flush()
  End Subroutine Flush_diagnostics

  !> @brief The state of the walker groups on the device (nothing in a CPU build). After Walker_alloc, before Walker_init_GR.
  Subroutine Engine_begin(groups)
    Type (walker_group_t), intent(inout) :: groups(:)
    Call Device_start(groups, file_info)
  End Subroutine Engine_begin

  Subroutine Engine_end(groups)
    Type (walker_group_t), intent(inout) :: groups(:)
    Call Device_finish(groups, file_info)
  End Subroutine Engine_end
end module qmc_hooks_mod
