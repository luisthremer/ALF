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
!> @author
!> ALF-project
!
!> @brief
!> Program variant "device path" (ALF_GPU): the one module of the simulation outside the device variants that knows
!> whether the build has a device path (ADR 0007, program variants in their own module).
!>
!> @details
!> In a GPU build the slots of the sweep get the variants of the device engine (Device_declare) and the walker groups their
!> state on the device (Device_start, Device_finish). Without ALF_GPU these routines do nothing.
!> The timer calls of the sweep steps feed the shell trace.
!--------------------------------------------------------------------
module device_path_mod
  Use iso_fortran_env, only: int64
  Use qmc_group_mod, only: walker_group_t
  Use shell_trace_mod, only: shell_trace_on, Shell_trace_enter, Shell_trace_leave, TRACE_PASS, TRACE_BEGIN, TRACE_WRAP, &
       &                     TRACE_STAB, TRACE_MEASURE, TRACE_TAU_M, TRACE_TAU_P, TRACE_UNKNOWN
#ifdef ALF_GPU
  Use dev_engine_mod, only: Engine_declare, Engine_start, Engine_bin, Engine_finish, Engine_launches
#endif
  Implicit none
  private
  public :: Device_gpu_build, Device_declare, Device_start, Device_bin, Device_finish
  public :: Slot_timer_start, Slot_timer_stop, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_MEAS, ST_TAUM, ST_TAUP

  Integer, parameter :: ST_SWEEP = 1, ST_BEGIN = 2, ST_WRAP = 3, ST_STAB = 8, ST_MEAS = 10, ST_TAUM = 11, ST_TAUP = 12
contains
  !> @brief A step of the sweep starts (ST_*).
  Subroutine Slot_timer_start(i)
    Integer, intent(in) :: i
    If (shell_trace_on) Call trace_timer(i, .true.)
  end Subroutine Slot_timer_start

  !> @brief A step of the sweep ends.
  Subroutine Slot_timer_stop(i)
    Integer, intent(in) :: i
    If (shell_trace_on) Call trace_timer(i, .false.)
  end Subroutine Slot_timer_stop

  Subroutine trace_timer(i, start)
    Integer, intent(in) :: i
    Logical, intent(in) :: start
    Integer :: step
    Integer(int64) :: launches
    Select case (i)
    Case (ST_SWEEP); step = TRACE_PASS
    Case (ST_BEGIN); step = TRACE_BEGIN
    Case (ST_WRAP);  step = TRACE_WRAP
    Case (ST_STAB);  step = TRACE_STAB
    Case (ST_MEAS);  step = TRACE_MEASURE
    Case (ST_TAUM);  step = TRACE_TAU_M
    Case (ST_TAUP);  step = TRACE_TAU_P
    Case default;    step = TRACE_UNKNOWN
    End select
    launches = 0
#ifdef ALF_GPU
    If (step == TRACE_PASS) launches = Engine_launches()
#endif
    If (start) then
       Call Shell_trace_enter(step, launches, 0_int64)
    Else
       Call Shell_trace_leave(step, launches, 0_int64, Device_gpu_build())
    Endif
  end Subroutine trace_timer

  Logical Function Device_gpu_build()
    Device_gpu_build=.false.
#ifdef ALF_GPU
    Device_gpu_build=.true.
#endif
  End Function Device_gpu_build

  !> @brief Offers the device variants of all slots.
  Subroutine Device_declare()
#ifdef ALF_GPU
    Call Engine_declare()
#endif
  End Subroutine Device_declare

  !> @brief The device state of the groups, once, before the first Green function.
  Subroutine Device_start(groups, file_info)
    Type (walker_group_t), intent(inout) :: groups(:)
    Character (len=*), intent(in) :: file_info
#ifdef ALF_GPU
    Call Engine_start(groups, file_info)
#endif
  End Subroutine Device_start

  !> @brief End of a bin, before it is written: observables that were summed on the device.
  Subroutine Device_bin()
#ifdef ALF_GPU
    Call Engine_bin()
#endif
  End Subroutine Device_bin

  !> @brief Counters of the engine to the info file, device state released.
  Subroutine Device_finish(groups, file_info)
    Type (walker_group_t), intent(inout) :: groups(:)
    Character (len=*), intent(in) :: file_info
#ifdef ALF_GPU
    Call Engine_finish(groups, file_info)
#endif
  End Subroutine Device_finish
end module device_path_mod
