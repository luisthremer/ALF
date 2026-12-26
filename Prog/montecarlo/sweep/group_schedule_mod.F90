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
!> @brief The order in which the walker groups advance (ADR 0018, item 7).
!> @details Groups share no data between two meeting points: the exchange of replicas and the end of a bin. Schedule_groups
!> advances every group from one meeting point to the next. What a group does there is the caller's.
!>
!> In turn (the order of a CPU build): sweep by sweep, one group after the other.
!> At the same time (GPU build, unless independent_groups = .false.): one host thread per group, no group waits for
!> another. In a GPU build each thread starts the kernels of its group, so several groups are on the device together.
!> Every walker has its own stream, fields and observables: the results do not depend on the order.
!> A run whose groups have to advance in turn does so, and the info file says why.
!--------------------------------------------------------------------
#include "omp_capabilities.inc"
Module group_schedule_mod
  Use qmc_group_mod, only: walker_group_t
  Implicit none
  Private
  Public :: Schedule_declare, Schedule_setup, Schedule_groups

  Abstract interface
     !> One step (all moves and sweeps between two values of the sweep counter) of one group.
     Subroutine advance_if(group, NSW)
       Import :: walker_group_t
       Type (walker_group_t), intent(inout) :: group
       Integer, intent(in) :: NSW
     End Subroutine advance_if
  End interface

  Logical, save :: choice = .false.
  Integer, save :: threads = 1      !< groups that advance at the same time
  Integer, parameter :: LAUNCHERS = OMP_LAUNCHERS      !< threads that may start kernels at the same time in this build

Contains

  !> @brief The setting independent_groups, in GPU builds with several walkers. A CPU build has the one order: in turn.
  Subroutine Schedule_declare(gpu_build)
    Use accel_config_mod, only: Accel_declare_flag, ACCEL_STABLE
    Use QMC_runtime_var, only: get_N_walkers
    Logical, intent(in) :: gpu_build
    choice = gpu_build .and. get_N_walkers() > 1
    If (choice) Call Accel_declare_flag('independent_groups', .true., ACCEL_STABLE)
  End Subroutine Schedule_declare

  !> @brief Chooses the schedule. Writes it to the info file if there is a choice.
  Subroutine Schedule_setup(n_groups, file_info, writes)
    Use Hamiltonian_main, only: host_parallel_safe
    Use model_turn_mod, only: Model_turns
    !$ Use omp_lib, only: omp_get_max_threads
    Integer, intent(in) :: n_groups
    Character (len=*), intent(in) :: file_info
    Logical, intent(in) :: writes
    Character (len=128) :: reason
    Integer :: unit

    threads = 1
    If (n_groups == 1) Return
    If (.not. choice) Return
    reason = refusal()
    If (len_trim(reason) == 0) then
       !$ threads = min(n_groups, omp_get_max_threads(), LAUNCHERS)
       If (LAUNCHERS < 2) then
          reason = 'the offload runtime of this build gives safe results with one launching thread only'
       elseif (threads < 2) then
          reason = 'OMP_NUM_THREADS allows one thread'
       Endif
    Endif
    Call Model_turns(threads > 1 .and. .not. host_parallel_safe)
    If (.not. writes) Return
    Open (newunit=unit, file=file_info, status='unknown', position='append')
    If (threads == 1) then
       Write(unit,'(A)') ' Walker groups advance in turn ('//trim(reason)//')'
    Else
       Write(unit,'(A,I0,A)') ' Walker groups advance at the same time: ', threads, ' threads'
       If (threads == LAUNCHERS) Write(unit,'(A)') ' Walker groups: the offload runtime of this build allows no more at the same time'
       If (.not. host_parallel_safe) Write(unit,'(A)') ' Walker groups, procedures of the model: in turn (host_parallel_safe not declared)'
    Endif
    Close(unit)
  End Subroutine Schedule_setup

  !> Why the groups cannot run at the same time: a property of the build or of a setting, empty if they can.
  Function refusal() result(reason)
    Use accel_config_mod, only: Accel_get_log
    Use linalg_mod, only: la_concurrent
    Use replay_mod, only: replay_mode
    Use shell_trace_mod, only: shell_trace_on
    Use stabilisation_mod, only: host_workers
    Character (len=128) :: reason
    reason = ''
    If (.not. Accel_get_log('independent_groups')) reason = 'independent_groups = .false.'
    If (.not. la_concurrent()) reason = 'the vendor library of this build has one work space'
    If (host_workers > 0) reason = 'walker_parallel uses the threads inside a group'
    If (replay_mode /= 0) reason = 'replay'
    If (shell_trace_on) reason = 'trace of the shell'
  End Function refusal

  !> @brief Advances every group by the sweeps first..last. No meeting point may lie between them.
  !> @param together  .false.: this step exchanges replicas, the groups advance in turn
  Subroutine Schedule_groups(groups, first, last, together, advance)
    Type (walker_group_t), intent(inout) :: groups(:)
    Integer, intent(in) :: first, last
    Logical, intent(in) :: together
    Procedure (advance_if) :: advance
    Integer :: ig, NSW

    If (threads == 1 .or. .not. together) then
       Do NSW = first, last
          Do ig = 1, size(groups)
             Call advance(groups(ig), NSW)
          Enddo
       Enddo
       Return
    Endif
    !$omp parallel do default(shared) private(ig, NSW) num_threads(threads) schedule(dynamic,1)
    Do ig = 1, size(groups)
       Do NSW = first, last
          Call advance(groups(ig), NSW)
       Enddo
    Enddo
    !$omp end parallel do
  End Subroutine Schedule_groups

End Module group_schedule_mod
