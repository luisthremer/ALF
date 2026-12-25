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
!> Trace of the sweep shell (docs/adr/0018, "Correctness"; luisthremer/ALF#516): which step of a sweep called which slot,
!> which variant served it, for how many walkers.
!>
!> @details
!> Off by default. A test turns it on with Shell_trace_open before the set-up; no input file does. The timer calls
!> Slot_timer_start / Slot_timer_stop of the shell (device_path_mod) are its only source: nothing is traced that has no
!> timer call, and a step that is not in the trace may still have run. Off, a timer call costs one test of shell_trace_on.
!>
!> The file is text: words separated by one blank, lines that start with # are no rows. The rows of a pass are written when
!> the pass (Sweep_up or Sweep_down of one group) ends:
!> \verbatim
!> # ALF shell trace 1
!> # pass visit step slot width calls variant kind check
!> 1 0 stab_begin stab_scheme 4 4 householder_qr cpu ok
!> 1 1 wrap propagate_slice+Sequential_scheme 4 1 host+standard cpu+cpu ok
!> # counts pass 1 launches 0 bytes 0 waits 0
!> \endverbatim
!>  * pass     number of the pass since the start of the run, over all groups in the order they ran. The main program runs
!>             up and down in turn for each group: odd passes go up, even ones down. The timers do not say so themselves.
!>  * visit    how many slices the pass has updated so far; 0 before the first one. In a pass up the visit is the time slice
!>             G stands on, in a pass down it is Ltrot - visit.
!>  * step     stab_begin, wrap (propagation and local updates), stabilise, sync, measure, tau_m, tau_p
!>  * slot     setting name of the slot; a+b if one timer call encloses two slots; - for work the trace cannot assign to one
!>  * width    walkers in the group
!>  * calls    calls that served the group: 1 for the whole group, width for a loop over its walkers. One row stands for all
!>             of them, so the sequence of rows does not depend on the width.
!>  * variant  the chosen variant of the slot in the registry (accel_config_mod)
!>  * kind     cpu, offload or vendor; with (inactive) if the device path of the run is off and the variant works on host data
!>  * check    ok, or WRONG: and the reason up to the end of the line
!>
!> Two runs take the same steps if columns 1 to 4 agree; width, calls, variant, kind and the counts may differ:
!> \verbatim
!> grep -v '^#' shell_trace.txt | cut -d' ' -f1-4
!> \endverbatim
!> The counts of a pass are those of its group. bytes: all copies between host and device (Sync_bytes). launches: a number
!> with + is a lower bound, because only the propagation and force kernels count theirs. waits: - because no build counts
!> them. A build without a device path writes 0 for all three.
!--------------------------------------------------------------------
module shell_trace_mod

  Use iso_fortran_env, only: int64, error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accel_coverage_mod, only: Coverage_variant, Coverage_check_variant
  Use accel_config_mod, only: NLEN, VLEN
  Use accelerate_mod, only: Propagate_slice_on_device, Local_update_on_device, Measure_on_device
  Use slot_walker_sync_mod, only: Walker_sync_on_device
  Use qmc_walker_mod, only: Walker_group_size
  Use Hamiltonian_main, only: Ltrot

  Implicit none
  private
  public :: Shell_trace_open, Shell_trace_close, Shell_trace_enter, Shell_trace_leave

  Logical, protected, public :: shell_trace_on = .false.

  !> Steps of the shell. TRACE_PASS encloses the others and gives no row of its own.
  Integer, parameter, public :: TRACE_PASS = 0, TRACE_BEGIN = 1, TRACE_WRAP = 2, TRACE_STAB = 3, TRACE_SYNC = 4, &
       &                        TRACE_MEASURE = 5, TRACE_TAU_M = 6, TRACE_TAU_P = 7, TRACE_UNKNOWN = 8
  Integer, parameter :: NSTEP = 8
  Character (len=10), parameter :: step_name(NSTEP) = [ Character(len=10) :: 'stab_begin', 'wrap', 'stabilise', 'sync', &
       & 'measure', 'tau_m', 'tau_p', 'unknown' ]
  ! the slots inside the timer call of each step ('' none, '-' work without a slot the trace can name)
  Character (len=17), parameter :: slot_of(2,NSTEP) = reshape([ Character(len=17) :: 'stab_scheme', '', &
       & 'propagate_slice', 'Sequential_scheme', 'stab_scheme', '', 'walker_sync', '', 'measure', '', &
       & 'time_displaced', 'measure', '-', 'measure', '-', '' ], [2,NSTEP])

  Integer :: unit = 0
  Integer :: n_pass = 0
  Logical :: in_pass = .false.
  Integer, allocatable :: events(:)     ! the steps of the running pass in the order of their timer calls
  Integer :: n_events = 0
  Integer(int64) :: bytes0 = 0, launches0 = 0

contains

  !> @brief Turns the trace on and starts its file. One process, one file: the caller names a file per process.
  Subroutine Shell_trace_open(file)
    Character (len=*), intent(in) :: file
    Integer :: ios
    If (shell_trace_on) Call Shell_trace_close()
    Open (newunit=unit, file=file, status='replace', action='write', iostat=ios)
    If (ios /= 0) then
       Write(error_unit,'(2A)') ' Error: cannot write the shell trace ', file
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    Write(unit,'(A)') '# ALF shell trace 1', '# pass visit step slot width calls variant kind check'
    n_pass = 0
    n_events = 0
    in_pass = .false.
    If (.not. allocated(events)) allocate(events(1024))
    shell_trace_on = .true.
  end Subroutine Shell_trace_open

  !> @brief Turns the trace off and closes its file.
  Subroutine Shell_trace_close()
    If (.not. shell_trace_on) return
    shell_trace_on = .false.
    Close(unit)
  end Subroutine Shell_trace_close

  !> @brief A timer call of the shell starts \p step (TRACE_*). \p launches, \p bytes: counters of the process so far.
  Subroutine Shell_trace_enter(step, launches, bytes)
    Integer, intent(in) :: step
    Integer(int64), intent(in) :: launches, bytes
    Integer, allocatable :: more(:)
    If (step == TRACE_PASS) then
       in_pass = .true.
       n_pass = n_pass + 1
       n_events = 0
       launches0 = launches
       bytes0 = bytes
       return
    Endif
    If (.not. in_pass) then
       Write(unit,'(3A)') '# WRONG: step ', trim(step_name(step)), ' outside a pass'
       return
    Endif
    If (n_events == size(events)) then
       allocate(more(2*n_events))
       more(1:n_events) = events
       call move_alloc(more, events)
    Endif
    n_events = n_events + 1
    events(n_events) = step
  end Subroutine Shell_trace_enter

  !> @brief The timer call of \p step ends; the end of a pass writes its rows. \p counted: this build counts device work
  !> (else there is none).
  Subroutine Shell_trace_leave(step, launches, bytes, counted)
    Integer, intent(in) :: step
    Integer(int64), intent(in) :: launches, bytes
    Logical, intent(in) :: counted
    If (step /= TRACE_PASS) return
    Call write_pass()
    If (counted) then
       Write(unit,'(A,I0,A,I0,A,I0,A)') '# counts pass ', n_pass, ' launches ', launches-launches0, '+ bytes ', bytes-bytes0, ' waits -'
    Else
       Write(unit,'(A,I0,A)') '# counts pass ', n_pass, ' launches 0 bytes 0 waits 0'
    Endif
    Flush(unit)
    in_pass = .false.
  end Subroutine Shell_trace_leave

  !> The rows of the pass: the wrap calls of a slice are one visit (their number per slice follows from Ltrot), the
  !> calls of one step within a visit are one row.
  Subroutine write_pass()
    Character (len=2*NLEN+1) :: slots(NSTEP), variants(NSTEP)
    Character (len=40) :: kinds(NSTEP)
    Character (len=2*VLEN) :: problem(NSTEP)
    Integer :: s, i, wraps, per_slice, visit, calls(NSTEP), order(NSTEP), n_order
    Do s = 1, NSTEP
       Call describe(s, slots(s), variants(s), kinds(s), problem(s))
    Enddo
    wraps = count(events(1:n_events) == TRACE_WRAP)
    per_slice = max(1, wraps/max(1, Ltrot))
    If (wraps /= per_slice*Ltrot) &
         & Write(unit,'(A,I0,A,I0,A,I0,A)') '# WRONG: ', wraps, ' wrap calls in pass ', n_pass, ' for ', Ltrot, ' slices'
    visit = 0
    wraps = 0
    calls = 0
    n_order = 0
    Do i = 1, n_events
       s = events(i)
       If (s == TRACE_WRAP) then
          If (mod(wraps, per_slice) == 0) then
             Call write_visit()
             visit = visit + 1
          Endif
          wraps = wraps + 1
       Endif
       If (calls(s) == 0) then
          n_order = n_order + 1
          order(n_order) = s
       Endif
       calls(s) = calls(s) + 1
    Enddo
    Call write_visit()
  contains
    Subroutine write_visit()
      Character (len=2*VLEN) :: check
      Integer :: j, k
      Do j = 1, n_order
         k = order(j)
         check = 'ok'
         If (len_trim(problem(k)) > 0) then
            check = 'WRONG: '//problem(k)
         Else If (calls(k) /= 1 .and. calls(k) /= Walker_group_size()) then
            Write(check,'(A,I0,A,I0,A)') 'WRONG: ', calls(k), ' calls for a group of ', Walker_group_size(), ' walkers'
         Endif
         Write(unit,'(I0,1X,I0,7(1X,A))') n_pass, visit, trim(step_name(k)), trim(slots(k)), &
              & itoa(Walker_group_size()), itoa(calls(k)), trim(variants(k)), trim(kinds(k)), trim(check)
      Enddo
      calls = 0
      n_order = 0
    End Subroutine write_visit
  end Subroutine write_pass

  !> Slots, variants, kinds and the first problem of the step \p s.
  Subroutine describe(s, slots, variants, kinds, problem)
    Integer, intent(in) :: s
    Character (len=*), intent(out) :: slots, variants, kinds, problem
    Character (len=NLEN) :: variant
    Character (len=20) :: kind
    Character (len=VLEN) :: why
    Integer :: k
    slots = ''; variants = ''; kinds = ''; problem = ''
    If (s == TRACE_UNKNOWN) problem = 'a timer of the shell that the trace does not know'
    Do k = 1, 2
       If (len_trim(slot_of(k,s)) == 0) cycle
       variant = '-'; kind = '-'; why = ''
       If (slot_of(k,s) /= '-') then
          variant = Coverage_variant(trim(slot_of(k,s)))
          Call Coverage_check_variant(trim(slot_of(k,s)), trim(variant), kind, why)
          If (len_trim(why) == 0) Call check_dispatcher(trim(slot_of(k,s)), trim(variant), trim(kind) /= 'cpu', why)
       Endif
       If (k == 1) then
          slots = slot_of(k,s); variants = variant; kinds = kind
       Else
          slots = trim(slots)//'+'//slot_of(k,s); variants = trim(variants)//'+'//variant; kinds = trim(kinds)//'+'//kind
       Endif
       If (len_trim(problem) == 0) problem = why
    Enddo
  end Subroutine describe

  !> The registry names the variant; the dispatcher of a slot knows where the one it calls works. They must agree.
  !> The dispatchers of stab_scheme and time_displaced do not say.
  Subroutine check_dispatcher(slot, variant, device, why)
    Character (len=*), intent(in) :: slot, variant
    Logical, intent(in) :: device
    Character (len=*), intent(inout) :: why
    Logical :: runs
    Select case (slot)
    Case ('propagate_slice');   runs = Propagate_slice_on_device()
    Case ('Sequential_scheme'); runs = Local_update_on_device()
    Case ('measure');           runs = Measure_on_device()
    Case ('walker_sync');       runs = Walker_sync_on_device()
    Case default;               return
    End select
    If (runs .neqv. device) why = 'the dispatcher of slot '//slot//' does not run the registered variant '//variant// &
         & ' (one works on the device, the other on the host)'
  end Subroutine check_dispatcher

  Function itoa(i) result(s)
    Integer, intent(in) :: i
    Character (len=:), allocatable :: s
    Character (len=12) :: t
    Write(t,'(I0)') i
    s = trim(t)
  end Function itoa

end module shell_trace_mod
