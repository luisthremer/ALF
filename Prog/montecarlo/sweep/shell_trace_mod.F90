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
!> Trace of the sweep shell (docs/adr/0018, "Correctness"; luisthremer/ALF#516): which slots a sweep called, in which step,
!> for which time slice and walkers, and which variant ran.
!>
!> @details
!> Off by default. A test turns it on with Shell_trace_open after the set-up; no input file does. There are two sources:
!>  * the steps: the timer calls Slot_timer_start / Slot_timer_stop of the shell (device_path_mod) say which step runs;
!>  * the slot calls: noted where the variant is called, with the arguments of that call. Slot measure notes them itself
!>    (Coverage_call in slot_measure_mod). The other slots are procedure pointers without code of their own: Attach puts a
!>    wrapper of this module between the pointer and the variant it pointed at. The wrapper notes the call and passes
!>    it on unchanged. Without a trace the pointers and the calls are as if this module did not exist.
!> A row therefore says that the call took place. It does not say that the variant computed the right thing: a propagator
!> that does nothing gives a perfect trace. That is the business of the tests that compare results.
!>
!> The file is text: words separated by one blank; lines that start with # are no rows. The rows of a pass (Sweep_up or
!> Sweep_down of one group) are written when it ends, one per slot and step:
!> \verbatim
!> # ALF shell trace 2
!> # pass visit step slot slice walkers nw calls variant kind check
!> 1 4 wrap propagate_slice 4 - 4 1 host cpu ok
!> 1 4 wrap Sequential_scheme 4 0..3 4 16 standard cpu ok
!> 1 4 stabilise stab_scheme 4 0..3 1 4 householder_qr/host cpu ok
!> untraced global_moves issue 465
!> # counts pass 1 launches 0 bytes 0 waits 0
!> \endverbatim
!>  * pass     number of the pass since the start of the run, over all groups
!>  * visit    how many slices the pass has updated so far, 0 before the first
!>  * step     stab_begin, wrap (propagation and local updates), stabilise, sync, measure, tau_m, tau_p; - for a slot call
!>             outside every step
!>  * slot     setting name of the slot that was called. The rows of a step stand in the order of the first calls.
!>  * slice    time slices the calls named, a..b for a run of them; - if the interface of the slot carries none
!>  * walkers  logical numbers of the walkers the calls named, in the order they were served; a walker served twice by a slot
!>             that serves it once per step stands there twice. - if the interface carries none.
!>  * nw       walkers per call: the width for a group call, 1 for a loop over the walkers
!>  * calls    number of calls (Sequential_scheme: ratios of proposals, or whole passes over the vertices)
!>  * variant  name of the variant the dispatcher called (stab_scheme: scheme/variant)
!>  * kind     cpu, offload or vendor; with (inactive) if the device path of the run is off and it works on host data
!>  * check    ok, or WRONG: and the reason up to the end of the line. Wrong are a step without the call of a slot it
!>             needs, a slot call outside a step, and a variant that is not the one the settings name or that this build
!>             cannot have (Coverage_running).
!>
!> untraced <name> issue <n>: something ran that has no rows; one row per name and pass. A name slot:operation, and
!> cgr_phase, is a part of a slot call that has its row. Any other name is a route that the shell does not cover yet; slot calls it
!> makes outside a pass have no rows. The routes that run inside wrap (moves on a time slice, MALA vertices) can take the
!> place of Sequential_scheme; a wrap step with such a route is not wrong without it.
!>
!> Two runs do the same steps if columns 1 to 5 agree, and serve the same walkers if column 6 agrees too:
!> \verbatim
!> grep -v '^#' shell_trace.txt | cut -d' ' -f1-6
!> \endverbatim
!> That is the order of the steps and slot calls, not the code between them: a separate route for one walker that calls the
!> same slots leaves the same rows (luisthremer/ALF#558).
!> The counts of a pass are those of its group. bytes: all copies between host and device (Sync_bytes). launches: a number
!> with + is a lower bound, because only the propagation and force kernels count theirs. waits: - because no build counts
!> them. A build without a device path writes 0 for all three.
!--------------------------------------------------------------------
module shell_trace_mod

  Use iso_fortran_env, only: int64, error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accel_coverage_mod, only: Coverage_running, Coverage_watch, Coverage_is_watched, WATCH_VARIANT
  Use accel_config_mod, only: NLEN, VLEN, MAXS, VK_CPU, VK_VENDOR, ACCEL_STABLE, Accel_get_str, Accel_slot_kinds
  Use accelerate_mod, only: Propagate_slice, Propagate_slice_add, Propagate_slice_pick, Propagate_slice_on_device, &
       & Propagate_slice_takes_group, Local_wrap, Local_ratio, Local_accept, Local_flush, Local_pass, Local_update_add, &
       & Local_update_pick, Local_update_on_device, Local_update_takes_group
  Use slot_propagate_mod, only: propagate_slice_if
  Use slot_local_update_mod, only: local_wrap_if, local_ratio_if, local_accept_if, local_flush_if
  Use slot_walker_sync_mod, only: walker_sync_g_if, Walker_to_host, Walker_to_device, Walker_host_sweep, Walker_sync_g, Walker_sync_group, &
       & Walker_sync_add, Walker_sync_pick, Walker_sync_on_device
  Use weight_phase_mod, only: g_check_t
  Use qmc_group_mod, only: walker_group_t
  Use stabilisation_mod, only: stab_op_t, stab_apply_if, stab_begin_if, stab_step_if, Stab_apply, Stab_apply_add, Stab_begin, Stab_step, Stab_resident_begin, Stabilise_resident, &
       & Stab_resident_tau_reset, Stab_resident_tau_wrap, Stab_variant_add, Stab_group_add, Stab_pick
  Use time_displaced_mod, only: Tau_workspace, tau_check_t, tau_member_t, tau_begin_if, tau_slice_if, tau_stab_if, &
       & tau_end_if, Tau_step_begin, Tau_step_slice, Tau_step_stab, &
       & Tau_step_end, Tau_resident_slice, Tau_resident_stab, Tau_step_add, Tau_step_pick, Tau_step_on_device
  Use device_memory_mod, only: Device_workspace
  Use UDV_State_mod, only: UDV_State
  Use Fields_mod, only: Fields
  Use field_state_mod, only: field_view_t
  Use qmc_walker_mod, only: qmc_walker_t

  Implicit none
  private
  public :: Shell_trace_open, Shell_trace_close, Shell_trace_enter, Shell_trace_leave, Shell_trace_require

  Logical, protected, public :: shell_trace_on = .false.

  !> Steps of the shell. TRACE_PASS encloses the others and gives no row of its own.
  Integer, parameter, public :: TRACE_PASS = 0, TRACE_BEGIN = 1, TRACE_WRAP = 2, TRACE_STAB = 3, TRACE_SYNC = 4, &
       &                        TRACE_MEASURE = 5, TRACE_TAU_M = 6, TRACE_TAU_P = 7, TRACE_UNKNOWN = 8
  Integer, parameter :: NO_STEP = 9, NSTEP = 9
  Character (len=10), parameter :: step_name(NSTEP) = [ Character(len=10) :: 'stab_begin', 'wrap', 'stabilise', 'sync', &
       & 'measure', 'tau_m', 'tau_p', 'unknown', '-' ]
  Integer, parameter :: SLEN = 20
  ! the slots a step cannot do without: a step in which one of them is not called is WRONG
  Character (len=SLEN), parameter :: needs(2,NSTEP) = reshape([ Character(len=SLEN) :: 'stab_scheme', '', &
       & 'propagate_slice', 'Sequential_scheme', 'stab_scheme', '', 'walker_sync', '', 'measure', '', &
       & 'time_displaced', 'measure', 'measure', '', '', '', '', '' ], [2,NSTEP])
  Integer, parameter :: NO_SLICE = -huge(1)      ! the call names no slice

  !> The calls of one slot in one step.
  Type :: row_t
     Integer :: step = NO_STEP
     Character (len=SLEN) :: slot = ''
     Integer, allocatable :: slices(:), walkers(:), widths(:)
     Integer :: calls = 0
     Character (len=NLEN) :: variant = '-'
     Character (len=20) :: kind = '-'
     Character (len=VLEN) :: problem = ''
  End type row_t

  Integer :: unit = 0
  Integer :: n_pass = 0, visit = 0
  Logical :: in_pass = .false.
  Integer :: step_now = NO_STEP
  Logical :: seen(2) = .false.                   ! the needed slots called since the running step began
  Type (row_t), allocatable :: rows(:)           ! the rows of the running visit
  Integer :: n_rows = 0
  Integer :: wrapped = 0                         ! walkers served by the wrap steps of the running visit
  Integer, parameter :: MAXU = 16
  Logical :: route_ran = .false.                 ! a route outside the shell ran since the last pass
  Integer :: n_untraced = 0
  Character (len=2*SLEN) :: untraced(MAXU) = ''
  Integer(int64) :: bytes0 = 0, launches0 = 0
  Integer :: n_attached = 0

  ! interfaces that the slot modules keep to themselves
  abstract interface
     subroutine pass_if(lanes, G, n, nfl, nw, nt, n1, n2, dir, phase, propose_s0, done)
       import :: field_view_t
       Type (field_view_t), intent(in) :: lanes(:)
       Integer, intent(in) :: n, nfl, nw, nt, n1, n2, dir
       Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
       Complex (Kind=Kind(0.d0)), intent(inout) :: phase(nw)
       Logical, intent(in) :: propose_s0
       Logical, intent(out) :: done
     end subroutine pass_if
     subroutine sync_group_if(group, point, first)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(in) :: group(:)
       Integer, intent(in) :: point
       Integer, intent(out) :: first
     end subroutine sync_group_if
     subroutine group_begin_if(group, first, dir)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, dir
     end subroutine group_begin_if
     subroutine group_step_if(group, first, nst, dir)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, nst, dir
     end subroutine group_step_if
     subroutine group_reset_if(group, first)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first
     end subroutine group_reset_if
     subroutine group_wrap_if(group, first, ntau, ntau1)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, ntau, ntau1
     end subroutine group_wrap_if
     subroutine group_tau_slice_if(members, first, t, interval)
       import :: tau_member_t
       Type (tau_member_t), intent(in) :: members(:)
       Integer, intent(in) :: first, t, interval
     end subroutine group_tau_slice_if
     subroutine group_tau_stab_if(members, first, nst, chk)
       import :: tau_member_t, tau_check_t
       Type (tau_member_t), intent(in) :: members(:)
       Integer, intent(in) :: first, nst
       Type (tau_check_t), intent(out) :: chk(:,:,:)
     end subroutine group_tau_stab_if
  end interface

  ! what the pointers of the slots pointed at when the wrappers were put in
  ! (an abstract interface for each: nvfortran crashes in the call of a pointer declared with the wrapper that calls it)
  procedure(propagate_slice_if), pointer :: next_propagate => null()
  procedure(local_ratio_if), pointer :: next_ratio => null()
  procedure(pass_if), pointer :: next_pass => null()
  procedure(local_wrap_if), pointer :: next_wrap => null()
  procedure(local_accept_if), pointer :: next_accept => null()
  procedure(local_flush_if), pointer :: next_flush => null()
  procedure(walker_sync_g_if), pointer :: next_sync_g => null()
  procedure(sync_group_if), pointer :: next_sync_group => null()
  procedure(stab_begin_if), pointer :: next_stab_begin => null()
  procedure(stab_step_if), pointer :: next_stab_step => null()
  procedure(stab_apply_if), pointer :: next_stab_apply => null()
  procedure(group_reset_if), pointer :: next_tau_reset => null()
  procedure(group_wrap_if), pointer :: next_tau_wrap => null()
  procedure(group_begin_if), pointer :: next_group_begin => null()
  procedure(group_step_if), pointer :: next_group_step => null()
  procedure(tau_begin_if), pointer :: next_tau_begin => null()
  procedure(tau_slice_if), pointer :: next_tau_slice => null()
  procedure(tau_stab_if), pointer :: next_tau_stab => null()
  procedure(tau_end_if), pointer :: next_tau_end => null()
  procedure(group_tau_slice_if), pointer :: next_group_tau_slice => null()
  procedure(group_tau_stab_if), pointer :: next_group_tau_stab => null()

contains

  !> @brief Turns the trace on and starts its file; after the set-up, when every slot has its variant. One process, one
  !> file: the caller names a file per process.
  Subroutine Shell_trace_open(file)
    Character (len=*), intent(in) :: file
    Integer :: ios
    If (shell_trace_on) Call Shell_trace_close()
    Open (newunit=unit, file=file, status='replace', action='write', iostat=ios)
    If (ios /= 0) then
       Write(error_unit,'(2A)') ' Error: cannot write the shell trace ', file
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    Write(unit,'(A)') '# ALF shell trace 2', '# pass visit step slot slice walkers nw calls variant kind check'
    n_pass = 0
    in_pass = .false.
    step_now = NO_STEP
    n_untraced = 0
    route_ran = .false.
    If (.not. allocated(rows)) allocate(rows(16))
    n_rows = 0
    Call check_slots()
    Call attach()
    Call Coverage_watch(.true., note_call, note_route)
    shell_trace_on = .true.
  end Subroutine Shell_trace_open

  !> Every slot of the registry must be one this module knows how to trace, or says that it does not.
  Subroutine check_slots()
    Integer :: n, i
    Character (len=NLEN) :: s(MAXS)
    Logical :: has(VK_CPU:VK_VENDOR, MAXS), placed(MAXS)
    Call Accel_slot_kinds(n, s, has, placed)
    Do i = 1, n
       Select case (s(i))
       Case ('propagate_slice', 'Sequential_scheme', 'measure', 'walker_sync', 'stab_scheme', 'time_displaced')  ! rows
       Case ('langevin_forces')                   ! part of the untraced routes Langevin, HMC, MALA
       Case ('cgr_phase')                         ! untraced, inside stab_scheme (note_stab_parts)
       Case default
          Call Shell_trace_require('', trim(s(i)))
       End select
    Enddo
  end Subroutine check_slots

  !> @brief Stops unless this module knows \p operation, a procedure pointer of the slot module \p module_name: it has a
  !> wrapper or a note here, or is one of the operations whose calls are not traced and are listed as such.
  !> @details The names come from outside: the traced program calls this for every procedure pointer that its build finds in
  !> the source of the slot modules (testsuite/Shell.tests/slot_operations.py). An operation that is new to a slot stops
  !> the trace here and is not passed over in silence.
  Subroutine Shell_trace_require(module_name, operation)
    Character (len=*), intent(in) :: module_name, operation
    Select case (operation)
    Case ('Propagate_slice', 'Local_ratio', 'Local_pass', 'chosen_eq', 'chosen_tau', 'Walker_sync_g', 'Walker_sync_group', &
         & 'Stab_apply', 'Stab_begin', 'Stab_step', 'Stab_resident_begin', 'Stabilise_resident', 'Tau_step_begin', &
         & 'Tau_step_slice', 'Tau_step_stab', 'Tau_step_end', 'Tau_resident_slice', 'Tau_resident_stab')     ! rows
    Case ('Local_wrap', 'Local_accept', 'Local_flush', 'Stab_resident_tau_reset', 'Stab_resident_tau_wrap')   ! untraced rows
    Case ('Forces_pass', 'Forces_reset', 'Forces_on_device_now')               ! part of the routes Langevin, HMC, MALA (#465)
    Case ('Walker_to_host', 'Walker_to_device', 'Walker_host_sweep')           ! copies around a sweep (#508): no rows
    Case default
       Write(error_unit,'(5A)') ' Error: the shell trace does not know ', operation, ' of ', module_name, &
            & ': give it a wrapper in shell_trace_mod, or list it there as not traced'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    End select
  end Subroutine Shell_trace_require

  !> @brief Turns the trace off and closes its file. The wrappers stay in place and only pass calls on.
  Subroutine Shell_trace_close()
    If (.not. shell_trace_on) return
    shell_trace_on = .false.
    Call Coverage_watch(.false.)
    Close(unit)
  end Subroutine Shell_trace_close

  !> @brief A timer call of the shell starts \p step (TRACE_*). \p launches, \p bytes: counters of the process so far.
  Subroutine Shell_trace_enter(step, launches, bytes)
    Integer, intent(in) :: step
    Integer(int64), intent(in) :: launches, bytes
    If (step == TRACE_PASS) then
       Call attach()                 ! again, if a slot was pointed at another variant since
       in_pass = .true.
       n_pass = n_pass + 1
       visit = 0
       wrapped = 0
       launches0 = launches
       bytes0 = bytes
       return
    Endif
    If (.not. in_pass) Write(unit,'(3A)') '# WRONG: step ', trim(step_name(step)), ' outside a pass'
    ! A slice is one wrap step for the group or one per walker: a new visit begins when the last one has served all.
    If (step == TRACE_WRAP .and. mod(wrapped, wraps_per_visit()) == 0) then
       Call write_rows()
       visit = visit + 1
    Endif
    If (step == TRACE_WRAP) wrapped = wrapped + 1
    step_now = step
    seen = .false.
  end Subroutine Shell_trace_enter

  !> @brief The timer call of \p step ends; the end of a pass writes its counts. \p counted: this build counts device work
  !> (else there is none).
  Subroutine Shell_trace_leave(step, launches, bytes, counted)
    Integer, intent(in) :: step
    Integer(int64), intent(in) :: launches, bytes
    Logical, intent(in) :: counted
    Integer :: k
    If (step /= TRACE_PASS) then
       Do k = 1, 2
          If (len_trim(needs(k,step)) == 0 .or. seen(k)) cycle
          Write(unit,'(I0,1X,I0,4A)') n_pass, visit, ' ', trim(step_name(step)), ' '//trim(needs(k,step)), &
               & ' - - 0 0 - - WRONG: step without a call of slot '//trim(needs(k,step))
       Enddo
       If (step == TRACE_UNKNOWN) Write(unit,'(A)') '# WRONG: a timer of the shell that the trace does not know'
       step_now = NO_STEP
       return
    Endif
    Call write_rows()
    If (counted) then
       Write(unit,'(A,I0,A,I0,A,I0,A)') '# counts pass ', n_pass, ' launches ', launches-launches0, '+ bytes ', bytes-bytes0, ' waits -'
    Else
       Write(unit,'(A,I0,A)') '# counts pass ', n_pass, ' launches 0 bytes 0 waits 0'
    Endif
    Flush(unit)
    in_pass = .false.
    n_untraced = 0
    route_ran = .false.
  end Subroutine Shell_trace_leave

  !> Wrap steps per slice: 1 if the last one served the whole group, else the number of its walkers.
  Integer Function wraps_per_visit()
    Use qmc_walker_mod, only: Walker_group_size
    Integer :: i
    wraps_per_visit = Walker_group_size()
    Do i = 1, n_rows
       If (rows(i)%step == TRACE_WRAP .and. rows(i)%slot == 'propagate_slice') &
            & wraps_per_visit = max(1, Walker_group_size()/max(1, rows(i)%widths(1)))
    Enddo
  end Function wraps_per_visit

  !> A route outside the shell runs. Its slot calls outside a pass are its own.
  Subroutine note_route(name, issue)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: issue
    route_ran = .true.
    If (step_now == TRACE_WRAP) then
       Where (needs(:,TRACE_WRAP) == 'Sequential_scheme') seen = .true.
    Endif
    Call note_untraced(name, issue)
  end Subroutine note_route

  !> Something ran that has no rows: one untraced row, once per pass.
  Subroutine note_untraced(name, issue)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: issue
    If (.not. shell_trace_on) return
    If (any(untraced(1:n_untraced) == name) .or. n_untraced == MAXU) return
    n_untraced = n_untraced + 1
    untraced(n_untraced) = name
    Write(unit,'(3A,I0)') 'untraced ', name, ' issue ', issue
    Flush(unit)
  end Subroutine note_untraced

  !> The dispatch of \p slot calls its variant. Under walker_parallel stab_scheme is called by several threads.
  Subroutine note_call(slot, slice, nw, n, walkers)
    Character (len=*), intent(in) :: slot
    Integer, intent(in) :: slice, nw, n, walkers(n)
    If (.not. shell_trace_on) return
    !$omp critical (shell_trace_note)
    Call add_call(slot, slice, nw, n, walkers)
    !$omp end critical (shell_trace_note)
  end Subroutine note_call

  Subroutine add_call(slot, slice, nw, n, walkers)
    Character (len=*), intent(in) :: slot
    Integer, intent(in) :: slice, nw, n, walkers(n)
    Type (row_t), allocatable :: more(:)
    Integer :: i
    Logical :: once
    Integer :: number(1)          ! named arrays, no array expressions, as arguments: nvfortran (KNOWN_ISSUES MG8)
    If (.not. in_pass) then
       If (.not. route_ran) Write(unit,'(3A)') '# WRONG: call of slot ', slot, ' outside a pass'
       return
    Endif
    Where (needs(:,step_now) == slot) seen = .true.
    ! Outside a step the slices tell the steps apart, so each slice has its row
    Do i = 1, n_rows
       If (rows(i)%step /= step_now .or. rows(i)%slot /= slot) cycle
       If (step_now /= NO_STEP .or. any(rows(i)%slices == slice)) exit
    Enddo
    If (i > n_rows) then
       If (n_rows == size(rows)) then
          allocate(more(2*n_rows))
          more(1:n_rows) = rows
          call move_alloc(more, rows)
       Endif
       n_rows = n_rows + 1
       rows(i)%step = step_now
       rows(i)%slot = slot
       rows(i)%calls = 0
       allocate(rows(i)%slices(0), rows(i)%walkers(0), rows(i)%widths(0))
       Call Coverage_running(slot, rows(i)%variant, rows(i)%kind, rows(i)%problem)
       If (step_now == NO_STEP .and. len_trim(rows(i)%problem) == 0) rows(i)%problem = 'slot call outside a step'
    Endif
    ! one call per walker and step, except where the step itself is a loop over vertices or slices
    once = .not. (slot == 'Sequential_scheme' .or. step_now == TRACE_TAU_M .or. step_now == TRACE_TAU_P)
    rows(i)%calls = rows(i)%calls + 1
    number(1) = slice
    Call collect(rows(i)%slices, 1, number, .true.)
    number(1) = nw
    Call collect(rows(i)%widths, 1, number, .true.)
    Call collect(rows(i)%walkers, n, walkers, .not. once)
  end Subroutine add_call

  !> Appends the numbers \p new to \p list, with \p distinct only those that are not in it.
  Subroutine collect(list, n, new, distinct)
    Integer, allocatable, intent(inout) :: list(:)
    Integer, intent(in) :: n, new(n)
    Logical, intent(in) :: distinct
    Integer, allocatable :: longer(:)
    Integer :: i, m
    Do i = 1, n
       m = size(list)
       If (distinct) then
          If (any(list == new(i))) cycle
       Endif
       allocate(longer(m+1))
       longer(1:m) = list
       longer(m+1) = new(i)
       call move_alloc(longer, list)
    Enddo
  end Subroutine collect

  !> Writes the rows of the running visit.
  Subroutine write_rows()
    Integer :: i
    Character (len=VLEN+8) :: check
    Do i = 1, n_rows
       check = 'ok'
       If (len_trim(rows(i)%problem) > 0) check = 'WRONG: '//rows(i)%problem
       Write(unit,'(I0,1X,I0,5(1X,A),1X,I0,3(1X,A))') n_pass, visit, trim(step_name(rows(i)%step)), trim(rows(i)%slot), &
            & runs(rows(i)%slices), runs(rows(i)%walkers), runs(rows(i)%widths), rows(i)%calls, trim(rows(i)%variant), &
            & trim(rows(i)%kind), trim(check)
       deallocate(rows(i)%slices, rows(i)%walkers, rows(i)%widths)
    Enddo
    n_rows = 0
  end Subroutine write_rows

  !> The numbers as text: 1..4,9 for 1 2 3 4 9; - if there are none.
  Function runs(list) result(text)
    Integer, intent(in) :: list(:)
    Character (len=:), allocatable :: text
    Character (len=32) :: piece
    Integer :: i, j
    text = ''
    i = 1
    Do while (i <= size(list))
       j = i
       Do while (j < size(list))
          If (list(j+1) /= list(j)+1) exit
          j = j + 1
       Enddo
       If (list(i) /= NO_SLICE) then
          If (j == i) Write(piece,'(I0)') list(i)
          If (j > i) Write(piece,'(I0,A,I0)') list(i), '..', list(j)
          If (len(text) > 0) text = text//','
          text = text//trim(piece)
       Endif
       i = j + 1
    Enddo
    If (len(text) == 0) text = '-'
  end Function runs

  ! ---------------------------------------------------------------- the wrappers

  !> Puts a wrapper before the variant of every slot that is a bare procedure pointer, unless it is there already. The
  !> slot keeps its answers on where it works and whether it takes a group, and the new variant starts as a copy of the one
  !> it wraps (WATCH_VARIANT in the *_add routines): an operation without a wrapper stays what it is in production, so the
  !> shell takes the same route with the trace as without it.
  Subroutine attach()
    Character (len=len(WATCH_VARIANT)+12) :: name
    Character (len=NLEN) :: scheme
    n_attached = n_attached + 1
    Write(name,'(A,I0)') WATCH_VARIANT, n_attached
    If (.not. Coverage_is_watched('propagate_slice')) then
       next_propagate => Propagate_slice
       Call Propagate_slice_add(trim(name), watch_propagate, ACCEL_STABLE, Propagate_slice_on_device(), &
            & takes_group=Propagate_slice_takes_group())
       Call Propagate_slice_pick(trim(name))
    Endif
    If (.not. Coverage_is_watched('Sequential_scheme')) then
       next_wrap => Local_wrap
       next_ratio => Local_ratio
       next_accept => Local_accept
       next_flush => Local_flush
       next_pass => Local_pass
       Call Local_update_add(trim(name), watch_wrap, watch_ratio, watch_accept, watch_flush, ACCEL_STABLE, &
            & Local_update_on_device(), pass=watch_pass, takes_group=Local_update_takes_group())
       Call Local_update_pick(trim(name))
    Endif
    If (.not. Coverage_is_watched('walker_sync')) then
       next_sync_g => Walker_sync_g
       If (associated(Walker_sync_group)) then
          next_sync_group => Walker_sync_group
          Call Walker_sync_add(trim(name), Walker_to_host, Walker_to_device, Walker_host_sweep, watch_sync_g, ACCEL_STABLE, &
               & Walker_sync_on_device(), watch_sync_group)
       Else
          Call Walker_sync_add(trim(name), Walker_to_host, Walker_to_device, Walker_host_sweep, watch_sync_g, ACCEL_STABLE, &
               & Walker_sync_on_device())
       Endif
       Call Walker_sync_pick(trim(name))
    Endif
    If (.not. Coverage_is_watched('stab_scheme')) then
       scheme = Accel_get_str('stab_scheme')
       next_stab_begin => Stab_begin
       next_stab_step => Stab_step
       Call Stab_variant_add(trim(scheme), trim(name), watch_stab_begin, watch_stab_step, .false.)
       If (associated(Stab_apply)) then
          next_stab_apply => Stab_apply
          Call Stab_apply_add(trim(scheme), trim(name), watch_stab_apply)
       Endif
       If (associated(Stabilise_resident)) then
          next_group_begin => Stab_resident_begin
          next_group_step => Stabilise_resident
          If (associated(Stab_resident_tau_reset)) then
             next_tau_reset => Stab_resident_tau_reset
             next_tau_wrap => Stab_resident_tau_wrap
             Call Stab_group_add(trim(scheme), trim(name), watch_group_begin, watch_group_step, watch_tau_reset, watch_tau_wrap)
          Else
             Call Stab_group_add(trim(scheme), trim(name), watch_group_begin, watch_group_step)
          Endif
       Endif
       Call Stab_pick(trim(scheme), trim(name))
    Endif
    If (.not. Coverage_is_watched('time_displaced')) then
       next_tau_begin => Tau_step_begin
       next_tau_slice => Tau_step_slice
       next_tau_stab => Tau_step_stab
       next_tau_end => Tau_step_end
       If (associated(Tau_resident_slice)) then
          next_group_tau_slice => Tau_resident_slice
          next_group_tau_stab => Tau_resident_stab
          Call Tau_step_add(trim(name), watch_tau_begin, watch_tau_slice, watch_tau_stab, watch_tau_end, ACCEL_STABLE, &
               & Tau_step_on_device(), watch_group_tau_slice, watch_group_tau_stab)
       Else
          Call Tau_step_add(trim(name), watch_tau_begin, watch_tau_slice, watch_tau_stab, watch_tau_end, ACCEL_STABLE, &
               & Tau_step_on_device())
       Endif
       Call Tau_step_pick(trim(name))
    Endif
  end Subroutine attach

  !> The walkers of a call, as a plain array.
  Subroutine note_group(slot, slice, nw, group)
    Character (len=*), intent(in) :: slot
    Integer, intent(in) :: slice, nw
    Type (qmc_walker_t), intent(in) :: group(:)
    Integer :: ids(size(group)), i
    Do i = 1, size(group)
       ids(i) = group(i)%logical_id
    Enddo
    Call note_call(slot, slice, nw, size(ids), ids)
  end Subroutine note_group

  !> A call that does not name its walkers.
  Subroutine note_nameless(slot, slice, nw)
    Character (len=*), intent(in) :: slot
    Integer, intent(in) :: slice, nw
    Integer :: none(1)
    none = 0
    Call note_call(slot, slice, nw, 0, none)
  end Subroutine note_nameless

  Subroutine note_lanes(slot, slice, nw, lanes)
    Character (len=*), intent(in) :: slot
    Integer, intent(in) :: slice, nw
    Type (field_view_t), intent(in) :: lanes(:)
    Integer :: ids(size(lanes)), i
    Do i = 1, size(lanes)
       ids(i) = lanes(i)%logical_id
    Enddo
    Call note_call(slot, slice, nw, size(ids), ids)
  end Subroutine note_lanes

  Subroutine watch_propagate(G, n, nfl, nw, t, dir)
    Integer, intent(in) :: n, nfl, nw, t, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Call note_nameless('propagate_slice', t, nw)
    Call next_propagate(G, n, nfl, nw, t, dir)
  end Subroutine watch_propagate

  Subroutine watch_ratio(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
    Complex (Kind=Kind(0.d0)), intent(out) :: ratio(nw)
    Logical, intent(in) :: explicit_g
    ! With an explicit G the proposal belongs to a global move on the slice or to a MALA vertex: Coverage_untraced says so.
    If (.not. explicit_g) Call note_lanes('Sequential_scheme', nt, nw, lanes)
    Call next_ratio(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
  end Subroutine watch_ratio

  !> The operations around a ratio: they have no rows, but the trace says that they ran.
  Subroutine note_update_parts()
    Call note_untraced('Sequential_scheme:wrap+accept+flush', 560)
  end Subroutine note_update_parts

  Subroutine watch_wrap(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: field(nw)
    Logical, intent(in) :: explicit_g
    Call note_update_parts()
    Call next_wrap(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
  end Subroutine watch_wrap

  Subroutine watch_accept(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw)
    Logical, intent(in) :: acc(nw), explicit_g
    Call note_update_parts()
    Call next_accept(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
  end Subroutine watch_accept

  Subroutine watch_flush(lanes, G, n, nfl, nw, point)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, point
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Call note_update_parts()
    Call next_flush(lanes, G, n, nfl, nw, point)
  end Subroutine watch_flush

  Subroutine watch_pass(lanes, G, n, nfl, nw, nt, n1, n2, dir, phase, propose_s0, done)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, n1, n2, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(inout) :: phase(nw)
    Logical, intent(in) :: propose_s0
    Logical, intent(out) :: done
    Call next_pass(lanes, G, n, nfl, nw, nt, n1, n2, dir, phase, propose_s0, done)
    If (done) Call note_lanes('Sequential_scheme', nt, nw, lanes)    ! else the variant did nothing
  end Subroutine watch_pass

  Subroutine watch_sync_g(walker, point, on_dev)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: point
    Logical, intent(out) :: on_dev
    Integer :: id(1)
    id(1) = walker%logical_id
    Call note_call('walker_sync', NO_SLICE, 1, 1, id)
    Call next_sync_g(walker, point, on_dev)
  end Subroutine watch_sync_g

  Subroutine watch_sync_group(group, point, first)
    Type (qmc_walker_t), intent(in) :: group(:)
    Integer, intent(in) :: point
    Integer, intent(out) :: first
    Call note_group('walker_sync', NO_SLICE, size(group), group)
    Call next_sync_group(group, point, first)
  end Subroutine watch_sync_group

  Subroutine watch_stab_begin(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    Integer :: id(1)
    id(1) = walker%logical_id
    Call note_call('stab_scheme', NO_SLICE, 1, 1, id)
    Call next_stab_begin(walker, dir)
  end Subroutine watch_stab_begin

  Subroutine watch_stab_step(walker, nst, dir, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t), intent(inout) :: chk(:)
    Integer :: id(1)
    id(1) = walker%logical_id
    Call note_call('stab_scheme', walker%Stab_nt(nst), 1, 1, id)
    Call note_stab_parts()
    Call next_stab_step(walker, nst, dir, chk)
  end Subroutine watch_stab_step

  !> The slot cgr_phase chooses inside a stabilisation step how the determinant phase is found. It has no call of its own.
  Subroutine note_stab_parts()
    Call note_untraced('cgr_phase', 513)
  end Subroutine note_stab_parts

  Subroutine watch_stab_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    If (size(ops) == 1) then                     ! the reset at the start of a sweep
       Call note_group('stab_scheme', NO_SLICE, size(group%walkers), group%walkers)
    Else
       Call note_group('stab_scheme', group%walkers(1)%Stab_nt(ops(1)%to), size(group%walkers), group%walkers)
       Call note_stab_parts()
    Endif
    Call next_stab_apply(group, ops, chk)
  end Subroutine watch_stab_apply

  !> The right propagation of the resident tau walk.
  Subroutine watch_tau_reset(group, first)
    Type (qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first
    Call note_untraced('stab_scheme:tau_reset+tau_wrap', 515)
    Call next_tau_reset(group, first)
  end Subroutine watch_tau_reset

  Subroutine watch_tau_wrap(group, first, ntau, ntau1)
    Type (qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first, ntau, ntau1
    Call note_untraced('stab_scheme:tau_reset+tau_wrap', 515)
    Call next_tau_wrap(group, first, ntau, ntau1)
  end Subroutine watch_tau_wrap

  Subroutine watch_group_begin(group, first, dir)
    Type (qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first, dir
    Call note_group('stab_scheme', NO_SLICE, size(group), group)
    Call next_group_begin(group, first, dir)
  end Subroutine watch_group_begin

  Subroutine watch_group_step(group, first, nst, dir)
    Type (qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first, nst, dir
    Call note_group('stab_scheme', group(1)%Stab_nt(nst), size(group), group)
    Call note_stab_parts()
    Call next_group_step(group, first, nst, dir)
  end Subroutine watch_group_step

  Subroutine watch_tau_begin(work, device, GR, GT0, G0T, G00, GTT)
    Type (Device_workspace), intent(inout) :: device
    Type (Tau_workspace), target, intent(inout) :: work
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(out) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    Call note_nameless('time_displaced', NO_SLICE, 1)
    Call next_tau_begin(work, device, GR, GT0, G0T, G00, GTT)
  end Subroutine watch_tau_begin

  Subroutine watch_tau_slice(work, device, nsigma, nt1, gtt)
    Type (Device_workspace), intent(inout) :: device
    Type (Tau_workspace), target, intent(inout) :: work
    Type (Fields), intent(in) :: nsigma
    Integer, intent(in) :: nt1
    Logical, intent(in) :: gtt
    Call note_nameless('time_displaced', nt1, 1)
    Call next_tau_slice(work, device, nsigma, nt1, gtt)
  end Subroutine watch_tau_slice

  Subroutine watch_tau_stab(work, device, nsigma, GR, udvst, nst, ntst, nt1, chk)
    Type (Device_workspace), intent(inout) :: device
    Type (Tau_workspace), target, intent(inout) :: work
    Type (Fields), intent(in) :: nsigma
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Class (UDV_State), intent(in) :: udvst(:,:)
    Integer, intent(in) :: nst, ntst, nt1
    Type (tau_check_t), intent(out) :: chk(:,:)
    Call note_nameless('time_displaced', nt1, 1)
    Call next_tau_stab(work, device, nsigma, GR, udvst, nst, ntst, nt1, chk)
  end Subroutine watch_tau_stab

  Subroutine watch_tau_end(work, device)
    Type (Device_workspace), intent(inout) :: device
    Type (Tau_workspace), target, intent(inout) :: work
    Call note_nameless('time_displaced', NO_SLICE, 1)
    Call next_tau_end(work, device)
  end Subroutine watch_tau_end

  Subroutine watch_group_tau_slice(members, first, t, interval)
    Type (tau_member_t), intent(in) :: members(:)
    Integer, intent(in) :: first, t, interval
    Call note_nameless('time_displaced', t, size(members))
    Call next_group_tau_slice(members, first, t, interval)
  end Subroutine watch_group_tau_slice

  Subroutine watch_group_tau_stab(members, first, nst, chk)
    Type (tau_member_t), intent(in) :: members(:)
    Integer, intent(in) :: first, nst
    Type (tau_check_t), intent(out) :: chk(:,:,:)
    Call note_nameless('time_displaced', NO_SLICE, size(members))
    Call next_group_tau_stab(members, first, nst, chk)
  end Subroutine watch_group_tau_stab

end module shell_trace_mod
