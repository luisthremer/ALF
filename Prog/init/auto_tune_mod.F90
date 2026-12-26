!  Copyright (C) 2016 - 2026 The ALF project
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

!--------------------------------------------------------------------
!> @brief
!> Tunes a run once, at its first start (Auto_tune = .T. in &VAR_QMC, issue luisthremer/ALF#561). PROTOTYPE.
!>
!> @details
!> First start: this program runs itself for short trials in alf_tune_trials/ and writes the fastest setting to alf_tuned. Later
!> starts only read that file. A trial is a process of its own: it cannot change the random numbers or the memory of the run, and
!> one that fails only loses its candidate. The run itself has not touched the device yet.
!> GPU build: number of walkers (scheme and group size keep their defaults). CPU build: update scheme, N_walkers stays as given.
!> Not done yet: trials under MPI (an MPI run reads alf_tuned, it cannot write it), parameter sets of PARALLEL_PARAMS.
!--------------------------------------------------------------------
module auto_tune_mod

  Use iso_fortran_env, only: error_unit, output_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, alf_exit, ERROR_GENERIC
  Use accel_config_mod, only: Accel_gpu_build

  Implicit none
  private
  public :: Tune_apply, Tune_trial_done, Tune_check, Tune_clock, Tune_long_sweep

  Character (len=*), parameter :: TUNED = 'alf_tuned', DIR = 'alf_tune_trials', RESULT_FILE = 'tune_result'
  Integer, parameter :: MAX_WALKERS = 1024, MAX_TRIALS = 16
  Real (Kind=Kind(0.d0)), parameter :: GAIN = 1.10d0       ! four times the walkers must give this much more throughput
  Real (Kind=Kind(0.d0)), parameter :: LONGEST = 200.d0    ! no trial that is expected to take more seconds
  Character (len=256) :: tuned_for = ''   ! model line of the file in use ('' = no tuning)
  Character (len=256) :: trial_for = ''
  Character (len=100) :: table(MAX_TRIALS)
  Integer :: n_trials = 0

contains

  !> @brief The build a file alf_tuned belongs to.
  Pure Character (len=3) Function this_build()
    this_build = merge('gpu', 'cpu', Accel_gpu_build())
  End Function this_build

  !> @brief A first sweep of a trial that takes more seconds than this is the only one.
  Pure Real (Kind=Kind(0.d0)) Function Tune_long_sweep()
    Tune_long_sweep = merge(10.d0, 3.d0, Accel_gpu_build())
  End Function Tune_long_sweep

  !> @brief Seconds since an arbitrary start.
  Real (Kind=Kind(0.d0)) Function Tune_clock()
    Integer (int64) :: c, r
    Call system_clock(c, r)
    Tune_clock = real(c, kind(0.d0))/real(r, kind(0.d0))
  End Function Tune_clock

  !> @brief Reading rank, after &VAR_QMC and the acceleration file, before anything uses them: put the tuned values in, tune first if
  !> there is no file yet.
  Subroutine Tune_apply(several_ranks, N_walkers, accel_text, accel_name)
    Logical, intent(in) :: several_ranks
    Integer, intent(inout) :: N_walkers
    Character (len=:), allocatable, intent(inout) :: accel_text
    Character (len=*), intent(inout) :: accel_name
    Character (len=32) :: word, made_by, scheme
    Logical :: there, bin_there, h5_there, set_there
    Integer :: unit, ios, nw
    Character (len=256) :: line

    inquire (file=TUNED, exist=there)
    If (.not. there) then
       inquire (file='confin_0', exist=bin_there)
       inquire (file='confin_0.h5', exist=h5_there)
       inquire (file='confout.manifest', exist=set_there)
       If (bin_there .or. h5_there .or. set_there) then
          Write(output_unit,'(A)') ' Auto_tune: this folder has configurations but no '//TUNED//'; the run goes on with its settings.'
          Return
       Endif
       If (several_ranks) then
          Write(error_unit,'(A)') ' Error: Auto_tune cannot run trials under MPI yet. Copy '//TUNED//' from a run of one process.'
          Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
       Endif
       Call tune(N_walkers, len_trim(accel_name) > 0)
       inquire (file=TUNED, exist=there)
       If (.not. there) Return
    Endif

    made_by = ''; scheme = '-'; nw = 0
    Open (newunit=unit, file=TUNED, status='old', action='read')
    Do
       Read (unit, '(A)', iostat=ios) line
       If (ios /= 0) exit
       If (index(line, 'for ') == 1) tuned_for = line(5:)
       If (index(line, 'build ') == 1) Read (line, *) word, made_by
       If (index(line, 'N_walkers ') == 1) Read (line, *, iostat=ios) word, nw
       If (index(line, 'Sequential_scheme ') == 1) Read (line, *) word, scheme
       If (ios /= 0) exit
    Enddo
    Close (unit)
    If (nw < 1 .or. len_trim(tuned_for) == 0) then
       Write(error_unit,'(A)') ' Error: '//TUNED//' is not complete. Delete it to tune again (only in a folder without configurations).'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    N_walkers = nw
    If (scheme /= '-' .and. made_by == this_build() .and. len_trim(accel_name) == 0) then
       accel_text = '&ACCEL'//new_line('a')//'Sequential_scheme = "'//trim(scheme)//'"'//new_line('a')//'/'//new_line('a')
       accel_name = TUNED
    Endif
    Write(output_unit,'(A,I0,A)') ' Auto_tune: settings from '//TUNED//': N_walkers = ', nw, ', Sequential_scheme = '//trim(scheme)
  End Subroutine Tune_apply

  !> @brief The trials and the file alf_tuned.
  Subroutine tune(N_walkers, own_file)
    Integer, intent(in) :: N_walkers
    Logical, intent(in) :: own_file
    Integer :: best, nw, unit, i
    Real (Kind=Kind(0.d0)) :: t0, wall, rate, best_rate
    Character (len=16) :: scheme, names(3)

    t0 = Tune_clock()
    best = N_walkers; best_rate = 0.d0; scheme = '-'
    If (Accel_gpu_build()) then
       nw = 4
       Do
          Call trial(nw, '-', rate, wall)
          If (rate < GAIN*best_rate .or. rate <= 0.d0) exit
          best = nw; best_rate = rate
          If (4*nw > MAX_WALKERS .or. 4*wall > LONGEST) exit
          nw = 4*nw
       Enddo
       ! the value in between, if the last step was too far
       If (nw > best .and. best_rate > 0.d0) then
          Call trial(2*best, '-', rate, wall)
          If (rate > sqrt(GAIN)*best_rate) then
             best = 2*best; best_rate = rate
          Endif
       Endif
    Else If (own_file) then
       Write(output_unit,'(A)') ' Auto_tune: the acceleration file of the user stays; nothing else to tune in a CPU build.'
       Return
    Else
       names = [character(len=16) :: 'standard', 'delayed', 'submatrix']
       Do i = 1, 3
          Call trial(N_walkers, names(i), rate, wall)
          If (rate > best_rate) then
             scheme = names(i); best_rate = rate
          Endif
          ! the time of the next trial is not known; it is no longer than about twice this one
          If (2*wall > LONGEST) exit
       Enddo
    Endif
    Call execute_command_line('rmdir '//DIR//' 2>/dev/null')     ! stays if a trial failed: its output is there
    If (best_rate <= 0.d0) then
       Write(error_unit,'(A)') ' Warning: Auto_tune: no trial worked (see '//DIR//'); the run goes on with its settings.'
       Return
    Endif
    Open (newunit=unit, file=TUNED, status='new', action='write')
    Write(unit,'(A)') 'ALF auto-tuning. Delete this file to tune again, only in a folder without configurations.'
    Write(unit,'(A)') 'for '//trim(trial_for)
    Write(unit,'(A)') 'build '//this_build()
    Write(unit,'(A,I0)') 'N_walkers ', best
    Write(unit,'(A)') 'Sequential_scheme '//trim(scheme)
    Write(unit,'(A,F0.1,A)') 'tuning took ', Tune_clock()-t0, ' s'
    Write(unit,'(A)') 'trials: walkers, scheme, seconds per sweep and walker, sweeps per second, seconds of the trial'
    Do i = 1, n_trials
       Write(unit,'(A)') trim(table(i))
    Enddo
    Close (unit)
  End Subroutine tune

  !> @brief One trial. rate: sweeps of single walkers per second, 0 if the trial failed.
  Subroutine trial(nw, scheme, rate, wall)
    Integer, intent(in) :: nw
    Character (len=*), intent(in) :: scheme
    Real (Kind=Kind(0.d0)), intent(out) :: rate, wall
    Character (len=64) :: folder
    Character (len=1024) :: me
    Character (len=1100) :: line
    Character (len=:), allocatable :: go
    Integer :: in, out, ios, stat, iunit
    Logical :: in_group
    Real (Kind=Kind(0.d0)) :: t, seconds

    rate = 0.d0
    t = Tune_clock()
    Write(folder,'(A,I0,A)') DIR//'/w', nw, trim(merge('          ', '_'//scheme(1:min(9,len(scheme))), scheme == '-'))
    Call execute_command_line('rm -rf '//trim(folder)//' && mkdir -p '//trim(folder)//' && cp seeds '//trim(folder)//'/')

    ! The parameters of the run; the last value of a name in a namelist group counts.
    in_group = .false.
    Open (newunit=in, file='parameters', status='old', action='read')
    Open (newunit=out, file=trim(folder)//'/parameters', status='new', action='write')
    Do
       Read (in, '(A)', iostat=ios) line
       If (ios /= 0) exit
       If (is_group(line)) in_group = .true.
       If (in_group .and. adjustl(line) == '/') then
          Write(out,'(A,I0)') 'N_walkers = ', nw
          Write(out,'(A)') 'Auto_tune = .F.', 'Tune_trial = .T.', 'CPU_MAX = 0.d0'
          If (scheme /= '-') Write(out,'(A)') 'Accel_file = "accel"'
          in_group = .false.
       Endif
       Write(out,'(A)') trim(line)
    Enddo
    Close (in); Close (out)
    If (scheme /= '-') then
       Open (newunit=out, file=trim(folder)//'/accel', status='new', action='write')
       Write(out,'(A)') '&ACCEL', 'Sequential_scheme = "'//trim(scheme)//'"', '/'
       Close (out)
    Endif

    Call get_command_argument(0, me)
    go = 'me=$(command -v "'//trim(me)//'"); case $me in /*) ;; *) me=$PWD/$me;; esac; cd '//trim(folder)//' && "$me" > out 2>&1'
    Call execute_command_line(go, exitstat=stat, cmdstat=ios)
    If (ios /= 0) Write(output_unit,'(A,I0)') ' Auto_tune: the shell did not start, status ', ios
    Open (newunit=iunit, file=trim(folder)//'/'//RESULT_FILE, status='old', action='read', iostat=ios)
    If (ios == 0) Read (iunit, *, iostat=ios) seconds
    If (ios == 0) Read (iunit, '(A)', iostat=ios) trial_for
    wall = Tune_clock() - t
    n_trials = n_trials + 1
    If (ios == 0) then
       Close (iunit)
       rate = nw/seconds
       Write(table(n_trials),'(I6,2X,A10,ES12.4,ES12.4,F9.1)') nw, scheme, seconds/nw, rate, wall
       Call execute_command_line('rm -rf '//trim(folder))
    Else
       Write(table(n_trials),'(I6,2X,A10,A,F9.1)') nw, scheme, '  FAILED, see '//trim(folder)//'/out  ', wall
    Endif
    Write(output_unit,'(A)') ' Auto_tune: '//trim(table(n_trials))
    Flush (output_unit)
  End Subroutine trial

  !> Is this the first line of the group &VAR_QMC?
  Pure Logical Function is_group(line)
    Character (len=*), intent(in) :: line
    Character (len=16) :: w
    Integer :: i
    w = adjustl(line)
    Do i = 1, len(w)
       If (w(i:i) >= 'a' .and. w(i:i) <= 'z') w(i:i) = achar(iachar(w(i:i))-32)
    Enddo
    is_group = w(1:8) == '&VAR_QMC' .and. scan(w(9:9), ' !'//achar(9)) == 1
  End Function is_group

  !> @brief A trial: write the time of one sweep of all walkers and end the program.
  Subroutine Tune_trial_done(seconds, ham_name, Ndim, N_FL, Ltrot)
    Real (Kind=Kind(0.d0)), intent(in) :: seconds
    Character (len=*), intent(in) :: ham_name
    Integer, intent(in) :: Ndim, N_FL, Ltrot
    Integer :: unit
    Open (newunit=unit, file=RESULT_FILE, status='replace', action='write')
    Write(unit,'(ES16.8)') seconds
    Write(unit,'(A)') trim(size_line(ham_name, Ndim, N_FL, Ltrot))
    Close (unit)
    Call alf_exit(0)
  End Subroutine Tune_trial_done

  !> @brief Stops a run whose alf_tuned was measured for another model or size (reading rank, after the model is set up).
  Subroutine Tune_check(ham_name, Ndim, N_FL, Ltrot)
    Character (len=*), intent(in) :: ham_name
    Integer, intent(in) :: Ndim, N_FL, Ltrot
    If (len_trim(tuned_for) == 0) Return
    If (tuned_for == size_line(ham_name, Ndim, N_FL, Ltrot)) Return
    Write(error_unit,'(A)') ' Error: '//TUNED//' was measured for: '//trim(tuned_for), &
         &                  '        this run is:             '//trim(size_line(ham_name, Ndim, N_FL, Ltrot)), &
         &                  '        Delete '//TUNED//' to tune again (only in a folder without configurations).'
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Subroutine Tune_check

  Function size_line(ham_name, Ndim, N_FL, Ltrot) result(line)
    Character (len=*), intent(in) :: ham_name
    Integer, intent(in) :: Ndim, N_FL, Ltrot
    Character (len=256) :: line
    Write(line,'(A,3(A,I0))') trim(ham_name), ' Ndim ', Ndim, ' N_FL ', N_FL, ' Ltrot ', Ltrot
  End Function size_line
end module auto_tune_mod
