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

!--------------------------------------------------------------------
!> @brief
!> The debug namelist: fault injection, self-tests, traces and profiling, read only by a debug build (ADR 0004, ticket
!> luisthremer/ALF#17).
!>
!> @details
!> A debug build (configure.sh ... DEBUG, macro ALF_DEBUG) reads the namelist named by `Debug_file` in &VAR_QMC, shows a red
!> "DEBUG BUILD" banner in the terminal (Debug_banner) and the info file (Debug_write_info), and lists every setting
!> of the namelist there. A build without the macro stops on a `Debug_file` (Debug_read_file): a debug namelist is never
!> silently ignored. The file has the form of the acceleration file:
!> \verbatim
!>  &DEBUG                          ! comments as in a namelist
!>  gpu_fault = "upd"
!>  replay    = "record"
!>  /
!> \endverbatim
!> The known names are the table `key_name` below; an unknown name, a value that is not .true./.false. for a logical
!> setting, or a value outside the list of allowed values stops the run at start-up. Debug_get/Debug_is return the value of a
!> setting (a production build never has one). The environment variables that these settings replaced stop the run in
!> every build (Debug_check_env). Like accel_config_mod this module may read the environment (design principle 21).
!--------------------------------------------------------------------
module debug_config_mod

  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FILE_NOT_FOUND
  Use iso_fortran_env, only: error_unit
  Use config_text_mod, only: lower, strip_comment, unquote, CFG_VLEN

  Implicit none
  private

  public :: Debug_build, Replay_build_only, Debug_read_file, Debug_load, Debug_check_env, Debug_get, Debug_is, Debug_declare_env
  public :: Debug_write_info, Debug_banner

  Integer, parameter :: NLEN = 24, MAXE = 32, NKEY = 14
  Character (len=*), parameter :: TXT_RED = achar(27)//'[1;31m', TXT_OFF = achar(27)//'[0m'

  ! name, kind ('s' string, 'l' logical), allowed values ('' = any, else ', '-separated)
  Character (len=NLEN), parameter :: key_name(NKEY) = [ Character (len=NLEN) :: &
       & 'replay', 'cgr_fault', 'cgr_phase_check', 'gpu_selftest', 'gpu_fault', 'gpu_fault_stab', 'gpu_fault_tau', &
       & 'gpu_noupdate', 'gpu_noobs', 'gpu_vxb_dbg', 'gpu_uprof', 'generic_kernels', 'queue_count', 'sync_skip' ]
  Character (len=1), parameter :: key_kind(NKEY) = [ 's', 's', 'l', 's', 's', 's', 's', 's', 's', 's', 's', 'l', 'l', 's' ]
  Character (len=24), parameter :: key_allowed(NKEY) = [ Character (len=24) :: &
       & 'record, replay', 'det', '', '', '', '', '', '', '', '', '', '', '', '' ]

  ! environment variables that moved (or were removed): name, where it went (env_to: 'd' debug namelist key, 'a' acceleration
  ! file, 'p' parameters file &VAR_QMC, ' ' removed), the name there, the first character of the value that acts (' ' = any
  ! non-empty value). Every build, every rank, stops on one of them (Debug_check_env). A backend adds the rows of its own
  ! settings with Debug_declare_env (in its Backend_install, before Debug_check_env).
  Integer, parameter :: NENV = 29, MAXX = 16
  Character (len=24), parameter :: env_name(NENV) = [ Character (len=24) :: &
       & 'ALF_REPLAY', 'ALF_CGR_FAULT', 'ALF_CGR_LU', 'ALF_GPU_SELFTEST', 'ALF_GPU_FAULT', 'ALF_GPU_FAULT_STAB', &
       & 'ALF_GPU_FAULT_TAU', 'ALF_GPU_NOUPDATE', 'ALF_GPU_NOOBS', 'ALF_GPU_VXB_DBG', 'ALF_GPU_UPROF', 'ALF_GPU_CGR_LU', &
       & 'ALF_GPU_DEBUG', 'ALFSB_COUNT', 'ALF_CGR_LU', 'ALF_GPU_CGR_LU', 'ALF_GPU_DISABLE', 'ALF_GPU_TL', &
       & 'ALF_GPU_TR', 'ALF_GPU_VB', 'ALF_GPU_HOPD', 'ALF_GPU_HOSTFT', 'ALF_GPU_VXB', 'ALF_GPU_VXB_M', &
       & 'ALF_GPU_VXB_NT', 'ALF_GPU_VXB_NAT', 'ALF_SHM_CHUNK_SIZE_GB', 'ALF_UNSTABLE_THRESHOLD', 'ALF_GPU_NS' ]
  Character (len=1), parameter :: env_to(NENV) = [ Character (len=1) :: &
       & 'd', 'd', 'd', 'd', 'd', 'd', 'd', 'd', 'd', 'd', 'd', 'd', ' ', 'd', 'a', &
       & 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'a', 'p', ' ' ]
  Character (len=24), parameter :: env_key(NENV) = [ Character (len=24) :: &
       & 'replay', 'cgr_fault', 'cgr_phase_check', 'gpu_selftest', 'gpu_fault', 'gpu_fault_stab', &
       & 'gpu_fault_tau', 'gpu_noupdate', 'gpu_noobs', 'gpu_vxb_dbg', 'gpu_uprof', 'cgr_phase_check', &
       & '', 'queue_count', 'cgr_phase', 'cgr_phase', 'gpu_disable', 'gpu_tl', &
       & 'gpu_tr', 'gpu_vb', 'gpu_hopd', 'gpu_hostft', 'gpu_vxb', 'gpu_vxb_m', &
       & 'gpu_vxb_nt', 'gpu_vxb_nat', 'shm_chunk_gb', 'Unstable_threshold', '' ]
  Character (len=1), parameter :: env_acts(NENV) = [ &
       & ' ', ' ', '2', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', '2', ' ', '1', ' ', &
       & ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ' ]
  ! rows added by the backend (Debug_declare_env)
  Integer :: n_xenv = 0
  Character (len=24) :: xenv_name(MAXX), xenv_key(MAXX)
  Character (len=1) :: xenv_to(MAXX), xenv_acts(MAXX)

  Character (len=CFG_VLEN) :: file_name = ''
  Integer :: n_ent = 0
  Character (len=NLEN) :: ent_name(MAXE)
  Character (len=CFG_VLEN) :: ent_value(MAXE)
  Integer :: ent_line(MAXE)

contains

  !> .true. in a debug build (configure.sh ... DEBUG).
  Logical Function Debug_build()
#ifdef ALF_DEBUG
    Debug_build = .true.
#else
    Debug_build = .false.
#endif
  end Function Debug_build

  !> .true. in a replay build (configure.sh ... REPLAY, macro ALF_REPLAY_BUILD) that is not a debug build: the debug namelist is read,
  !> but only its key replay is accepted (ticket luisthremer/ALF#52).
  Logical Function Replay_build_only()
#if defined(ALF_REPLAY_BUILD) && !defined(ALF_DEBUG)
    Replay_build_only = .true.
#else
    Replay_build_only = .false.
#endif
  end Function Replay_build_only

  !> a debug namelist can be read: debug build or replay build
  Logical Function reads_namelist()
#if defined(ALF_DEBUG) || defined(ALF_REPLAY_BUILD)
    reads_namelist = .true.
#else
    reads_namelist = .false.
#endif
  end Function reads_namelist

  !> @brief Reads the whole debug namelist \p path into \p text. A build with neither ALF_DEBUG nor ALF_REPLAY_BUILD stops here:
  !> a debug namelist is an error there. Stops the run if the file cannot be read.
  Subroutine Debug_read_file(path, text)
    Character (len=*), intent(in) :: path
    Character (len=:), allocatable, intent(out) :: text
    Integer :: u, ios, n
    Call refuse_in_production(path)
    Open(newunit=u, file=path, access='stream', form='unformatted', action='read', status='old', iostat=ios)
    If (ios /= 0) then
       Write(error_unit,'(A)') ' Error: cannot open the debug namelist '//trim(path)//' (named by Debug_file in &VAR_QMC)'
       Call Terminate_on_error(ERROR_FILE_NOT_FOUND, __FILE__, __LINE__)
    Endif
    Inquire(unit=u, size=n)
    allocate(character(len=max(n,0)) :: text)
    If (n > 0) Read(u, iostat=ios) text
    Close(u)
    If (ios /= 0) then
       Write(error_unit,'(A)') ' Error: cannot read the debug namelist '//trim(path)
       Call Terminate_on_error(ERROR_FILE_NOT_FOUND, __FILE__, __LINE__)
    Endif
  end Subroutine Debug_read_file

  !> @brief Stores the debug namelist \p text (named \p source; '' = none). Replaces an earlier one. Stops the run on a
  !> syntax error, an unknown name, a name set twice, or an invalid value.
  Subroutine Debug_load(text, source)
    Character (len=*), intent(in) :: text, source
    Character (len=CFG_VLEN) :: line, v
    Integer :: p, q, ln, state, eq, j, k
    file_name = source
    n_ent = 0
    If (len_trim(source) == 0) Return
    Call refuse_in_production(source)
    state = 0     ! 0 before &DEBUG, 1 inside, 2 after the closing /
    p = 1
    ln = 0
    Do while (p <= len(text))
       q = index(text(p:), new_line('a'))
       If (q == 0) then
          q = len(text) + 1
       Else
          q = p + q - 1
       Endif
       ln = ln + 1
       line = strip_comment(text(p:q-1))
       p = q + 1
       If (len_trim(line) == 0) cycle
       Select case (state)
       Case (0)
          If (lower(line) /= '&debug') Call fail_file(ln, 'the file must start with &DEBUG')
          state = 1
       Case (1)
          If (trim(line) == '/') then
             state = 2
             cycle
          Endif
          eq = index(line, '=')
          If (eq < 2) Call fail_file(ln, 'expected name = value')
          If (n_ent == MAXE) Call fail_file(ln, 'too many settings')
          n_ent = n_ent + 1
          ent_name(n_ent) = lower(adjustl(line(1:eq-1)))
          v = adjustl(line(eq+1:))
          j = len_trim(v)
          If (j > 0) then
             If (v(j:j) == ',') v(j:j) = ' '
          Endif
          ent_value(n_ent) = unquote(v)
          ent_line(n_ent) = ln
          k = find_key(ent_name(n_ent))
          If (k == 0) Call fail_file(ln, 'unknown setting '//trim(ent_name(n_ent))//' (known: '//trim(known_names())//')')
          Do j = 1, n_ent - 1
             If (ent_name(j) == ent_name(n_ent)) Call fail_file(ln, trim(ent_name(n_ent))//' is set twice (line '// &
                  & trim(itoa(ent_line(j)))//')')
          Enddo
          If (Replay_build_only() .and. trim(key_name(k)) /= 'replay') Call fail_file(ln, trim(key_name(k))// &
               & ' is a debug setting: this REPLAY build reads only replay from the debug namelist (configure with DEBUG for the rest)')
          Call check_value(k, ln)
       Case default
          Call fail_file(ln, 'text after the closing /')
       End select
    Enddo
    If (state == 0) Call fail_file(0, 'the file must start with &DEBUG')
    If (state == 1) Call fail_file(0, 'no closing / after &DEBUG')
  end Subroutine Debug_load

  !> @brief Stops the run if an environment variable that moved to the debug namelist, the acceleration file or the parameters
  !> file (or was removed, as ALF_GPU_DEBUG with the debug build) is set. Every build, every rank. The only reader of the
  !> environment besides OMP_NUM_THREADS (check_omp_num_threads_mod).
  Subroutine Debug_check_env()
    Integer :: i
    Do i = 1, NENV
       Call check_env_row(env_name(i), env_to(i), env_key(i), env_acts(i))
    Enddo
    Do i = 1, n_xenv
       Call check_env_row(xenv_name(i), xenv_to(i), xenv_key(i), xenv_acts(i))
    Enddo
  end Subroutine Debug_check_env

  !> @brief A backend adds a row to the moved environment variables (in its Backend_install): variable \p name moved to
  !> \p to ('a' acceleration file, 'd' debug namelist, 'p' parameters file, ' ' removed) as \p key; \p acts = the first
  !> character of a value that acts (' ' = any).
  Subroutine Debug_declare_env(name, to, key, acts)
    Character (len=*), intent(in) :: name, to, key, acts
    If (n_xenv == MAXX) then
       Write(error_unit,'(A)') ' Error: too many environment rows declared by the backend (debug_config_mod MAXX)'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    n_xenv = n_xenv + 1
    xenv_name(n_xenv) = name
    xenv_to(n_xenv) = to
    xenv_key(n_xenv) = key
    xenv_acts(n_xenv) = acts
  end Subroutine Debug_declare_env

  !> one row of the moved environment variables: stops the run if the variable is set (and its value acts)
  Subroutine check_env_row(e_name, e_to, e_key, e_acts)
    Character (len=*), intent(in) :: e_name, e_to, e_key, e_acts
    Character (len=64) :: v
    Integer :: l, st
    v = ''
    Call get_environment_variable(trim(e_name), v, l, st)
    If (st > 0 .or. l < 1) Return     ! st = -1: set, value longer than v (still a moved variable)
    If (e_acts /= ' ' .and. v(1:1) /= e_acts) Return
    Select case (e_to)
    Case ('a')
       Write(error_unit,'(A)') ' Error: '//trim(e_name)//' moved to the acceleration file: set '//trim(e_key)// &
            & ' there (Accel_file in &VAR_QMC; see Scripts_and_Parameters_files/Accel_* and Libraries/accelerate/config/README.md)'
    Case ('p')
       Write(error_unit,'(A)') ' Error: '//trim(e_name)//' moved to the parameters file: set '//trim(e_key)// &
            & ' in &VAR_QMC'
    Case ('d')
       If (key_kind(find_key(e_key)) == 'l') then
          Write(error_unit,'(A)') ' Error: '//trim(e_name)//' moved to the debug namelist: set '//trim(e_key)// &
               & ' = .true. there (Debug_file in &VAR_QMC, debug build only)'
       Else
          Write(error_unit,'(A)') ' Error: '//trim(e_name)//' moved to the debug namelist: set '//trim(e_key)// &
               & ' = "'//trim(v)//'" there (Debug_file in &VAR_QMC, debug build only)'
       Endif
    Case default
       If (trim(e_name) == 'ALF_GPU_DEBUG') then
          Write(error_unit,'(A)') ' Error: '//trim(e_name)//' was removed: configure a debug build (source configure.sh '// &
               & '... DEBUG) and name a debug namelist (Debug_file in &VAR_QMC)'
       Else
          Write(error_unit,'(A)') ' Error: '//trim(e_name)//' was removed: it has no effect any more; unset it'
       Endif
    End select
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine check_env_row

  !> .true. and the value if the setting \p name (a key of the namelist) is set; never in a build with neither ALF_DEBUG nor ALF_REPLAY_BUILD (a replay build holds only `replay`).
  Logical Function Debug_get(name, val)
    Character (len=*), intent(in)  :: name
    Character (len=*), intent(out) :: val
    Integer :: e
    Debug_get = .false.
    val = ''
    e = find_ent(name)
    If (e > 0) then
       val = ent_value(e)
       Debug_get = .true.
    Endif
  end Function Debug_get

  !> The setting \p name is set and equals \p val (logical settings: val '.true.' or '.false.').
  Logical Function Debug_is(name, val)
    Character (len=*), intent(in) :: name, val
    Character (len=CFG_VLEN) :: e
    Debug_is = Debug_get(name, e)
    If (Debug_is) Debug_is = (trim(e) == val)
  end Function Debug_is

  !> @brief Writes the DEBUG BUILD box (the namelist and every setting in it) to the open \p unit; nothing in a production
  !> build.
  Subroutine Debug_write_info(unit)
    Integer, intent(in) :: unit
    Integer :: i
    If (Replay_build_only()) then
       Write(unit,'(A)') ' ------------------------------ REPLAY BUILD --------------------------'
       Write(unit,'(A)') ' Production build that reads the key replay of the debug namelist (record/replay of decisions).'
       If (len_trim(file_name) == 0) then
          Write(unit,'(A)') ' Debug namelist       : none'
       Else
          Write(unit,'(A)') ' Debug namelist       : '//trim(file_name)
       Endif
       Do i = 1, n_ent
          Write(unit,'(A)') ' '//ent_name(i)//' = '//trim(ent_value(i))
       Enddo
       Write(unit,'(A)') ' ----------------------------------------------------------------------'
       Return
    Endif
    If (.not. Debug_build()) Return
    Write(unit,'(A)') ' ------------------------------ DEBUG BUILD ---------------------------'
    Write(unit,'(A)') ' This is a debug build: debug switches can act. Not for production runs.'
    If (len_trim(file_name) == 0) then
       Write(unit,'(A)') ' Debug namelist       : none'
    Else
       Write(unit,'(A)') ' Debug namelist       : '//trim(file_name)
    Endif
    Do i = 1, n_ent
       Write(unit,'(A)') ' '//ent_name(i)//' = '//trim(ent_value(i))
    Enddo
    Write(unit,'(A)') ' ----------------------------------------------------------------------'
  end Subroutine Debug_write_info

  !> @brief Writes the red DEBUG BUILD banner to \p unit (the terminal; call on the root rank); nothing in a production build.
  Subroutine Debug_banner(unit)
    Integer, intent(in) :: unit
    If (.not. Debug_build()) Return
    Write(unit,'(A)') TXT_RED//' ======================================================================'//TXT_OFF
    Write(unit,'(A)') TXT_RED//' DEBUG BUILD: debug switches can act. Not for production runs.'//TXT_OFF
    Write(unit,'(A)') TXT_RED//' ======================================================================'//TXT_OFF
  end Subroutine Debug_banner

  ! ---------------------------------------------------------------- helpers

  !> a build with neither ALF_DEBUG nor ALF_REPLAY_BUILD never takes a debug namelist
  Subroutine refuse_in_production(path)
    Character (len=*), intent(in) :: path
    If (reads_namelist()) Return
    Write(error_unit,'(A)') ' Error: Debug_file = '//trim(path)//' in &VAR_QMC, but this is not a debug build: a debug '// &
         & 'namelist is never ignored. Remove Debug_file, or configure with DEBUG (source configure.sh ... DEBUG; REPLAY for the key replay only).'
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine refuse_in_production

  Integer Function find_key(name)
    Character (len=*), intent(in) :: name
    Integer :: k
    find_key = 0
    Do k = 1, NKEY
       If (trim(key_name(k)) == trim(lower(name))) find_key = k
    Enddo
  end Function find_key

  Integer Function find_ent(name)
    Character (len=*), intent(in) :: name
    Integer :: k
    find_ent = 0
    Do k = 1, n_ent
       If (trim(ent_name(k)) == trim(lower(name))) find_ent = k
    Enddo
  end Function find_ent

  !> logical settings take .true./.false. (stored in that form), enumerated settings one of their allowed values
  Subroutine check_value(k, ln)
    Integer, intent(in) :: k, ln
    Character (len=CFG_VLEN) :: v
    v = ent_value(n_ent)
    If (key_kind(k) == 'l') then
       Select case (trim(lower(v)))
       Case ('.true.', 't', '.t.'); ent_value(n_ent) = '.true.'
       Case ('.false.', 'f', '.f.'); ent_value(n_ent) = '.false.'
       Case default; Call fail_file(ln, trim(key_name(k))//' = '//trim(v)//' is not .true. or .false.')
       End select
    Else If (len_trim(key_allowed(k)) > 0) then
       If (index(', '//trim(key_allowed(k))//',', ', '//trim(v)//',') == 0) &
            & Call fail_file(ln, trim(key_name(k))//' = '//trim(v)//' is invalid ('//trim(replace_comma(key_allowed(k)))//')')
    Endif
  end Subroutine check_value

  !> 'a, b' -> 'a or b'
  Function replace_comma(s) result(r)
    Character (len=*), intent(in) :: s
    Character (len=64) :: r
    Integer :: i
    r = s
    i = index(r, ',')
    If (i > 0) r = r(1:i-1)//' or'//r(i+1:)
    r = adjustl(r)
  end Function replace_comma

  Function known_names() result(s)
    Character (len=512) :: s
    Integer :: k
    s = ''
    Do k = 1, NKEY
       If (k > 1) s = trim(s)//', '
       s = trim(s)//trim(key_name(k))
    Enddo
  end Function known_names

  Function itoa(i) result(s)
    Integer, intent(in) :: i
    Character (len=12) :: s
    Write(s,'(I0)') i
  end Function itoa

  Subroutine fail_file(ln, msg)
    Integer, intent(in) :: ln
    Character (len=*), intent(in) :: msg
    If (ln > 0) then
       Write(error_unit,'(A)') ' Error: debug namelist '//trim(file_name)//', line '//trim(itoa(ln))//': '//trim(msg)
    Else
       Write(error_unit,'(A)') ' Error: debug namelist '//trim(file_name)//': '//trim(msg)
    Endif
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine fail_file

end module debug_config_mod
