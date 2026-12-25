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
!> The acceleration settings of a run: declarations, the acceleration file, the start-up checks and the GPU INFO box
!> (ADR 0004, ticket luisthremer/ALF#15).
!>
!> @details
!> A slot is chosen by a setting named after the slot (e.g. Sequential_scheme); its value is one of the slot's declared
!> variants. A variant declares its own settings next to its code (Accel_declare_int); a setting may be used by several
!> variants of one slot. The acceleration file is a namelist-style file:
!> \verbatim
!>  &ACCEL                          ! comments as in a namelist
!>  Sequential_scheme = "submatrix"
!>  N_delay           = 64
!>  /
!> \endverbatim
!> one `name = value` per line (a trailing comma is allowed), names case-insensitive. Order of use: the variants
!> declare, Accel_load stores the file, Accel_check stops the run on an unknown name, a value that is not of the
!> declared type or out of range, a setting the chosen variant does not use, or an experimental variant without
!> `allow_experimental = .true.`. Only then Accel_get_* return values: the file's, else the built-in default
!> (marked "untuned"). Settings are read once at start-up; they do not change during the run.
!> This module (Libraries/accelerate/config/) is the only place that may read environment variables (design
!> principle 21; CI: testsuite/Build.tests/check_env_reads.py). A setting that belongs to no variant is declared with
!> Accel_declare_flag / _number / _real (status ACCEL_EXPERIMENTAL: the file needs allow_experimental). Its only preprocessor switches are the platform ones
!> of the GPU INFO box (GPU build or not, OpenMP device query), as in any Libraries/ adapter (ADR 0007).
!> The build's backend names itself (Accel_set_backend_label: GPU INFO box and backend line) and declares what it cannot
!> run (Accel_declare_limit; the device path asks Accel_limit), both in its Backend_install (ticket #35).
!--------------------------------------------------------------------
module accel_config_mod

  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FILE_NOT_FOUND
  Use iso_fortran_env, only: error_unit
  Use config_text_mod, only: lower, CFG_OK, CFG_CANNOT_OPEN, CFG_CANNOT_READ, cfg_read_file, cfg_next_line, cfg_entry_value
#ifdef ALF_GPU
  Use omp_lib, only: omp_get_num_devices, omp_get_default_device
#endif

  Implicit none
  private

  public :: Accel_declare_slot, Accel_declare_variant, Accel_declare_int
  public :: Accel_declare_flag, Accel_declare_number, Accel_declare_real, Accel_declare_text
  public :: Accel_read_file, Accel_load, Accel_check
  public :: Accel_get_str, Accel_get_int, Accel_get_log, Accel_get_real, Accel_get_text
  public :: Accel_write_info, Accel_slot_rows, Accel_slot_kinds, Accel_variant_kind
  public :: Accel_set_backend_label, Accel_backend_tag, Accel_declare_limit, Accel_limit

  Integer, parameter, public :: ACCEL_STABLE = 0, ACCEL_EXPERIMENTAL = 1
  !> Kinds of a variant: host code; generic OpenMP offload without a vendor library; needs a vendor library (ADR 0018).
  Integer, parameter, public :: VK_CPU = 1, VK_OFFLOAD = 2, VK_VENDOR = 3

  Integer, parameter, public :: NLEN = 64, VLEN = 256, MAXS = 64   ! public: the widths of the rows of Accel_slot_rows
  Integer, parameter :: ULEN = 512
  Integer, parameter :: KIND_SLOT = 1, KIND_INT = 2, KIND_LOG = 3, KIND_REAL = 4, KIND_TEXT = 5
  Character (len=*), parameter :: ALLOW_KEY = 'allow_experimental'

  ! declared settings: slots (KIND_SLOT, value = a variant name) and variant settings (KIND_INT)
  Integer :: n_set = 0
  Character (len=NLEN) :: set_name(MAXS), set_slot(MAXS)
  Integer :: set_kind(MAXS), set_lo(MAXS), set_hi(MAXS), set_status(MAXS)
  Real (Kind=Kind(0.d0)) :: set_rlo(MAXS), set_rhi(MAXS)
  Character (len=VLEN) :: set_default(MAXS)
  Character (len=ULEN) :: set_users(MAXS)            ! variants that use the setting (KIND_INT), ', '-separated

  ! declared variants
  Integer :: n_var = 0
  Character (len=NLEN) :: var_slot(MAXS), var_name(MAXS)
  Integer :: var_status(MAXS)
  Integer :: var_kind(MAXS)               ! VK_* of the declaration, 0: derived (kind_of)
  Logical :: var_host(MAXS)               ! a device variant with a host implementation as well
  Integer :: var_dev(MAXS)                ! -1: the slot has no host/device meaning, 0: host variant, 1: device variant

  ! the acceleration file
  Character (len=VLEN) :: file_name = ''
  Integer :: n_ent = 0
  Character (len=NLEN) :: ent_name(MAXS)
  Character (len=VLEN) :: ent_value(MAXS)
  Integer :: ent_line(MAXS)
  Logical :: allow_exp = .false., allow_in_file = .false.
  Logical :: checked = .false.

  ! the backend's names (empty: the host backend) and the features it cannot run, with the reason
  Character (len=VLEN) :: bk_label = ''
  Character (len=16) :: bk_tag = ''
  Integer, parameter :: MAXL = 16
  Integer :: n_lim = 0
  Character (len=NLEN) :: lim_name(MAXL)
  Character (len=VLEN) :: lim_reason(MAXL)

contains

  !> @brief Declares a slot: the setting named \p slot chooses one of its variants; \p default_variant without a file.
  Subroutine Accel_declare_slot(slot, default_variant)
    Character (len=*), intent(in) :: slot, default_variant
    Integer :: i
    i = find_set(slot)
    If (i > 0) then
       If (set_kind(i) /= KIND_SLOT .or. lower(set_default(i)) /= lower(default_variant)) &
            & Call fail_decl('slot '//slot//' declared twice with different defaults')
       Return
    Endif
    i = new_set(slot)
    set_kind(i) = KIND_SLOT
    set_default(i) = lower(default_variant)
  end Subroutine Accel_declare_slot

  !> @brief Declares variant \p variant of \p slot with status ACCEL_STABLE or ACCEL_EXPERIMENTAL.
  Subroutine Accel_declare_variant(slot, variant, status, on_device, kind, host_also)
    Character (len=*), intent(in) :: slot, variant
    Integer,           intent(in) :: status
    !> works on device-resident data (device coverage). Absent in every declaration of a slot: the slot selects a method,
    !> not a place to run, and has no host/device meaning (no missing default).
    Logical, intent(in), optional :: on_device
    Logical, intent(in), optional :: host_also   !< a device variant that has a host implementation too (stab_scheme)
    Integer, intent(in), optional :: kind        !< VK_*; absent: derived from on_device
    Integer :: k, dev, given
    Logical :: host
    If (find_set(slot) == 0) Call fail_decl('variant '//variant//' of the undeclared slot '//slot)
    dev = -1
    If (present(on_device)) dev = merge(1, 0, on_device)
    given = 0
    If (present(kind)) given = kind
    host = .false.
    If (present(host_also)) host = host_also
    k = find_var(slot, variant)
    If (k > 0) then
       ! the slot modules declare their variants twice (Lowrank_declare_settings, Accel_declare_slots): the same again
       If (var_status(k) /= status .or. var_dev(k) /= dev .or. var_kind(k) /= given .or. (var_host(k) .neqv. host)) &
            & Call fail_decl('variant '//trim(variant)//' of slot '//trim(slot)//' is registered twice, differently')
       Return
    Endif
    If (n_var == MAXS) Call fail_decl('too many variants: the table holds 64 over all slots (issue #507)')
    n_var = n_var + 1
    var_slot(n_var) = slot
    var_name(n_var) = lower(variant)
    var_status(n_var) = status
    var_kind(n_var) = given
    var_dev(n_var) = dev
    var_host(n_var) = host
  end Subroutine Accel_declare_variant

  !> @brief Declares the integer setting \p name, used by \p variant of \p slot, with its default and range lo..hi.
  !> @details Several variants may declare the same setting; default and range must then agree.
  Subroutine Accel_declare_int(slot, variant, name, default, lo, hi)
    Character (len=*), intent(in) :: slot, variant, name
    Integer,           intent(in) :: default, lo, hi
    Character (len=VLEN) :: d
    Integer :: i
    If (find_var(slot, variant) == 0) Call fail_decl(name//' of the undeclared variant '//slot//' = '//variant)
    Write(d,'(I0)') default
    i = find_set(name)
    If (i > 0) then
       If (set_kind(i) /= KIND_INT .or. lower(set_slot(i)) /= lower(slot) .or. set_default(i) /= d .or. &
            & set_lo(i) /= lo .or. set_hi(i) /= hi) Call fail_decl(name//' declared twice with different slot, default or range')
       If (.not. in_list(lower(variant), set_users(i))) set_users(i) = trim(set_users(i))//', '//lower(variant)
       Return
    Endif
    i = new_set(name)
    set_kind(i) = KIND_INT
    set_slot(i) = slot
    set_default(i) = d
    set_lo(i) = lo
    set_hi(i) = hi
    set_users(i) = lower(variant)
  end Subroutine Accel_declare_int

  !> @brief Declares the logical setting \p name that belongs to no variant (a switch of the run), with its default and
  !> status. A file that names an ACCEL_EXPERIMENTAL setting needs allow_experimental = .true.
  Subroutine Accel_declare_flag(name, default, status)
    Character (len=*), intent(in) :: name
    Logical,           intent(in) :: default
    Integer,           intent(in) :: status
    Integer :: i
    i = free_setting(name, KIND_LOG, status)
    set_default(i) = merge('.true. ', '.false.', default)
  end Subroutine Accel_declare_flag

  !> @brief Declares the integer setting \p name that belongs to no variant, with default, range lo..hi and status.
  Subroutine Accel_declare_number(name, default, lo, hi, status)
    Character (len=*), intent(in) :: name
    Integer,           intent(in) :: default, lo, hi, status
    Integer :: i
    i = free_setting(name, KIND_INT, status)
    Write(set_default(i),'(I0)') default
    set_lo(i) = lo
    set_hi(i) = hi
  end Subroutine Accel_declare_number

  !> @brief Declares the real setting \p name that belongs to no variant, with default, range lo..hi and status.
  Subroutine Accel_declare_real(name, default, lo, hi, status)
    Character (len=*), intent(in) :: name
    Real (Kind=Kind(0.d0)), intent(in) :: default, lo, hi
    Integer,           intent(in) :: status
    Integer :: i
    i = free_setting(name, KIND_REAL, status)
    Write(set_default(i),'(G0)') default
    set_default(i) = adjustl(set_default(i))
    set_rlo(i) = lo
    set_rhi(i) = hi
  end Subroutine Accel_declare_real

  !> @brief Declares the text setting \p name that belongs to no variant (free text, for example a list of names), with its
  !> default and status. The value is not checked here; the module that reads it checks its content.
  Subroutine Accel_declare_text(name, default, status)
    Character (len=*), intent(in) :: name, default
    Integer,           intent(in) :: status
    Integer :: i
    i = free_setting(name, KIND_TEXT, status)
    set_default(i) = default
  end Subroutine Accel_declare_text

  !> @brief Reads the whole file \p path into \p text; stops the run if it cannot be read.
  Subroutine Accel_read_file(path, text)
    Character (len=*), intent(in) :: path
    Character (len=:), allocatable, intent(out) :: text
    Integer :: status
    Call cfg_read_file(path, text, status)
    If (status == CFG_CANNOT_OPEN) then
       Write(error_unit,'(A)') ' Error: cannot open the acceleration file '//trim(path)//' (named by Accel_file in &VAR_QMC)'
       Call Terminate_on_error(ERROR_FILE_NOT_FOUND, __FILE__, __LINE__)
    Else If (status == CFG_CANNOT_READ) then
       Write(error_unit,'(A)') ' Error: cannot read the acceleration file '//trim(path)
       Call Terminate_on_error(ERROR_FILE_NOT_FOUND, __FILE__, __LINE__)
    Endif
  end Subroutine Accel_read_file

  !> @brief Stores the acceleration file \p text (named \p source; '' = no file, built-in defaults). Replaces an
  !> earlier file. Stops the run on a syntax error, a name set twice, or no &ACCEL group.
  Subroutine Accel_load(text, source)
    Character (len=*), intent(in) :: text, source
    Character (len=VLEN) :: line, msg
    Integer :: p, ln, state, eq, j
    Logical :: too_long
    file_name = source
    n_ent = 0
    allow_exp = .false.
    allow_in_file = .false.
    checked = .false.
    If (len_trim(source) == 0) Return
    state = 0     ! 0 before &ACCEL, 1 inside, 2 after the closing /
    p = 1
    ln = 0
    Do while (p <= len(text))
       Call cfg_next_line(text, p, ln, line, too_long)
       If (too_long) then     ! CR2-1: a longer line would be cut without a message
          Write(msg,'(A,I0,A)') 'line longer than ', VLEN, ' characters'
          Call fail_file(ln, msg)
       Endif
       If (len_trim(line) == 0) cycle
       Select case (state)
       Case (0)
          If (lower(line) /= '&accel') Call fail_file(ln, 'the file must start with &ACCEL')
          state = 1
       Case (1)
          If (trim(line) == '/') then
             state = 2
             cycle
          Endif
          eq = index(line, '=')
          If (eq < 2) Call fail_file(ln, 'expected name = value')
          If (n_ent == MAXS) Call fail_file(ln, 'too many settings: the table holds 64 (issue #507)')
          n_ent = n_ent + 1
          ent_name(n_ent) = adjustl(line(1:eq-1))
          ent_value(n_ent) = cfg_entry_value(line, eq)
          ent_line(n_ent) = ln
          Do j = 1, n_ent - 1
             If (lower(ent_name(j)) == lower(ent_name(n_ent))) then
                Write(line,'(A,I0,A,I0,A)') trim(ent_name(n_ent))//' is set twice (lines ', ent_line(j), ' and ', ln, ')'
                Call fail_file(0, line)
             Endif
          Enddo
       Case default
          Call fail_file(ln, 'text after the closing /')
       End select
    Enddo
    If (state == 0) Call fail_file(0, 'the file must start with &ACCEL')
    If (state == 1) Call fail_file(0, 'no closing / after &ACCEL')
  end Subroutine Accel_load

  !> @brief The start-up checks (ADR 0004). Stops the run with a message on the first problem; afterwards Accel_get_*
  !> may be called.
  Subroutine Accel_check()
    Character (len=VLEN) :: v, msg
    Integer :: e, i, iv, ios, k
    Real (Kind=Kind(0.d0)) :: rv
    ! names, types and ranges
    Do e = 1, n_ent
       If (lower(ent_name(e)) /= ALLOW_KEY) cycle
       Select case (lower(ent_value(e)))
       Case ('.true.', 't', '.t.'); allow_exp = .true.
       Case ('.false.', 'f', '.f.'); allow_exp = .false.
       Case default; Call fail_file(ent_line(e), ALLOW_KEY//' = '//trim(ent_value(e))//' is not .true. or .false.')
       End select
       allow_in_file = .true.
    Enddo
    Do e = 1, n_ent
       v = ent_value(e)
       If (lower(ent_name(e)) == ALLOW_KEY) then
          cycle
       Endif
       i = find_set(ent_name(e))
       If (i == 0) Call fail_file(ent_line(e), 'unknown setting '//trim(ent_name(e))//' (known: '//trim(known_names())//')')
       Select case (set_kind(i))
       Case (KIND_SLOT)
          If (find_var(set_name(i), v) == 0) Call fail_file(ent_line(e), trim(set_name(i))//' = "'//trim(v)// &
               & '" is not a variant; choose one of: '//variants_of(set_name(i)))
       Case (KIND_INT)
          Read(v, *, iostat=ios) iv
          If (ios /= 0 .or. verify(trim(v), '+-0123456789') /= 0) &
               & Call fail_file(ent_line(e), trim(set_name(i))//' = '//trim(v)//' is not an integer')
          If (iv < set_lo(i) .or. iv > set_hi(i)) then
             Write(msg,'(A,I0,A,I0)') trim(set_name(i))//' = '//trim(v)//' is out of range ', set_lo(i), ' .. ', set_hi(i)
             Call fail_file(ent_line(e), msg)
          Endif
       Case (KIND_LOG)
          Select case (lower(v))
          Case ('.true.', 't', '.t.', '.false.', 'f', '.f.')
          Case default; Call fail_file(ent_line(e), trim(set_name(i))//' = '//trim(v)//' is not .true. or .false.')
          End select
       Case (KIND_REAL)
          Read(v, *, iostat=ios) rv
          If (ios /= 0 .or. verify(trim(v), '+-0123456789.eEdD') /= 0) &
               & Call fail_file(ent_line(e), trim(set_name(i))//' = '//trim(v)//' is not a number')
          If (rv < set_rlo(i) .or. rv > set_rhi(i)) then
             Write(msg,'(A,ES9.2,A,ES9.2)') trim(set_name(i))//' = '//trim(v)//' is out of range ', set_rlo(i), ' .. ', set_rhi(i)
             Call fail_file(ent_line(e), msg)
          Endif
       End select
       ! an experimental setting needs allow_experimental
       If (set_status(i) == ACCEL_EXPERIMENTAL .and. .not. allow_exp) Call fail_file(ent_line(e), &
            & trim(set_name(i))//' is experimental; set allow_experimental = .true. in the acceleration file to use it')
    Enddo
    ! settings the chosen variant does not use
    Do e = 1, n_ent
       i = find_set(ent_name(e))
       If (i == 0) cycle
       If (set_kind(i) /= KIND_INT .or. len_trim(set_slot(i)) == 0) cycle
       v = chosen(set_slot(i))
       If (.not. in_list(trim(v), set_users(i))) Call fail_file(ent_line(e), trim(set_name(i))//' is not used by '// &
            & trim(set_slot(i))//' = '//trim(v)//' (used by: '//trim(set_users(i))//'); remove it from the file')
    Enddo
    ! experimental variants need allow_experimental = .true.
    Do i = 1, n_set
       If (set_kind(i) /= KIND_SLOT) cycle
       k = find_var(set_name(i), chosen(set_name(i)))
       If (k == 0) Call fail_decl('slot '//trim(set_name(i))//': default variant '//trim(chosen(set_name(i)))// &
            & ' is not declared')   ! a file value is checked above; only a default can miss
       If (var_status(k) == ACCEL_EXPERIMENTAL .and. .not. allow_exp) Call fail_file(0, trim(set_name(i))//' = '// &
            & trim(var_name(k))//' is experimental; set allow_experimental = .true. in the acceleration file to use it')
    Enddo
    checked = .true.
  end Subroutine Accel_check

  !> @brief The value of slot \p name: the chosen variant (lower case).
  Function Accel_get_str(name) result(val)
    Character (len=*), intent(in) :: name
    Character (len=NLEN) :: val
    Integer :: i
    i = get_index(name, KIND_SLOT)
    val = chosen(set_name(i))
  end Function Accel_get_str

  !> @brief The value of the integer setting \p name (file, else the declared default).
  Integer Function Accel_get_int(name)
    Character (len=*), intent(in) :: name
    Integer :: i, e
    i = get_index(name, KIND_INT)
    e = find_ent(name)
    If (e > 0) then
       Read(ent_value(e), *) Accel_get_int
    Else
       Read(set_default(i), *) Accel_get_int
    Endif
  end Function Accel_get_int

  !> @brief The value of the logical setting \p name (file, else the declared default).
  Logical Function Accel_get_log(name)
    Character (len=*), intent(in) :: name
    Integer :: i, e
    Character (len=VLEN) :: v
    i = get_index(name, KIND_LOG)
    e = find_ent(name)
    If (e > 0) then
       v = ent_value(e)
    Else
       v = set_default(i)
    Endif
    Accel_get_log = (lower(v) == '.true.' .or. lower(v) == 't' .or. lower(v) == '.t.')
  end Function Accel_get_log

  !> @brief The value of the real setting \p name (file, else the declared default).
  Real (Kind=Kind(0.d0)) Function Accel_get_real(name)
    Character (len=*), intent(in) :: name
    Integer :: i, e
    i = get_index(name, KIND_REAL)
    e = find_ent(name)
    If (e > 0) then
       Read(ent_value(e), *) Accel_get_real
    Else
       Read(set_default(i), *) Accel_get_real
    Endif
  end Function Accel_get_real

  !> @brief The value of the text setting \p name (file, else the declared default; quotes removed).
  Function Accel_get_text(name) result(val)
    Character (len=*), intent(in) :: name
    Character (len=VLEN) :: val
    Integer :: i, e
    i = get_index(name, KIND_TEXT)
    e = find_ent(name)
    If (e > 0) then
       val = ent_value(e)
    Else
       val = set_default(i)
    Endif
  end Function Accel_get_text

  !> @brief Writes the GPU INFO box (backend, devices, every acceleration setting with its source) to the open \p unit.
  Subroutine Accel_write_info(unit)
    Integer, intent(in) :: unit
    Character (len=VLEN) :: v, src
    Integer :: i, e
    Write(unit,'(A)') ' ------------------------------ GPU INFO ------------------------------'
    If (len_trim(bk_label) > 0) then
       Write(unit,'(A)') ' Backend              : '//trim(bk_label)
    Else
#if defined(ALF_GPU)
       Write(unit,'(A)') ' Backend              : host (GPU code path on the host, GPU=host)'
#else
       Write(unit,'(A)') ' Backend              : host (no GPU build)'
#endif
    Endif
#ifdef ALF_GPU
    Write(unit,'(A,I0,A,I0)') ' OpenMP devices       : ', omp_get_num_devices(), ', default device ', omp_get_default_device()
#endif
    If (len_trim(file_name) == 0) then
       Write(unit,'(A)') ' Acceleration file    : none (built-in defaults, untuned)'
    Else
       Write(unit,'(A)') ' Acceleration file    : '//trim(file_name)
    Endif
    Write(unit,'(A)') ' '//pad(ALLOW_KEY)//' = '//pad(trim(merge('.true. ', '.false.', allow_exp)))//' '// &
         & trim(merge('(file)           ', '(untuned default)', allow_in_file))
    Do i = 1, n_set
       e = find_ent(set_name(i))
       If (set_kind(i) == KIND_SLOT) then
          v = chosen(set_name(i))
       Else If (e > 0) then
          v = ent_value(e)
       Else
          v = set_default(i)
       Endif
       If (set_kind(i) == KIND_TEXT) v = '"'//trim(v)//'"'
       src = merge('(file)           ', '(untuned default)', e > 0)
       If (set_kind(i) == KIND_SLOT) then
          If (var_status(find_var(set_name(i), v)) == ACCEL_EXPERIMENTAL) src = trim(src)//' experimental'
       Else If (len_trim(set_slot(i)) == 0) then
          If (set_status(i) == ACCEL_EXPERIMENTAL) src = trim(src)//' experimental'
       Else
          src = trim(src)//' used by: '//trim(set_users(i))
          If (.not. in_list(trim(chosen(set_slot(i))), set_users(i))) src = trim(src)//' (not used here)'
       Endif
       Write(unit,'(A)') ' '//pad(set_name(i))//' = '//pad(v)//' '//trim(src)
    Enddo
    Write(unit,'(A)') ' ----------------------------------------------------------------------'
  end Subroutine Accel_write_info

  !> @brief The slots that have a host/device meaning (their variants were declared with on_device), one row each: the
  !> chosen variant (file, else default), whether it works on the device, and why it does not (\p reason, empty for a
  !> device variant). Used by the device coverage report (accel_coverage_mod); after Accel_check.
  Subroutine Accel_slot_rows(n, slot, variant, on_device, reason)
    Integer, intent(out) :: n
    Character (len=NLEN), intent(out) :: slot(MAXS), variant(MAXS)
    Logical, intent(out) :: on_device(MAXS)
    Character (len=VLEN), intent(out) :: reason(MAXS)
    Integer :: i, v, k
    Logical :: any_dev
    n = 0
    Do i = 1, n_set
       If (set_kind(i) /= KIND_SLOT) cycle
       v = find_var(set_name(i), chosen(set_name(i)))
       If (v == 0) cycle
       If (var_dev(v) < 0) cycle
       n = n + 1
       slot(n) = set_name(i)
       variant(n) = var_name(v)
       on_device(n) = var_dev(v) == 1
       reason(n) = ''
       If (.not. on_device(n)) then
          any_dev = .false.
          Do k = 1, n_var
             If (trim(var_slot(k)) == trim(set_name(i)) .and. var_dev(k) == 1) any_dev = .true.
          Enddo
          If (find_ent(set_name(i)) > 0) then
             reason(n) = 'the acceleration file chooses the host variant'
          Else If (any_dev) then
             reason(n) = 'host variant by default'
          Else
             reason(n) = 'this build offers no device variant of the slot'
          Endif
       Endif
    Enddo
  end Subroutine Accel_slot_rows

  !> @brief Kind of variant number \p k: the one its registration gave, else VK_CPU for a variant that does not work on
  !> the device and VK_OFFLOAD (generic OpenMP offload) for one that does. The build's backend does not change it: a
  !> backend that registers a vendor kernel passes VK_VENDOR.
  Integer Function kind_of(k)
    Integer, intent(in) :: k
    kind_of = var_kind(k)
    If (kind_of > 0) return
    kind_of = VK_CPU
    If (var_dev(k) == 1) kind_of = VK_OFFLOAD
  end Function kind_of

  !> @brief Kind (VK_*) of variant \p variant of \p slot; 0 if it is not declared.
  Integer Function Accel_variant_kind(slot, variant)
    Character (len=*), intent(in) :: slot, variant
    Integer :: k
    Accel_variant_kind = 0
    k = find_var(slot, variant)
    If (k > 0) Accel_variant_kind = kind_of(k)
  end Function Accel_variant_kind

  !> @brief Every declared slot (with or without a host/device meaning), the kinds it has variants of: has(VK_*, i), and
  !> whether it has a host/device meaning: placed(i) is .false. for a slot that selects a method (no variant of it was
  !> declared with on_device).
  Subroutine Accel_slot_kinds(n, slot, has, placed)
    Integer, intent(out) :: n
    Character (len=NLEN), intent(out) :: slot(MAXS)
    Logical, intent(out) :: has(VK_CPU:VK_VENDOR, MAXS), placed(MAXS)
    Integer :: i, k
    n = 0
    has = .false.
    placed = .false.
    Do i = 1, n_set
       If (set_kind(i) /= KIND_SLOT) cycle
       n = n + 1
       slot(n) = set_name(i)
       Do k = 1, n_var
          If (trim(var_slot(k)) /= trim(set_name(i))) cycle
          has(kind_of(k), n) = .true.
          If (var_dev(k) >= 0) placed(n) = .true.
          If (var_host(k)) has(VK_CPU, n) = .true.
       Enddo
    Enddo
  end Subroutine Accel_slot_kinds

  !> @brief The build's backend names itself (in its Backend_install): \p label for the GPU INFO box, \p tag for the
  !> backend line of a GPU run (e.g. a short upper-case name). Not called: the host backend.
  Subroutine Accel_set_backend_label(label, tag)
    Character (len=*), intent(in) :: label, tag
    bk_label = label
    bk_tag = tag
  end Subroutine Accel_set_backend_label

  !> The backend's tag (Accel_set_backend_label), 'HOST' for the host backend.
  Function Accel_backend_tag() result(tag)
    Character (len=16) :: tag
    tag = bk_tag
    If (len_trim(tag) == 0) tag = 'HOST'
  end Function Accel_backend_tag

  !> @brief The build's backend cannot run \p feature (in its Backend_install); \p reason is what the device path reports.
  !> Features asked today: device_required (a run without an OpenMP device stops the device path), stab3 (STAB3 layout on
  !> the device), global_tau (global tau moves), walkers (N_walkers > 1), dimer_corr (device dimer correlation),
  !> philox (public runs with rng = "philox"), philox_builds (Philox only in builds without Tempering, parallel
  !> parameters, HDF5, STAB1/2/3 and LOG), philox_individual (Philox with individual walkers on the device path only with
  !> plain sequential sweeps at finite temperature, in serial builds), walkers_builds (N_walkers > 1 only in serial builds with plain
  !> files and the default stabilisation), walkers_plain (N_walkers > 1 without resident groups only with plain
  !> sequential sweeps at finite temperature, the scheme standard and discrete fields on one site).
  Subroutine Accel_declare_limit(feature, reason)
    Character (len=*), intent(in) :: feature, reason
    If (n_lim == MAXL) Call fail_decl('too many backend limits')
    n_lim = n_lim + 1
    lim_name(n_lim) = lower(feature)
    lim_reason(n_lim) = reason
  end Subroutine Accel_declare_limit

  !> .true. if the build's backend declared \p feature as a limit; then \p reason (if present) is its reason, else unchanged.
  Logical Function Accel_limit(feature, reason)
    Character (len=*), intent(in) :: feature
    Character (len=*), intent(inout), optional :: reason
    Integer :: i
    Accel_limit = .false.
    Do i = 1, n_lim
       If (trim(lim_name(i)) == lower(feature)) then
          Accel_limit = .true.
          If (present(reason)) reason = lim_reason(i)
          Return
       Endif
    Enddo
  end Function Accel_limit

  ! ---------------------------------------------------------------- helpers

  !> chosen variant of a slot: the file's value (lower case), else the slot's default
  Function chosen(slot) result(v)
    Character (len=*), intent(in) :: slot
    Character (len=NLEN) :: v
    Integer :: e
    e = find_ent(slot)
    If (e > 0) then
       v = lower(ent_value(e))
    Else
       v = set_default(find_set(slot))
    Endif
  end Function chosen

  Integer Function get_index(name, kind)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: kind
    If (.not. checked) Call fail_decl('Accel_get('//name//') before Accel_check')
    get_index = find_set(name)
    If (get_index == 0) Call fail_decl('Accel_get('//name//'): not declared')
    If (set_kind(get_index) /= kind) Call fail_decl('Accel_get('//name//'): wrong type')
  end Function get_index

  !> a setting of no variant: a second declaration must agree in kind and status
  Integer Function free_setting(name, kind, status)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: kind, status
    Integer :: i
    i = find_set(name)
    If (i > 0) then      ! declared again (a second Setup_accel): must agree
       If (set_kind(i) /= kind .or. set_status(i) /= status .or. len_trim(set_slot(i)) > 0) &
            & Call fail_decl(name//' declared twice with different kind or status')
       free_setting = i
       Return
    Endif
    i = new_set(name)
    set_kind(i) = kind
    set_status(i) = status
    free_setting = i
  end Function free_setting

  Integer Function new_set(name)
    Character (len=*), intent(in) :: name
    If (n_set == MAXS) Call fail_decl('too many settings: the table holds 64 (issue #507)')
    n_set = n_set + 1
    new_set = n_set
    set_name(n_set) = name
    set_slot(n_set) = ''
    set_users(n_set) = ''
    set_lo(n_set) = 0
    set_hi(n_set) = 0
    set_status(n_set) = ACCEL_STABLE
    set_rlo(n_set) = 0.d0
    set_rhi(n_set) = 0.d0
  end Function new_set

  Integer Function find_set(name)
    Character (len=*), intent(in) :: name
    Integer :: k
    find_set = 0
    Do k = 1, n_set
       If (lower(set_name(k)) == lower(name)) find_set = k
    Enddo
  end Function find_set

  Integer Function find_var(slot, variant)
    Character (len=*), intent(in) :: slot, variant
    Integer :: k
    find_var = 0
    Do k = 1, n_var
       If (lower(var_slot(k)) == lower(slot) .and. var_name(k) == lower(variant)) find_var = k
    Enddo
  end Function find_var

  Integer Function find_ent(name)
    Character (len=*), intent(in) :: name
    Integer :: k
    find_ent = 0
    Do k = 1, n_ent
       If (lower(ent_name(k)) == lower(name)) find_ent = k
    Enddo
  end Function find_ent

  Function variants_of(slot) result(s)
    Character (len=*), intent(in) :: slot
    Character (len=ULEN) :: s
    Integer :: k
    s = ''
    Do k = 1, n_var
       If (lower(var_slot(k)) /= lower(slot)) cycle
       If (len_trim(s) > 0) s = trim(s)//', '
       s = trim(s)//' '//trim(var_name(k))
       If (var_status(k) == ACCEL_EXPERIMENTAL) s = trim(s)//' (experimental)'
    Enddo
    s = adjustl(s)
  end Function variants_of

  Function known_names() result(s)
    Character (len=ULEN) :: s
    Integer :: i
    s = ALLOW_KEY
    Do i = 1, n_set
       s = trim(s)//', '//trim(set_name(i))
    Enddo
  end Function known_names

  !> .true. if item is one of the ', '-separated names of list
  Logical Function in_list(item, list)
    Character (len=*), intent(in) :: item, list
    in_list = index(', '//trim(list)//',', ', '//trim(item)//',') > 0
  end Function in_list

  Function pad(s) result(r)
    Character (len=*), intent(in) :: s
    Character (len=20) :: r
    r = s
  end Function pad

  Subroutine fail_file(ln, msg)
    Integer, intent(in) :: ln
    Character (len=*), intent(in) :: msg
    If (ln > 0) then
       Write(error_unit,'(A,I0,A)') ' Error: acceleration file '//trim(file_name)//', line ', ln, ': '//trim(msg)
    Else
       Write(error_unit,'(A)') ' Error: acceleration file '//trim(file_name)//': '//trim(msg)
    Endif
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine fail_file

  Subroutine fail_decl(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit,'(A)') ' accel_config_mod: '//trim(msg)
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine fail_decl

end module accel_config_mod
