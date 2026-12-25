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
!> The device coverage of a run: one plan of what runs on the device and what on the host, and why (ADR 0011, ticket
!> luisthremer/ALF#40, glossary: device coverage).
!>
!> @details
!> Nothing here knows a slot, an observable or a model. The plan has three sources, all registered by the code that makes
!> the decision:
!>  * the slots: every slot whose variants were declared with on_device (accel_slot_mod does it) gives one row, the chosen
!>    variant (accel_config_mod, Accel_slot_rows);
!>  * Coverage_add: a module that decides at start-up that a step or an observable runs on the host (or on the device, or
!>    on the device with a small host share) registers it with the reason;
!>  * Coverage_declare_assisted: a backend declares, in its Backend_install, a vendor routine that does part of its work
!>    on the host (it cannot be detected); the report prints it under the slot that calls it.
!> Three states: COV_DEVICE, COV_HOST (a host variant: the step or observable runs on the host) and COV_ASSISTED (runs on
!> the device with a share on the host: a decision drawn on the host, a vendor routine that is host-assisted). The strict
!> setting (coverage_strict, ADR 0011) stops a device run that has an entry in state COV_HOST; COV_ASSISTED entries
!> are listed and do not stop it. A host build (no GPU code) has no entries and says that every slot is a host variant.
!--------------------------------------------------------------------
module accel_coverage_mod

  Use accel_config_mod, only: Accel_slot_rows, Accel_backend_tag, NLEN, VLEN, MAXS, Accel_slot_kinds, VK_CPU, VK_OFFLOAD, &
       &                      VK_VENDOR, Accel_get_str, Accel_variant_kind
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit

  Implicit none
  private

  public :: Coverage_add, Coverage_declare_assisted, Coverage_reset, Coverage_write, Coverage_n_host, Coverage_enforce, &
       &    Coverage_report, Coverage_write_host_build, Coverage_set_path, Coverage_assisted, Coverage_use_routine

  public :: Coverage_variant, Coverage_check_variant

  Integer, parameter, public :: COV_DEVICE = 1, COV_HOST = 2, COV_ASSISTED = 3

  Integer, parameter :: MAXC = 256, MAXA = 16, SLEN = 40, ILEN = 96, RLEN = 256

  Character (len=7), parameter :: KNAME(VK_CPU:VK_VENDOR) = [character(len=7) :: 'cpu', 'offload', 'vendor']

  Logical :: path_active = .true.     ! the device path of this run is active (else every slot works on host data)
  Integer :: n_ent = 0
  Character (len=SLEN) :: e_slot(MAXC)
  Character (len=ILEN) :: e_item(MAXC)
  Integer :: e_state(MAXC)
  Character (len=RLEN) :: e_reason(MAXC)

  ! vendor routines that are host-assisted, declared by the backend (kept over Coverage_reset)
  Integer :: n_ast = 0
  Character (len=SLEN) :: a_slot(MAXA)
  Character (len=ILEN) :: a_routine(MAXA)
  Character (len=RLEN) :: a_note(MAXA)

contains

  !> @brief Registers one step or observable of \p slot: its \p item, the \p state and, unless it is COV_DEVICE, the reason.
  Subroutine Coverage_add(slot, item, state, reason)
    Character (len=*), intent(in) :: slot, item
    Integer, intent(in) :: state
    Character (len=*), intent(in), optional :: reason
    If (n_ent == MAXC) then
       Write(error_unit,*) 'Error: too many device coverage entries'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    n_ent = n_ent + 1
    e_slot(n_ent) = slot
    e_item(n_ent) = item
    e_state(n_ent) = state
    e_reason(n_ent) = ''
    If (present(reason)) e_reason(n_ent) = reason
  end Subroutine Coverage_add

  !> @brief The backend declares that \p routine, called under \p slot, does part of its work on the host (\p note says
  !> which part). In Backend_install; it cannot be detected automatically.
  Subroutine Coverage_declare_assisted(slot, routine, note)
    Character (len=*), intent(in) :: slot, routine, note
    If (n_ast == MAXA) then
       Write(error_unit,*) 'Error: too many host-assisted routines declared'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    n_ast = n_ast + 1
    a_slot(n_ast) = slot
    a_routine(n_ast) = routine
    a_note(n_ast) = note
  end Subroutine Coverage_declare_assisted

  !> @brief Forgets the registered entries (not the backend's declarations); for tests and a second set-up in one program.
  Subroutine Coverage_reset()
    n_ent = 0
  end Subroutine Coverage_reset

  !> @brief Register another active caller of a backend routine.
  !> @details Copy its declared assistance only if this backend uses it.
  !> Optional calls disappear on reset, leaving the installed backend intact.
  Subroutine Coverage_use_routine(slot,routine)
    Character(*), intent(in) :: slot,routine
    Integer :: i
    Do i=1,n_ast
       If (a_routine(i)/=routine) Cycle
       If (a_slot(i)/=slot) Call Coverage_add(slot,routine,COV_ASSISTED,a_note(i))
       Return
    Enddo
  End Subroutine

  !> @brief Does the current plan declare host assistance under this slot?
  !> @details This includes the backend declarations. The caller still has
  !> to establish whether any work in this slot actually completed.
  Logical Function Coverage_assisted(slot)
    Character(*), intent(in) :: slot
    Coverage_assisted=path_active.and.(any(e_slot(1:n_ent)==slot.and.e_state(1:n_ent)==COV_ASSISTED) &
         & .or.any(a_slot(1:n_ast)==slot))
  End Function

  !> @brief Says whether the device path of the run is active (Device_setup, after the decision). Inactive: every slot row is a
  !> host variant, whatever variant the slot chose.
  Subroutine Coverage_set_path(active)
    Logical, intent(in) :: active
    path_active = active
  end Subroutine Coverage_set_path

  !> The number of entries in state COV_HOST plus the slots whose chosen variant is a host variant.
  Integer Function Coverage_n_host()
    Integer :: n, i
    Character (len=NLEN) :: s(MAXS), v(MAXS)
    Logical :: d(MAXS)
    Character (len=VLEN) :: r(MAXS)
    Call slot_rows(n, s, v, d, r)
    Coverage_n_host = count(.not. (d(1:n) .and. path_active))
    Do i = 1, n_ent
       If (e_state(i) == COV_HOST) Coverage_n_host = Coverage_n_host + 1
    Enddo
  end Function Coverage_n_host

  !> @brief Writes the device coverage box to the open \p unit. \p device_build: the build has the GPU code (else the box
  !> says that every slot is a host variant). One block per slot, one line per entry: state, item, reason.
  Subroutine Coverage_write(unit, device_build)
    Integer, intent(in) :: unit
    Logical, intent(in) :: device_build
    Integer :: n, i, j
    Character (len=NLEN) :: s(MAXS), v(MAXS)
    Logical :: d(MAXS)
    Character (len=VLEN) :: r(MAXS)
    Write(unit,'(A)') ' --------------------------- DEVICE COVERAGE --------------------------'
    Call slot_rows(n, s, v, d, r)
    If (.not. device_build) then
       Write(unit,'(A)') ' Host build: every slot is a host variant (no device code in this build).'
       Do i = 1, n
          Write(unit,'(A)') ' '//pad(s(i), 18)//' '//pad(v(i), 22)//' host variant'
       Enddo
    Else
       If (trim(Accel_backend_tag()) == 'HOST') then
          Write(unit,'(A)') ' Backend HOST (GPU=host): the device variants run on the host, there is no device.'
       Else
          Write(unit,'(A)') ' Backend '//trim(Accel_backend_tag())
       Endif
       If (.not. path_active) then
          Do i = 1, n
             d(i) = .false.
             If (len_trim(r(i)) == 0) r(i) = 'the device path is inactive (entry "device path")'
          Enddo
       Endif
       Do i = 1, n
          If (d(i)) then
             Write(unit,'(A)') ' '//pad(s(i), 18)//' '//pad(v(i), 22)//' device'
          Else
             Write(unit,'(A)') ' '//pad(s(i), 18)//' '//pad(v(i), 22)//' host variant: '//trim(r(i))
          Endif
          Do j = 1, n_ent
             If (trim(e_slot(j)) == trim(s(i))) Call write_entry(unit, j)
          Enddo
          Do j = 1, n_ast
             If (trim(a_slot(j)) == trim(s(i)) .and. d(i)) &
                  & Write(unit,'(A)') '     host-assisted      '//pad(a_routine(j), 24)//' '//trim(a_note(j))
          Enddo
       Enddo
       ! entries of a path that is no slot (the whole device path, the Fourier transform, ...)
       Do j = 1, n_ent
          If (.not. is_slot(trim(e_slot(j)), n, s)) then
             If (.not. announced(j)) Write(unit,'(A)') ' '//trim(e_slot(j))
             Call write_entry(unit, j)
          Endif
       Enddo
    Endif
    If (device_build) then
       Write(unit,'(A,I0,A)') ' Host variants: ', Coverage_n_host(), ' (coverage_strict = .true. in the acceleration file stops a run that has any)'
    Else
       Write(unit,'(A,I0)') ' Host variants: ', Coverage_n_host()
    Endif
    Write(unit,'(A)') ' ----------------------------------------------------------------------'
    Call write_kinds(unit, device_build)
  contains
    Logical Function announced(k)
      Integer, intent(in) :: k
      Integer :: m
      announced = .false.
      Do m = 1, k - 1
         If (trim(e_slot(m)) == trim(e_slot(k))) announced = .true.
      Enddo
    End Function announced
  end Subroutine Coverage_write

  !> @brief The run's device coverage under the setting \p strict: with it, a device run (\p device_build) that has an
  !> entry in state COV_HOST or a host variant of a slot stops here with the list, printed to the terminal and appended to
  !> the info file \p info_file (group root only: \p write_info). Without it, nothing happens.
  Subroutine Coverage_enforce(strict, device_build, info_file, write_info)
    Logical, intent(in) :: strict, device_build, write_info
    Character (len=*), intent(in) :: info_file
    Integer :: u, ios
    If (.not. strict .or. .not. device_build) return
    If (Coverage_n_host() == 0) return
    Write(error_unit,'(A)') ' Error: coverage_strict = .true., but this run would use host variants:'
    Call Coverage_write(error_unit, device_build)
    If (write_info) then
       Open (newunit=u, file=trim(info_file), status='unknown', position='append', iostat=ios)
       If (ios == 0) then
          Write(u,'(A)') ' Error: coverage_strict = .true., but this run would use host variants:'
          Call Coverage_write(u, device_build)
          Close(u)
       Endif
    Endif
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine Coverage_enforce

  !> @brief The box of a build without GPU code to the open \p unit; nothing in a GPU build (it writes its box at the end of
  !> Device_setup, once the device path is decided).
  Subroutine Coverage_write_host_build(unit)
    Integer, intent(in) :: unit
#ifndef ALF_GPU
    Call Coverage_write(unit, .false.)
#endif
  end Subroutine Coverage_write_host_build

  !> @brief Appends the coverage box to the info file \p info_file (group root only: \p write_info).
  Subroutine Coverage_report(info_file, write_info, device_build)
    Character (len=*), intent(in) :: info_file
    Logical, intent(in) :: write_info, device_build
    Integer :: u, ios
    If (.not. write_info) return
    Open (newunit=u, file=trim(info_file), status='unknown', position='append', iostat=ios)
    If (ios /= 0) return
    Call Coverage_write(u, device_build)
    Close(u)
  end Subroutine Coverage_report

  !> @brief The chosen variant of \p slot (acceleration file, else the default); after Accel_check.
  Function Coverage_variant(slot) result(variant)
    Character (len=*), intent(in) :: slot
    Character (len=NLEN) :: variant
    variant = Accel_get_str(slot)
  end Function Coverage_variant

  !> @brief Whether \p variant may serve \p slot in this build and run (trace of the shell, shell_trace_mod).
  !> \p kind: cpu, offload or vendor, with (inactive) if it is a device variant and the device path of the run is off;
  !> ? if the slot has no such variant. \p problem: empty, or what is wrong, with the names of the slot and the variant.
  Subroutine Coverage_check_variant(slot, variant, kind, problem)
    Character (len=*), intent(in) :: slot, variant
    Character (len=*), intent(out) :: kind, problem
    Integer :: k, n, i
    Character (len=NLEN) :: s(MAXS)
    Logical :: has(VK_CPU:VK_VENDOR, MAXS), placed(MAXS)
    problem = ''
    k = Accel_variant_kind(slot, variant)
    If (k == 0) then
       kind = '?'
       problem = 'variant '//variant//' is not registered for slot '//slot
       Call Accel_slot_kinds(n, s, has, placed)
       Do i = 1, n
          If (Accel_variant_kind(trim(s(i)), variant) == 0) cycle
          problem = trim(problem)//', it belongs to slot '//trim(s(i))
          Exit
       Enddo
       Return
    Endif
    kind = KNAME(k)
#ifdef ALF_GPU
    If (k == VK_VENDOR .and. (Accel_backend_tag() == 'HOST' .or. Accel_backend_tag() == 'OMP')) &
         & problem = 'variant '//variant//' of slot '//slot//' has kind vendor, but this build has no vendor library'
    If (k /= VK_CPU .and. .not. path_active) kind = trim(kind)//'(inactive)'
#else
    If (k /= VK_CPU) problem = 'variant '//variant//' of slot '//slot//' has kind '//trim(kind)// &
         & ', but a build without a device path has cpu variants only'
#endif
  end Subroutine Coverage_check_variant

  ! ---------------------------------------------------------------- helpers

  !> @brief The second box: per slot the kinds it has variants of and the default it misses (ADR 0018): a CPU default in
  !> every build, a generic offload default in a GPU build. It reports only; the slot-gaps test judges the gaps.
  Subroutine write_kinds(unit, device_build)
    Integer, intent(in) :: unit
    Logical, intent(in) :: device_build
    Integer :: n, i, k
    Character (len=NLEN) :: s(MAXS)
    Logical :: has(VK_CPU:VK_VENDOR, MAXS), placed(MAXS)
    Character (len=64) :: kinds, missing
    Call Accel_slot_kinds(n, s, has, placed)
    Write(unit,'(A)') ' ----------------------------- SLOT KINDS -----------------------------'
    If (device_build) then
       Write(unit,'(A)') ' GPU build, backend '//trim(Accel_backend_tag())
    Else
       Write(unit,'(A)') ' Host build'
    Endif
    Do i = 1, n
       If (.not. placed(i)) then                        ! its variants are methods, not places: nothing can be missing
          Write(unit,'(A)') ' '//pad(s(i), 18)//' selects a method'
          Cycle
       Endif
       kinds = ''
       Do k = VK_CPU, VK_VENDOR
          If (has(k, i)) kinds = trim(kinds)//' '//KNAME(k)
       Enddo
       missing = ''
       If (.not. has(VK_CPU, i)) missing = ' cpu'
       If (device_build .and. .not. has(VK_OFFLOAD, i)) missing = trim(missing)//' offload'
       If (len_trim(missing) > 0) missing = 'missing default:'//missing
       Write(unit,'(A)') ' '//pad(s(i), 18)//' kinds: '//pad(adjustl(kinds), 22)//' '//trim(missing)
    Enddo
    Write(unit,'(A)') ' ----------------------------------------------------------------------'
  end Subroutine write_kinds

  Subroutine write_entry(unit, j)
    Integer, intent(in) :: unit, j
    Character (len=14) :: st
    Select case (e_state(j))
    Case (COV_DEVICE);   st = 'device'
    Case (COV_HOST);     st = 'HOST VARIANT'
    Case default;        st = 'host-assisted'
    End Select
    If (e_state(j) == COV_DEVICE .or. len_trim(e_reason(j)) == 0) then
       Write(unit,'(A)') '     '//pad(st, 14)//' '//trim(e_item(j))
    Else
       Write(unit,'(A)') '     '//pad(st, 14)//' '//pad(e_item(j), 44)//' '//trim(e_reason(j))
    Endif
  end Subroutine write_entry

  Logical Function is_slot(name, n, s)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Character (len=NLEN), intent(in) :: s(MAXS)
    Integer :: i
    is_slot = .false.
    Do i = 1, n
       If (trim(s(i)) == name) is_slot = .true.
    Enddo
  end Function is_slot

  Subroutine slot_rows(n, s, v, d, r)
    Integer, intent(out) :: n
    Character (len=NLEN), intent(out) :: s(MAXS), v(MAXS)
    Logical, intent(out) :: d(MAXS)
    Character (len=VLEN), intent(out) :: r(MAXS)
    Call Accel_slot_rows(n, s, v, d, r)
  end Subroutine slot_rows

  Function pad(x, w) result(y)
    Character (len=*), intent(in) :: x
    Integer, intent(in) :: w
    Character (len=max(w, len_trim(x))) :: y
    y = x
  end Function pad

end module accel_coverage_mod
