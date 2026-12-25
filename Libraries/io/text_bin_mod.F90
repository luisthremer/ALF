!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

!> @brief Appends a bin of measurements to the text files so that it is either complete or absent (#417).
!> @details The lines of one file are collected in a text_lines_t and appended with one checked call. The old length of
!> every file is kept until the bin of all observables is complete; Text_bin_undo cuts the files back to it. The
!> counterpart for data.h5 is in io_adapter_mod (io_hdf5_bin_keep, io_hdf5_bin_undo).
Module text_bin_mod
  Use iso_fortran_env, only: error_unit, int64
  Use fs_mod, only: Append_path, Truncate_path, Remove_path
  Implicit none
  Private
  Public :: text_lines_t, Text_bin_append, Text_bin_failed, Text_bin_keep, Text_bin_undo

  !> Lines of text, each ended by a newline: what formatted writes to a file would give.
  Type :: text_lines_t
     Private
     Character(:), allocatable :: buffer
     Integer(int64) :: used = 0
  Contains
     Procedure :: add => Text_lines_add
  End type text_lines_t

  ! A file of the current bin and its length before, or -1 if the bin created it.
  Type :: appended_t
     Character(256) :: path
     Integer(int64) :: old_length
  End type appended_t
  Type(appended_t), allocatable, save :: journal(:)
  ! Set once a bin could not be appended, never cleared.
  Logical, save :: failed = .false.

Contains

  !> @brief Add one line exactly as given, trailing blanks included.
  Subroutine Text_lines_add(this, line)
    Class(text_lines_t), intent(inout) :: this
    Character(*), intent(in) :: line
    Character(:), allocatable :: larger
    Integer(int64) :: need

    need = this%used + len(line) + 1
    If (.not.allocated(this%buffer)) Allocate(character(max(need,4096_int64)) :: this%buffer)
    If (need > len(this%buffer,int64)) then
       Allocate(character(2*need) :: larger)
       larger(1:this%used) = this%buffer(1:this%used)
       Call move_alloc(larger, this%buffer)
    Endif
    this%buffer(this%used+1:need) = line//new_line('a')
    this%used = need
  End Subroutine Text_lines_add

  !> @brief Append the lines to a file. After the first failure nothing more is appended.
  Subroutine Text_bin_append(path, lines)
    Character(*), intent(in) :: path
    Type(text_lines_t), intent(in) :: lines
    Integer(int64) :: old

    If (failed .or. lines%used==0) return
    Call Append_path(path, lines%buffer(1:lines%used), old, failed)
    failed = .not.failed
    If (failed) Write(error_unit,'(a,a,a)') 'Print_bin: ', trim(path), ' could not be written; the bin is not saved.'
    If (old < -1) return   ! not opened, nothing changed
    If (.not.allocated(journal)) Allocate(journal(0))
    journal = [journal, appended_t(path, old)]
  End Subroutine Text_bin_append

  !> @brief True once this process could not append a bin; the caller stops before it publishes a checkpoint.
  Logical Function Text_bin_failed()
    Text_bin_failed = failed
  End Function Text_bin_failed

  !> @brief The current bin of all observables is complete on every rank: nothing to take back any more.
  Subroutine Text_bin_keep()
    If (allocated(journal)) Deallocate(journal)
  End Subroutine Text_bin_keep

  !> @brief Cut every file back to its length at the last Text_bin_keep and remove files created since.
  !> @details What cannot be set back is named on error_unit.
  Subroutine Text_bin_undo()
    Integer :: i
    Logical :: ok

    If (.not.allocated(journal)) return
    Do i = size(journal), 1, -1
       If (journal(i)%old_length < 0) then
          ok = Remove_path(journal(i)%path)
          If (.not.ok) Write(error_unit,'(a,a,a)') 'ERROR: remove ', trim(journal(i)%path), ' by hand before a restart.'
       Else
          ok = Truncate_path(journal(i)%path, journal(i)%old_length)
          If (.not.ok) Write(error_unit,'(a,a,a,i0,a)') 'ERROR: cut ', trim(journal(i)%path), ' to ', journal(i)%old_length, &
               & ' bytes by hand before a restart.'
       Endif
    Enddo
    Deallocate(journal)
  End Subroutine Text_bin_undo

End Module text_bin_mod
