!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
!> A bin of text files that does not fit (file size limit, like a full disk) is taken back completely (#417).
!> The first bin is kept, the third file of the second bin exceeds the limit in the middle of its text.
Program text_bin_test
  Use iso_c_binding, only: c_int
  Use iso_fortran_env, only: error_unit
  Use fs_mod, only: Read_file, Remove_path
  Use text_bin_mod, only: text_lines_t, Text_bin_append, Text_bin_failed, Text_bin_keep, Text_bin_undo
  Implicit none
  Interface
     Function limit_text_file(bytes) Bind(C) Result(rc)
       Import :: c_int
       Integer(c_int), value :: bytes
       Integer(c_int) :: rc
     End Function limit_text_file
  End Interface
  Character(*), parameter :: nl = new_line('a')
  Type(text_lines_t) :: small, large
  Character(100) :: row
  Integer :: i, nfail
  Logical :: there

  nfail = 0
  Do i = 1, 4
     Call Want(Remove_path('text_bin_'//char(48+i)), 'old files removed')
  Enddo
  Call small%add('a line ')
  Call small%add('')
  row = repeat('x', 100)
  Do i = 1, 200            ! 20200 bytes, more than the first size of the buffer
     Call large%add(row)
  Enddo

  Call Text_bin_append('text_bin_1', small)
  Call Text_bin_append('text_bin_2', large)
  Call Want(.not.Text_bin_failed(), 'first bin')
  Call Text_bin_keep()
  Call Holds('text_bin_1', 'a line '//nl//nl)
  Call Holds('text_bin_2', repeat(row//nl, 200))

  Call Want(limit_text_file(30000)==0, 'limit set')
  Call Text_bin_append('text_bin_3', small)       ! new in this bin
  Call Text_bin_append('text_bin_1', small)
  Call Text_bin_append('text_bin_1', small)       ! twice: the older length counts
  Call Want(.not.Text_bin_failed(), 'second bin, small files')
  Do i = 1, 200            ! longer than the limit by itself: macOS does not count the 20200 bytes in the file
     Call large%add(row)
  Enddo
  Call Text_bin_append('text_bin_2', large)       ! 60600 bytes do not fit
  Call Want(Text_bin_failed(), 'the failure is noticed')
  Call Text_bin_append('text_bin_4', small)       ! nothing more is written
  Inquire(file='text_bin_4', exist=there)
  Call Want(.not.there, 'no file after the failure')
  Call Text_bin_undo()
  Call Holds('text_bin_1', 'a line '//nl//nl)
  Call Holds('text_bin_2', repeat(row//nl, 200))
  Inquire(file='text_bin_3', exist=there)
  Call Want(.not.there, 'the new file is removed')
  If (nfail>0) Error stop 1
  Write(*,'(a)') 'PASS: text bin'

Contains
  Subroutine Want(ok, what)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: what
    If (ok) return
    nfail = nfail+1
    Write(error_unit,'(a,a)') 'FAIL: ', what
  End Subroutine Want

  Subroutine Holds(path, text)
    Character(*), intent(in) :: path, text
    Character(:), allocatable :: got
    Logical :: ok
    Call Read_file(path, got, ok)
    If (ok) ok = len(got)==len(text)
    If (ok) ok = got==text
    Call Want(ok, path//' holds what was written')
  End Subroutine Holds
End Program text_bin_test
