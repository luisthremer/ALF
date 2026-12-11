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
!> Text helpers shared by the settings-file readers (accel_config_mod, debug_config_mod).
!> @details
!> Lower case, comment stripping and unquoting for the namelist-style files of the acceleration settings and the
!> debug namelist, plus the one file reader and line splitter both use (cfg_read_file, cfg_next_line, cfg_entry_value).
!> The callers keep their own error messages; these routines only report.
!--------------------------------------------------------------------
module config_text_mod

  Implicit none
  private

  public :: lower, strip_comment, unquote, cfg_read_file, cfg_next_line, cfg_entry_value
  Integer, parameter, public :: CFG_VLEN = 256

  !> cfg_read_file status
  Integer, parameter, public :: CFG_OK = 0, CFG_CANNOT_OPEN = 1, CFG_CANNOT_READ = 2

contains

  !> Reads the whole file \p path into \p text. \p status is CFG_OK, CFG_CANNOT_OPEN or CFG_CANNOT_READ.
  Subroutine cfg_read_file(path, text, status)
    Character (len=*), intent(in) :: path
    Character (len=:), allocatable, intent(out) :: text
    Integer, intent(out) :: status
    Integer :: u, ios, n
    status = CFG_OK
    Open(newunit=u, file=path, access='stream', form='unformatted', action='read', status='old', iostat=ios)
    If (ios /= 0) then
       allocate(character(len=0) :: text)
       status = CFG_CANNOT_OPEN
       Return
    Endif
    Inquire(unit=u, size=n)
    allocate(character(len=max(n,0)) :: text)
    ios = 0
    If (n > 0) Read(u, iostat=ios) text
    Close(u)
    If (ios /= 0) status = CFG_CANNOT_READ
  end Subroutine cfg_read_file

  !> Takes the next line of \p text starting at position \p p (advanced past it) as \p line (comment stripped, left-adjusted)
  !> and counts it in \p ln. \p too_long is .true. if the line has more than CFG_VLEN characters (CR of a CRLF line not
  !> counted; CR2-1): the caller stops the run, as \p line would be cut.
  Subroutine cfg_next_line(text, p, ln, line, too_long)
    Character (len=*), intent(in) :: text
    Integer, intent(inout) :: p, ln
    Character (len=CFG_VLEN), intent(out) :: line
    Logical, intent(out) :: too_long
    Integer :: q, n
    q = index(text(p:), new_line('a'))
    If (q == 0) then
       q = len(text) + 1
    Else
       q = p + q - 1
    Endif
    ln = ln + 1
    n = len_trim(text(p:q-1))
    If (n > 0) then
       If (text(p+n-1:p+n-1) == achar(13)) n = n - 1
    Endif
    too_long = n > CFG_VLEN
    line = strip_comment(text(p:q-1))
    p = q + 1
  end Subroutine cfg_next_line

  !> The value of a 'name = value' \p line: after the =, without a trailing comma, unquoted.
  Function cfg_entry_value(line, eq) result(v)
    Character (len=*), intent(in) :: line
    Integer, intent(in) :: eq
    Character (len=CFG_VLEN) :: v
    Integer :: j
    v = adjustl(line(eq+1:))
    j = len_trim(v)
    If (j > 0) then
       If (v(j:j) == ',') v(j:j) = ' '
    Endif
    v = unquote(v)
  end Function cfg_entry_value

  !> lower case, left-adjusted
  Function lower(s) result(r)
    Character (len=*), intent(in) :: s
    Character (len=len(s)) :: r
    Integer :: k
    r = s
    Do k = 1, len(s)
       If (r(k:k) >= 'A' .and. r(k:k) <= 'Z') r(k:k) = achar(iachar(r(k:k)) + 32)
    Enddo
    r = adjustl(r)
  end Function lower

  !> the line without a trailing ! comment (outside quotes) and without a carriage return, left-adjusted
  Function strip_comment(s) result(r)
    Character (len=*), intent(in) :: s
    Character (len=CFG_VLEN) :: r
    Character (len=1) :: q
    Integer :: k
    r = s
    q = ' '
    Do k = 1, len_trim(r)
       If (q == ' ') then
          If (r(k:k) == '"' .or. r(k:k) == "'") then
             q = r(k:k)
          Else If (r(k:k) == '!') then
             r(k:) = ''
             exit
          Endif
       Else If (r(k:k) == q) then
          q = ' '
       Endif
    Enddo
    Do k = 1, len_trim(r)
       If (r(k:k) == achar(13) .or. r(k:k) == achar(9)) r(k:k) = ' '
    Enddo
    r = adjustl(r)
  end Function strip_comment

  Function unquote(s) result(r)
    Character (len=*), intent(in) :: s
    Character (len=CFG_VLEN) :: r
    Integer :: n
    r = adjustl(s)
    n = len_trim(r)
    If (n >= 2) then
       If ((r(1:1) == '"' .and. r(n:n) == '"') .or. (r(1:1) == "'" .and. r(n:n) == "'")) r = r(2:n-1)
    Endif
  end Function unquote

end module config_text_mod
