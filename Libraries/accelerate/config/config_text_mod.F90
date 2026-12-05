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
!> debug namelist.
!--------------------------------------------------------------------
module config_text_mod

  Implicit none
  private

  public :: lower, strip_comment, unquote
  Integer, parameter, public :: CFG_VLEN = 256

contains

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
