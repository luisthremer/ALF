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

!> @brief Canonical "key=type:value" lines of the model identity (#373). Reals are written bit for bit.
!> @details The generated read_write_parameters files of the Hamiltonians call Identity_add once per parameter.
Module identity_text_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Implicit none
  Private
  Public :: Identity_add, Identity_value

  Interface Identity_add
     Module Procedure add_integer, add_logical, add_real, add_string
     Module Procedure add_integers, add_reals
  End Interface Identity_add

Contains

  !> @brief Return a canonical parameter value, including its type tag.
  !> @details An empty result means absent. Keys are matched only on line boundaries.
  Function Identity_value(text,key,occurrence) result(value)
    Character(*), intent(in) :: text,key
    Integer, optional, intent(in) :: occurrence
    Character(:), allocatable :: value
    Integer :: first,last,i,n,offset

    value = ''
    n = 1
    If (present(occurrence)) n = occurrence
    first = 1
    Do i = 1,n
       offset = index(text(first:),new_line('a')//key//'=')
       If (offset==0) return
       first = first+offset+len(key)+1
    Enddo
    last = index(text(first:),new_line('a'))
    If (last>0) value = text(first:first+last-2)
  End Function Identity_value

  Subroutine add_line(text,key,type,value)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key, type, value
    text = text//key//'='//type//':'//value//new_line('a')
  End Subroutine add_line

  Function Int_text(value) result(word)
    Integer, intent(in) :: value
    Character(:), allocatable :: word
    Character(24) :: buffer
    Write(buffer,'(i0)') value
    word = trim(buffer)
  End Function Int_text

  Function Real_text(value) result(word)
    Real(Kind=Kind(0.d0)), intent(in) :: value
    Character(16) :: word
    Write(word,'(z16.16)') transfer(value,0_int64)
  End Function Real_text

  Subroutine add_integer(text,key,value)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key
    Integer, intent(in) :: value
    Call add_line(text,key,'i',Int_text(value))
  End Subroutine add_integer

  Subroutine add_logical(text,key,value)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key
    Logical, intent(in) :: value
    Call add_line(text,key,'l',merge('T','F',value))
  End Subroutine add_logical

  Subroutine add_real(text,key,value)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key
    Real(Kind=Kind(0.d0)), intent(in) :: value
    Call add_line(text,key,'r',Real_text(value))
  End Subroutine add_real

  ! Hex of the characters, so that no value can end a line or look like another key.
  Subroutine add_string(text,key,value)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key, value
    Character(2*len_trim(value)) :: hex
    Integer :: i
    Do i = 1, len_trim(value)
       Write(hex(2*i-1:2*i),'(z2.2)') iachar(value(i:i))
    Enddo
    Call add_line(text,key,'s',hex)
  End Subroutine add_string

  Subroutine add_integers(text,key,values)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key
    Integer, intent(in) :: values(:)
    Integer :: i
    Do i = 1, size(values)
       Call add_integer(text,key//'('//Int_text(i)//')',values(i))
    Enddo
  End Subroutine add_integers

  Subroutine add_reals(text,key,values)
    Character(:), allocatable, intent(inout) :: text
    Character(*), intent(in) :: key
    Real(Kind=Kind(0.d0)), intent(in) :: values(:)
    Integer :: i
    Do i = 1, size(values)
       Call add_real(text,key//'('//Int_text(i)//')',values(i))
    Enddo
  End Subroutine add_reals

End Module identity_text_mod
