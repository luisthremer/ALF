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

! Helper of restart_import.py (#373): the saved words of a stream that was just started from a seed.
! usage: fresh_words <seed> <parameter group> <walker>
Program fresh_words
  Use Random_Wrap, only: legacy_rng_t, Get_seed_len
  Implicit none
  Type(legacy_rng_t) :: rng
  Integer, allocatable :: words(:)
  Integer :: value(3), i, n
  Character(32) :: text

  Do i = 1, 3
     Call get_command_argument(i,text)
     Read(text,*) value(i)
  Enddo
  Call rng%fresh(value(1),value(2),value(3))
  Call Get_seed_len(n)
  Allocate(words(n))
  Call rng%export(words)
  Write(*,'(*(i0,1x))') words
End Program fresh_words
