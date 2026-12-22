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

!> @brief Predict the native seed words for the fixed Hubbard experiment without ALF.
!> @details Scalar requests, independent seed expansion for the four positive Start lines.
!> The second segment restores the whole first vector, including a possible leading zero.
Program rng_demand
  Use iso_fortran_env, only: int64
  Implicit none
  Integer :: n, i, j, owner, area, stage
  Integer, parameter :: seed(4) = [814342,1048,452938,790789]
  Integer, allocatable :: words(:)
  Integer(int64) :: v
  Real(Kind=Kind(0.d0)) :: draw
  Character(16) :: arg

  Call get_command_argument(1,arg)
  Read(arg,*) area
  Call random_seed(size=n)
  Allocate(words(n))
  Do owner=1,4
     words(1)=seed(owner)
     Do i=2,n
        v=62089911_int64*words(i-1)+4349_int64
        words(i)=int(modulo(v+2147483648_int64,4294967296_int64)-2147483648_int64)
     Enddo
     Do stage=1,2
        Call random_seed(put=words)
        Do j=1,area*merge(121,12,stage==1)
           Call random_number(draw)
        Enddo
        Call random_seed(get=words)
        Write(*,'(*(i0,1x))') words
     Enddo
  Enddo
End Program rng_demand
