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

! Issue #371. Real legacy output under a system-imposed short write.
Program restart_publication
  Use, intrinsic :: iso_c_binding, only: c_int
  Use Fields_mod, only: Fields, Fields_out
  Use comm_mod, only: comm_world
  Use Random_Wrap, only: legacy_rng_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Interface
     Function Limit_text_file(bytes) Bind(C,name='limit_text_file')
       Import :: c_int
       Integer(c_int), value, intent(in) :: bytes
       Integer(c_int) :: Limit_text_file
     End Function Limit_text_file
  End Interface
  Type(Fields) :: f
  Type(legacy_rng_t) :: rng
  Character(32) :: mode,arg
  Integer(c_int) :: limit
  Integer :: i

  Call get_command_argument(1,mode)
  Call get_command_argument(2,arg)
  Read(arg,*) limit
  Call rng%fresh(4377,0,0)
  Call f%make(4,2000)
  f%local_type=[1,2,3,4]
  Do i=1,size(f%f,2)
     f%f(1,i)=(-1.d0,-0.d0)
     f%f(2,i)=(2.d0,-0.d0)
     f%f(3,i)=cmplx(nearest(1.d0+i/64.d0,1.d0),-0.d0,Kind(0.d0))
     f%f(4,i)=cmplx(-1.d0,nearest(1.d0-i/64.d0,1.d0),Kind(0.d0))
  Enddo
  f%f(3,1)=(-0.d0,-0.d0)
  f%f(4,1)=(-1.d0,-0.d0)
  If (mode=='cache') f%restart_cache=[1.125d0,0.125d0,-0.d0,1.25d0]
  If (limit>0) then
     If (Limit_text_file(limit)/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  Endif
  Call Fields_out(f,comm_world(),rng)
End Program restart_publication
