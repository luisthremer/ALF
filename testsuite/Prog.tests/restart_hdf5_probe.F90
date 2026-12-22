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
! Temporary, for one CI run (NVHPC crash of the driver's delete loop, #372); remove before merge.
! External procedures in their own file, so the caller cannot inline them. An unallocated actual
! argument arrives as an absent optional one.
Module restart_hdf5_address
  Use, intrinsic :: iso_fortran_env, only: int64
  Use, intrinsic :: iso_c_binding, only: c_loc
  Use restart_schema_mod, only: restart_record_t, restart_target_t
  Implicit none
Contains
  Integer(int64) Function Record_address(x)
    Type(restart_record_t), intent(in), target :: x
    Record_address = transfer(c_loc(x),0_int64)
  End Function Record_address
  Integer(int64) Function Target_address(x)
    Type(restart_target_t), intent(in), target :: x
    Target_address = transfer(c_loc(x),0_int64)
  End Function Target_address
  Integer(int64) Function Flag_address(x)
    Logical, intent(in), target :: x
    Flag_address = transfer(c_loc(x),0_int64)
  End Function Flag_address
End Module restart_hdf5_address

Subroutine Probe_record(record,address,version)
  Use, intrinsic :: iso_fortran_env, only: int64
  Use restart_schema_mod, only: restart_record_t
  Use restart_hdf5_address, only: Record_address
  Implicit none
  Type(restart_record_t), intent(in), optional :: record
  Integer(int64), intent(out) :: address
  Integer, intent(out) :: version
  address = 0
  version = -1
  If (.not.present(record)) return
  address = Record_address(record)
  version = record%format_version
End Subroutine Probe_record

! What the caller is about to hand to the writer.
Subroutine Report_call(allocated_at,record,target,done)
  Use, intrinsic :: iso_fortran_env, only: int64, output_unit
  Use restart_schema_mod, only: restart_record_t, restart_target_t
  Use restart_hdf5_address, only: Record_address, Target_address, Flag_address
  Implicit none
  Integer(int64), intent(in) :: allocated_at
  Type(restart_record_t), intent(in), optional :: record
  Type(restart_target_t), intent(in) :: target
  Logical, intent(inout) :: done
  Integer(int64) :: address
  address = 0
  If (present(record)) address = Record_address(record)
  Write(output_unit,'(4(a,z0))') 'DIAG call record=',address,' allocated=',allocated_at, &
       & ' target=',Target_address(target),' done=',Flag_address(done)
  Flush(output_unit)
End Subroutine Report_call
