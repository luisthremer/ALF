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

! The rule behind the check column of the shell trace (Coverage_check_variant, luisthremer/ALF#516), on a small registry:
! a variant of another slot, an unknown variant, and a kind that this build cannot have must be named.
Program shell_trace_check
  Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, ACCEL_STABLE, VK_VENDOR, VLEN, Accel_backend_tag
  Use accel_coverage_mod, only: Coverage_check_variant, Coverage_set_path
  Implicit none
  Logical :: failed = .false.

  Call Accel_declare_slot('measure', 'host')
  Call Accel_declare_variant('measure', 'host', ACCEL_STABLE, .false.)
  Call Accel_declare_variant('measure', 'device', ACCEL_STABLE, .true.)
  Call Accel_declare_variant('measure', 'library', ACCEL_STABLE, .true., kind=VK_VENDOR)
  Call Accel_declare_slot('stab_scheme', 'householder_qr')
  Call Accel_declare_variant('stab_scheme', 'householder_qr', ACCEL_STABLE, .false.)

  Call expect('host', 'cpu', '')
  Call expect('householder_qr', '?', 'variant householder_qr is not registered for slot measure, it belongs to slot stab_scheme')
  Call expect('nobody', '?', 'variant nobody is not registered for slot measure')
#ifdef ALF_GPU
  Call expect('device', 'offload', '')
  Call Coverage_set_path(.false.)
  Call expect('device', 'offload(inactive)', '')
  Call Coverage_set_path(.true.)
  If (Accel_backend_tag() == 'HOST') &
       & Call expect('library', 'vendor', 'variant library of slot measure has kind vendor, but this build has no vendor library')
#else
  Call expect('device', 'offload', 'variant device of slot measure has kind offload, but a build without a device path has cpu variants only')
  Call expect('library', 'vendor', 'variant library of slot measure has kind vendor, but a build without a device path has cpu variants only')
#endif
  If (failed) Error stop 1
  Write(*,'(A)') 'PASS'

contains

  Subroutine expect(variant, kind, problem)
    Character (len=*), intent(in) :: variant, kind, problem
    Character (len=20) :: got_kind
    Character (len=VLEN) :: got
    Call Coverage_check_variant('measure', variant, got_kind, got)
    If (got_kind == kind .and. got == problem) return
    failed = .true.
    Write(*,'(9A)') 'FAIL ', variant, ': kind "', trim(got_kind), '", problem "', trim(got), '", expected "', kind, '", "'//problem//'"'
  end Subroutine expect

end Program shell_trace_check
