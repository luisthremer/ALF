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

! The rule behind the check column of the shell trace (Coverage_picked, Coverage_running, luisthremer/ALF#516), on a small
! registry: a variant of another slot, an unknown one, one picked behind the settings and a kind this build cannot have must
! be named.
Program shell_trace_check
  Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, Accel_check, ACCEL_STABLE, VK_VENDOR, VLEN, &
       &                      NLEN, Accel_backend_tag
  Use accel_coverage_mod, only: Coverage_picked, Coverage_running, Coverage_set_path
  Implicit none
  Logical :: failed = .false.
  Character (len=NLEN) :: variant
  Character (len=20) :: kind
  Character (len=VLEN) :: problem

  Call Accel_declare_slot('measure', 'host')
  Call Accel_declare_variant('measure', 'host', ACCEL_STABLE, .false.)
  Call Accel_declare_variant('measure', 'other', ACCEL_STABLE, .false.)
  Call Accel_declare_variant('measure', 'library', ACCEL_STABLE, .true., kind=VK_VENDOR)
  Call Accel_declare_slot('stab_scheme', 'householder_qr')
  Call Accel_declare_variant('stab_scheme', 'householder_qr', ACCEL_STABLE, .false.)
  Call Accel_declare_slot('Sequential_scheme', 'auto')
  Call Accel_declare_variant('Sequential_scheme', 'auto', ACCEL_STABLE, .false.)
  Call Accel_declare_variant('Sequential_scheme', 'submatrix', ACCEL_STABLE, .false.)
  Call Accel_check()

  Call Coverage_running('measure', variant, kind, problem)
  If (index(problem, 'did not say which variant') == 0) Call report('measure', 'a slot without a variant')

  Call expect('measure', 'host', .false., 0, .false., 'cpu', '')
  Call expect('measure', 'other', .false., 0, .false., 'cpu', 'variant other of slot measure runs, but it was picked behind the setting host')
  Call expect('measure', 'householder_qr', .false., 0, .false., 'cpu', &
       & 'variant householder_qr is not registered for slot measure, it belongs to slot stab_scheme')
  Call expect('measure', 'nobody', .false., 0, .false., 'cpu', 'variant nobody is not registered for slot measure')
  Call expect('stab_scheme', 'householder_qr/host', .false., 0, .false., 'cpu', '')
  Call expect('stab_scheme', 'householder_qr/other', .false., 0, .true., 'cpu', &
       & 'variant householder_qr/other of slot stab_scheme runs, but it was picked behind the setting householder_qr')
  Call expect('Sequential_scheme', 'submatrix', .false., 0, .false., 'cpu', '')   ! auto may pick any registered variant
#ifdef ALF_GPU
  Call expect('stab_scheme', 'householder_qr/device', .true., 0, .false., 'offload', '')
  Call Coverage_set_path(.false.)
  Call expect('stab_scheme', 'householder_qr/device', .true., 0, .false., 'offload(inactive)', '')
  Call Coverage_set_path(.true.)
  If (Accel_backend_tag() == 'HOST') Call expect('measure', 'library', .true., VK_VENDOR, .false., 'vendor', &
       & 'variant library of slot measure has kind vendor, but this build has no vendor library')
#else
  Call expect('stab_scheme', 'householder_qr/device', .true., 0, .false., 'offload', &
       & 'variant householder_qr/device of slot stab_scheme has kind offload, but a build without a device path has cpu variants only')
  Call expect('measure', 'library', .true., VK_VENDOR, .false., 'vendor', &
       & 'variant library of slot measure has kind vendor, but a build without a device path has cpu variants only')
#endif
  If (failed) Error stop 1
  Write(*,'(A)') 'PASS'

contains

  Subroutine expect(slot, picked, on_device, vk, by_name, want_kind, want)
    Character (len=*), intent(in) :: slot, picked, want_kind, want
    Logical, intent(in) :: on_device, by_name
    Integer, intent(in) :: vk
    Call Coverage_picked(slot, picked, on_device, vk, by_name)
    Call Coverage_running(slot, variant, kind, problem)
    If (variant /= picked .or. kind /= want_kind .or. problem /= want) Call report(slot, picked)
  end Subroutine expect

  Subroutine report(slot, what)
    Character (len=*), intent(in) :: slot, what
    failed = .true.
    Write(*,'(9A)') 'FAIL ', slot, ' ', what, ': "', trim(variant), '" "', trim(kind), '" "'//trim(problem)//'"'
  end Subroutine report

end Program shell_trace_check
