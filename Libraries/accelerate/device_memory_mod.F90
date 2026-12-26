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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Copies between host and device of arrays a backend has mapped.
!>
!> @details
!> Explicit-shape dummies: the caller passes a mapped array or a contiguous part of it. The arrays themselves belong to
!> their owner (the backend's scratch, or the walker group of the device engine).
!--------------------------------------------------------------------
Module device_memory_mod
  Use, intrinsic :: iso_c_binding, only: c_intptr_t
  Use, intrinsic :: iso_fortran_env, only: int64
  Implicit none
  Private
  Public :: Dev_new_z, Dev_map_z, Dev_map_d, Dev_map_i, Dev_put_z, Dev_get_z, Dev_put_d, Dev_get_d, Dev_put_i, Dev_get_i
  Public :: Sync_to_host_r, Sync_to_host_i, Sync_to_device_i, Sync_to_device_addr
#if defined(ALF_OMP_OFFLOAD)
  Public :: Target_on_device
#endif

contains

#if defined(ALF_OMP_OFFLOAD)
  !> @brief Does a target region run on the device? Without a driver the OpenMP runtime runs it on the host, without a message.
  Logical Function Target_on_device()
    Use omp_lib, only: omp_is_initial_device
    Integer :: host
    host = 1
    !$omp target map(tofrom: host)
    host = merge(1, 0, omp_is_initial_device())
    !$omp end target
    Target_on_device = host == 0
  end Function Target_on_device
#endif

  !> @brief Device to host, n reals.
  Subroutine Sync_to_host_r(n, x)
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: x(n)
    If (n <= 0) Return
    !$omp target update from(x)
  end Subroutine Sync_to_host_r

  !> @brief Device to host, n integers.
  Subroutine Sync_to_host_i(n, x)
    Integer, intent(in) :: n
    Integer, intent(inout) :: x(n)
    If (n <= 0) Return
    !$omp target update from(x)
  end Subroutine Sync_to_host_i

  !> @brief Host to device, n integers.
  Subroutine Sync_to_device_i(n, x)
    Integer, intent(in) :: n
    Integer, intent(in) :: x(n)
    If (n <= 0) Return
    !$omp target update to(x)
  end Subroutine Sync_to_device_i

  !> @brief Host to device, a list of n device addresses.
  Subroutine Sync_to_device_addr(n, x)
    Integer, intent(in) :: n
    Integer(c_intptr_t), intent(in) :: x(n)
    If (n <= 0) Return
    !$omp target update to(x)
  end Subroutine Sync_to_device_addr

  !> @brief Map n numbers with their values (enter) or release them without a copy.
  Subroutine Dev_map_z(enter, n, x)
    Logical, intent(in) :: enter
    Integer(int64), intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(n)
    If (enter) then
       !$omp target enter data map(to: x)
    else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine Dev_map_z

  !> @brief n numbers which live on the device only: zero there; the host array is not touched, so it takes no main memory.
  Subroutine Dev_new_z(n, x)
    Integer(int64), intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(n)
    Integer(int64) :: i
    !$omp target enter data map(alloc: x)
    !$omp target teams distribute parallel do map(alloc: x)
    Do i = 1, n
       x(i) = (0.d0, 0.d0)
    Enddo
  End Subroutine Dev_new_z

  !> @brief Map n numbers with their values (enter) or release them without a copy.
  Subroutine Dev_map_d(enter, n, x)
    Logical, intent(in) :: enter
    Integer(int64), intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: x(n)
    If (enter) then
       !$omp target enter data map(to: x)
    else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine Dev_map_d

  !> @brief Map n numbers with their values (enter) or release them without a copy.
  Subroutine Dev_map_i(enter, n, x)
    Logical, intent(in) :: enter
    Integer(int64), intent(in) :: n
    Integer, intent(inout) :: x(n)
    If (enter) then
       !$omp target enter data map(to: x)
    else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine Dev_map_i

  !> @brief Host to device, n numbers; n >= 1.
  Subroutine Dev_put_z(n, x)
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(n)
    !$omp target update to(x)
  End Subroutine Dev_put_z

  !> @brief Device to host, n numbers; n >= 1.
  Subroutine Dev_get_z(n, x)
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(n)
    !$omp target update from(x)
  End Subroutine Dev_get_z

  !> @brief Host to device, n numbers; n >= 1.
  Subroutine Dev_put_d(n, x)
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: x(n)
    !$omp target update to(x)
  End Subroutine Dev_put_d

  !> @brief Device to host, n numbers; n >= 1.
  Subroutine Dev_get_d(n, x)
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: x(n)
    !$omp target update from(x)
  End Subroutine Dev_get_d

  !> @brief Host to device, n numbers; n >= 1.
  Subroutine Dev_put_i(n, x)
    Integer, intent(in) :: n
    Integer, intent(inout) :: x(n)
    !$omp target update to(x)
  End Subroutine Dev_put_i

  !> @brief Device to host, n numbers; n >= 1.
  Subroutine Dev_get_i(n, x)
    Integer, intent(in) :: n
    Integer, intent(inout) :: x(n)
    !$omp target update from(x)
  End Subroutine Dev_get_i

end Module device_memory_mod
