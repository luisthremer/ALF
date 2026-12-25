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
!> OpenMP offload backend (GPU=offload): installs the vendor-free variants of the la_* building blocks (linalg_offload_mod).
!>
!> @details
!> One of the files that provide accel_backend_mod; a build compiles exactly one (Libraries/Modules/Makefile). The kernel
!> table holds no numerical kernel: every device kernel is the generic OpenMP body. Its two entries say what is missing:
!> free_bytes stops a resident group, vxb_init says that vertex blocks run as
!> per-vertex updates. The limits are those of the features that have not run
!> with this backend; a limit goes when its feature has been run on a card.
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_set_device
  use linalg_offload_mod, only: Offload_table
  use accel_config_mod, only: Accel_set_backend_label, Accel_declare_limit, Accel_get_log
  use device_memory_mod, only: Dev_initial_target
  use accel_kernels_mod, only: accel_kernels_t, Kernels_install, Kernels_get
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use iso_c_binding, only: c_int
  use iso_fortran_env, only: int64, error_unit, output_unit
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'openmp_offload'
contains

  !> @brief Installs the la_* variants and declares the limits.
  subroutine Backend_install()
    type(accel_kernels_t) :: k
    call la_set_device(Offload_table())
    call Accel_set_backend_label('OpenMP offload, no vendor library', 'OMP')
    call Accel_declare_limit('device_required', 'no OpenMP offload device found (issue #495)')
    call Accel_declare_limit('philox', 'Philox is not tested with this GPU backend: only GPU=host, nvidia, intel (issue #495)')
    call Accel_declare_limit('walkers', 'Error: N_walkers > 1 is not supported (yet) in GPU=offload builds (issue #495).')
    k = Kernels_get()
    k%free_bytes => no_capacity_query
    k%vxb_init => no_vertex_kernel
    call Kernels_install(k)
  end subroutine Backend_install

  !> Stops the set-up of a walker group that stays on the device: its size cannot be checked against the free memory
  integer(int64) function no_capacity_query()
    no_capacity_query = -1
    write(error_unit,'(A)') 'Resident group: groups of walkers kept on the device are not supported in GPU=offload builds: '// &
         & 'the backend has no capacity query (issue #495)'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end function no_capacity_query

  !> No vertex-block kernel: a nonzero value keeps the per-vertex device update
  integer(c_int) function no_vertex_kernel()
    write(output_unit,'(A)') ' GPU vertex blocks: not supported in GPU=offload builds, no OpenMP form of the block kernel '// &
         & '(issue #495); the per-vertex device update runs instead'
    no_vertex_kernel = 1
  end function no_vertex_kernel

  !> @brief Stops a run whose target regions would run on the host, before the first one of the simulation.
  !> @details The OpenMP runtime does that without a message when the driver of the card is missing. A probe region says where
  !> it runs. A run with gpu_disable = .true. uses the host variants and needs no device.
  subroutine Backend_start()
    if (Accel_get_log('gpu_disable')) return
    if (.not. Dev_initial_target()) return
    write(error_unit,'(A)') ' Error: this GPU=offload build found no offload device: its target regions run on the host '// &
         & '(issue #495). Check the driver of the card and OMP_TARGET_OFFLOAD, or set gpu_disable = .true. in the '// &
         & 'acceleration file for a run on the host.'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine Backend_start

end module accel_backend_mod
