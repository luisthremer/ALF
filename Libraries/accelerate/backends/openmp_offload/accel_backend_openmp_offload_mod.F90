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
!> table holds no numerical kernel: every device kernel is the generic OpenMP body. Its entry vxb_init says that the vertex
!> blocks of the vendor kernels are missing. There is no query of the free memory: a resident group tries its allocation
!> once (Dev_resident_map). The limits are those of the features that have not run
!> with this backend; a limit goes when its feature has been run on a card.
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_set_device, la_device_t
  use linalg_offload_mod, only: Offload_table
  use accel_config_mod, only: Accel_set_backend_label, Accel_declare_limit
  use accel_kernels_mod, only: accel_kernels_t, Kernels_install, Kernels_get
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use iso_c_binding, only: c_int
  use iso_fortran_env, only: error_unit, output_unit
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'openmp_offload'
contains

  !> @brief Installs the la_* variants and declares the limits.
  subroutine Backend_install()
    type(accel_kernels_t) :: k
    type(la_device_t) :: t
    t = Offload_table()
    t%concurrent = .true.                   ! a work space per host thread
    call la_set_device(t)
    call Accel_set_backend_label('OpenMP offload, no vendor library', 'OMP')
    call Accel_declare_limit('device_required', 'no OpenMP offload device found (issue #495)')
    k = Kernels_get()
    k%vxb_init => no_vertex_kernel
    call Kernels_install(k)
  end subroutine Backend_install

  !> No vertex-block kernel: a nonzero value keeps the per-vertex device update
  integer(c_int) function no_vertex_kernel()
    write(output_unit,'(A)') ' GPU vertex blocks: not supported in GPU=offload builds, no OpenMP form of the block kernel '// &
         & '(issue #495); the per-vertex device update runs instead'
    no_vertex_kernel = 1
  end function no_vertex_kernel

  !> @brief Stops a run whose target regions would run on the host, before the first one of the simulation.
  !> @details The OpenMP runtime does that without a message when the driver of the card is missing. A probe region says where
  !> it runs.
  subroutine Backend_start()
    if (.not. runs_on_host()) return
    write(error_unit,'(A)') ' Error: this GPU=offload build found no offload device: its target regions run on the host '// &
         & '(issue #495). Check the driver of the card and OMP_TARGET_OFFLOAD.'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine Backend_start

  !> @brief Whether a target region runs on the host.
  logical function runs_on_host()
    use omp_lib, only: omp_is_initial_device
    integer :: host
    host = 1
    !$omp target map(tofrom: host)
    host = merge(1, 0, omp_is_initial_device())
    !$omp end target
    runs_on_host = host == 1
  end function runs_on_host

end module accel_backend_mod
