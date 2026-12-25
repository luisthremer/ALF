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
!> table stays empty: every device kernel is the generic OpenMP body. The limits are those of the features that have not run
!> with this backend; a limit goes when its feature has been run on a card.
!--------------------------------------------------------------------
module accel_backend_mod
  use linalg_mod, only: la_set_device
  use linalg_offload_mod, only: Offload_table
  use accel_config_mod, only: Accel_set_backend_label, Accel_declare_limit
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'openmp_offload'
contains

  !> @brief Installs the la_* variants and declares the limits.
  subroutine Backend_install()
    call la_set_device(Offload_table())
    call Accel_set_backend_label('OpenMP offload, no vendor library', 'OMP')
    call Accel_declare_limit('device_required', 'no OpenMP offload device found')
    call Accel_declare_limit('philox', 'Philox is not tested with this GPU backend: only GPU=host, nvidia and intel')
    call Accel_declare_limit('walkers', 'Error: N_walkers > 1 is not supported (yet) in GPU=offload builds (not tested).')
  end subroutine Backend_install

  !> @brief The backend's own kernels (kernel table, accel_kernels_mod), after the settings are read: none.
  subroutine Backend_start()
  end subroutine Backend_start

end module accel_backend_mod
