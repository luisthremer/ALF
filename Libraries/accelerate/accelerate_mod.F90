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
!> The accelerate interface: what the simulation uses of the accelerate layer (ADR 0001, 0002).
!>
!> @details
!> Accel_init is the dispatcher of the build's backend. One build compiles one technology set (configure.sh GPU=...;
!> Libraries/Modules/Makefile compiles the one file of backends/<technology>/ that provides accel_backend_mod), and
!> Accel_init installs that backend's variants of the la_* building blocks in the device table of linalg_mod. The host
!> backend installs nothing, so every la_* call stays the host call.
!> The slots of the algorithm steps (slots/slot_<step>_mod.F90) are re-exported here: the algorithm calls the slot (one
!> indirect call), each variant offers itself with <Slot>_add during Setup_accel, Accel_declare_slots declares every slot
!> with its variants to the acceleration settings, and Accel_dispatch fills every slot with the variant the acceleration
!> file names (accel_config_mod). Slots today: propagate_slice (slot_propagate_mod), measure
!> (slot_measure_mod), local_update (acceleration key Sequential_scheme, slot_local_update_mod).
!--------------------------------------------------------------------
module accelerate_mod
  use accel_backend_mod, only: Backend_install, BACKEND_NAME
#if defined(ALF_OMP_OFFLOAD)
  use iso_c_binding, only: c_ptr
  use linalg_mod, only: la_set_mapped_probe
  use omp_lib, only: omp_target_is_present, omp_get_default_device, omp_get_num_devices, omp_is_initial_device
  use iso_fortran_env, only: error_unit
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
#endif
  use slot_propagate_mod, only: Propagate_slice, Propagate_slice_add, Propagate_slice_declare, Propagate_slice_pick, &
       &                        Propagate_slice_on_device
  use slot_measure_mod, only: Measure_eq, Measure_tau, Measure_add, Measure_declare, Measure_pick, Measure_on_device
  use slot_local_update_mod, only: Local_wrap, Local_ratio, Local_accept, Local_flush, Local_update_add, &
       &                           Local_update_declare, Local_update_pick, Local_update_on_device, &
       &                           LOCAL_FLUSH_NOW, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END, &
       &                           Local_force, Local_store, Local_recall, Local_block, Local_block_ready, Local_gstore_host, LOCAL_SLICE_ENTER, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT
  implicit none
  private
  public :: Accel_init, Accel_start, Accel_backend, Accel_declare_slots, Accel_dispatch
  public :: Propagate_slice, Propagate_slice_add, Propagate_slice_pick, Propagate_slice_on_device
  public :: Measure_eq, Measure_tau, Measure_add, Measure_pick, Measure_on_device
  public :: Local_wrap, Local_ratio, Local_accept, Local_flush, Local_update_add, Local_update_declare, &
       &    Local_update_pick, Local_update_on_device, LOCAL_FLUSH_NOW, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END, &
       &    Local_force, Local_store, Local_recall, Local_block, Local_block_ready, Local_gstore_host, LOCAL_SLICE_ENTER, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT

  logical :: installed = .false., started = .false.
contains

  !> @brief Installs the variants of the build's backend and declares its settings, once (later calls do nothing).
  !> Before Accel_check. Called by Setup_accel and
  !> Setup_gpu before any device data exists, and by tests that call la_* on device data directly.
  subroutine Accel_init()
    if (installed) return
    call Backend_install()
#if defined(ALF_OMP_OFFLOAD)
    call la_set_mapped_probe(Accel_mapped)      ! a la_* routine without a device variant stops on mapped data
#endif
    installed = .true.
  end subroutine Accel_init

#if defined(ALF_OMP_OFFLOAD)
  !> @brief .true. if p is mapped on the offload device; .false. when the default device is the host (every address is
  !> "present" there).
  logical function Accel_mapped(p)
    type(c_ptr), intent(in) :: p
    integer :: device
    device = omp_get_default_device()
    Accel_mapped = .false.
    if (device < 0 .or. device >= omp_get_num_devices()) return
    Accel_mapped = omp_target_is_present(p, device) /= 0
  end function Accel_mapped
#endif

  !> @brief Once, before the first target region of the run: stops an offload build whose target regions would run on the host.
  !> @details The OpenMP runtime does that without a message when the driver of the card is missing. A probe region says where
  !> it runs. A build without offload flags has nothing to check.
  subroutine Accel_start()
#if defined(ALF_OMP_OFFLOAD)
    integer :: host
#endif
    if (started) return
    started = .true.
#if defined(ALF_OMP_OFFLOAD)
    host = 1
    !$omp target map(tofrom: host)
    host = merge(1, 0, omp_is_initial_device())
    !$omp end target
    if (host == 0) return
    write(error_unit,'(A)') ' Error: this GPU build found no offload device: its target regions run on the host '// &
         & '(issue #495). Check the driver of the card and OMP_TARGET_OFFLOAD.'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
#endif
  end subroutine Accel_start

  !> @brief Technology of the build's backend: host, cuda, sycl_onemkl or hip.
  function Accel_backend() result(name)
    character(len=len(BACKEND_NAME)) :: name
    name = BACKEND_NAME
  end function Accel_backend

  !> @brief Declares every slot with the variants offered to it (after the variants' <Slot>_add, before Accel_check).
  subroutine Accel_declare_slots()
    call Propagate_slice_declare()
    call Measure_declare()
    call Local_update_declare()
  end subroutine Accel_declare_slots

  !> @brief The dispatcher of the slots: fills every slot with the variant the acceleration file names (after Accel_check).
  subroutine Accel_dispatch()
    call Accel_start()
    call Propagate_slice_pick()
    call Measure_pick()
    call Local_update_pick()
  end subroutine Accel_dispatch

end module accelerate_mod
