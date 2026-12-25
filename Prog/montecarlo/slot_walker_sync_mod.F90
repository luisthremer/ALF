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
!> Slot walker_sync: the synchronisation points of a step that runs on the host only (the tempering exchange, the
!> global moves).
!>
!> @details
!> Walker_to_host(walker): before such a step, G, the UDV storage and the fields of the walker are made current on the
!> host. Walker_to_device(walker): after it, the (possibly new) configuration is handed back to where the other steps
!> keep it. The variant host does nothing (the host copies are the only ones); a device variant copies (every copy
!> counted by the synchronisation points of device_memory_mod).
!> Walker_host_sweep(walker, on): sweeps whose steps act on the host G (sequential and global-tau MALA) switch the walker
!> to the host (on) and back (off). Walker_sync_g(walker, point, on_dev): the named synchronisation points of the sweep
!> before a wrap (SYNC_G_WRAP, supplying G_d to device slots) or reader of G.
!> At SYNC_G_MEASURE on_dev = .true. says that G is current on the device and the
!> measurement takes the device copy (G_d) instead. The host variant does nothing and returns on_dev = .false.
!> Variants offer themselves with Walker_sync_add from
!> Setup_accel (host: Walker_sync_declare_settings, here); Walker_sync_declare declares the acceleration key
!> walker_sync, Walker_sync_pick fills the slot. The slot takes one walker; walker groups come with ticket #31.
!> A slot call is one indirect call.
!--------------------------------------------------------------------
module slot_walker_sync_mod
  Use qmc_walker_mod, only: qmc_walker_t
  Use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  Use accel_config_mod, only: Accel_declare_slot, Accel_get_str, ACCEL_STABLE
  use accel_coverage_mod, only: WATCH_VARIANT
  Implicit none
  private
  public :: walker_sync_if
  public :: walker_host_sweep_if, walker_sync_g_if
  public :: Walker_to_host, Walker_to_device, Walker_host_sweep, Walker_sync_g, Walker_sync_group, Walker_sync_add, Walker_sync_declare, &
       &    Walker_sync_pick, Walker_sync_on_device, Walker_sync_declare_settings
  public :: SYNC_G_MEASURE, SYNC_G_TAU_P_STAB, SYNC_G_TAU_P_END, SYNC_G_TAU_M, SYNC_G_WRAP

  !> Synchronisation points of the sweep (Walker_sync_g): equal-time measurement; projector Tau_p after a stabilisation
  !> (reads udvr and G); projector Tau_p at the end of the downward sweep (reads G); Tau_m (reads G and udvst).
  Integer, parameter :: SYNC_G_MEASURE = 1, SYNC_G_TAU_P_STAB = 2, SYNC_G_TAU_P_END = 3, SYNC_G_TAU_M = 4, SYNC_G_WRAP = 5

  abstract interface
     !> One synchronisation point of the walker (see the module header).
     subroutine walker_sync_if(walker)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: walker
     end subroutine walker_sync_if
     !> Switch the walker to host sweeps (on) or back (see the module header).
     subroutine walker_host_sweep_if(walker, on)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: walker
       Logical, intent(in) :: on
     end subroutine walker_host_sweep_if
     !> A synchronisation point of the sweep (see the module header).
     subroutine walker_sync_g_if(walker, point, on_dev)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: walker
       Integer, intent(in) :: point
       Logical, intent(out) :: on_dev
     end subroutine walker_sync_g_if
     subroutine walker_sync_group_if(group, point, first)
       import :: qmc_walker_t
       Type(qmc_walker_t), intent(in) :: group(:)
       Integer, intent(in) :: point
       Integer, intent(out) :: first
     end subroutine walker_sync_group_if
  end interface

  !> The slot: the chosen variant (null until Walker_sync_pick).
  procedure(walker_sync_if), pointer, protected :: Walker_to_host => null()
  procedure(walker_sync_if), pointer, protected :: Walker_to_device => null()
  procedure(walker_host_sweep_if), pointer, protected :: Walker_host_sweep => null()
  procedure(walker_sync_g_if), pointer, protected :: Walker_sync_g => null()

  procedure(walker_sync_group_if), pointer, protected :: Walker_sync_group => null()

  type :: proc_t
     procedure(walker_sync_if), pointer, nopass :: to_host => null()
     procedure(walker_sync_if), pointer, nopass :: to_device => null()
     procedure(walker_host_sweep_if), pointer, nopass :: host_sweep => null()
     procedure(walker_sync_g_if), pointer, nopass :: sync_g => null()
     procedure(walker_sync_group_if), pointer, nopass :: sync_group => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  !> @brief Offers the host variant (no copies).
  subroutine Walker_sync_declare_settings()
    call Walker_sync_add('host', sync_none, sync_none, host_sweep_none, sync_g_none, ACCEL_STABLE, .false.)
  end subroutine Walker_sync_declare_settings

  !> The host variant: nothing to copy.
  subroutine sync_none(walker)
    Type (qmc_walker_t), intent(inout) :: walker
  end subroutine sync_none

  !> The host variant: the walker is on the host already.
  subroutine host_sweep_none(walker, on)
    Type (qmc_walker_t), intent(inout) :: walker
    Logical, intent(in) :: on
  end subroutine host_sweep_none

  !> The host variant: G is on the host, the measurement takes walker%GR.
  subroutine sync_g_none(walker, point, on_dev)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: point
    Logical, intent(out) :: on_dev
    on_dev = .false.
  end subroutine sync_g_none

  !> @brief Offers variant \p name with its \p to_host, \p to_device, \p host_sweep and \p sync_g, status ACCEL_STABLE or
  !> ACCEL_EXPERIMENTAL, \p on_device = .true. if it works on device-resident walker data.
  subroutine Walker_sync_add(name, to_host, to_device, host_sweep, sync_g, status, on_device, sync_group, kind)
    character(len=*), intent(in) :: name
    procedure(walker_sync_if) :: to_host, to_device
    procedure(walker_host_sweep_if) :: host_sweep
    procedure(walker_sync_g_if) :: sync_g
    procedure(walker_sync_group_if), optional :: sync_group
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('walker_sync', name, status, on_device, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    if (index(name, WATCH_VARIANT) == 1) procs(i) = procs(variants%chosen)   ! a watched variant keeps every operation of the one it wraps
    procs(i)%to_host => to_host
    procs(i)%to_device => to_device
    procs(i)%host_sweep => host_sweep
    procs(i)%sync_g => sync_g
    if (present(sync_group)) procs(i)%sync_group => sync_group
  end subroutine Walker_sync_add

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check).
  subroutine Walker_sync_declare()
    call Accel_declare_slot('walker_sync', trim(variants%default_name('walker_sync')))
    call variants%declare('walker_sync')
  end subroutine Walker_sync_declare

  !> @brief Fills the slot: with variant \p name if given (tests), else with the acceleration file's choice (after
  !> Accel_check).
  subroutine Walker_sync_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('walker_sync', name)
    else
       i = variants%find('walker_sync', trim(Accel_get_str('walker_sync')))
    endif
    Walker_to_host => procs(i)%to_host
    Walker_to_device => procs(i)%to_device
    Walker_host_sweep => procs(i)%host_sweep
    Walker_sync_g => procs(i)%sync_g
    Walker_sync_group => procs(i)%sync_group
  end subroutine Walker_sync_pick

  !> @brief .true. if the chosen variant works on device-resident walker data.
  logical function Walker_sync_on_device()
    Walker_sync_on_device = .false.
    if (variants%chosen > 0) Walker_sync_on_device = variants%on_device(variants%chosen)
  end function Walker_sync_on_device

end module slot_walker_sync_mod
