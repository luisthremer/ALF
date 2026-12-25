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
!> Slot langevin_forces: the fermion forces of the continuous fields and the storage reset of the Langevin, HMC and
!> global MALA steps (Langevin_HMC_mod).
!>
!> @details
!> Forces_pass: on input G on slice 0 and the storage full of left propagations; G is propagated slice by slice from 0
!> to Ltrot (stabilised at the slices Stab_nt), the forces of every continuous field are written to Forces(:, t), the
!> phase is checked at every stabilisation slice and, with Calc_Obser_eq, the equal-time observables of the slices
!> LOBS_ST..LOBS_EN are measured with weight Delta_t_running.
!> Forces_reset: after the fields changed, the storage from Ltrot down to 0 and G with its phase on slice 0 are rebuilt.
!> Forces_on_device_now: .true. if the chosen variant holds G and the storage on the device at this moment (the host
!> copies of udvl and udvst are then stale: the determinants of HMC and MALA rebuild them on the host).
!> The variants offer themselves with Forces_add from Setup_accel (host: Langevin_declare_settings in Langevin_HMC_mod);
!> Forces_declare declares the acceleration key langevin_forces, Forces_pick fills the slot. The slot takes one walker
!> as its parts (Langevin_HMC_mod sits below qmc_walker_mod, so it cannot take the walker); walker groups come with
!> ticket #31. Its arguments are Prog types (UDV_State), so the slot lives here and not in Libraries/accelerate/slots.
!> A slot call is one indirect call.
!--------------------------------------------------------------------
module slot_forces_mod
  Use UDV_State_mod, only: UDV_State
  Use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  Use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  Implicit none
  private
  public :: forces_pass_if, forces_reset_if, forces_on_device_if
  public :: Forces_pass, Forces_reset, Forces_on_device_now, Forces_add, Forces_declare, Forces_pick, Forces_on_device

  abstract interface
     !> Forces of one walker (see the module header).
     subroutine forces_pass_if(lanes, Forces, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, &
          &                    Calc_Obser_eq, Delta_t_running)
       Use field_state_mod, only: field_view_t
       Use device_memory_mod, only: Device_workspace
       Use cgr1_mod, only: CGR_workspace
       Use slot_measure_mod, only: Measure_workspace
       import :: UDV_State
       Type(Measure_workspace), intent(inout) :: measure
       Type(Device_workspace), intent(inout) :: device
       Type(CGR_workspace), intent(inout) :: solver
       Type(field_view_t), intent(in) :: lanes(:)
       Complex (Kind=Kind(0.d0)), intent(inout) :: Forces(:,:), Phase
       Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
       Complex (Kind=Kind(0.d0)), intent(inout), allocatable :: Test(:,:)
       Class (UDV_State), intent(inout), allocatable :: udvr(:), udvl(:)
       Integer, intent(in), allocatable :: Stab_nt(:)
       Class (UDV_State), intent(in), allocatable :: udvst(:,:)
       Integer, intent(in) :: LOBS_ST, LOBS_EN
       Logical, intent(in) :: Calc_Obser_eq
       Real (Kind=Kind(0.d0)), intent(in) :: Delta_t_running
     end subroutine forces_pass_if
     !> Storage and G of one walker on slice 0 for the current fields (see the module header).
     subroutine forces_reset_if(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
       Use Fields_mod, only: Fields
       Use device_memory_mod, only: Device_workspace
       Use cgr1_mod, only: CGR_workspace
       import :: UDV_State
       Type(Device_workspace), intent(inout) :: device
       Type(CGR_workspace), intent(inout) :: solver
       Type(Fields), intent(in) :: nsigma
       Complex (Kind=Kind(0.d0)), intent(inout) :: Phase
       Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
       Class (UDV_State), intent(inout), allocatable :: udvr(:), udvl(:)
       Integer, intent(in), allocatable :: Stab_nt(:)
       Class (UDV_State), intent(inout), allocatable :: udvst(:,:)
     end subroutine forces_reset_if
     !> .true. if G and the storage are on the device now.
     logical function forces_on_device_if(device)
       Use device_memory_mod, only: Device_workspace
       Type(Device_workspace), intent(in) :: device
     end function forces_on_device_if
  end interface

  !> The slot: the chosen variant (null until Forces_pick).
  procedure(forces_pass_if),      pointer, protected :: Forces_pass => null()
  procedure(forces_reset_if),     pointer, protected :: Forces_reset => null()
  procedure(forces_on_device_if), pointer, protected :: Forces_on_device_now => null()

  type :: proc_t
     procedure(forces_pass_if),      pointer, nopass :: pass => null()
     procedure(forces_reset_if),     pointer, nopass :: reset => null()
     procedure(forces_on_device_if), pointer, nopass :: now => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  !> @brief Offers variant \p name: its \p pass, \p reset and \p now, status ACCEL_STABLE or ACCEL_EXPERIMENTAL,
  !> \p on_device = .true. if it works on device-resident walker data.
  subroutine Forces_add(name, pass, reset, now, status, on_device, kind)
    character(len=*), intent(in) :: name
    procedure(forces_pass_if) :: pass
    procedure(forces_reset_if) :: reset
    procedure(forces_on_device_if) :: now
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('langevin_forces', name, status, on_device, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    procs(i)%pass => pass
    procs(i)%reset => reset
    procs(i)%now => now
  end subroutine Forces_add

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check).
  subroutine Forces_declare()
    call Accel_declare_slot('langevin_forces', trim(variants%default_name('langevin_forces')))
    call variants%declare('langevin_forces')
  end subroutine Forces_declare

  !> @brief Fills the slot: with variant \p name if given (tests), else with the acceleration file's choice (after
  !> Accel_check).
  subroutine Forces_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('langevin_forces', name)
    else
       i = variants%find('langevin_forces', trim(Accel_get_str('langevin_forces')))
    endif
    Forces_pass => procs(i)%pass
    Forces_reset => procs(i)%reset
    Forces_on_device_now => procs(i)%now
  end subroutine Forces_pick

  !> @brief .true. if the chosen variant works on device-resident walker data.
  logical function Forces_on_device()
    Forces_on_device = .false.
    if (variants%chosen > 0) Forces_on_device = variants%on_device(variants%chosen)
  end function Forces_on_device

end module slot_forces_mod
