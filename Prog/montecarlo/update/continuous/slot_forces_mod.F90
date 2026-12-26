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
!> @brief
!> Slot langevin_forces: the operations on the whole imaginary time axis of a walker group, and the forces of one slice.
!> @details
!> The start of a run, Langevin, HMC and global MALA steps, global moves and the restart use the same five procedures:
!>   Stack_rebuild  the left stack from the fields, the right side at its start, G and the flavour phases at slice 0
!>   Stack_start    the right side to its start, before a pass from slice 0 up
!>   Stack_refresh  G at the stabilisation slice nst from the right side, moved there, and the stored left side (not changed)
!>   Stack_det      phase and log modulus of the fermion determinant of every computed flavour
!>   Force_slice    G to slice t through hopping and all vertices, with sum_ij O_ij (delta_ij - G_ji) after every vertex
!> The flavour phases are those of the determinant without the alpha term of the vertices (weight_phase_mod adds it).
!> Every operation takes nw >= 1 neighbouring walkers of a group. stack_t points to the state of one walker on the host. A device
!> variant finds its own state by the logical ID of the lane.
module slot_forces_mod
  Use UDV_State_mod, only: UDV_State
  Use cgr1_mod, only: CGR_workspace
  Use weight_phase_mod, only: g_check_t
  Use field_state_mod, only: field_view_t
  Use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  Use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  Implicit none
  private
  public :: stack_t, stack_rebuild_if, stack_start_if, stack_refresh_if, stack_det_if, force_slice_if
  public :: Stack_rebuild, Stack_start, Stack_refresh, Stack_det, Force_slice
  public :: Forces_add, Forces_declare, Forces_pick, Forces_on_device

  type :: stack_t
     Class (UDV_State), pointer :: udvr(:) => null(), udvl(:) => null(), udvst(:,:) => null()
     Integer, pointer :: stab_nt(:) => null()        !< lower bound 0
     Type (CGR_workspace), pointer :: solver => null()
  end type stack_t

  abstract interface
     subroutine stack_rebuild_if(lanes, stacks, G, n, nfl, nw, keep_left, phase_array)
       import :: field_view_t, stack_t
       Type (field_view_t), intent(in) :: lanes(:)
       Type (stack_t), intent(inout) :: stacks(:)
       Integer, intent(in) :: n, nfl, nw
       Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
       Logical, intent(in) :: keep_left               !< the left stack is that of the fields already (a Stack_det with rebuild)
       Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(nfl,nw)
     end subroutine stack_rebuild_if
     subroutine stack_start_if(lanes, stacks)
       import :: field_view_t, stack_t
       Type (field_view_t), intent(in) :: lanes(:)
       Type (stack_t), intent(inout) :: stacks(:)
     end subroutine stack_start_if
     subroutine stack_refresh_if(lanes, stacks, nst, G, n, nfl, nw, phase_array, chk)
       import :: field_view_t, stack_t, g_check_t
       Type (field_view_t), intent(in) :: lanes(:)
       Type (stack_t), intent(inout) :: stacks(:)
       Integer, intent(in) :: nst, n, nfl, nw
       Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
       Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(nfl,nw)
       Type (g_check_t), intent(inout) :: chk(nfl,nw)
     end subroutine stack_refresh_if
     subroutine stack_det_if(lanes, stacks, rebuild, phase_det, det_vec)
       import :: field_view_t, stack_t
       Type (field_view_t), intent(in) :: lanes(:)
       Type (stack_t), intent(inout) :: stacks(:)
       Logical, intent(in) :: rebuild                 !< the left stack is stale: from the fields first
       Complex (Kind=Kind(0.d0)), intent(inout) :: phase_det(:,:)     !< (computed flavour, walker)
       Real (Kind=Kind(0.d0)), intent(inout) :: det_vec(:,:,:)        !< the logarithm is the sum over the first index
     end subroutine stack_det_if
     subroutine force_slice_if(lanes, G, n, nfl, nw, nt, nop, Z)
       import :: field_view_t
       Type (field_view_t), intent(in) :: lanes(:)
       Integer, intent(in) :: n, nfl, nw, nt, nop
       Complex (Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
       Complex (Kind=Kind(0.d0)), intent(out) :: Z(nfl,nop,nw)
     end subroutine force_slice_if
  end interface

  procedure(stack_rebuild_if), pointer, protected :: Stack_rebuild => null()
  procedure(stack_start_if),   pointer, protected :: Stack_start   => null()
  procedure(stack_refresh_if), pointer, protected :: Stack_refresh => null()
  procedure(stack_det_if),     pointer, protected :: Stack_det     => null()
  procedure(force_slice_if),   pointer, protected :: Force_slice   => null()
  type :: proc_t
     procedure(stack_rebuild_if), pointer, nopass :: rebuild => null()
     procedure(stack_start_if),   pointer, nopass :: start   => null()
     procedure(stack_refresh_if), pointer, nopass :: refresh => null()
     procedure(stack_det_if),     pointer, nopass :: det     => null()
     procedure(force_slice_if),   pointer, nopass :: slice   => null()
  end type proc_t
  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  subroutine Forces_add(name, rebuild, start, refresh, det, slice, status, on_device, kind)
    character(len=*), intent(in) :: name
    procedure(stack_rebuild_if) :: rebuild
    procedure(stack_start_if) :: start
    procedure(stack_refresh_if) :: refresh
    procedure(stack_det_if) :: det
    procedure(force_slice_if) :: slice
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('langevin_forces', name, status, on_device, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    procs(i)%rebuild => rebuild
    procs(i)%start => start
    procs(i)%refresh => refresh
    procs(i)%det => det
    procs(i)%slice => slice
  end subroutine Forces_add

  subroutine Forces_declare()
    call Accel_declare_slot('langevin_forces', trim(variants%default_name('langevin_forces')))
    call variants%declare('langevin_forces')
  end subroutine Forces_declare

  subroutine Forces_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('langevin_forces', name)
    else
       i = variants%find('langevin_forces', trim(Accel_get_str('langevin_forces')))
    endif
    Stack_rebuild => procs(i)%rebuild
    Stack_start   => procs(i)%start
    Stack_refresh => procs(i)%refresh
    Stack_det     => procs(i)%det
    Force_slice   => procs(i)%slice
  end subroutine Forces_pick

  logical function Forces_on_device()
    Forces_on_device = .false.
    if (variants%chosen > 0) Forces_on_device = variants%on_device(variants%chosen)
  end function Forces_on_device

end module slot_forces_mod
