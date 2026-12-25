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
!> Slot propagate_slice: propagates the Green functions of a walker group through the hopping of one time slice.
!>
!> @details
!> For every walker w of the group and every computed flavour nf (Calc_Fl_map):
!>   dir = +1:  G(:,:,nf,w) <- B_T(t) G B_T(t)^-1   (WRAPGRUP, the Langevin force pass)
!>   dir = -1:  G(:,:,nf,w) <- B_T(t)^-1 G B_T(t)   (WRAPGRDO)
!> with B_T(t) = exp(-Dtau H_T(t)) the hopping of slice t. A single walker is a group of size one (nw = 1); G is
!> passed where it lives (the walker's GR on the host, the device copy on the device) and is not copied. A variant
!> that serves nw > 1 walkers in one call says so in Propagate_slice_add (takes_group); the step asks
!> Propagate_slice_takes_group and keeps its loop over the walkers for every other variant.
!> Variants offer themselves with Propagate_slice_add (Setup_accel, before Accel_declare_slots); the dispatcher
!> (Accel_dispatch) points Propagate_slice at the variant named propagate_slice in the acceleration file.
!> A slot call is one indirect call. How to add a slot: docs/ai/DESIGN.md (Adding a variant or a slot).
!--------------------------------------------------------------------
module slot_propagate_mod
  use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  use accel_coverage_mod, only: WATCH_VARIANT
  implicit none
  private
  public :: propagate_slice_if, Propagate_slice, Propagate_slice_add, Propagate_slice_declare, Propagate_slice_pick, &
       &    Propagate_slice_on_device, Propagate_slice_takes_group

  abstract interface
     !> G of nw walkers (n x n, nfl flavours each) through the hopping of slice t, direction dir = +1 or -1.
     subroutine propagate_slice_if(G, n, nfl, nw, t, dir)
       integer, intent(in) :: n, nfl, nw, t, dir
       complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
     end subroutine propagate_slice_if
  end interface

  !> The slot: the chosen variant (null until Propagate_slice_pick).
  procedure(propagate_slice_if), pointer, protected :: Propagate_slice => null()

  type :: proc_t
     procedure(propagate_slice_if), pointer, nopass :: p => null()
  end type proc_t

  type(accel_variants_t), save :: variants
  type(proc_t), allocatable, save :: procs(:)

contains

  !> @brief Offers variant \p name: \p proc, status ACCEL_STABLE or ACCEL_EXPERIMENTAL, \p on_device = .true. if it works
  !> on device-resident G, \p takes_group = .true. if it serves a walker group (nw > 1) in one call (default .false.).
  subroutine Propagate_slice_add(name, proc, status, on_device, takes_group, kind)
    character(len=*), intent(in) :: name
    procedure(propagate_slice_if) :: proc
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    logical, intent(in), optional :: takes_group
    integer, intent(in), optional :: kind   ! VK_VENDOR: needs a vendor library (accel_config_mod)
    integer :: i
    i = variants%add('propagate_slice', name, status, on_device, takes_group, grows=.true., kind=kind)
    if (.not.allocated(procs)) allocate(procs(ACCEL_MAX_VARIANTS))
    if (i > size(procs)) procs = [procs, procs]
    if (index(name, WATCH_VARIANT) == 1) procs(i) = procs(variants%chosen)   ! a watched variant keeps every operation of the one it wraps
    procs(i)%p => proc
  end subroutine Propagate_slice_add

  !> @brief Declares the slot and its offered variants to the acceleration settings (before Accel_check).
  subroutine Propagate_slice_declare()
    call Accel_declare_slot('propagate_slice', trim(variants%default_name('propagate_slice')))
    call variants%declare('propagate_slice')
  end subroutine Propagate_slice_declare

  !> @brief Fills the slot: with variant \p name if given (tests, tools), else with the acceleration file's choice
  !> (after Accel_check).
  subroutine Propagate_slice_pick(name)
    character(len=*), intent(in), optional :: name
    integer :: i
    if (present(name)) then
       i = variants%find('propagate_slice', name)
    else
       i = variants%find('propagate_slice', trim(Accel_get_str('propagate_slice')))
    endif
    Propagate_slice => procs(i)%p
  end subroutine Propagate_slice_pick

  !> @brief .true. if the chosen variant works on device-resident G.
  logical function Propagate_slice_on_device()
    Propagate_slice_on_device = .false.
    if (variants%chosen > 0) Propagate_slice_on_device = variants%on_device(variants%chosen)
  end function Propagate_slice_on_device

  !> @brief .true. if the chosen variant serves a walker group (nw > 1) in one call.
  logical function Propagate_slice_takes_group()
    Propagate_slice_takes_group = variants%takes_group_chosen()
  end function Propagate_slice_takes_group

end module slot_propagate_mod
