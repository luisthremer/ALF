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
!> The variant list of a slot (ADR 0001): names, status, where each variant works, and the dispatcher's choice.
!>
!> @details
!> Every slot module (slot_<step>_mod) keeps one accel_variants_t next to its procedure pointers. A variant offers
!> itself with add (name, ACCEL_STABLE or ACCEL_EXPERIMENTAL, on_device); declare tells accel_config_mod about every
!> offered variant; find returns the index of a variant by name and records it as the chosen one. The slot's default
!> (default_name) is the first variant offered that works on the device, else the first one: a GPU build runs its
!> device variant untuned, a host build the host variant.
!> Walker groups (luisthremer/ALF#327): a variant that serves a whole walker group in one call (nw > 1) says so when it
!> offers itself (takes_group = .true.); the algorithm step makes one call per group only if the chosen variant of
!> every slot it uses takes a group (takes_group_chosen), and keeps its loop over the walkers otherwise.
!--------------------------------------------------------------------
module accel_slot_mod
  use accel_config_mod, only: Accel_declare_variant
  use accel_coverage_mod, only: Coverage_picked
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use iso_fortran_env, only: error_unit
  implicit none
  private

  !> First size of a slot's tables. A slot that does not pass grows to add has a fixed procedure table of this size.
  integer, parameter, public :: ACCEL_MAX_VARIANTS = 8
  integer, parameter :: VNAME = 32

  !> The variants offered to one slot and the chosen one.
  type, public :: accel_variants_t
     integer :: n = 0, chosen = 0
     character(len=VNAME), allocatable :: name(:)
     integer, allocatable :: status(:)
     logical, allocatable :: on_device(:)
     logical, allocatable :: takes_group(:)
     integer, allocatable :: kind(:)        ! VK_* of accel_config_mod as offered, 0: derived from on_device
   contains
     procedure :: takes_group_chosen => variants_takes_group
     procedure :: add => variants_add
     procedure :: declare => variants_declare
     procedure :: default_name => variants_default
     procedure :: find => variants_find
  end type accel_variants_t

contains

  !> @brief Offers variant \p name of \p slot (status, works on the device or not) and returns its index. A name offered
  !> twice stops the run. \p takes_group = .true.: the variant serves a walker group (nw > 1) in one call (default
  !> .false.: one walker per call). \p grows = .true.: the caller's procedure table grows with the returned index; else it
  !> holds ACCEL_MAX_VARIANTS and one more stops the run. \p kind: VK_VENDOR for a variant that needs a vendor library;
  !> absent: derived from on_device (accel_config_mod).
  integer function variants_add(this, slot, name, status, on_device, takes_group, grows, kind) result(i)
    class(accel_variants_t), intent(inout) :: this
    character(len=*), intent(in) :: slot, name
    integer, intent(in) :: status
    logical, intent(in) :: on_device
    logical, intent(in), optional :: takes_group, grows
    integer, intent(in), optional :: kind
    logical :: may_grow
    do i = 1, this%n
       if (this%name(i) == name) then
          write(error_unit,'(A)') ' Error: variant '//trim(name)//' of slot '//slot//' is registered twice'
          call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
       endif
    enddo
    may_grow = .false.
    if (present(grows)) may_grow = grows
    if (this%n == ACCEL_MAX_VARIANTS .and. .not. may_grow) then
       write(error_unit,'(A,I0,A)') ' Error: too many variants of slot '//slot//': its procedure table holds ', &
            & ACCEL_MAX_VARIANTS, ' (issue #507)'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    if (.not. allocated(this%name)) then
       call variants_resize(this, ACCEL_MAX_VARIANTS)
    else if (this%n == size(this%name)) then
       call variants_resize(this, 2*this%n)
    endif
    this%n = this%n + 1
    i = this%n
    this%name(i) = name
    this%status(i) = status
    this%on_device(i) = on_device
    this%takes_group(i) = .false.
    if (present(takes_group)) this%takes_group(i) = takes_group
    this%kind(i) = 0
    if (present(kind)) this%kind(i) = kind
  end function variants_add

  !> @brief Gives the tables of \p this room for \p m variants, keeping the offered ones.
  subroutine variants_resize(this, m)
    class(accel_variants_t), intent(inout) :: this
    integer, intent(in) :: m
    character(len=VNAME), allocatable :: name(:)
    integer, allocatable :: status(:), kind(:)
    logical, allocatable :: on_device(:), takes_group(:)
    allocate(name(m), status(m), on_device(m), takes_group(m), kind(m))
    if (this%n > 0) then
       name(1:this%n) = this%name(1:this%n)
       status(1:this%n) = this%status(1:this%n)
       on_device(1:this%n) = this%on_device(1:this%n)
       takes_group(1:this%n) = this%takes_group(1:this%n)
       kind(1:this%n) = this%kind(1:this%n)
    endif
    call move_alloc(name, this%name)
    call move_alloc(status, this%status)
    call move_alloc(on_device, this%on_device)
    call move_alloc(takes_group, this%takes_group)
    call move_alloc(kind, this%kind)
  end subroutine variants_resize

  !> @brief .true. if the chosen variant serves a walker group in one call (.false. before a variant is chosen).
  logical function variants_takes_group(this)
    class(accel_variants_t), intent(in) :: this
    variants_takes_group = .false.
    if (this%chosen > 0) variants_takes_group = this%takes_group(this%chosen)
  end function variants_takes_group

  !> @brief Declares every offered variant of \p slot to the acceleration settings (after Accel_declare_slot).
  subroutine variants_declare(this, slot)
    class(accel_variants_t), intent(in) :: this
    character(len=*), intent(in) :: slot
    integer :: i
    do i = 1, this%n
       call Accel_declare_variant(slot, trim(this%name(i)), this%status(i), this%on_device(i), this%kind(i))
    enddo
  end subroutine variants_declare

  !> @brief The default variant of \p slot: the first one offered that works on the device, else the first one.
  function variants_default(this, slot) result(name)
    class(accel_variants_t), intent(in) :: this
    character(len=*), intent(in) :: slot
    character(len=VNAME) :: name
    integer :: i
    if (this%n == 0) then
       write(error_unit,'(A)') ' Error: no variant offered to slot '//slot
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    name = this%name(1)
    do i = 1, this%n
       if (this%on_device(i)) then
          name = this%name(i)
          return
       endif
    enddo
  end function variants_default

  !> @brief Index of variant \p name of \p slot, recorded as the chosen one; stops if no such variant was offered.
  integer function variants_find(this, slot, name) result(i)
    class(accel_variants_t), intent(inout) :: this
    character(len=*), intent(in) :: slot, name
    do i = 1, this%n
       if (this%name(i) == name) then
          this%chosen = i
          call Coverage_picked(slot, trim(name), this%on_device(i), this%kind(i), .false.)
          return
       endif
    enddo
    write(error_unit,'(A)') ' Error: '//slot//' has no variant '//trim(name)//' in this build'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end function variants_find

end module accel_slot_mod
