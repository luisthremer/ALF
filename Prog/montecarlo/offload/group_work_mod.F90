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
!> Scratch of one walker group on the device: stab_work_t for the stabilisation, tau_work_t for the solve of the
!> time-displaced walk, and the mapping of plain arrays.
!>
!> @details
!> An object belongs to the module that computes with it and serves one group at a time. The kernels receive its arrays as
!> explicit-shape arguments: a component of a derived type is never named in a target region. The bytes are part of the
!> plan of resident_layout_mod (Resident_plan).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module group_work_mod
  Use resident_layout_mod, only: Resident_error
  Implicit none
  Private
  Public :: Map_z, Map_d, Map_i     !< (enter, n, x): map the n elements of x with their values, or release them without a copy

  Integer, parameter :: dp = Kind(0.d0)

  !> n sites, m = n or 2n (order of the largest QR: the extended system of the time-displaced pass), nw walkers.
  Type, public :: stab_work_t
     Integer :: n = 0, m = 0, nw = 0
     Complex (dp), allocatable :: a(:,:,:), b(:,:,:), c(:,:,:)              !< (n,n,nw)
     Complex (dp), allocatable :: vectors(:,:,:), gram(:,:,:), work(:,:,:)  !< (m,m,nw): block reflector
     Complex (dp), allocatable :: tau(:,:), d(:,:)                          !< (n,nw)
     Complex (dp), allocatable :: phase(:,:), result(:)                     !< (8,nw), (nw)
     Real (dp), allocatable :: norm(:,:), check(:,:)                        !< (m,nw), (4,nw)
     Integer, allocatable :: perm(:,:), sign(:)                             !< (n,nw), (nw)
   contains
     Procedure :: alloc => stab_alloc
     Procedure :: free => stab_free
     Procedure, private :: map => stab_map
  End Type stab_work_t

  !> The extended systems of CGR2_2, order m = 2n, one per walker. The block reflector is that of stab_work_t.
  Type, public :: tau_work_t
     Integer :: n = 0, nw = 0
     Complex (dp), allocatable :: h1(:,:,:), h2(:,:,:)                      !< (2n,2n,nw)
     Complex (dp), allocatable :: tau(:,:), d(:,:)                          !< (2n,nw)
     Complex (dp), allocatable :: columns(:,:,:)                            !< (4,n,nw): deviation of every column
     Real (dp), allocatable :: check(:,:)                                   !< (9,nw): largest and summed deviation, order
     Integer, allocatable :: perm(:,:)                                      !< (2n,nw)
   contains
     Procedure :: alloc => tau_alloc
     Procedure :: free => tau_free
     Procedure, private :: map => tau_map
  End Type tau_work_t

Contains

  Subroutine stab_alloc(this, n, m, nw)
    Class (stab_work_t), intent(inout) :: this
    Integer, intent(in) :: n, m, nw
    Integer :: stat
    If (allocated(this%a)) Call Resident_error('repeated stabilisation workspace')
    this%n = n
    this%m = m
    this%nw = nw
    Allocate (this%a(n,n,nw), this%b(n,n,nw), this%c(n,n,nw), this%vectors(m,m,nw), this%gram(m,m,nw), &
         & this%work(m,m,nw), this%tau(n,nw), this%d(n,nw), this%phase(8,nw), this%result(nw), this%norm(m,nw), &
         & this%check(4,nw), this%perm(n,nw), this%sign(nw), stat=stat)
    If (stat /= 0) Call Resident_error('stabilisation allocation failed')
    this%a = 0.d0
    this%b = 0.d0
    this%c = 0.d0
    this%vectors = 0.d0
    this%gram = 0.d0
    this%work = 0.d0
    this%tau = 0.d0
    this%d = 0.d0
    this%phase = 0.d0
    this%result = 0.d0
    this%norm = 0.d0
    this%check = 0.d0
    this%perm = 1
    this%sign = 1
    Call this%map(.true.)
  End Subroutine stab_alloc

  Subroutine stab_free(this)
    Class (stab_work_t), intent(inout) :: this
    If (.not. allocated(this%a)) Return
    Call this%map(.false.)
    Deallocate (this%a, this%b, this%c, this%vectors, this%gram, this%work, this%tau, this%d, this%phase, this%result, &
         & this%norm, this%check, this%perm, this%sign)
    this%nw = 0
  End Subroutine stab_free

  Subroutine stab_map(this, enter)
    Class (stab_work_t), intent(inout) :: this
    Logical, intent(in) :: enter
    Call Map_z(enter, size(this%a), this%a)
    Call Map_z(enter, size(this%b), this%b)
    Call Map_z(enter, size(this%c), this%c)
    Call Map_z(enter, size(this%vectors), this%vectors)
    Call Map_z(enter, size(this%gram), this%gram)
    Call Map_z(enter, size(this%work), this%work)
    Call Map_z(enter, size(this%tau), this%tau)
    Call Map_z(enter, size(this%d), this%d)
    Call Map_z(enter, size(this%phase), this%phase)
    Call Map_z(enter, size(this%result), this%result)
    Call Map_d(enter, size(this%norm), this%norm)
    Call Map_d(enter, size(this%check), this%check)
    Call Map_i(enter, size(this%perm), this%perm)
    Call Map_i(enter, size(this%sign), this%sign)
  End Subroutine stab_map

  Subroutine tau_alloc(this, n, nw)
    Class (tau_work_t), intent(inout) :: this
    Integer, intent(in) :: n, nw
    Integer :: stat
    If (allocated(this%h1)) Call Resident_error('repeated tau workspace')
    this%n = n
    this%nw = nw
    Allocate (this%h1(2*n,2*n,nw), this%h2(2*n,2*n,nw), this%tau(2*n,nw), this%d(2*n,nw), this%columns(4,n,nw), &
         & this%check(9,nw), this%perm(2*n,nw), stat=stat)
    If (stat /= 0) Call Resident_error('tau allocation failed')
    this%h1 = 0.d0
    this%h2 = 0.d0
    this%tau = 0.d0
    this%d = 0.d0
    this%columns = 0.d0
    this%check = 0.d0
    this%perm = 1
    Call this%map(.true.)
  End Subroutine tau_alloc

  Subroutine tau_free(this)
    Class (tau_work_t), intent(inout) :: this
    If (.not. allocated(this%h1)) Return
    Call this%map(.false.)
    Deallocate (this%h1, this%h2, this%tau, this%d, this%columns, this%check, this%perm)
    this%nw = 0
  End Subroutine tau_free

  Subroutine tau_map(this, enter)
    Class (tau_work_t), intent(inout) :: this
    Logical, intent(in) :: enter
    Call Map_z(enter, size(this%h1), this%h1)
    Call Map_z(enter, size(this%h2), this%h2)
    Call Map_z(enter, size(this%tau), this%tau)
    Call Map_z(enter, size(this%d), this%d)
    Call Map_z(enter, size(this%columns), this%columns)
    Call Map_d(enter, size(this%check), this%check)
    Call Map_i(enter, size(this%perm), this%perm)
  End Subroutine tau_map

  Subroutine Map_z(enter, n, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: n
    Complex (dp), intent(inout) :: x(*)
    If (enter) Then
       !$omp target enter data map(to: x(1:n))
    Else
       !$omp target exit data map(delete: x(1:n))
    Endif
  End Subroutine Map_z

  Subroutine Map_d(enter, n, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: n
    Real (dp), intent(inout) :: x(*)
    If (enter) Then
       !$omp target enter data map(to: x(1:n))
    Else
       !$omp target exit data map(delete: x(1:n))
    Endif
  End Subroutine Map_d

  Subroutine Map_i(enter, n, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: n
    Integer, intent(inout) :: x(*)
    If (enter) Then
       !$omp target enter data map(to: x(1:n))
    Else
       !$omp target exit data map(delete: x(1:n))
    Endif
  End Subroutine Map_i

End Module group_work_mod
#endif
