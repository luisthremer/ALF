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

!> @brief Checked dimensions and byte counts of a resident walker group.
!> @details All owners stay mapped, even between two visits to a group.
!> Only the scratch of the current numerical step scales with group width.
!> Counts passed to kernels and Sync_* are default integers, totals are int64.
Module resident_layout_mod
  Use iso_fortran_env, only: int64, error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Private
  Public :: Resident_plan, Resident_error, Resident_add, Resident_product

  !> @brief Dimensions before allocation.
  !> @details Shared and backend bytes are process totals. Scratch bytes are
  !> additional per simultaneous walker, excluding the four tau matrices.
  Type, public :: resident_shape_t
     Integer :: n=0, nfl=0, nfe=0, nop=0, ltrot=0, nstm=0
     Integer :: owners=0, width=0, first_id=0, parameter_group=0
     Integer :: sites=1, bands=1, eq_slots=0, tau_slots=0, times=1, local_values=0
     Integer :: measure_steps=0
     Logical :: with_local=.false., with_philox=.false.
     Logical :: with_tau=.false., dense=.false.
     Logical :: with_stab=.false., with_tau_solver=.false.
     Integer(int64) :: shared_bytes=0, backend_bytes=0, scratch_bytes=0
  End type

  !> @brief Sizes after validation.
  !> @details Aggregate sizes include the padding of empty observable tables.
  Type, public :: resident_plan_t
     Type(resident_shape_t) :: shape
     Logical :: initial=.true.
     Integer(int64) :: budget=0
     Integer(int64) :: state_bytes=0, obs_bytes=0, work_bytes=0, total_bytes=0
  End type

Contains
  !> @brief Refuse a group before allowing a partial setup or a stale read.
  !> @details Use the common termination path also when MPI is enabled.
  Subroutine Resident_error(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,'(2a)') 'Resident group: ',trim(reason)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine

  !> @brief Add a non-negative allocation to a byte count.
  !> @details Check both operands before the sum is evaluated.
  Subroutine Resident_add(total,amount)
    Integer(int64), intent(inout) :: total
    Integer(int64), intent(in) :: amount
    If (min(total,amount)<0) Call Resident_error('negative byte count')
    If (amount>huge(total)-total) Call Resident_error('size overflow')
    total=total+amount
  End Subroutine

  !> @brief Checked product for an allocation or a batch stride.
  !> @details Zero is allowed for absent work. No multiplication precedes its bound check.
  Integer(int64) Function Resident_product(dims,unit) Result(bytes)
    Integer, intent(in) :: dims(:)
    Integer(int64), intent(in) :: unit
    Integer :: i
    bytes=unit
    If (unit<0 .or. any(dims<0)) Call Resident_error('negative dimension')
    Do i=1,size(dims)
       If (dims(i)==0) Then
          bytes=0
          Return
       Endif
       If (bytes>huge(bytes)/dims(i)) Call Resident_error('size overflow')
       bytes=bytes*dims(i)
    Enddo
  End Function

  Subroutine array_bytes(total,dims,unit,copies)
    Integer(int64), intent(inout) :: total
    Integer, intent(in) :: dims(:), unit, copies
    Integer(int64) :: count
    count=Resident_product(dims,1_int64)
    If (count>huge(0)) Call Resident_error('size overflow in array index')
    Call Resident_add(total,Resident_product([unit,copies],count))
  End Subroutine

  !> @brief Validate the full physical mapping, including inactive groups.
  !> @details U and V are complex square matrices. The default decomposition
  !> stores complex D and a determinant for every stack and left/right factor.
  Subroutine Resident_plan(s,p)
    Type(resident_shape_t), intent(in) :: s
    Type(resident_plan_t), intent(out) :: p
    Integer :: ne,nt,nv,q
    If (min(s%n,s%nfl,s%nfe,s%ltrot,s%nstm,s%owners,s%width,s%sites,s%bands,s%times)<1) &
         & Call Resident_error('nonpositive dimension')
    ! A free system has no field rows. The packed column extent still has
    ! to fit in a default integer when the element count is zero.
    If (s%ltrot>huge(0)/s%owners) Call Resident_error('size overflow in field columns')
    If (min(s%nop,s%first_id,s%parameter_group,s%eq_slots,s%tau_slots,s%local_values,s%measure_steps)<0 .or. s%nfe>s%nfl) &
         & Call Resident_error('invalid layout')
    If (.not.s%with_tau .and. s%tau_slots/=0) Call Resident_error('tau slots without tau')
    If (mod(s%owners,s%width)/=0) Call Resident_error('incomplete group')
    If (s%first_id>huge(0)-(s%owners-1) .or. s%nfl==huge(0)) Call Resident_error('size overflow')
    p%shape=s
    Call array_bytes(p%state_bytes,[s%n,s%n,s%nfl,s%owners],16,1)
    Call array_bytes(p%state_bytes,[s%nop,s%ltrot,s%owners],16,1)
    Call array_bytes(p%state_bytes,[s%nfl+1,s%owners],16,1)
    Call array_bytes(p%state_bytes,[2,s%owners],8,1)
    Call array_bytes(p%state_bytes,[s%n,s%n,s%nstm,s%nfe,s%owners],16,2)
    Call array_bytes(p%state_bytes,[s%n,s%nstm,s%nfe,s%owners],16,1)
    Call array_bytes(p%state_bytes,[s%nstm,s%nfe,s%owners],16,1)
    Call array_bytes(p%state_bytes,[s%n,s%n,2,s%nfe,s%owners],16,2)
    Call array_bytes(p%state_bytes,[s%n,2,s%nfe,s%owners],16,1)
    Call array_bytes(p%state_bytes,[2,s%nfe,s%owners],16,1)
    If (max(s%eq_slots,s%tau_slots,s%local_values)>huge(0)/s%owners) Call Resident_error('size overflow')
    ne=max(1,s%eq_slots*s%owners)
    nt=max(1,s%tau_slots*s%owners)
    nv=max(1,s%local_values*s%owners)
    Call array_bytes(p%obs_bytes,[s%sites,s%bands,s%bands,ne],16,1)
    Call array_bytes(p%obs_bytes,[s%bands,ne],16,1)
    Call array_bytes(p%obs_bytes,[nv],16,1)
    If (s%measure_steps>0) Then
       Call array_bytes(p%work_bytes,[s%measure_steps,s%width],16,2)
       Call array_bytes(p%work_bytes,[s%n,s%n,s%nfl,s%width],16,1)
       If (s%with_tau) Call array_bytes(p%work_bytes,[s%n,s%n,s%nfl,s%width,4],16,1)
    Endif
    If (s%with_philox) Then
       ! One key/cursor request and raw result per active lane, plus
       ! four uniform slots (two proposal, gate, decision).
       Call array_bytes(p%work_bytes,[8,s%width],8,2)
       Call array_bytes(p%work_bytes,[4,s%width],8,1)
    Endif
    If (s%with_local) Then
       Call array_bytes(p%work_bytes,[s%nfe],4,1)
       Call array_bytes(p%work_bytes,[s%n,2,s%nfe,s%width],16,1)
       Call array_bytes(p%work_bytes,[s%nfe,s%width],16,3)
       Call array_bytes(p%work_bytes,[2,s%width],16,1)
    Endif
    If (s%with_tau) Then
       Call array_bytes(p%obs_bytes,[s%sites,s%times,s%bands,s%bands,nt],16,1)
       Call array_bytes(p%obs_bytes,[s%bands,nt],16,1)
       Call array_bytes(p%work_bytes,[s%n,s%n,s%nfl,s%width],16,4)
    Endif
    If (s%with_stab) Then
       ! One flavour at a time. The tau solve shares the QR norms and
       ! the three work arrays of the block reflector at twice the order.
       q=merge(2,1,s%with_tau)
       Call array_bytes(p%work_bytes,[s%n,s%n,s%width],16,3)
       Call array_bytes(p%work_bytes,[q,s%n,q,s%n,s%width],16,3)
       Call array_bytes(p%work_bytes,[s%n,s%width],16,2)
       Call array_bytes(p%work_bytes,[s%n,s%width],4,1)
       Call array_bytes(p%work_bytes,[q,s%n,s%width],8,1)
       Call array_bytes(p%work_bytes,[8,s%width],16,1)
       Call array_bytes(p%work_bytes,[s%width],16,1)
       Call array_bytes(p%work_bytes,[4,s%width],8,1)
       Call array_bytes(p%work_bytes,[s%width],4,1)
    Endif
    If (s%with_tau_solver) Then
       If (.not.s%with_stab .or. .not.s%with_tau) Call Resident_error('incomplete grouped tau storage')
       ! The extended matrix and right-hand side coexist with the
       ! Householder work. The three N by N matrices are shared with QR.
       Call array_bytes(p%work_bytes,[2,s%n,2,s%n,s%width],16,2)
       Call array_bytes(p%work_bytes,[2,s%n,s%width],16,2)
       Call array_bytes(p%work_bytes,[2,s%n,s%width],4,1)
       Call array_bytes(p%work_bytes,[4,s%n,s%width],16,1)
       Call array_bytes(p%work_bytes,[9,s%width],8,1)
    Endif
    If (s%dense) Then
       Call array_bytes(p%work_bytes,[s%n,s%n,s%width,s%nfl,4],16,1)
       Call array_bytes(p%work_bytes,[s%n,s%n,s%width],16,1)
    Endif
    Call Resident_add(p%work_bytes,Resident_product([s%width],s%scratch_bytes))
    Call Resident_add(p%total_bytes,s%shared_bytes)
    Call Resident_add(p%total_bytes,s%backend_bytes)
    Call Resident_add(p%total_bytes,p%state_bytes)
    Call Resident_add(p%total_bytes,p%obs_bytes)
    Call Resident_add(p%total_bytes,p%work_bytes)
  End Subroutine
End Module resident_layout_mod
