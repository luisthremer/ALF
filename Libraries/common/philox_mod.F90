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

Module philox_mod
  !> @brief Philox4x32-10 and a bounded iterator over one counter prefix.
  !> @details Stream version 1 in docs/ai/DESIGN.md. Array element one is
  !> word zero. Every word is an unsigned value held in a signed int64.
  Use, intrinsic :: iso_fortran_env, only: int64
  Use runtime_error_mod, only: Is_finite
  Implicit none
  Private
  Public :: Philox_window, philox_state_t, philox_t, Philox_block, PHILOX_ROUNDS

  Integer, parameter :: PHILOX_ROUNDS = 10
  Integer(int64), parameter :: mask = 4294967295_int64, top_bit = 2147483648_int64
  Integer(int64), parameter :: m0 = int(z'D2511F53',int64), m1 = int(z'CD9E8D57',int64)
  ! Scalar increments need no device mapping (RNG374).
  Integer(int64), parameter :: weyl0 = int(z'9E3779B9',int64), weyl1 = int(z'BB67AE85',int64)

  ! The first two counter words address the current block. Never advance
  ! the other two. Position four denotes exhaustion at the last block.
  Type :: philox_state_t
     Integer :: rounds = 0
     Integer(int64) :: key(2) = 0, counter(4) = 0
     Integer :: p = 0
     Logical :: has_spare = .false.
     Real(Kind=Kind(0.d0)) :: spare = 0.d0
  Contains
     Procedure :: valid => Cursor_valid
  End Type philox_state_t

  Type :: philox_t
     Private
     Type(philox_state_t) :: cursor
     Integer(int64) :: block(4) = 0
     Logical :: cached = .false.
  Contains
     Procedure :: install => Install_cursor
     Procedure :: snapshot => Snapshot_cursor
     Procedure :: available => Words_available
     Procedure :: take => Take_words
     Procedure :: advance => Advance_words
     Procedure :: take_spare => Take_spare
     Procedure :: save_spare => Save_spare
  End Type philox_t

Contains

  ! Both fixed multipliers have bit 31 set. Subtract that bit first:
  ! (m-2^31)*x < 2^63. Add x*2^31 as two halves, carrying at most
  ! one bit from the low sum (<2^33). The high result is below 2^32.
  Pure Subroutine Multiply(m,x,hi,lo)
    !$omp declare target
    Integer(int64), intent(in) :: m,x
    Integer(int64), intent(out) :: hi,lo
    Integer(int64) :: product,low_sum
    product = (m-top_bit)*x
    low_sum = iand(product,mask) + ishft(iand(x,1_int64),31)
    hi = ishft(product,-32) + ishft(x,-1) + ishft(low_sum,-32)
    lo = iand(low_sum,mask)
  End Subroutine Multiply

  Pure Subroutine Philox_round(x,key)
    !$omp declare target
    Integer(int64), intent(inout) :: x(4)
    Integer(int64), intent(in) :: key(2)
    Integer(int64) :: h0,l0,h1,l1
    Call Multiply(m0,x(1),h0,l0)
    Call Multiply(m1,x(3),h1,l1)
    x = [ieor(ieor(h1,x(2)),key(1)),l1,ieor(ieor(h0,x(4)),key(2)),l0]
  End Subroutine Philox_round

  Pure Subroutine Generate(key,counter,block)
    !$omp declare target
    Integer(int64), intent(in) :: key(2),counter(4)
    Integer(int64), intent(out) :: block(4)
    Integer(int64) :: k(2)
    Integer :: r
    block = counter
    k = key
    Call Philox_round(block,k)
    Do r=2,PHILOX_ROUNDS
       k(1) = iand(k(1)+weyl0,mask)
       k(2) = iand(k(2)+weyl1,mask)
       Call Philox_round(block,k)
    Enddo
  End Subroutine Generate

  Pure Logical Function In_range(key,counter)
    Integer(int64), intent(in) :: key(2),counter(4)
    In_range = all(key>=0 .and. key<=mask) .and. all(counter>=0 .and. counter<=mask)
  End Function In_range

  !> @brief Evaluate a block for any two-word key and four-word counter.
  !> @details Invalid input leaves the supplied output unchanged.
  Pure Subroutine Philox_block(key,counter,block,ok)
    Integer(int64), intent(in) :: key(2),counter(4)
    Integer(int64), intent(inout) :: block(4)
    Logical, intent(out) :: ok
    ok = In_range(key,counter)
    If (ok) Call Generate(key,counter,block)
  End Subroutine Philox_block

  !> @brief Validate a saved cursor and the exact binary64 spare.
  !> @details An absent spare has a single representation, positive zero.
  Pure Logical Function Cursor_valid(this)
    Class(philox_state_t), intent(in) :: this
    Cursor_valid = this%rounds==PHILOX_ROUNDS .and. In_range(this%key,this%counter) .and. &
         & this%p>=0 .and. (this%p<4 .or. (this%p==4 .and. all(this%counter(1:2)==mask))) .and. &
         & Is_finite(this%spare) .and. (this%has_spare .or. transfer(this%spare,0_int64)==0)
  End Function Cursor_valid

  !> @brief Restore a checked cursor. The first draw reconstructs its block.
  Pure Subroutine Install_cursor(this,state,ok)
    Class(philox_t), intent(inout) :: this
    Type(philox_state_t), intent(in) :: state
    Logical, intent(out) :: ok
    ok = state%valid()
    If (.not.ok) return
    this%cursor = state
    this%cached = .false.
  End Subroutine Install_cursor

  !> @brief Copy the exact address of the next word, excluding redundant block data.
  Pure Subroutine Snapshot_cursor(this,state,ok)
    Class(philox_t), intent(in) :: this
    Type(philox_state_t), intent(inout) :: state
    Logical, intent(out) :: ok
    ok = this%cursor%rounds==PHILOX_ROUNDS
    If (ok) state = this%cursor
  End Subroutine Snapshot_cursor

  !> @brief Consume the saved variate, including at the exhausted cursor.
  !> @details No raw word request inspects or changes the spare.
  Pure Subroutine Take_spare(this,value,found)
    Class(philox_t), intent(inout) :: this
    Real(Kind=Kind(0.d0)), intent(out) :: value
    Logical, intent(out) :: found
    found = this%cursor%has_spare
    value = this%cursor%spare
    If (.not.found) return
    this%cursor%has_spare = .false.
    this%cursor%spare = 0.d0
  End Subroutine Take_spare

  !> @brief Save one finite variate alongside the next word position.
  !> @details Refuse to overwrite an unconsumed spare.
  Pure Subroutine Save_spare(this,value,ok)
    Class(philox_t), intent(inout) :: this
    Real(Kind=Kind(0.d0)), intent(in) :: value
    Logical, intent(out) :: ok
    ok = this%cursor%rounds==PHILOX_ROUNDS .and. .not.this%cursor%has_spare .and. Is_finite(value)
    If (.not.ok) return
    this%cursor%spare = value
    this%cursor%has_spare = .true.
  End Subroutine Save_spare

  !> @brief Test whether the entire request fits before drawing anything.
  !> @details Locate the last requested word with a split addition. Neither
  !> the 66-bit address nor count + p must fit in a signed integer.
  Pure Logical Function Words_available(this,count)
    Class(philox_t), intent(in) :: this
    Integer(int64), intent(in) :: count
    Integer(int64) :: last,blocks,low
    Words_available = .false.
    If (this%cursor%rounds/=PHILOX_ROUNDS .or. count<0) return
    Words_available = .true.
    If (count<=4-this%cursor%p) return
    last = count-1
    blocks = ishft(last,-2) + ishft(iand(last,3_int64)+this%cursor%p,-2)
    low = this%cursor%counter(1) + iand(blocks,mask)
    Words_available = this%cursor%counter(2)+ishft(blocks,-32)+ishft(low,-32)<=mask
  End Function Words_available

  ! The caller has proved that the current word exists. Never carry
  ! into the owner's prefix, even when consuming the last legal word.
  Pure Subroutine Advance_word(counter,p)
    !$omp declare target
    Integer(int64), intent(inout) :: counter(4)
    Integer, intent(inout) :: p
    p = p+1
    If (p<4) return
    If (counter(1)<mask) then
       counter(1) = counter(1)+1
    Else if (counter(2)<mask) then
       counter(1) = 0
       counter(2) = counter(2)+1
    Else
       return
    Endif
    p = 0
  End Subroutine Advance_word

  !> @brief Advance over words already generated by the device variant.
  !> @details Discard the cached block. The next host draw regenerates
  !> it at the exact cursor, including a partially consumed block.
  Pure Subroutine Advance_words(this,count,ok)
    Class(philox_t), intent(inout) :: this
    Integer, intent(in) :: count
    Logical, intent(out) :: ok
    Integer(int64) :: i
    ok = Words_available(this,int(count,int64))
    If (.not.ok) return
    this%cached = .false.
    Do i=0_int64,int(count,int64)-1
       Call Advance_word(this%cursor%counter,this%cursor%p)
    Enddo
  End Subroutine Advance_words

  !> @brief Generate a bounded window for one checked vertex request.
  !> @details Input is key, counter, word position and uniform count.
  !> Stream_request checks the full range before a group can launch.
  Pure Subroutine Philox_window(request,words,ok)
    !$omp declare target
    Integer(int64), intent(in) :: request(8)
    Integer(int64), intent(out) :: words(8)
    Logical, intent(out) :: ok
    Integer(int64) :: counter(4),block(4)
    Integer :: p,i
    ok = .false.
    words = 0
    If (any(request<0_int64).or.any(request(1:6)>mask)) return
    If (request(7)>4.or.request(8)>4) return
    counter = request(3:6)
    p = int(request(7))
    If (p==4.and.any(counter(1:2)/=mask)) return
    Do i=1,2*int(request(8))
       If (p==4) then
          words = 0
          return
       Endif
       If (i==1.or.p==0) Call Generate(request(1:2),counter,block)
       words(i) = block(p+1)
       Call Advance_word(counter,p)
    Enddo
    ok = .true.
  End Subroutine Philox_window

  !> @brief Take successive words or refuse without changing output or stream.
  Pure Subroutine Take_words(this,words,ok)
    Class(philox_t), intent(inout) :: this
    Integer(int64), intent(inout) :: words(:)
    Logical, intent(out) :: ok
    Integer(int64) :: i
    ok = Words_available(this,size(words,kind=int64))
    If (.not.ok) return
    Associate (s => this%cursor)
      Do i=0,size(words,kind=int64)-1
         If (.not.this%cached) Call Generate(s%key,s%counter,this%block)
         words(i+1) = this%block(s%p+1)
         Call Advance_word(s%counter,s%p)
         this%cached = s%p>0
      Enddo
    End Associate
  End Subroutine Take_words
End Module philox_mod
