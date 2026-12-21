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

! Compare the same input via the primitive, resumed single words and a
! versioned stream where the input has an owner. Python checks the values.
Program philox_host
  Use, intrinsic :: iso_fortran_env, only: int32, int64, input_unit, output_unit, error_unit, iostat_end
  Use philox_mod, only: philox_t, philox_state_t, Philox_block
  Use Random_Wrap, only: rng_state_t, legacy_rng_t, RNG_PHILOX, RNG_FORTRAN
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Integer(int64), parameter :: mask = 4294967295_int64
  Type(philox_state_t) :: initial
  Integer :: ios, n
  Integer(int64) :: key(2), counter(4)
  Character(160) :: message

  Call invalid_inputs()
  initial%rounds = 10
  Do
     Read(input_unit,*,iostat=ios,iomsg=message) key,counter,initial%p,n
     If (ios==iostat_end) exit
     If (ios/=0) Call fail(message)
     If (n<0 .or. n>64) Call fail('input size')
     ! Keep list-directed I/O off array components (T365-1).
     initial%key = key
     initial%counter = counter
     Call check_request(initial,n)
  Enddo
Contains
  Subroutine check_request(start,count)
    Type(philox_state_t), intent(in) :: start
    Integer, intent(in) :: count
    Type(philox_t) :: stream, single
    Type(philox_state_t) :: saved
    Integer(int64) :: block(4), words(count), word(1)
    Integer :: i
    Logical :: ok, available, accepted
    Call Philox_block(start%key,start%counter,block,ok)
    If (.not.ok) Call fail('primitive refused a valid block')
    Call stream%install(start,ok)
    If (.not.ok) Call fail('iterator install')
    available = stream%available(int(count,int64))
    words = -1
    Call stream%take(words,accepted)
    If (available.neqv.accepted) Call fail('inconsistent availability')
    Call stream%snapshot(saved,ok)
    If (.not.ok) Call fail('iterator snapshot')
    If (accepted) then
       saved = start
       Do i=1,count
          Call single%install(saved,ok)
          If (.not.ok) Call fail('single install')
          Call single%take(word,ok)
          If (.not.ok .or. word(1)/=words(i)) Call fail('resumed word')
          Call single%snapshot(saved,ok)
          If (.not.ok) Call fail('single snapshot')
       Enddo
       Call same_state(stream,saved)
    Else
       Call same_state(stream,start)
    Endif
    If (start%key(2)==0 .and. all(start%counter(3:4)<=huge(0_int32))) &
         & Call check_handle(start,saved,words,accepted)
    Write(output_unit,'(4(i0,1x),a,*(1x,i0))') block,'|',merge(1,0,accepted),saved%key,saved%counter,saved%p,words
  End Subroutine check_request

  Subroutine stage(record,raw)
    Type(rng_state_t), intent(out) :: record
    Type(philox_state_t), intent(in) :: raw
    record%state_version = 1
    record%algorithm = RNG_PHILOX
    record%stream_version = 1
    record%logical_id = int(raw%counter(3))
    record%parameter_group = int(raw%counter(4))
    record%position = 17
    record%philox = raw
  End Subroutine stage

  Subroutine check_handle(start,finish,expected,accepted)
    Type(philox_state_t), intent(in) :: start, finish
    Integer(int64), intent(in) :: expected(:)
    Logical, intent(in) :: accepted
    Type(legacy_rng_t) :: handle
    Type(rng_state_t) :: record
    Integer(int64) :: words(size(expected))
    Integer :: group, id
    Logical :: ok
    Call stage(record,start)
    group = record%parameter_group
    id = record%logical_id
    Call handle%install(record,group,id,ok)
    If (.not.ok) Call fail('versioned install')
    words = -1
    Call handle%raw(words,ok)
    If ((ok.neqv.accepted) .or. any(words/=expected)) Call fail('versioned raw')
    Call handle%snapshot(record,ok)
    If (.not.ok .or. .not.record%valid(group,id)) Call fail('versioned snapshot')
    If (record%algorithm/=RNG_PHILOX .or. record%stream_version/=1 .or. &
         & record%state_version/=1 .or. record%position/=17) Call fail('raw metadata')
    If (.not.equal(record%philox,finish)) Call fail('versioned resume')
  End Subroutine check_handle

  Subroutine invalid_inputs()
    Type(philox_t) :: stream
    Type(philox_state_t) :: raw, bad
    Type(legacy_rng_t) :: handle
    Type(rng_state_t) :: state, damaged, after
    Integer(int64) :: words(4)
    Integer :: i
    Logical :: ok
    words = -1
    Call stream%take(words,ok)
    If (ok .or. any(words/=-1)) Call fail('unbound take')
    Call stream%snapshot(raw,ok)
    If (ok) Call fail('unbound snapshot')
    raw = philox_state_t(rounds=10,key=[mask,0_int64],counter=[mask,0_int64,13_int64,2_int64],p=3)
    Call stream%install(raw,ok)
    If (.not.ok) Call fail('first install')
    If (stream%available(-1_int64) .or. .not.stream%available(huge(0_int64))) Call fail('wide request')
    Call stage(state,raw)
    Call handle%install(state,2,13,ok)
    If (.not.ok) Call fail('valid control')
    Do i=1,10
       bad = raw
       Select case(i)
       Case(1)
          bad%key(1) = -1
       Case(2)
          bad%key(2) = mask+1
       Case(3)
          bad%counter(1) = -1
       Case(4)
          bad%counter(4) = mask+1
       Case(5)
          bad%rounds = 7
       Case(6)
          bad%p = -1
       Case(7)
          bad%p = 4
       Case(8)
          bad%p = 5
       Case(9)
          bad%counter(1:2) = mask
          bad%p = 5
       Case default
          bad%counter(3) = mask+1
       End select
       If (i<=4) then
          Call Philox_block(bad%key,bad%counter,words,ok)
          If (ok .or. any(words/=-1)) Call fail('invalid primitive')
       Endif
       Call stream%install(bad,ok)
       If (ok) Call fail('invalid iterator')
       Call same_state(stream,raw)
       damaged = state
       damaged%philox = bad
       Call reject(handle,damaged)
    Enddo
    Do i=1,8
       damaged = state
       Select case(i)
       Case(1)
          damaged%philox%key(2) = 1
       Case(2)
          damaged%philox%counter(3) = 14
       Case(3)
          damaged%philox%counter(4) = 3
       Case(4)
          damaged%stream_version = 2
       Case(5)
          damaged%words = [1]
       Case(6)
          damaged%runtime = 'native'
       Case(7)
          damaged%word_bits = 32
       Case default
          Deallocate(damaged%philox)
       End select
       Call reject(handle,damaged)
    Enddo
    Call handle%seed(RNG_FORTRAN,137,2,13,ok)
    If (ok) Call fail('native seed on a live Philox stream')
    Call handle%snapshot(after,ok)
    If (.not.ok .or. after%position/=17) Call fail('invalid install mutated position')
    If (.not.equal(after%philox,raw)) Call fail('invalid install mutated payload')
    bad = raw
    bad%counter(1:2) = [0_int64,3758096384_int64]
    bad%p = 1
    Call stream%install(bad,ok)
    If (.not.ok .or. .not.stream%available(huge(0_int64))) Call fail('exact upper length')
    bad%p = 2
    Call stream%install(bad,ok)
    If (.not.ok .or. stream%available(huge(0_int64))) Call fail('one past upper length')
    bad%counter(1:2) = mask
    Call stream%install(bad,ok)
    If (.not.ok .or. .not.stream%available(2_int64)) Call fail('two words at limit')
    If (stream%available(3_int64)) Call fail('carry past last block')
    Call legacy_guard(state)
  End Subroutine invalid_inputs

  Subroutine legacy_guard(record)
    Type(rng_state_t), intent(inout) :: record
    Type(legacy_rng_t) :: native
    Integer(int64) :: word(1)
    Logical :: ok
    Call native%seed(RNG_FORTRAN,137,2,13,ok)
    If (.not.ok) Call fail('native control')
    word = -1
    Call native%raw(word,ok)
    If (ok .or. any(word/=-1) .or. native%position()/=0) Call fail('native raw request')
    Call native%install(record,2,13,ok)
    If (ok) Call fail('changed generator on restore')
    Call native%snapshot(record,ok)
    If (.not.ok .or. allocated(record%philox)) Call fail('stale raw payload')
    Allocate(record%philox)
    If (record%valid(2,13)) Call fail('ambiguous native payload')
  End Subroutine legacy_guard

  Subroutine reject(handle,record)
    Type(legacy_rng_t), intent(inout) :: handle
    Type(rng_state_t), intent(in) :: record
    Logical :: ok
    If (record%valid(2,13)) Call fail('invalid record')
    Call handle%install(record,2,13,ok)
    If (ok) Call fail('invalid install')
  End Subroutine reject

  Subroutine same_state(stream,expected)
    Type(philox_t), intent(in) :: stream
    Type(philox_state_t), intent(in) :: expected
    Type(philox_state_t) :: found
    Logical :: ok
    Call stream%snapshot(found,ok)
    If (.not.ok .or. .not.equal(found,expected)) Call fail('cursor changed')
  End Subroutine same_state

  Logical Function equal(a,b)
    Type(philox_state_t), intent(in) :: a,b
    equal = a%rounds==b%rounds .and. all(a%key==b%key) .and. all(a%counter==b%counter) .and. a%p==b%p
  End Function equal

  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program philox_host
