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

! A fixture supplies forced words and scripts for both uninterrupted and
! repeatedly restored handles. Send binary64 values as bits, never text reals.
Program philox_draws
  Use, intrinsic :: iso_fortran_env, only: int32, int64, input_unit, output_unit, error_unit, iostat_end
  Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, rng_state_t, RNG_PHILOX, &
       & Philox_uniform, Philox_index, Philox_pair
  Use philox_mod, only: philox_t, philox_state_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Integer, parameter :: dp = kind(0.d0)
  Integer(int64), parameter :: mask = 4294967295_int64, limit = huge(0_int64)
  Integer(int64) :: words(4), key(2), counter(4), position
  Integer :: ios, i, n, count, p
  Real(dp) :: u, x, y
  Character(160) :: message, script

  Call corrupt_spares()
  Call spare_bits()
  Call decisions()
  Read(input_unit,*) count
  Do i=1,count
     Read(input_unit,*) words,n
     u = Philox_uniform(words(:2))
     Call Philox_pair(words,x,y)
     Write(output_unit,'(*(i0,1x))') bits(u),Philox_index(u,n),bits(x),bits(y)
  Enddo
  Do
     Read(input_unit,*,iostat=ios,iomsg=message) key,counter,p,position,script
     If (ios==iostat_end) exit
     If (ios/=0) Call fail(message)
     Call run(.false.)
     Call run(.true.)
  Enddo

Contains

  Subroutine stage(state,k,c,next,offset)
    Type(rng_state_t), intent(out) :: state
    Integer(int64), intent(in) :: k(2),c(4),offset
    Integer, intent(in) :: next
    state%state_version = 1
    state%algorithm = RNG_PHILOX
    state%stream_version = 1
    state%parameter_group = int(c(4))
    state%logical_id = int(c(3))
    state%position = offset
    Allocate(state%philox)
    state%philox%rounds = 10
    state%philox%key = k
    state%philox%counter = c
    state%philox%p = next
  End Subroutine stage

  Subroutine run(split)
    Logical, intent(in) :: split
    Type(legacy_rng_t) :: rng
    Type(rng_state_t) :: state
    Type(legacy_draw_t) :: ticket
    Integer :: j,group,id
    Integer(int64) :: word(1),value
    Real(dp) :: draw
    Logical :: ok,accepted
    Call stage(state,key,counter,p,position)
    group = state%parameter_group
    id = state%logical_id
    Call rng%install(state,group,id,ok)
    If (.not.ok) Call fail('install')
    Do j=1,len_trim(script)
       Select case(script(j:j))
       Case('R')
          word = -1
          Call rng%raw(word,accepted)
          value = word(1)
       Case('U')
          value = bits(rng%uniform(accepted))
       Case('G')
          value = bits(rng%gaussian(accepted))
       Case('I')
          value = rng%choose(huge(0_int32),accepted)
       Case('N')
          value = rng%choose(0,accepted)
       Case('T')
          Call rng%prepare(ticket,accepted)
          value = 0
          If (accepted) then
             If (.not.rng%next(ticket) .or. ticket%offset()/=rng%position()) Call fail('ticket order')
             Call rng%consume(ticket,draw)
             value = bits(draw)
             If (value/=bits(ticket%value()) .or. rng%next(ticket)) Call fail('ticket retirement')
          Endif
       Case default
          Call fail('unknown request')
       End select
       ! Reuse the same destination even immediately after consuming the spare.
       Call rng%snapshot(state,ok)
       If (.not.ok .or. .not.state%valid(group,id)) Call fail('snapshot')
       If (state%position/=rng%position()) Call fail('event position')
       Associate (s => state%philox)
         Write(output_unit,'(*(i0,1x))') merge(1,0,accepted),value,s%key,s%counter,s%p,state%position, &
              & merge(1,0,s%has_spare),bits(s%spare)
       End Associate
       If (split) then
          Call rng%install(state,group,id,ok)
          If (.not.ok) Call fail('resume')
       Endif
    Enddo
  End Subroutine run

  Subroutine corrupt_spares()
    Integer(int64), parameter :: bad(6) = [int(z'7ff8000000000001',int64),int(z'7ff0000000000000',int64), &
         & int(z'fff0000000000000',int64),int(z'8000000000000000',int64),1_int64,int(z'3ff0000000000000',int64)]
    Type(legacy_rng_t) :: rng
    Type(rng_state_t) :: state,damaged
    Integer :: j
    Logical :: ok
    Integer(int64) :: saved
    ! The last available value may be a spare even when no event fits.
    Call stage(state,[0_int64,0_int64],[mask,mask,2_int64,3_int64],4,limit)
    saved = int(z'bfc16707f5581aff',int64)
    state%philox%has_spare = .true.
    state%philox%spare = transfer(saved,0.d0)
    Call rng%install(state,3,2,ok)
    If (.not.ok) Call fail('exhausted cursor with a spare')
    Do j=1,size(bad)
       damaged = state
       damaged%position = 0
       damaged%philox%p = 0
       damaged%philox%has_spare = j<=3
       damaged%philox%spare = transfer(bad(j),0.d0)
       If (damaged%valid(3,2)) Call fail('validated corrupt spare')
       Call rng%install(damaged,3,2,ok)
       If (ok) Call fail('installed corrupt spare')
    Enddo
    If (bits(rng%gaussian())/=saved) Call fail('restored spare bits')
    Call rng%snapshot(state,ok)
    If (.not.ok .or. state%position/=limit .or. state%philox%p/=4) Call fail('corrupt install changed state')
    If (state%philox%has_spare .or. bits(state%philox%spare)/=0) Call fail('stale spare')
  End Subroutine corrupt_spares

  Subroutine spare_bits()
    Integer(int64), parameter :: samples(4) = [0_int64,int(z'8000000000000000',int64),1_int64,int(z'3fe123456789abcd',int64)]
    Type(philox_t) :: stream
    Type(philox_state_t) :: cursor
    Integer :: j
    Real(dp) :: value
    Logical :: ok
    Call stream%save_spare(1.d0,ok)
    If (ok) Call fail('spare on unbound cursor')
    cursor%rounds = 10
    Call stream%install(cursor,ok)
    If (.not.ok) Call fail('spare test install')
    Call stream%save_spare(transfer(int(z'7ff8000000000000',int64),0.d0),ok)
    If (ok) Call fail('cached nonfinite sine')
    Do j=1,size(samples)
       Call stream%save_spare(transfer(samples(j),0.d0),ok)
       If (.not.ok) Call fail('finite sine')
       Call stream%save_spare(1.d0,ok)
       If (ok) Call fail('overwrote a spare')
       Call stream%snapshot(cursor,ok)
       If (.not.ok .or. .not.cursor%has_spare .or. bits(cursor%spare)/=samples(j)) Call fail('saved sine bits')
       Call stream%install(cursor,ok)
       If (.not.ok) Call fail('finite spare install')
       Call stream%take_spare(value,ok)
       If (.not.ok .or. bits(value)/=samples(j)) Call fail('reloaded sine bits')
    Enddo
  End Subroutine spare_bits

  Subroutine decisions()
    Type(legacy_rng_t) :: rng
    Type(legacy_draw_t) :: first,second
    Type(rng_state_t) :: state
    Integer(int64) :: before
    Logical :: ok
    Call stage(state,[0_int64,0_int64],[mask,mask,0_int64,0_int64],0,0_int64)
    Call rng%install(state,0,0,ok)
    If (.not.ok) Call fail('decision install')
    Call rng%prepare(first,ok)
    If (.not.ok) Call fail('first prepared draw')
    Call rng%prepare(second,ok)
    If (.not.ok) Call fail('second prepared draw')
    before = bits(first%value())
    Call rng%prepare(first,ok)
    If (ok .or. bits(first%value())/=before .or. .not.rng%next(first)) Call fail('ticket overwritten on exhaustion')
    If (rng%next(second) .or. first%offset()/=1 .or. second%offset()/=2) Call fail('out of order')
    Call rng%snapshot(state,ok)
    If (ok) Call fail('pending snapshot')
    Call rng%install(state,0,0,ok)
    If (ok) Call fail('pending install')
    Call rng%consume(first)
    Call rng%consume(second)
    If (.not.rng%idle() .or. rng%position()/=2) Call fail('repeated draw on retirement')
    Call rng%install(state,0,0,ok)
    If (.not.ok) Call fail('decision resume')
    Call rng%prepare(second)
    If (rng%next(first)) Call fail('stale decision')
    Call rng%consume(second)
  End Subroutine decisions

  Integer(int64) Function bits(value)
    Real(dp), intent(in) :: value
    bits = transfer(value,0_int64)
  End Function bits

  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program philox_draws
