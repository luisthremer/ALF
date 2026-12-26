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

! Versioned in-memory continuation. The draw and state oracle is RANDOM_NUMBER
! with one uninterrupted sequence of scalar calls, independent of Random_Wrap.
Program rng_state
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit, compiler_version
  Use Random_Wrap, only: legacy_rng_t, legacy_draw_t, rng_state_t, RNG_FORTRAN, &
       & RNG_STATE_VERSION, RNG_FORTRAN_VERSION, Ranset, Ranget, ranf_wrap, rang_wrap, nranf
  Use Natural_Constants, only: twopi
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
  Implicit none
  Integer, parameter :: group = 2, id = 13, dp = kind(0.d0)
  Integer(int64), parameter :: limit = huge(0_int64)
  Integer :: k, i, choice, refused, seed
  Integer, allocatable :: words(:), reference(:,:), actual(:)
  Real(dp) :: draws(5), value
  Type(legacy_rng_t) :: rng, other
  Type(legacy_draw_t) :: old, current, next
  Type(rng_state_t) :: saved, damaged, after
  Logical :: ok

  Call random_seed(size=k)
  Allocate(words(k),actual(k),reference(k,0:size(draws)))
  Call previous_handle()
  Call resume_elsewhere()
  Call rng%restore(words,group,id)
  Call rng%prepare(current)
  If (rng%next(old)) Call fail('stale ticket accepted after restore into a new handle')
  Call rng%consume(current)

  ! A valid saved vector whose first word is zero must bypass fresh expansion.
  words(1) = 0
  Call random_seed(put=words)
  Call random_seed(get=reference(:,0))
  Do i=1,size(draws)
     Call random_number(draws(i))
     Call random_seed(get=reference(:,i))
  Enddo
  Call rng%restore(words,group,id)
  Call rng%snapshot(saved,ok)
  If (.not.ok) Call fail('snapshot refused')
  If (.not.saved%valid(group,id)) Call fail('valid snapshot refused')
  If (saved%state_version/=1 .or. saved%state_version/=RNG_STATE_VERSION .or. &
       & saved%algorithm/=RNG_FORTRAN .or. saved%stream_version/=1 .or. &
       & saved%stream_version/=RNG_FORTRAN_VERSION) Call fail('wrong version or generator')
  If (saved%runtime/=compiler_version() .or. saved%word_bits/=storage_size(0)) Call fail('runtime metadata')
  If (saved%position/=0 .or. any(saved%words/=reference(:,0))) Call fail('leading zero lost')
  value = rng%uniform()
  If (value/=draws(1)) Call fail('leading zero first draw')
  Call rng%install(saved,group,id,ok)
  If (.not.ok) Call fail('leading zero install')
  value = rng%uniform(ok)
  If (.not.ok .or. value/=draws(1)) Call fail('restored first draw')
  Call rng%snapshot(saved,ok)
  If (.not.ok .or. saved%position/=1 .or. any(saved%words/=reference(:,1))) Call fail('wrong split point')

  ! A failed restore must preserve a *different* live state, including
  ! the ambient Analysis generator and any outstanding decisions.
  value = rng%gaussian(ok)
  If (.not.ok) Call fail('Gaussian refused')
  Call check_gaussian(value)
  refused = 0
  damaged = saved
  damaged%state_version = 2
  Call reject('state version')
  damaged = saved
  damaged%stream_version = 0
  Call reject('stream version')
  damaged = saved
  damaged%algorithm = -1
  Call reject('algorithm')
  damaged = saved
  damaged%parameter_group = group+1
  Call reject('parameter group')
  damaged = saved
  damaged%logical_id = id+1
  Call reject('logical ID')
  damaged = saved
  damaged%logical_id = -1
  If (damaged%valid(group,-1)) Call fail('negative owner')
  Call reject('negative ID')
  damaged = saved
  damaged%position = -1
  Call reject('position')
  damaged = saved
  damaged%runtime = 'different runtime'
  Call reject('runtime')
  damaged = saved
  Deallocate(damaged%runtime)
  Call reject('missing runtime')
  damaged = saved
  damaged%word_bits = 2*storage_size(0)
  Call reject('word size')
  Call reject_length(k-1,'short vector')
  Call reject_length(k+1,'long vector')
  damaged = saved
  Deallocate(damaged%words)
  Call reject('missing vector')
  Call rng%seed(-1,137,group,id,ok)
  If (ok) Call fail('unknown generator seeded')
  Call rng%seed(RNG_FORTRAN,137,-1,id,ok)
  If (ok) Call fail('negative group seeded')
  Call check_live(3)
  Call other%seed(RNG_FORTRAN,137,group,id+1,ok)
  If (.not.ok) Call fail('second owner')
  Call other%install(saved,group,id,ok)
  If (ok .or. .not.other%owns(group,id+1)) Call fail('install into a swapped live handle')

  ! Retire a block of two decisions in order, even when both are rejected.
  Call rng%prepare(old)
  Call rng%prepare(next)
  If (old%value()/=draws(4) .or. next%value()/=draws(5)) Call fail('prepared values')
  If (old%offset()/=4 .or. next%offset()/=5) Call fail('prepared positions')
  Call rng%snapshot(after,ok)
  If (ok) Call fail('pending snapshot')
  Call rng%install(saved,group,id,ok)
  If (ok) Call fail('pending install')
  Call rng%seed(RNG_FORTRAN,137,group,id,ok)
  If (ok) Call fail('pending seed')
  If (rng%next(next) .or. .not.rng%next(old)) Call fail('pending order changed')
  Call rng%consume(old)
  Call rng%consume(next)
  Call check_live(5)
  Call rng%install(saved,group,id,ok)
  If (.not.ok) Call fail('valid install')
  Call check_live(1)
  value = rng%gaussian()
  Call check_gaussian(value)
  Call rng%prepare(current)
  If (rng%next(old)) Call fail('stale ticket after install at matching position')
  Call rng%consume(current,value)
  If (value/=draws(4)) Call fail('restored acceptance')
  choice = rng%choose(7,ok)
  If (.not.ok .or. choice/=nint(draws(5)*7+0.5d0)) Call fail('restored integer choice')
  Call check_live(5)

  ! The native vector is opaque, independent of the diagnostic event count.
  ! At most one more scalar is available. The Gaussian needs both or neither.
  saved%position = limit-1
  Call rng%install(saved,group,id,ok)
  If (.not.ok) Call fail('near-limit install')
  value = rng%gaussian(ok)
  If (ok) Call fail('partial Gaussian')
  choice = rng%choose(0,ok)
  If (ok) Call fail('empty range')
  Call check_limit(limit-1,1)
  Call rng%prepare(current,ok)
  If (.not.ok .or. current%offset()/=limit .or. current%value()/=draws(2)) Call fail('last event')
  Call rng%prepare(current,ok)
  If (ok .or. .not.rng%next(current)) Call fail('overflow destroyed pending event')
  Call rng%consume(current)
  value = rng%uniform(ok)
  If (ok) Call fail('uniform overflow')
  choice = rng%choose(7,ok)
  If (ok) Call fail('choice overflow')
  Call check_limit(limit,2)

  ! Fresh zero has different semantics. Check the original Analysis calls and
  ! the second fresh start after model draws against the same expanded seed.
  seed = 8752143
  Do i=1,k
     ! Independent signed 32-bit expansion, with no out-of-range conversion.
     seed = int(modulo(62089911_int64*seed+4349_int64+2_int64**31,2_int64**32)-2_int64**31)
     words(i) = seed
  Enddo
  Call random_seed(put=words)
  Call random_seed(get=reference(:,0))
  Do i=1,4
     Call random_number(draws(i))
     Call random_seed(get=reference(:,i))
  Enddo
  Call rng%seed(RNG_FORTRAN,0,group,id,ok)
  If (.not.ok) Call fail('fresh seed refused')
  Call check_live(0)
  value = rng%uniform()
  If (value/=draws(1)) Call fail('model draw')
  Call rng%fresh(0,group,id)
  Call check_live(0)
  Call Ranset([0])
  value = ranf_wrap()
  If (value/=draws(1)) Call fail('Analysis uniform')
  value = rang_wrap()
  Call check_gaussian(value)
  choice = nranf(7)
  If (choice/=nint(draws(4)*7+0.5d0)) Call fail('Analysis integer choice')
  Call Ranget(actual)
  If (any(actual/=reference(:,4))) Call fail('Analysis words')
  Write(*,*) 'PASS rng_state, corrupt states refused',refused,'native words',k
Contains
  ! The first handle has gone out of scope. Its retired ticket must never
  ! match a new decision with the same owner, position and ordinal.
  Subroutine previous_handle()
    Type(legacy_rng_t) :: previous
    Call previous%fresh(137,group,id)
    Call previous%prepare(old)
    Call previous%consume(old)
    Call previous%export(words)
    Call previous%snapshot(saved,ok)
    If (.not.ok) Call fail('previous handle snapshot')
  End Subroutine previous_handle

  Subroutine resume_elsewhere()
    Type(legacy_rng_t) :: resumed
    Call resumed%snapshot(after,ok)
    If (ok) Call fail('unbound snapshot')
    value = resumed%uniform(ok)
    If (ok) Call fail('unbound draw')
    Call resumed%install(saved,group,id+1,ok)
    If (ok .or. resumed%owns(group,id+1)) Call fail('wrong destination')
    Call resumed%install(saved,group,id,ok)
    If (.not.ok .or. resumed%position()/=1) Call fail('new handle continuation')
    Call resumed%export(actual)
    If (any(actual/=words)) Call fail('new handle words')
    Call resumed%prepare(current)
    If (resumed%next(old)) Call fail('stale ticket on a new handle')
    Call resumed%consume(current)
  End Subroutine resume_elsewhere

  ! Array section assignment can retain the original length (T364-1).
  ! Construct the malformed shape explicitly, including length zero for k=1.
  Subroutine reject_length(length,reason)
    Integer, intent(in) :: length
    Character(*), intent(in) :: reason
    Integer :: n
    damaged = saved
    Deallocate(damaged%words)
    Allocate(damaged%words(length))
    n = min(k,length)
    damaged%words(:) = 0
    damaged%words(:n) = saved%words(:n)
    If (size(damaged%words)/=length) Call fail('fixture length')
    Call reject(reason)
    Call rng%snapshot(damaged,ok)
    If (.not.ok .or. .not.damaged%valid(group,id)) Call fail('reused snapshot')
    If (damaged%position/=3 .or. any(damaged%words/=reference(:,3))) Call fail('resized snapshot')
  End Subroutine reject_length

  Subroutine reject(reason)
    Character(*), intent(in) :: reason
    If (damaged%valid(group,id)) Call fail('validated '//reason)
    ! An ambient state that no stream operation leaves behind (a stream draws ahead in batches).
    Call random_seed(put=reference(:,0))
    Call rng%install(damaged,group,id,ok)
    If (ok) Call fail('installed '//reason)
    Call random_seed(get=actual)
    If (any(actual/=reference(:,0))) Call fail('ambient state changed after '//reason)
    Call check_live(3)
    refused = refused+1
  End Subroutine reject

  Subroutine check_live(step)
    Integer, intent(in) :: step
    Call check_limit(int(step,int64),step)
  End Subroutine check_live

  Subroutine check_limit(position,step)
    Integer(int64), intent(in) :: position
    Integer, intent(in) :: step
    If (.not.rng%owns(group,id) .or. rng%position()/=position .or. .not.rng%idle()) Call fail('live metadata')
    Call rng%export(actual)
    If (any(actual/=reference(:,step))) Call fail('live words')
  End Subroutine check_limit

  Subroutine check_gaussian(x)
    Real(dp), intent(in) :: x
    Real(dp) :: expected
    expected = sqrt(-2.d0 * log(draws(2))) * cos(twopi*draws(3))
    If (.not.Is_finite(x) .or. .not.Is_finite(expected)) Call fail('Gaussian value')
    If (abs(x-expected)>16*epsilon(1.d0)*max(1.d0,abs(expected))) Call fail('Gaussian value')
  End Subroutine check_gaussian

  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program rng_state
