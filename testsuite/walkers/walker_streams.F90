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

! Direct scalar intrinsic reference, independent of lane order, with two distinct ID namespaces.
Program walker_streams
  Use iso_fortran_env, only: int64
  Use Natural_Constants, only: twopi
  Use Random_Wrap, only: legacy_rng_t, legacy_draw_t
  Use field_state_mod, only: field_view_t, Fields_views_valid, Fields, Fields_init
  Implicit none
  Integer, parameter :: dp = Kind(0.d0), nw = 4, steps = 96
  Integer, parameter :: seeds(nw) = [0,4513,78521,743], owners(nw) = [0,1,1,0], groups(nw) = [0,0,1,1]
  Type(legacy_rng_t), allocatable, target :: rng(:)
  Type(legacy_draw_t), allocatable :: proposal(:)
  Type(legacy_draw_t) :: next
  Type(Fields), allocatable, target :: sigma(:)
  Type(field_view_t), allocatable :: lanes(:)
  Integer, allocatable :: words(:), reference(:,:,:), actual(:)
  Real(dp) :: expected(4,steps,nw), observed(4,nw), a, b, skip
  Integer :: k, w, i, j, t, lane, schedule, accepted, rejected, skipped
  Integer(int64) :: used(nw)
  Logical :: take(steps,nw)
  Call random_seed(size=k)
  Allocate(rng(nw),sigma(nw),proposal(nw),lanes(nw))
  Allocate(words(k),actual(k),reference(k,steps,nw))
  expected = 0.d0
  Do w=1,nw
     ! Simulate uninterrupted, with one seed per stream and no saves between scalar draws.
     j = seeds(w)
     If (j == 0) j = 8752143
     Do i=1,k
        If (i /= 1 .or. seeds(w) == 0) j = int(62089911_int64*j + 4349_int64)
        words(i) = j
     Enddo
     Call random_seed(put=words)
     Do t=1,steps
        Call random_number(expected(1,t,w))
        Call random_number(a)
        Call random_number(b)
        expected(2,t,w) = sqrt(-2.d0 * log(a)) * cos(twopi*b)
        Call random_number(expected(3,t,w))
        take(t,w) = expected(3,t,w) < 0.6d0
        If (take(t,w)) Call random_number(expected(4,t,w))
        Call random_seed(get=reference(:,t,w))
     Enddo
  Enddo
  accepted = count(take .and. expected(4,:,:) < 0.5d0)
  rejected = count(take) - accepted
  skipped = count(.not. take)
  If (min(accepted,rejected,skipped)==0) Call fail('uncovered decision')
  Do schedule=1,2
     used = 0
     Do w=1,nw
        Call rng(w)%fresh(seeds(w),groups(w),owners(w))
        lanes(w) = field_view_t(sigma(w),rng(w),owners(w),parameter_group=groups(w))
     Enddo
     If (.not. Fields_views_valid(lanes,nw,.true.)) Call fail('valid streams refused')
     lanes(4)%rng => rng(1)
     If (Fields_views_valid(lanes,nw,.true.)) Call fail('reused stream escaped')
     lanes(4) = lanes(1)
     If (Fields_views_valid(lanes,nw,.true.)) Call fail('duplicate owner escaped')
     lanes(4) = field_view_t(sigma(4),rng(4),owners(4),parameter_group=groups(4))
     Do t=1,steps
        observed = 0.d0
        !$omp parallel do if(schedule==2) private(w) schedule(static,1)
        Do lane=1,nw
           w = 1+mod(lane+t-1,nw)
           If (schedule==2) w = nw+1-w
           observed(1,w) = rng(w)%uniform()
           observed(2,w) = rng(w)%gaussian()
           observed(3,w) = rng(w)%uniform()
           If (observed(3,w) < 0.6d0) Call rng(w)%prepare(proposal(w))
        Enddo
        !$omp end parallel do
        Do w=nw,1,-1
           used(w) = used(w)+4
           If (take(t,w)) then
              used(w) = used(w)+1
              If (rng(1+mod(w,nw))%next(proposal(w))) Call fail('foreign ticket')
              If (rng(w)%idle()) Call fail('pending acceptance lost')
              Call rng(w)%consume(proposal(w),observed(4,w))
              If (rng(w)%next(proposal(w))) Call fail('duplicate draw')
           Endif
           If (any(observed([1,3,4],w)/=expected([1,3,4],t,w))) Call fail('wrong uniform')
           If (abs(observed(2,w)-expected(2,t,w)) > 16*epsilon(1.d0)*max(1.d0,abs(expected(2,t,w)))) &
                & Call fail('wrong Gaussian')
           If (rng(w)%position()/=used(w)) Call fail('consumption')
           Call rng(w)%export(actual)
           If (any(actual /= reference(:,t,w))) Call fail('state words')
           If (t==steps/2) then
              Call rng(w)%restore(actual,groups(w),owners(w))
              used(w) = 0
           Endif
        Enddo
     Enddo
  Enddo
  Call field_draws()
  Call rng(1)%prepare(proposal(1))
  Call rng(1)%prepare(next)
  If (rng(1)%next(next)) Call fail('out-of-order acceptance')
  Call rng(1)%consume(proposal(1))
  Call rng(1)%consume(next)
  If (.not. rng(1)%idle()) Call fail('unfinished acceptance')
  ! The first pending draw after a new restore has the same ordinal, but
  ! an old generation must never become consumable again.
  Call rng(1)%export(words)
  Call rng(1)%restore(words,groups(1),owners(1))
  Call rng(1)%prepare(proposal(1))
  Call rng(1)%consume(proposal(1))
  Call rng(1)%restore(words,groups(1),owners(1))
  Call rng(1)%prepare(next)
  If (rng(1)%next(proposal(1))) Call fail('stale acceptance')
  Call rng(1)%consume(next)
  ! A copied vector can still carry the right identity. Check the same
  ! reference used for every scheduled step, including an extra draw.
  Call rng(2)%restore(reference(:,steps,3),groups(2),owners(2))
  Call rng(2)%export(actual)
  If (all(actual==reference(:,steps,2))) Call fail('reused state escaped')
  Call rng(2)%restore(reference(:,steps,2),groups(2),owners(2))
  skip = rng(2)%uniform()
  Call rng(2)%export(actual)
  If (all(actual==reference(:,steps,2))) Call fail('extra consumption escaped')
  Write(*,*) 'PASS walker_streams per schedule accepted rejected skipped',accepted,rejected,skipped
Contains
  Subroutine fail(reason)
    Use iso_fortran_env, only: error_unit
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
  ! Flip both parts in the legacy order. An Ising sign flip consumes nothing.
  Subroutine field_draws()
    Use iso_fortran_env, only: error_unit
    Integer, parameter :: alternatives(3) = [2,-2,-1]
    Integer, parameter :: samples = 32
    Integer :: step, choice
    Integer, allocatable :: field_state(:,:)
    Integer(int64) :: initial
    Real(dp) :: selector, drift
    Complex(dp) :: hs, expected_field(samples)
    Type(Fields) :: f
    Call Fields_init(1.d0)
    Call f%make(2,1)
    f%local_type = [1,4]
    f%local_protocol(2) = 2
    f%f = (1.d0,0.d0)
    ! Generate the entire reference before the adapter touches the intrinsic again.
    Allocate(field_state(k,samples))
    Call rng(1)%export(words)
    initial = rng(1)%position()
    Call random_seed(put=words)
    Do step=1,samples
       Call random_number(selector)
       Call random_number(drift)
       Call random_seed(get=field_state(:,step))
       choice = max(1,min(3,nint(3*selector+0.5d0)))
       expected_field(step) = cmplx(real(alternatives(choice),dp),drift-0.5d0,dp)
    Enddo
    Do step=1,samples
       hs = f%flip(1,1,rng(1))
       If (hs/=(-1.d0,0.d0)) Call fail('Ising flip')
       If (rng(1)%position()/=initial+2*(step-1)) Call fail('unexpected Ising draw')
       hs = f%flip(2,1,rng(1))
       Call rng(1)%export(words)
       If (rng(1)%position()/=initial+2*step) Call fail('wrong two-component draw count')
       If (any(field_state(:,step)/=words)) Call fail('unexpected field draw')
       If (hs/=expected_field(step)) then
          Write(error_unit,*) 'step',step,' field',hs,' expected',expected_field(step)
          Call fail('two-component draw order')
       Endif
    Enddo
  End Subroutine field_draws
End Program walker_streams
