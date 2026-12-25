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

! Direct intrinsic reference with permuted walker order, skipped proposals and forced decisions.
Program walker_events
  Use iso_fortran_env, only: error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Random_Wrap, only: legacy_rng_t, legacy_draw_t
  Use walker_report_mod, only: walker_report_t, control_stats_t, decision_event_t, Event_follows, Writes_complete
  Use replay_mod, only: Replay_init, Replay_decision, Replay_force, Replay_flush, Replay_finish
  Use Trace_updates_mod, only: Trace_update_write, Trace_finish, MOVE_LOCAL
  Use debug_config_mod, only: Debug_load
  Use Control, only: Control_upgrade, Control_upgrade_eff, Control_summary
  Implicit none
  Integer, parameter :: dp = Kind(0.d0), steps=16, nw=2
  Integer :: k, j, lane, t, u, s, event(steps,nw), used(steps,nw), n(nw), i, ios, phase(2)
  Integer :: code, own, nt, vertex, took, order(2), expected(2), id, group, index_, seen(2)
  Integer, allocatable :: words(:), seed(:,:), state(:,:,:)
  Real(dp) :: gate, actual, raw(steps,nw), weight(steps,nw), w, r, re, im, pre, pim
  Logical :: take(steps,nw), proposed(steps,nw), device, natural
  Type(legacy_rng_t), allocatable :: rng(:)
  Type(legacy_draw_t) :: ticket
  Type(walker_report_t), allocatable :: reports(:)
  Type(control_stats_t) :: summary
  Type(decision_event_t) :: planted
  Character(1) :: identity
  Character(12) :: move
  Character(*), parameter :: nl = new_line('a')

  Call random_seed(size=k)
  Allocate(words(k),seed(k,nw),state(k,steps,nw),rng(nw),reports(nw))
  Call Debug_load('&DEBUG'//nl//'replay = "replay"'//nl//'/'//nl,'walker event probe')
  n = 0
  take = .false.
  Do i=1,nw
     seed(:,i) = [(101*i+37*j,j=1,k)]
     Call random_seed(put=seed(:,i))
     Write(identity,'(I1)') i-1
     Open(newunit=u,file='replay_decisions_walker_'//identity//'.txt',status='replace',action='write')
     Do t=1,steps
        event(t,i) = 1+mod(t+2*i,6)
        Call random_number(gate)
        proposed(t,i) = mod(t+i,4)/=0
        If (proposed(t,i)) then
           Call random_number(raw(t,i))
           weight(t,i) = merge(0.25d0,0.75d0,mod(t*i,3)==0)
           take(t,i) = mod(t+2*i,5)<2
           n(i) = n(i)+1
           Write(u,'(I0,1X,I1,1X,ES24.16)') event(t,i),merge(1,0,take(t,i)),weight(t,i)
        Endif
        used(t,i) = t+n(i)
        Call random_seed(get=state(:,t,i))
     Enddo
     Close(u)
     Call rng(i)%restore(seed(:,i),0,i-1)
  Enddo
  Call Replay_init(reports,[0,0],[0,1])
  Open(newunit=u,file='trace_updates.txt',status='replace',action='write')
  Close(u)
  expected = 0
  phase = 1
  Do t=1,steps
     order = [1,2]
     If (mod(t,2)==0) order=[2,1]
     Do lane=1,nw
        i = order(lane)
        gate = rng(i)%uniform()
        If (proposed(t,i)) then
           expected(i) = expected(i)+1
           device = mod(t+i,3)==0
           Call rng(i)%prepare(ticket)
           r = ticket%value()
           If (r /= raw(t,i)) Call fail('wrong prepared draw')
           w = weight(t,i)
           If (device) then
              Call Replay_force(reports(i),event(t,i),r,ticket%offset())
           Else
              Call Replay_decision(reports(i),event(t,i),w,r,ticket%offset())
           Endif
           Call rng(i)%consume(ticket)
           If ((w>r) .neqv. take(t,i)) Call fail('forced decision')
           natural=w>raw(t,i)
           Associate (last=>reports(i)%last)
              If (last%logical_id/=i-1 .or. last%ordinal/=expected(i)) Call fail('cursor')
              If (last%site/=event(t,i) .or. last%position/=used(t,i)) Call fail('event boundary')
              If (last%draw/=raw(t,i) .or. last%forced/=merge(1,0,take(t,i))) Call fail('raw draw')
              If (device) then
                 If (last%natural/=-1 .or. last%weight/=-1.d0) Call fail('device sentinel')
              Else
                 If (last%natural/=merge(1,0,natural) .or. last%weight/=w) Call fail('unforced decision')
              Endif
           End Associate
           If (w>r) phase(i) = -phase(i)
           Call Control_upgrade(reports(i)%stats,w>r)
           Call Control_upgrade_eff(reports(i)%stats,w>r)
           Call Trace_update_write(reports(i),MOVE_LOCAL,t,i,cmplx(phase(i),0,dp),w,raw(t,i),w>r,cmplx(0,phase(i),dp))
        Else
           Call Control_upgrade_eff(reports(i)%stats,.false.)
        Endif
        Call rng(i)%export(words)
        If (any(words/=state(:,t,i)) .or. rng(i)%position()/=used(t,i)) Call fail('state words or position')
     Enddo
     If (mod(t,steps/2)==0) then
        Call Replay_flush(reports)
        Call Control_summary(reports(2:1:-1),summary)
        If (summary%NC_up/=sum(expected) .or. summary%NC_eff_up/=2*t) Call fail('pooled attempts')
        Do i=1,nw
           j=count(take(:t,i).and.proposed(:t,i))
           If (reports(i)%stats%ACC_up/=j .or. phase(i)/=(-1)**j) Call fail('accepted phase')
           If (reports(i)%stats%NC_up/=expected(i) .or. reports(i)%stats%NC_eff_up/=t) Call fail('per-ID attempts')
        Enddo
        If (summary%ACC_up/=count(take(:t,:).and.proposed(:t,:))) Call fail('pooled accepts')
     Endif
  Enddo
  planted=reports(1)%last
  If (Event_follows(reports(1),planted)) Call fail('duplicate event')
  planted%ordinal = planted%ordinal+1
  planted%position = planted%position+1
  If (.not.Event_follows(reports(1),planted)) Call fail('next event')
  If (Event_follows(reports(2),planted)) Call fail('swapped event')
  planted%ordinal=planted%ordinal+1
  If (Event_follows(reports(1),planted)) Call fail('missing event')
  reports(1)%written = reports(1)%written-1
  If (Writes_complete(reports(1))) Call fail('lost decision')
  reports(1)%written = reports(1)%written+1
  reports(1)%trace_written = reports(1)%trace_written+1
  If (Writes_complete(reports(1))) Call fail('double trace')
  reports(1)%trace_written = reports(1)%trace_written-1
  Call Replay_finish(reports)
  Call Trace_finish(reports)
  Do i=1,nw
     If (.not.Writes_complete(reports(i))) Call fail('finalization')
     Write(identity,'(I1)') i-1
     Open(newunit=u,file='replay_check_walker_'//identity//'.txt',status='old',action='read')
     Do t=1,steps
        If (.not.proposed(t,i)) cycle
        Read(u,*,iostat=ios) s,code,own,actual
        If (ios/=0) Call fail('missing check row')
        If (s/=event(t,i) .or. code/=merge(1,0,take(t,i))) Call fail('check order')
        If (mod(t+i,3)==0) then
           If (own/=-1 .or. actual/=-1.d0) Call fail('saved device sentinel')
        Else
           If (own/=merge(1,0,weight(t,i)>raw(t,i)) .or. actual/=weight(t,i)) Call fail('saved weight')
        Endif
     Enddo
     Read(u,*,iostat=ios) s
     If (.not.is_iostat_end(ios)) Call fail('extra check')
     Close(u)
  Enddo
  phase=1
  seen=0
  Open(newunit=u,file='trace_updates.txt',status='old',action='read')
  Do t=1,steps
     order=[1,2]
     If (mod(t,2)==0) order=[2,1]
     Do lane=1,nw
        i=order(lane)
        If (.not.proposed(t,i)) cycle
        If (take(t,i)) phase(i)=-phase(i)
        seen(i)=seen(i)+1
        Read(u,*,iostat=ios) id,group,index_,move,nt,vertex,re,im,w,r,took,pre,pim
        If (ios/=0) Call fail('missing trace row')
        If (nt/=t .or. vertex/=i .or. re/=phase(i) .or. im/=0.d0) Call fail('trace order or phase')
        If (id/=i-1 .or. group/=0 .or. index_/=seen(i) .or. move/='local') Call fail('trace owner or kind')
        If (pre/=0.d0 .or. pim/=phase(i)) Call fail('trace phase after the decision')
        If (w/=weight(t,i) .or. r/=raw(t,i) .or. took/=merge(1,0,take(t,i))) Call fail('trace payload')
     Enddo
  Enddo
  Read(u,*,iostat=ios) s
  If (.not.is_iostat_end(ios)) Call fail('extra trace row')
  Close(u)
  Write(*,*) 'PASS walker_events attempted, accepted',summary%NC_up,summary%ACC_up
Contains
  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program walker_events
