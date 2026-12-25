!  Copyright (C) 2026 The ALF project
!
!  This file is part of the ALF project.
!
!  The ALF project is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  The ALF project is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with ALF.  If not, see http://www.gnu.org/licenses/.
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
!

!> @brief Record or force decisions without drawing from the walker a second time.
!> @details The rank owns units, one pair of files per logical walker when there are
!> several. The legacy one-walker suffix and columns stay unchanged. A replay event
!> belongs to the scalar draw that supplied the decision, even in a device queue.
Module replay_mod
  Use iso_fortran_env, only: int64, error_unit
  Use walker_report_mod, only: walker_report_t, control_stats_t, decision_event_t, trace_event_t, Event_follows, Writes_complete
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
  Implicit none
  Private
  Public :: replay_mode, Replay_init, Replay_decision, Replay_force, Replay_flush, Replay_finish
  Public :: REPLAY_LOCAL, REPLAY_MALA_SEQ, REPLAY_MALA_GTAU, REPLAY_TEMPER, REPLAY_GLOBAL, REPLAY_HMC
  Integer, parameter :: REPLAY_LOCAL = 1, REPLAY_MALA_SEQ = 2, REPLAY_MALA_GTAU = 3, REPLAY_TEMPER = 4, &
       &                REPLAY_GLOBAL = 5, REPLAY_HMC = 6

  ! Only setup reads the debug configuration. Decision producers never change it.
  Integer, protected :: replay_mode = 0
  Type :: rank_file_t
     Integer :: parameter_group = -1, logical_id = -1
     Integer :: decisions = -1, checks = -1
     Integer(int64) :: rows = 0
  End Type rank_file_t
  Type(rank_file_t), allocatable :: files(:)
  Integer :: first_id

Contains

  Subroutine Replay_error(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,'(A)') 'replay: '//trim(reason)
    Flush(error_unit)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine Replay_error

  !> @brief Set up a rank's file ownership and its independent decision cursors.
  Subroutine Replay_init(reports, groups, ids)
    Use comm_mod, only: comm_world_rank, comm_world_size
    Use debug_config_mod, only: Debug_get
    Use config_text_mod, only: CFG_VLEN
    Type(walker_report_t), intent(inout) :: reports(:)
    Integer, intent(in) :: groups(:), ids(:)
    Character(len=CFG_VLEN) :: value
    Character(len=64) :: suffix, rank
    Integer :: i, slot, st
    Logical :: exists

    If (allocated(files)) Call Replay_error('files still active')
    If (size(reports)==0 .or. size(reports)/=size(ids) .or. size(ids)/=size(groups)) Call Replay_error('invalid owners')
    If (any(groups/=groups(1)) .or. groups(1)<0 .or. minval(ids)<0) Call Replay_error('invalid identity')
    ! Fresh cursors; the progress of a continued run (#373) stays.
    Do i = 1, size(reports)
       ! stats, last and trace are named for amdflang 23.0.0git (KNOWN_ISSUES AF1).
       reports(i) = walker_report_t(stats=control_stats_t(), last=decision_event_t(), trace=trace_event_t(), &
            & bins=reports(i)%bins, sweeps=reports(i)%sweeps, &
            & equal_count=reports(i)%equal_count, tau_count=reports(i)%tau_count)
    Enddo
    reports%parameter_group = groups
    reports%logical_id = ids
    replay_mode = 0
    If (.not.Debug_get('replay',value)) return
    Select case(trim(value))
    Case ('record')
       replay_mode = 1
    Case ('replay')
       replay_mode = 2
    Case default
       Call Replay_error('expected record or replay')
    End Select
    first_id = minval(ids)
    rank = ''
    If (comm_world_size()>1) Write(rank,'(A,I0)') '_',comm_world_rank()
    Allocate(files(size(ids)),stat=st)
    If (st/=0) Call Replay_error('cannot allocate file directory')
    Do i=1,size(ids)
       slot = ids(i)-first_id+1
       If (slot<1 .or. slot>size(files)) Call Replay_error('missing local identity')
       Associate (f => files(slot))
          If (f%logical_id>=0) Call Replay_error('duplicate identity')
          f%logical_id = ids(i)
          f%parameter_group = groups(i)
          suffix = rank
          If (size(ids)>1) Write(suffix,'(A,A,I0)') trim(rank),'_walker_',ids(i)
          If (replay_mode==1) then
             Open(newunit=f%decisions,file='replay_decisions'//trim(suffix)//'.txt',status='replace',action='write',iostat=st)
             If (st/=0) Call Replay_error('cannot create decision file '//trim(suffix))
          Else
             ! A legacy run with no decisions may have no file. The first request will require it.
             Inquire(file='replay_decisions'//trim(suffix)//'.txt',exist=exists)
             If (exists) then
                Open(newunit=f%decisions,file='replay_decisions'//trim(suffix)//'.txt',status='old',action='read',iostat=st)
                If (st/=0) Call Replay_error('cannot open decision file '//trim(suffix))
             Endif
             Open(newunit=f%checks,file='replay_check'//trim(suffix)//'.txt',status='replace',action='write',iostat=st)
             If (st/=0) Call Replay_error('cannot create check file '//trim(suffix))
          Endif
       End Associate
    Enddo
  End Subroutine Replay_init

  Integer Function File_slot(report)
    Type(walker_report_t), intent(in) :: report
    Integer :: slot
    If (.not.allocated(files)) Call Replay_error('rank files are closed')
    slot = report%logical_id-first_id+1
    If (slot<1 .or. slot>size(files)) Call Replay_error('nonlocal decision')
    If (files(slot)%parameter_group/=report%parameter_group .or. files(slot)%logical_id/=report%logical_id) &
         & Call Replay_error('wrong owner')
    If (files(slot)%rows/=report%written) Call Replay_error('wrong decision cursor')
    File_slot = slot
  End Function File_slot

  ! The legacy writer uses ES24.16. List-directed input alone accepts a
  ! truncated exponent (E+0 instead of E+00) or even a missing exponent.
  ! With three exponent digits Fortran may omit the E, e.g. 1.0...+100.
  Pure Logical Function Complete_weight(token)
    Character(*), intent(in) :: token
    Character(*), parameter :: digits='0123456789'
    Integer :: a, e

    Complete_weight=.false.
    If (len(token)<22) return
    a=1
    If (index('+-',token(1:1))>0) a=2
    If (len(token)/=a+21) return
    If (index(digits,token(a:a))==0 .or. token(a+1:a+1)/='.') return
    If (verify(token(a+2:a+17),digits)/=0) return
    e=a+18
    If (index('eEdD',token(e:e))>0) e=e+1
    If (index('+-',token(e:e))==0) return
    Complete_weight=verify(token(e+1:),digits)==0
  End Function Complete_weight

  ! Read a single bounded physical row. List-directed external READ would borrow
  ! fields from the next row and accept nulls, repetition, slash or trailing fields.
  Integer Function Next_toggle(unit,site)
    Integer, intent(in) :: unit, site
    Character(len=256) :: line
    Integer :: st, n, k, nfields, record_site, toggle
    Real(Kind=Kind(0.d0)) :: weight
    Logical :: in_field

    If (unit==-1) Call Replay_error('missing replay_decisions file')
    Read(unit,'(A)',advance='no',iostat=st,size=n) line
    If (.not.is_iostat_eor(st)) Call Replay_error('decisions out of sync, missing or overlong row')
    nfields = 0
    in_field = .false.
    Do k=1,n
       If (line(k:k)==achar(9)) line(k:k)=' '
       If (line(k:k)/=' ' .and. .not.in_field) nfields=nfields+1
       in_field = line(k:k)/=' '
    Enddo
    If (nfields/=3 .or. verify(line(:n),'0123456789.+-eEdD ')/=0) Call Replay_error('invalid decision row')
    k=index(trim(line(:n)),' ',back=.true.)+1
    If (.not.Complete_weight(trim(line(k:n)))) Call Replay_error('incomplete recorded weight')
    Read(line(:n),*,iostat=st) record_site,toggle,weight
    If (st/=0) Call Replay_error('invalid decision payload')
    If (record_site/=site) Call Replay_error('decisions out of sync, wrong site')
    If (toggle/=0 .and. toggle/=1) Call Replay_error('nonbinary decision')
    If (.not.Is_finite(weight)) Call Replay_error('nonfinite recorded weight')
    Next_toggle = toggle
  End Function Next_toggle

  !> @brief Submit one acceptance comparison and preserve its unforced weight and draw.
  Subroutine Replay_decision(report,site,weight,r,position)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: site
    Real(Kind=Kind(0.d0)), intent(in) :: weight
    Real(Kind=Kind(0.d0)), intent(inout) :: r
    Integer(int64), intent(in) :: position
    Call Submit(report,site,r,position,weight)
  End Subroutine Replay_decision

  !> @brief Force a prepared device comparison whose weight stays on the device.
  Subroutine Replay_force(report,site,r,position)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: site
    Real(Kind=Kind(0.d0)), intent(inout) :: r
    Integer(int64), intent(in) :: position
    Call Submit(report,site,r,position)
  End Subroutine Replay_force

  Subroutine Submit(report,site,r,position,weight)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: site
    Real(Kind=Kind(0.d0)), intent(inout) :: r
    Integer(int64), intent(in) :: position
    Real(Kind=Kind(0.d0)), optional, intent(in) :: weight
    Type(decision_event_t) :: event

    If (replay_mode==0) return
    event%parameter_group = report%parameter_group
    event%logical_id = report%logical_id
    event%site = site
    event%draw = r
    event%ordinal = report%last%ordinal+1
    event%position = position
    If (present(weight)) then
       event%weight = weight
       event%natural = merge(1,0,weight>r)
    Else if (replay_mode==1) then
       Call Replay_error('decisions are taken on the device here, record on the host')
    Endif
    If (.not.Event_follows(report,event)) Call Replay_error('swapped, duplicate or out-of-order decision')
    Call Transfer_event(report,event)
    If (replay_mode==2) r=merge(-huge(0.d0),huge(0.d0),event%forced==1)
    report%last = event
    report%written = event%ordinal
  End Subroutine Submit

  ! The rank owns file operations. A caller has exclusive use of its own report.
  Subroutine Transfer_event(report,event)
    Type(walker_report_t), intent(in) :: report
    Type(decision_event_t), intent(inout) :: event
    Integer :: slot,st
    slot = File_slot(report)
    Associate (f => files(slot))
       If (replay_mode==1) then
          event%forced = event%natural
          Write(f%decisions,'(I0,1X,I1,1X,ES24.16)',iostat=st) event%site,event%natural,event%weight
       Else
          event%forced = Next_toggle(f%decisions,event%site)
          If (event%natural<0) then
             Write(f%checks,'(I0,1X,I1,1X,A)',iostat=st) event%site,event%forced,'-1 -1'
          Else
             Write(f%checks,'(I0,1X,I1,1X,I1,1X,ES24.16)',iostat=st) event%site,event%forced,event%natural,event%weight
          Endif
       Endif
       If (st/=0) Call Replay_error('decision write failed')
       f%rows = f%rows+1
    End Associate
  End Subroutine Transfer_event

  !> @brief Flush each writer once at the bin boundary, checking every owner.
  Subroutine Replay_flush(reports)
    Type(walker_report_t), intent(in) :: reports(:)
    Integer :: i,slot,st
    Logical :: seen(size(reports))
    If (.not.allocated(files)) return
    seen=.false.
    If (size(reports)/=size(files)) Call Replay_error('missing walker at flush')
    Do i=1,size(reports)
       If (.not.Writes_complete(reports(i))) Call Replay_error('incomplete write')
       slot=File_slot(reports(i))
       If (seen(slot)) Call Replay_error('duplicate walker at flush')
       seen(slot)=.true.
       If (replay_mode==1) then
          Flush(files(slot)%decisions,iostat=st)
       Else
          Flush(files(slot)%checks,iostat=st)
       Endif
       If (st/=0) Call Replay_error('flush failed')
    Enddo
  End Subroutine Replay_flush

  !> @brief Verify complete consumption and close all rank-owned files before reporting success.
  Subroutine Replay_finish(reports)
    Type(walker_report_t), intent(in) :: reports(:)
    Integer :: i, st
    Character :: unused
    If (.not.allocated(files)) return
    Call Replay_flush(reports)
    Do i=1,size(files)
       Associate (f => files(i))
          If (replay_mode==2) then
             If (f%decisions/=-1) then
                Read(f%decisions,'(A)',advance='no',iostat=st) unused
                If (.not.is_iostat_end(st)) Call Replay_error('decisions out of sync, unconsumed row')
             Endif
             Close(f%checks,iostat=st)
             If (st/=0) Call Replay_error('close check file failed')
          Endif
          If (f%decisions/=-1) then
             Close(f%decisions,iostat=st)
             If (st/=0) Call Replay_error('close decision file failed')
          Endif
       End Associate
    Enddo
    Deallocate(files)
  End Subroutine Replay_finish
End Module replay_mod
