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

! Compare standalone starts to one complete, unpartitioned inventory.
! The independent checker generates the owners and checks the raw words.
Program philox_owners
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use Random_Wrap, only: legacy_rng_t, rng_state_t, RNG_FORTRAN, RNG_PHILOX, Seed_philox
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use comm_mod, only: comm_init, comm_finalize, comm_world, comm_world_size, comm_world_rank, &
       & comm_bcast, comm_sendrecv_replace
  !$ Use omp_lib, only: omp_get_num_threads, omp_get_thread_num
  Implicit none
  Integer, parameter :: n=8, draws=17, fields=14
  Integer(int64) :: seeds(n), groups(n), ids(n), cursor(fields,n)
  Integer :: rank, ranks, local, input, out, cases, trial, i, threads
  Character(32) :: mode, filename
  ! The test transports only small integers (at most uint32) through
  ! comm_mod's binary64 vector overload. The output files are traces.
  Real(Kind=Kind(0.d0)) :: packet(fields)

  Call get_command_argument(1,mode)
  rank = 0
  ranks = 1
  threads = 1
  If (mode=='mpi') then
     Call comm_init()
     rank = comm_world_rank()
     ranks = comm_world_size()
     If (ranks/=2) Call fail('expected two world ranks')
  Else if (mode=='threads') then
     !$ threads = 4
  Endif
  local = n/ranks
  Write(filename,'(a,i0)') 'rank-',rank
  Open(newunit=out,file=filename,status='replace',action='write')
  Open(newunit=input,file='owners',status='old',action='read')
  Read(input,*) cases
  If (rank==0) Call refusals()
  Do trial=1,cases
     Do i=1,n
        Read(input,*) seeds(i),groups(i),ids(i)
     Enddo
     If (rank==0) Call fresh_starts()
     If (ranks>1) then
        Do i=1,n
           If (rank==0) packet = real(cursor(:,i),kind(0.d0))
           Call comm_bcast(packet,comm_world())
           cursor(:,i) = int(packet,int64)
        Enddo
     Endif
     Call leg(2,rank)
     If (ranks>1) then
        ! Each rank sends its actual partial cursors to the other rank.
        Do i=1,local
           packet = real(cursor(:,rank*local+i),kind(0.d0))
           Call comm_sendrecv_replace(packet,1-rank,12,1-rank,12)
           cursor(:,(1-rank)*local+i) = int(packet,int64)
        Enddo
     Endif
     Call leg(4,ranks-1-rank)
  Enddo
  Close(input)
  Close(out)
  If (ranks>1) Call comm_finalize()

Contains

  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail

  Subroutine capture(stream,snapshot_words)
    Type(legacy_rng_t), intent(in) :: stream
    Integer(int64), intent(out) :: snapshot_words(:)
    Type(rng_state_t) :: state
    Logical :: ok
    Call stream%snapshot(state,ok)
    If (.not.ok .or. .not.allocated(state%philox)) Call fail('snapshot')
    If (.not.state%valid(state%parameter_group,state%logical_id)) Call fail('invalid snapshot')
    ! Mirror resume. Keep array components out of the typed constructor (T366-2).
    snapshot_words(1:7) = [integer(int64) :: state%state_version, state%algorithm, state%stream_version, &
         & state%parameter_group, state%logical_id, state%position, state%philox%rounds]
    snapshot_words(8:9) = state%philox%key
    snapshot_words(10:13) = state%philox%counter
    snapshot_words(14) = state%philox%p
  End Subroutine capture

  Subroutine fresh_starts()
    Type(legacy_rng_t), allocatable :: streams(:)
    Integer :: row
    Logical :: ok
    Do row=1,n
       Call standalone(row)
    Enddo
    Allocate(streams(n))
    Call Seed_philox(streams,seeds,groups,ids,ok)
    If (.not.ok) Call fail('fresh inventory')
    Do row=1,n
       Call capture(streams(row),cursor(:,row))
       Write(out,'(*(i0,1x))') trial,0,row,1,0,cursor(:,row)
    Enddo
  End Subroutine fresh_starts

  Subroutine standalone(row)
    Integer, intent(in) :: row
    Type(legacy_rng_t) :: stream
    Integer(int64) :: words(draws), snapshot_words(fields)
    Integer :: j
    Logical :: ok
    Call stream%seed(RNG_PHILOX,int(seeds(row)),int(groups(row)),int(ids(row)),ok)
    If (.not.ok) Call fail('standalone')
    Do j=1,draws
       Call stream%raw(words(j:j),ok)
       If (.not.ok) Call fail('scalar raw')
    Enddo
    Call capture(stream,snapshot_words)
    Write(out,'(*(i0,1x))') trial,1,row,1,0,snapshot_words,words
  End Subroutine standalone

  Subroutine leg(width,source)
    Integer, intent(in) :: width,source
    Integer :: first, lane, row, count(n), team(n), worker(n)
    Integer(int64) :: words(draws,n)
    Do first=1,local,width
       !$omp parallel do if(threads>1) num_threads(width) schedule(static,1) private(row)
       Do lane=first,first+width-1
          row = source*local+merge(lane,local+1-lane,width==2)
          team(row) = 1
          worker(row) = 0
          !$ team(row) = omp_get_num_threads()
          !$ worker(row) = omp_get_thread_num()
          count(row) = 4+mod(row-1,4)
          If (width==4) count(row) = draws-count(row)
          Call resume(row,words(:count(row),row))
       Enddo
       !$omp end parallel do
       Do lane=first,first+width-1
          row = source*local+merge(lane,local+1-lane,width==2)
          If (team(row)/=min(threads,width)) Call fail('wrong team size')
          Write(out,'(*(i0,1x))') trial,width,row,team(row),worker(row),cursor(:,row),words(:count(row),row)
       Enddo
    Enddo
  End Subroutine leg

  Subroutine resume(row,words)
    Integer, intent(in) :: row
    Integer(int64), intent(out) :: words(:)
    Type(legacy_rng_t) :: live
    Type(rng_state_t) :: state
    Logical :: ok
    Allocate(state%philox)
    state%state_version = int(cursor(1,row))
    state%algorithm = int(cursor(2,row))
    state%stream_version = int(cursor(3,row))
    state%parameter_group = int(cursor(4,row))
    state%logical_id = int(cursor(5,row))
    state%position = cursor(6,row)
    state%philox%rounds = int(cursor(7,row))
    state%philox%key = cursor(8:9,row)
    state%philox%counter = cursor(10:13,row)
    state%philox%p = int(cursor(14,row))
    Call live%install(state,int(groups(row)),int(ids(row)),ok)
    If (.not.ok .or. .not.live%owns(int(groups(row)),int(ids(row)))) Call fail('owner on restore')
    Call live%seed(RNG_PHILOX,int(seeds(row)),int(groups(row)),int(ids(row)),ok)
    If (ok) Call fail('reseed on continuation')
    Call live%raw(words,ok)
    If (.not.ok) Call fail('grouped raw')
    Call capture(live,cursor(:,row))
  End Subroutine resume

  Subroutine refusals()
    Integer(int64), parameter :: bound=2147483648_int64
    Integer(int64), parameter :: pairs(4)=0, unique(4)=[0_int64,1_int64,2_int64,3_int64]
    Integer(int64), parameter :: invalid(4)=[-1_int64,bound,2*bound+7,huge(0_int64)]
    Integer(int64) :: before(fields), after(fields), word(1), bad(4), x
    Type(legacy_rng_t) :: live(4)
    Type(rng_state_t) :: state
    Logical :: ok
    Integer :: j
    Call reject(pairs(:3),pairs,unique)
    Call reject(pairs,pairs(:3),unique)
    Call reject(pairs,pairs,unique(:3))
    Call reject(pairs,pairs,[unique(:3),0_int64])
    Call reject(unique,pairs,[unique(:3),0_int64])
    Call reject(unique,pairs,[0_int64,1_int64,1_int64,2_int64])
    ! Separate repeated owners by a pair differing in only one byte.
    Do j=0,30,5
       bad = [0_int64,ishft(1_int64,j),0_int64,3_int64]
       Call reject(unique,pairs,bad)
       Call reject(unique,bad,pairs)
    Enddo
    Do j=1,size(invalid)
       x = invalid(j)
       bad = unique
       bad(4) = x
       Call reject(pairs,pairs,bad)
       Call reject(pairs,bad,unique)
       If (x>=bound) Call reject(bad,pairs,unique)
    Enddo
    Call reject([unique(:3),-bound-1],pairs,unique)
    Call reject([unique(:3),-huge(0_int64)],pairs,unique)
    Call Seed_philox(live(:0),pairs(:0),pairs(:0),unique(:0),ok)
    If (ok) Call fail('empty inventory')
    Call Seed_philox(live(4:),pairs(4:),pairs(4:),unique(4:),ok)
    If (.not.ok) Call fail('last owner')
    Call live(4)%raw(word,ok)
    If (.not.ok) Call fail('last owner draw')
    Call capture(live(4),before)
    ! Seed and group zero, owner three, one raw word consumed in the first block.
    If (any(before/=[1,2,1,0,3,0,10,0,0,0,0,3,0,1])) Call fail('wrong initial owner snapshot')
    Call Seed_philox(live,pairs,pairs,unique,ok)
    If (ok) Call fail('rebound owner')
    Call capture(live(4),after)
    If (any(before/=after)) Call fail('overwrote live owner')
    Do j=1,3
       Call live(j)%snapshot(state,ok)
       If (ok) Call fail('installed before detecting bound destination')
    Enddo
    Call live(1)%seed(RNG_FORTRAN,123,0,0,ok)
    If (.not.ok) Call fail('native control')
    Call live(1)%seed(RNG_PHILOX,123,0,0,ok)
    If (ok) Call fail('changed live generator')
  End Subroutine refusals

  Subroutine reject(values,sets,owners)
    Integer(int64), intent(in) :: values(:),sets(:),owners(:)
    Type(legacy_rng_t) :: live(4)
    Type(rng_state_t) :: state
    Logical :: ok
    Integer :: j
    Call Seed_philox(live,values,sets,owners,ok)
    If (ok) Call fail('accepted malformed inventory')
    Do j=1,size(live)
       Call live(j)%snapshot(state,ok)
       If (ok) Call fail('partial installation')
       ! A damaged cursor could also refuse a snapshot. Verify that every
       ! destination can still be bound for its first and only time.
       Call live(j)%seed(RNG_PHILOX,0,0,j-1,ok)
       If (.not.ok) Call fail('partial installation left unusable handle')
    Enddo
  End Subroutine reject
End Program philox_owners
