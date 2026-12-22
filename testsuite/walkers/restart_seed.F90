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

! Test tool of restart_sets.py (#373), not part of ALF.out: read a legacy run folder as ALF does and
! publish its walkers as a restart set. ALF.out itself writes sets only when it already continues one
! (and, later, with Philox), so a test needs this way to create the first one.
Program restart_seed
  Use qmc_init_mod, only: QMC_init
  Use qmc_walker_mod, only: qmc_walker_t
  Use restart_set_mod, only: Set_start, Set_publish_walkers
  Use comm_mod, only: comm_barrier, comm_world, comm_world_rank, comm_finalize
  Use iso_fortran_env, only: int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Type(qmc_walker_t), allocatable :: walkers(:)
  Integer :: nbins, unit
  Character(16) :: argument
  Integer(int64) :: request(8)
  Logical :: ok

  Call QMC_init(walkers,nbins)
  Call Set_start(0,walkers)
  ! 'miscount': one time-displaced pass more than the schedule of a run without bins has.
  Call get_command_argument(1,argument)
  If (argument=='miscount') walkers(1)%report%tau_count = walkers(1)%report%tau_count+1
  ! 'queued': a Philox draw handed out and not yet used, as a device window leaves it. Publication must stop.
  If (argument=='queued') then
     Call walkers(1)%rng%request(1,request,ok)
     If (ok) Call walkers(1)%rng%stage(request,[0.5d0],ok)
     If (.not.ok) Error stop 'cannot queue a draw'
  Endif
  If (argument=='next') then
     Call next_words()
  Else
     Call Set_publish_walkers(walkers,0)
  Endif
  ! Nothing was measured, so there is nothing to finalize but the run marker and MPI.
  Call comm_barrier(comm_world())
  If (comm_world_rank()==0) then
     Open(newunit=unit, file='RUNNING', status='unknown')
     Close(unit, status='delete')
  Endif
  Call comm_finalize()
Contains
  ! Read the installed handle before any sweep. The intrinsic reference uses
  ! just the independently decoded words supplied by the test in this copy.
  Subroutine next_words()
    Integer :: iw, j, count, file
    Integer, allocatable :: words(:)
    Integer(int64) :: raw(8), reference(8)
    Real(Kind=Kind(0.d0)) :: draw
    Character(32) :: owner
    Logical :: valid

    Call random_seed(size=count)
    Allocate(words(count))
    Do iw=1,size(walkers)
       Write(owner,'(i0)') walkers(iw)%logical_id
       If (walkers(iw)%rng%uses_philox()) then
          Call walkers(iw)%rng%raw(raw,valid)
          If (.not.valid) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Else
          Open(newunit=file,file='native-'//trim(owner),status='old',action='read')
          Read(file,*) words
          Close(file)
          Call random_seed(put=words)
          Do j=1,size(reference)
             Call random_number(draw)
             reference(j) = transfer(draw,0_int64)
          Enddo
          Do j=1,size(raw)
             draw = walkers(iw)%rng%uniform(valid)
             If (.not.valid) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
             raw(j) = transfer(draw,0_int64)
          Enddo
          If (any(raw/=reference)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Endif
       Open(newunit=file,file='next-'//trim(owner),status='new',action='write')
       Write(file,'(8(z16.16,1x))') raw
       Close(file)
    Enddo
  End Subroutine next_words
End Program restart_seed
