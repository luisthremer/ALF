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

!> @brief
!> Record and replay of the Metropolis decisions of a run (replay test, seam S2).
!> @details
!> Switch: `replay = "record" | "replay"` of the debug namelist (debug build only, ticket #17), read at the first decision.
!> Unset (and in every production build): replay_mode = 0 and the callers skip this module (one integer test per decision).
!> Every decision site draws its random number r as before and then, if replay_mode /= 0, calls
!>   Replay_decision(site, Weight, r)  before the test "Weight > r" (host and device paths with the weight on the host), or
!>   Replay_force(site, r)             where the test runs on the device (vertex blocks: the weight is not on the host).
!> record: one line "site toggle weight" per decision to replay_decisions.txt (replay_decisions_<rank>.txt with more than
!>         one MPI rank); r is not changed.
!> replay: the next line of that file is read; r becomes -huge (accept) or +huge (reject), so the caller takes the recorded
!>         decision; "site forced own weight" goes to replay_check[_<rank>].txt (own = -1, weight = -1 for Replay_force).
!>         A different site or the end of the file stops the run (decisions out of sync).
!> The random numbers are drawn as without replay, so the stream stays aligned.  Sites: 1 local update (Upgrade2, every
!> variant of the slot local_update; device site_update and vertex blocks), 2 sequential MALA, 3 global tau MALA, 4 tempering exchange,
!> 5 global move, 6 HMC / global MALA.
module replay_mod
   implicit none
   private
   public :: replay_mode, Replay_decision, Replay_force, Replay_on, Replay_group_read, Replay_group_check
   public :: REPLAY_LOCAL, REPLAY_MALA_SEQ, REPLAY_MALA_GTAU, REPLAY_TEMPER, REPLAY_GLOBAL, REPLAY_HMC

   integer, parameter :: REPLAY_LOCAL = 1, REPLAY_MALA_SEQ = 2, REPLAY_MALA_GTAU = 3, REPLAY_TEMPER = 4, &
        &                REPLAY_GLOBAL = 5, REPLAY_HMC = 6
   !> -1 not read yet, 0 off, 1 record, 2 replay
   integer, protected :: replay_mode = -1
   integer :: dec_unit = -1, chk_unit = -1

contains

   !> Reads `replay` of the debug namelist and opens the files of the mode.
   subroutine Replay_init()
      use iso_fortran_env, only: error_unit
      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      use comm_mod, only: comm_world_rank, comm_world_size
      use debug_config_mod, only: Debug_get
      use config_text_mod, only: CFG_VLEN
      character(len=CFG_VLEN) :: v
      character(len=64) :: suffix
      integer :: st

      suffix = ''
      if (comm_world_size() > 1) write(suffix, '(A,I0)') '_', comm_world_rank()
      replay_mode = 0
      if (.not. Debug_get('replay', v)) return     ! debug namelist (debug build only); the value is checked at start-up
      select case (trim(v))
      case ('record')
         replay_mode = 1
         open(newunit=dec_unit, file='replay_decisions'//trim(suffix)//'.txt', status='replace', action='write')
      case ('replay')
         replay_mode = 2
         open(newunit=dec_unit, file='replay_decisions'//trim(suffix)//'.txt', status='old', action='read', iostat=st)
         if (st /= 0) then
            write(error_unit,*) 'replay = replay: no replay_decisions'//trim(suffix)//'.txt in the working directory'
            call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
         endif
         open(newunit=chk_unit, file='replay_check'//trim(suffix)//'.txt', status='replace', action='write')
      case default
         write(error_unit,*) 'replay = '//trim(v)//' invalid (record or replay)'
         call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      end select
   end subroutine Replay_init

   !> .true. if the run records or replays decisions (reads the setting if that has not happened yet).
   logical function Replay_on()
      if (replay_mode < 0) call Replay_init()
      Replay_on = (replay_mode /= 0)
   end function Replay_on

   !> Next recorded decision (replay mode); stops the run if the file ends or names another site.
   logical function next_toggle(site)
      use iso_fortran_env, only: error_unit
      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      integer, intent(in) :: site
      integer :: s, t, st
      real(kind=kind(0.d0)) :: w

      read(dec_unit, *, iostat=st) s, t, w
      if (st /= 0 .or. s /= site) then
         if (st /= 0) then
            write(error_unit,'(A,I0)') 'replay = replay: decisions out of sync, record file ended at a decision of site ', site
         else
            write(error_unit,'(A,I0,A,I0)') 'replay = replay: decisions out of sync, record has site ', s, ', run is at site ', site
         endif
         call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      next_toggle = (t == 1)
   end function next_toggle

   !> Decision "Weight > r" taken on the host: record it, or replace r so that the recorded decision is taken.
   subroutine Replay_decision(site, Weight, r)
      integer,                   intent(in)    :: site
      real(kind=kind(0.d0)),     intent(in)    :: Weight
      real(kind=kind(0.d0)),     intent(inout) :: r
      logical :: forced

      if (replay_mode < 0) call Replay_init()
      if (replay_mode == 1) then
         write(dec_unit, '(I0,1X,I1,1X,ES24.16)') site, merge(1, 0, Weight > r), Weight
      elseif (replay_mode == 2) then
         forced = next_toggle(site)
         write(chk_unit, '(I0,1X,I1,1X,I1,1X,ES24.16)') site, merge(1, 0, forced), merge(1, 0, Weight > r), Weight
         r = merge(-huge(0.d0), huge(0.d0), forced)
      endif
   end subroutine Replay_decision

   !> @brief Supply one recorded decision to a device group, retaining the natural draw for comparison.
   real(kind=kind(0.d0)) function Replay_group_read()
      Replay_group_read = merge(1.d0, 0.d0, next_toggle(REPLAY_LOCAL))
   end function Replay_group_read

   !> @brief Compare the natural decision of the group kernel with the decision it replayed.
   subroutine Replay_group_check(forced, weight, draw)
      real(kind=kind(0.d0)), intent(in) :: forced, weight, draw
      write(chk_unit, '(I0,1X,I1,1X,I1,1X,ES24.16)') REPLAY_LOCAL, nint(forced), merge(1,0,weight > draw), weight
   end subroutine Replay_group_check

   !> Decision taken on the device against r (the weight is not on the host): replay only.
   subroutine Replay_force(site, r)
      use iso_fortran_env, only: error_unit
      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      integer,                   intent(in)    :: site
      real(kind=kind(0.d0)),     intent(inout) :: r
      logical :: forced

      if (replay_mode < 0) call Replay_init()
      if (replay_mode == 1) then
         write(error_unit,*) 'replay = record: the decisions are taken on the device here; record on the host (ALF_GPU_DISABLE=1)'
         call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      elseif (replay_mode == 2) then
         forced = next_toggle(site)
         write(chk_unit, '(I0,1X,I1,1X,A)') site, merge(1, 0, forced), '-1 -1'
         r = merge(-huge(0.d0), huge(0.d0), forced)
      endif
   end subroutine Replay_force

end module replay_mod
