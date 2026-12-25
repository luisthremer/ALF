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

Module slice_update_mod

  !--------------------------------------------------------------------
  !> @brief The update step of one time slice of a sweep: propagation of G and the local updates of a walker group.
  !> @details Called by the slice loop of qmc_sweep_mod. A group of several walkers takes the single slot call
  !> Wrap_slice_group if the sweep says so (\p one_call), else the loop over the walkers in Wrap_slice.
  !> Count_group_call, the counter of the batched slot calls, is shared with slice_measure_mod.
  !--------------------------------------------------------------------

  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_assert_ready, Walker_gather, Walker_scatter
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use Hamiltonian_main, only: N_FL
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO, Wrapgr_group
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_WRAP, Walker_sync_group
  Use device_memory_mod, only: G_d, residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_WRAP
  Use QMC_runtime_var, only: get_Propose_S0, get_Nt_sequential_start, get_Nt_sequential_end, &
       &                     get_N_Global_tau, get_Sequential_MALA, get_Delta_t_MALA_sequential, &
       &                     get_Max_Force_MALA_sequential, get_N_Global_tau_MALA, &
       &                     get_delta_t_MALA_global_tau, get_Max_Force_MALA_global_tau

  Implicit none
  private

  public :: Wrap_slice, Count_group_call

  contains

    !> @brief Credit one batched slot call to its smallest logical ID, independent of lane order.
    ! Moves into the group context with S4 (luisthremer/ALF#501).
    Subroutine Count_group_call(group, measurement)
      Type(qmc_walker_t), intent(inout) :: group(:)
      Logical, intent(in) :: measurement
      Integer :: owner
      owner = minloc(group%logical_id,dim=1)
      Associate (stat => group(owner)%report%stats)
         If (measurement) then
            stat%group_measurements = stat%group_measurements + 1
         else
            stat%group_slices = stat%group_slices + 1
         endif
      End Associate
    End Subroutine Count_group_call

    !> @brief One time slice of the group, dir = +1 up from slice ntau (WRAPGRUP) or -1 down from slice ntau
    !> (WRAPGRDO): propagation of G and the local updates. A group of several walkers: one slot call per group
    !> (Wrap_slice_group) if Sweep_group_plan says so, else the loop over the walkers.
    Subroutine Wrap_slice(group, ntau, dir, one_call)
      Logical, intent(in) :: one_call
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: iw
      Logical :: on_dev
      If (one_call) then
         Call Wrap_slice_group(group, ntau, dir)
         return
      endif
      Do iw = 1, size(group)
         Call Slot_timer_start(ST_WRAP)
         Call Walker_sync_g(group(iw), SYNC_G_WRAP, on_dev)
         If (on_dev) then
            Call Wrap_one(G_d)
         Else
            Call Wrap_one(group(iw)%GR)
         Endif
         Call Slot_timer_stop(ST_WRAP)
         Call Walker_assert_ready(group(iw))
      Enddo
    contains
      Subroutine Wrap_one(GR)
         Complex(Kind=Kind(0.d0)), allocatable, intent(inout) :: GR(:,:,:)
         If (dir == +1) then
            CALL WRAPGRUP([Walker_view(group(iw))], GR,NTAU,group(iw)%PHASE,get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         else
            CALL WRAPGRDO([Walker_view(group(iw))], GR,NTAU, group(iw)%PHASE,get_Propose_S0(),get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         endif
      End Subroutine Wrap_one
    end Subroutine Wrap_slice

    !> @brief The slice of Wrap_slice for a group of several walkers in one slot call per group: G and the phases of the
    !> group are gathered into one array each. Wrapgr_group updates each walker's own fields and stream
    !> through views that exist only for this call. Copy G and the phases back afterwards.
    Subroutine Wrap_slice_group(group, ntau, dir)
      Type (qmc_walker_t), target, intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: first
      Call Slot_timer_start(ST_WRAP)
      Call Lowrank_assert_flushed("before group slot")
      Call Walker_gather(group)
      Associate (work => group(1)%batch)
         If (residence%shape%with_local) then
            Call Walker_sync_group(group,SYNC_G_WRAP,first)
            Call Wrapgr_group(work%views,G_d(1,1,1+(first-1)*N_FL),size(group),ntau,work%phase,dir)
         Else
            Call Wrapgr_group(work%views, work%green, size(group), ntau, work%phase, dir)
         Endif
      End associate
      Call Lowrank_assert_flushed("after group slot")
      Call Walker_scatter(group,.true.)
      Call Count_group_call(group,.false.)
      Call Slot_timer_stop(ST_WRAP)
    end Subroutine Wrap_slice_group

end Module slice_update_mod
