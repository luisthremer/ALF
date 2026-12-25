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

Module slice_measure_mod

  !--------------------------------------------------------------------
  !> @brief The equal-time measurement step of one time slice of a sweep for a walker group.
  !> @details Called by the slice loop of qmc_sweep_mod, with the decision (\p one_call) of Sweep_group_measure_plan.
  !--------------------------------------------------------------------

  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_assert_ready
  Use qmc_group_mod, only: walker_group_t, Group_begin, Group_end, Group_count_call
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use group_ctx_mod, only: Group_error
  Use Hamiltonian_main, only: Ndim, N_FL, Observable_destination
  Use accelerate_mod, only: Measure_eq
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_MEASURE, Walker_sync_group
  Use device_memory_mod, only: G_d, residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_SYNCG, ST_MEAS

  Implicit none
  private

  public :: Measure_slice

  contains

    !> @brief Equal-time measurement on slice ntau1 (slot measure: Symm, reconstruction, ham%Obser) of every walker of
    !> the group. On the host every group, also one of a single walker, is one call with the views in the group order.
    !> A resident group is one call too, at every width. Sweep_group_measure_plan selects the loop (one call per walker
    !> with a single view) only where a device holds the Green function of one walker at a time (gpu_state_mod).
    !> Stops if a walker has no observable set: only isolated slot tests may measure into the arrays of the model.
    Subroutine Measure_slice(group, ntau1, one_call)
      Logical, intent(in) :: one_call
      Type (walker_group_t), intent(inout) :: group
      Integer,               intent(in)    :: ntau1
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer :: iw, first
      Real (Kind=Kind(0.d0)) :: Mc_step_weight
      Logical :: on_dev
      Mc_step_weight = 1.d0
      walkers => group%walkers
      Do iw = 1, size(walkers)
         If (.not. associated(Observable_destination(walkers(iw)%logical_id))) &
              & Call Group_error("Measurement of a walker without its own observable set")
      Enddo
      If (one_call) then
         Call Slot_timer_start(ST_MEAS)
         Call Lowrank_assert_flushed("before group slot")
         Call Group_begin(group)
         Associate (ctx => group%ctx)
            If (residence%shape%with_local) then
               Call Walker_sync_group(walkers,SYNC_G_MEASURE,first)
               Call Measure_eq(walkers(1)%measure,ctx%lanes,G_d(1,1,1+(first-1)*N_FL),Ndim,N_FL,ctx%nw,ctx%phase,Ntau1,Mc_step_weight)
            Else
               Call Measure_eq(walkers(1)%measure, ctx%lanes, ctx%G, Ndim, N_FL, ctx%nw, ctx%phase, Ntau1, Mc_step_weight)
            Endif
         End associate
         Call Lowrank_assert_flushed("after group slot")
         Call Group_end(group,updated=.false.)
         Call Group_count_call(group,measurement=.true.)
         Call Slot_timer_stop(ST_MEAS)
         return
      endif
      Do iw = 1, size(walkers)
         ! synchronisation point (slot walker_sync): G current where the measurement reads it
         Call Slot_timer_start(ST_SYNCG)
         Call Walker_sync_g(walkers(iw), SYNC_G_MEASURE, on_dev)
         Call Slot_timer_stop(ST_SYNCG)
         Call Slot_timer_start(ST_MEAS)
         If (on_dev) then
            Call Measure_eq(walkers(iw)%measure, [Walker_view(walkers(iw))], G_d, Ndim, N_FL, 1, [walkers(iw)%PHASE], Ntau1, Mc_step_weight)
         else
            Call Measure_eq(walkers(iw)%measure, [Walker_view(walkers(iw))], walkers(iw)%GR, Ndim, N_FL, 1, [walkers(iw)%PHASE], Ntau1, Mc_step_weight)
         Endif
         Call Slot_timer_stop(ST_MEAS)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Measure_slice

end Module slice_measure_mod
