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
  !> @details
  !> Update_slice is the one shell of this step, for every model, every kind of move and every number of walkers; one
  !> walker is a group of one. The arithmetic is behind the slots propagate_slice and local_update, the order of the
  !> vertices and the proposal are in visit_mod, the decision is Upgrade2 (upgrade_mod).
  !> Every vertex of the sequential range is one visit of the whole group. The moves on one time slice (global tau) and
  !> both kinds of MALA take one walker after the other (luisthremer/ALF#521); their walkers may leave G behind different
  !> vertices, so the shell keeps a place for each.
  !> Wrap_slice calls the shell for a group: the synchronisation, the brackets of a slot call, and for a chosen variant
  !> that serves one walker per call (Update_takes_group) the shell once per walker.
  !--------------------------------------------------------------------

  Use field_state_mod, only: field_view_t, Fields_views_valid
  Use visit_mod, only: update_plan_t, visit_list_t, proposal_t, Plan_make, Propose_visit, Propose_slice
  Use qmc_group_mod, only: walker_group_t, Group_begin, Group_end, Group_count_call
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use upgrade_mod, only: Upgrade2, Commit_slice
  Use Hamiltonian_main, only: Ndim, N_FL, Op_V
  Use Wrapgr_mod, only: Wrapgr_PlaceGR, Wrapgr_Random_update, Wrapgr_Langevin_update, Wrapgr_MALA_visit
  Use accelerate_mod, only: Propagate_slice, Local_wrap, Local_flush, Local_pass, Local_block, Local_block_ready, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, &
       &                    LOCAL_SWEEP_END, LOCAL_SLICE_ENTER, Propagate_slice_takes_group, Local_update_takes_group, &
       &                    Local_update_on_device
  Use accel_config_mod, only: Accel_get_str
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_WRAP, Walker_sync_group
  Use device_memory_mod, only: G_d, residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_WRAP
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use QMC_runtime_var, only: get_Propose_S0, get_Nt_sequential_start, get_Nt_sequential_end, &
       &                     get_N_Global_tau, get_Sequential_MALA, get_Delta_t_MALA_sequential, &
       &                     get_Max_Force_MALA_sequential, get_N_Global_tau_MALA, &
       &                     get_delta_t_MALA_global_tau, get_Max_Force_MALA_global_tau

  Implicit none
  private

  public :: Plan_updates, Update_takes_group, Wrap_slice, Update_slice

  contains

    !> @brief Whether one slot call serves the whole group; if not, \p reason says which variant takes one walker per call.
    Logical Function Update_takes_group(reason)
      Character (len=*), intent(out) :: reason
      reason = ''
      If (.not. Propagate_slice_takes_group()) then
         reason = 'propagate_slice = '//trim(Accel_get_str('propagate_slice'))//' serves one walker per call, issue #511'
      elseif (.not. Local_update_takes_group() .or. (Local_update_on_device() .and. .not.residence%shape%with_local)) then
         reason = 'Sequential_scheme = '//trim(Accel_get_str('Sequential_scheme'))//' serves one walker per call, issue #511'
      endif
      Update_takes_group = (len_trim(reason) == 0)
    End Function Update_takes_group

    !> @brief The update plan of a group of nw walkers from the settings of the run, once per sweep.
    Subroutine Plan_updates(plan, nw)
      Type (update_plan_t), intent(out) :: plan
      Integer, intent(in) :: nw
      Character (len=160) :: reason

      Call Plan_make(plan, nw, get_Nt_sequential_start(), get_Nt_sequential_end(), get_Propose_S0(), get_Sequential_MALA())
      plan%n_global_tau      = get_N_Global_tau()
      plan%n_global_tau_mala = get_N_Global_tau_MALA()
      plan%dt_mala_seq    = get_Delta_t_MALA_sequential()
      plan%force_mala_seq = get_Max_Force_MALA_sequential()
      plan%dt_mala_tau    = get_delta_t_MALA_global_tau()
      plan%force_mala_tau = get_Max_Force_MALA_global_tau()
      plan%block = Local_block_ready() .and. .not. any(plan%up%mala)
      If (plan%block) Call plan%slice%alloc(nw, size(plan%up%vert))
      If (nw == 1) return
      If (.not. Update_takes_group(reason)) plan%batch = 1
    End Subroutine Plan_updates

    !> @brief One time slice of the group, dir = +1 up from slice ntau or -1 down from slice ntau: propagation of G and
    !> the updates.
    Subroutine Wrap_slice(group, plan, ntau, dir)
      Type (walker_group_t), intent(inout) :: group
      Type (update_plan_t),  intent(inout) :: plan
      Integer,               intent(in)    :: ntau, dir
      Integer :: iw, last, first
      Logical :: on_dev

      Call Slot_timer_start(ST_WRAP)
      Call Lowrank_assert_flushed("before group slot")
      on_dev = .false.
      If (.not. residence%shape%with_local) then
         Do iw = 1, group%ctx%nw
            Call Walker_sync_g(group%walkers(iw), SYNC_G_WRAP, on_dev)
         Enddo
      Endif
      Call Group_begin(group)
      Associate (ctx => group%ctx)
         If (residence%shape%with_local) then
            Call Walker_sync_group(group%walkers, SYNC_G_WRAP, first)
            Call Update_slice(ctx%lanes, G_d(1,1,1+(first-1)*N_FL), ctx%nw, ntau, dir, ctx%phase, plan)
         Elseif (on_dev) then     ! one walker per device mirror (Device_setup refuses a larger group)
            Call Update_slice(ctx%lanes, G_d(1,1,1), ctx%nw, ntau, dir, ctx%phase, plan)
         Else
            Do iw = 1, ctx%nw, plan%batch
               last = iw + plan%batch - 1
               Call Update_slice(ctx%lanes(iw:last), ctx%G(:,:,:,iw:last), plan%batch, ntau, dir, ctx%phase(iw:last), plan)
            Enddo
         Endif
      End associate
      Call Lowrank_assert_flushed("after group slot")
      Call Group_end(group, updated=.true.)
      If (plan%batch == group%ctx%nw) Call Group_count_call(group, measurement=.false.)
      Call Slot_timer_stop(ST_WRAP)
    End Subroutine Wrap_slice

    !> @brief The shell of the update step for nw >= 1 walkers.
    !> @details dir = +1: G on slice ntau goes to slice ntau+1, whose fields are updated. dir = -1: the fields of slice ntau
    !> are updated, then G goes to slice ntau-1. Behind vertex m of a slice G contains the vertices 1..m of that slice, so it
    !> comes in and goes out at m = size(Op_V,1), and passes the hopping at m = 0; vertices outside the sequential range are
    !> only passed (KNOWN_ISSUES H5).
    !> @param [inout] G(Ndim,Ndim,N_FL,nw)  Green functions of the walkers, in the order of lanes
    !> @param [inout] phase(nw)
    Subroutine Update_slice(lanes, G, nw, ntau, dir, phase, plan)
      Type (field_view_t), intent(in) :: lanes(:)
      Integer, intent(in) :: nw, ntau, dir
      Complex (Kind=Kind(0.d0)), intent(inout) :: G(Ndim,Ndim,N_FL,nw), phase(nw)
      Type (update_plan_t), intent(inout) :: plan
      Integer :: nt, nvert
      Logical :: done

      If (.not. Fields_views_valid(lanes, nw, need_rng=.true.)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      nvert = size(Op_V,1)
      nt = merge(ntau+1, ntau, dir == 1)

      Call Local_flush(lanes, G, Ndim, N_FL, nw, LOCAL_SLICE_ENTER)
      If (dir == 1) then
         Call Propagate_slice(G, Ndim, N_FL, nw, nt, +1)
         plan%place(1:nw) = 0
         If (plan%hi >= plan%lo) Call Place(plan%lo-1)
      Else
         plan%place(1:nw) = nvert
         Call Tau_moves()
         Call Place(merge(plan%hi, 0, plan%hi >= plan%lo))
      Endif

      Call Local_flush(lanes, G, Ndim, N_FL, nw, LOCAL_SLICE_BEGIN)
      ! a device variant may do all vertices of the slice itself: with its own proposals (the individual route), or, for a
      ! group, with the proposals of the shell (Visit_blocks)
      Call Local_pass(lanes, G, Ndim, N_FL, nw, nt, plan%lo, plan%hi, dir, phase, plan%propose_s0, done)
      If (.not. done) then
         If (dir == 1) then
            Call Visits(plan%up)
         Else
            Call Visits(plan%down)
         Endif
      Endif
      ! From here G is explicit: the other moves, the hopping, stabilisation and measurement read it.
      ! Slice 1 on the way down ends a sweep.
      Call Local_flush(lanes, G, Ndim, N_FL, nw, merge(LOCAL_SWEEP_END, LOCAL_SLICE_END, dir == -1 .and. ntau == 1))

      If (dir == 1) then
         plan%place(1:nw) = merge(plan%hi, 0, plan%hi >= plan%lo)
         Call Tau_moves()
         Call Place(nvert)
      Else
         If (plan%hi >= plan%lo) then
            plan%place(1:nw) = plan%lo-1
            Call Place(0)
         Endif
         Call Propagate_slice(G, Ndim, N_FL, nw, nt, -1)
      Endif

    contains

      !> G of every walker from its place to the place behind vertex m1: one call where all start at the same vertex.
      Subroutine Place(m1)
        Integer, intent(in) :: m1
        Integer :: iw
        If (all(plan%place(1:nw) == plan%place(1))) then
           Call Wrapgr_PlaceGR(lanes, G, plan%place(1), m1, nt)
        Else
           Do iw = 1, nw
              Call Wrapgr_PlaceGR(lanes(iw:iw), G(1,1,1,iw), plan%place(iw), m1, nt)
           Enddo
        Endif
        plan%place(1:nw) = m1
      End Subroutine Place

      !> The moves on one time slice, walker by walker.
      Subroutine Tau_moves()
        Integer :: iw
        Do iw = 1, nw
           If (plan%n_global_tau > 0) &
                & Call Wrapgr_Random_update(lanes(iw:iw), G(:,:,:,iw), plan%place(iw), nt, phase(iw), plan%n_global_tau)
           If (plan%n_global_tau_mala > 0) &
                & Call Wrapgr_Langevin_update(lanes(iw:iw), G(:,:,:,iw), plan%place(iw), nt, phase(iw), &
                &                             plan%n_global_tau_mala, plan%dt_mala_tau, plan%force_mala_tau)
        Enddo
      End Subroutine Tau_moves

      Subroutine Visits(list)
        Type (visit_list_t), intent(in) :: list
        If (plan%block) then
           Call Visit_blocks(list)
        Else
           Call Visit_vertices(list)
        Endif
      End Subroutine Visits

      !> All visits of the list in one call: the proposals first, then wraps, decisions and updates in the variant.
      Subroutine Visit_blocks(list)
        Type (visit_list_t), intent(in) :: list
        Associate (s => plan%slice)
          Call Propose_slice(lanes, list, nt, plan%propose_s0, plan%prop, s)
          Call Local_block(lanes, G, Ndim, N_FL, nw, nt, dir, size(list%vert), list%vert, s%hs_new, s%s0, s%t0, s%compare, &
               & s%active, phase, s%ratio, s%weight, s%phase, s%accept)
          Call Commit_slice(lanes, nw, nt, list%vert, s, phase)
        End associate
      End Subroutine Visit_blocks

      !> One visit per vertex of the list: wrap, proposal, decision, wrap.
      Subroutine Visit_vertices(list)
        Type (visit_list_t), intent(in) :: list
        Integer :: v, n, iw

        Do v = 1, size(list%vert)
           n = list%vert(v)
           If (list%mala(v)) then
              Do iw = 1, nw
                 Call Wrapgr_MALA_visit(lanes(iw:iw), G(:,:,:,iw), n, nt, dir, phase(iw), plan%dt_mala_seq, plan%force_mala_seq)
              Enddo
              cycle
           Endif
           Do iw = 1, nw
              plan%prop%hs_old(iw) = lanes(iw)%sigma%f(n, nt)
           Enddo
           Call Local_wrap(lanes, G, Ndim, N_FL, nw, n, nt, plan%prop%hs_old, list%kind_before, dir, .false.)
           Call Propose_visit(lanes, n, nt, plan%propose_s0, plan%prop)
           Call Upgrade2(lanes, G, nw, n, nt, phase, plan%prop, final=.true., explicit_g=.false.)
           If (dir == -1) then
              ! the wrap down takes the field out again, so it needs the new one
              Do iw = 1, nw
                 plan%prop%hs_old(iw) = lanes(iw)%sigma%f(n, nt)
              Enddo
           Endif
           Call Local_wrap(lanes, G, Ndim, N_FL, nw, n, nt, plan%prop%hs_old, list%kind_after, dir, .false.)
        Enddo
      End Subroutine Visit_vertices

    End Subroutine Update_slice

End Module slice_update_mod
