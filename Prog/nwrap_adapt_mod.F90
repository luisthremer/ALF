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

Module nwrap_adapt_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Adaptive Nwrap: two-point (on-off) control with hysteresis of the number of time slices between two
  !> stabilisations, fed by the Precision Green (max |G_wrapped - G_new|) that every stabilisation measures.
  !>
  !> @details
  !> Off by default (Nwrap_adapt = .F.): then every routine returns at once and the run is the fixed-Nwrap run.
  !> On: the feedback is the largest Precision Green of one sweep (all stabilisations of all walkers of the
  !> process, Control_PrecisionG_window).  At the start of the next sweep (Nwrap_adapt_sweep):
  !> The step is s = max(1, Nwrap/8) (PG grows slowly with Nwrap: about x6 from Nwrap 10 to 30 at L = 28).
  !>  * PG > Nwrap_PG_hard: that Nwrap is banned for the rest of the run (ceiling = Nwrap - 1), Nwrap -= 2 s;
  !>  * PG > Nwrap_PG_high: Nwrap -= s;
  !>  * PG < Nwrap_PG_low for Nwrap_k_up sweeps in a row: Nwrap += s (up to the ceiling, min(Nwrap_max, Ltrot));
  !>  * otherwise (the hysteresis band): no change.
  !> Defaults 1e-11 / 1e-10 / 1e-8: the sweep max has heavy tails (L = 8: single sweeps ~50x above the typical sweep max at
  !> the same Nwrap), so the upper threshold sits two decades below the hard limit.
  !> Never below Nwrap_min.  A change re-lays out the stabilisation points of every walker (Walker_relayout, and
  !> gpu_stab_relayout on the device path), which rebuilds the left storage from the fields.  The fields, G, the
  !> phase and the random numbers are not touched: only the numerical stabilisation changes, not the Markov chain.
  !> The stacks are allocated once for Nwrap_min (Walker_layout in main), so a re-layout allocates nothing.
  !> Record: one line per sweep in Nwrap_log (Nwrap_log_<rank> with MPI) and a summary in the info file.
  !--------------------------------------------------------------------

  Use iso_fortran_env, only: int64
  Use Hamiltonian_main, only: Ltrot
  Use qmc_walker_mod, only: qmc_walker_t, Walker_relayout, Walker_activate, Walker_deactivate
  Use QMC_runtime_var, only: get_Nwrap, get_Nwrap_adapt, get_Nwrap_min, get_Nwrap_max, get_Nwrap_k_up, &
       &                     get_Nwrap_PG_low, get_Nwrap_PG_high, get_Nwrap_PG_hard
  Use Control, only: Control_PrecisionG_window
  Use comm_mod, only: comm_world, comm_world_size, comm_world_rank, is_root
#ifdef ALF_GPU
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_relayout, gpu_walker_load, gpu_walker_store
#endif

  Implicit none
  private

  public :: Nwrap_adapt_layout_nwrap, Nwrap_adapt_init, Nwrap_adapt_note, Nwrap_adapt_sweep, Nwrap_adapt_finish
  public :: Nwrap_adapt_decide

  Logical, save :: on = .false.
  Integer, save :: nw = 0, nw_layout = 0, nw_min = 0, ceil = 0, quiet = 0, k_up = 0
  Integer, save :: nw_start = 0, nw_lo_used = 0, nw_hi_used = 0
  Integer, save :: nsweep = 0, n_up = 0, n_down = 0, n_hard = 0, n_relayout = 0, win_slice = -1
  Integer (int64), save :: nw_sum = 0
  Real (Kind=Kind(0.d0)), save :: pg_low = 0.d0, pg_high = 0.d0, pg_hard = 0.d0, win_max = 0.d0, pg_run = 0.d0
  Real (Kind=Kind(0.d0)), save :: t_relayout = 0.d0
  Character (len=64), save :: log_file = 'Nwrap_log'

contains

  !--------------------------------------------------------------------
  !> @brief Nwrap for the allocation of the storage (Walker_layout in main): Nwrap_min with the adaptive Nwrap, else Nwrap.
  !--------------------------------------------------------------------
  Integer function Nwrap_adapt_layout_nwrap() result(n)
    if (get_Nwrap_adapt()) then
       n = get_Nwrap_min()
    else
       n = get_Nwrap()
    endif
  end function Nwrap_adapt_layout_nwrap

  !--------------------------------------------------------------------
  !> @brief
  !> Starts the controller (after Walker_layout): the first sweep runs with Nwrap (Nwrap_adapt_sweep re-lays out).
  !> @param[in] file_info info file (one line with the settings)
  !--------------------------------------------------------------------
  Subroutine Nwrap_adapt_init(file_info)
    Character (len=*), intent(in) :: file_info
    Integer :: u
    Real (Kind=Kind(0.d0)) :: x

    on = get_Nwrap_adapt()
    if (.not. on) return
    nw_start = get_Nwrap(); nw = nw_start; nw_layout = get_Nwrap_min(); nw_min = get_Nwrap_min()
    ceil = min(get_Nwrap_max(), Ltrot); k_up = get_Nwrap_k_up()
    pg_low = get_Nwrap_PG_low(); pg_high = get_Nwrap_PG_high(); pg_hard = get_Nwrap_PG_hard()
    nw_lo_used = nw; nw_hi_used = nw
    x = Control_PrecisionG_window(.true.)
    if (comm_world_size() > 1) write(log_file,'(A,I0)') 'Nwrap_log_', comm_world_rank()
    open(newunit=u, file=log_file, status='unknown', position='append')
    write(u,'(A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2,A,ES9.2)') '# run start: Nwrap ', nw, ', min ', nw_min, ', ceiling ', ceil, &
         & ', k_up ', k_up, ', PG low ', pg_low, ', high ', pg_high, ', hard ', pg_hard
    write(u,'(A)') '# sweep  Nwrap  PG_max_sweep  slice  action  Nwrap_next'
    close(u)
    if (is_root(comm_world())) then
       open(newunit=u, file=file_info, status='unknown', position='append')
       write(u,'(A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2,A,ES9.2,A)') ' Adaptive Nwrap: ON, start ', nw, ', min ', nw_min, &
            & ', ceiling ', ceil, ', k_up ', k_up, ', PG low ', pg_low, ', high ', pg_high, ', hard ', pg_hard, &
            & ' (stacks for Nwrap_min; trace in Nwrap_log)'
       close(u)
    endif
  end Subroutine Nwrap_adapt_init

  !--------------------------------------------------------------------
  !> @brief After a stabilisation at slice ntau: remembers the slice of the largest Precision Green of the sweep.
  !--------------------------------------------------------------------
  Subroutine Nwrap_adapt_note(ntau)
    Integer, intent(in) :: ntau
    Real (Kind=Kind(0.d0)) :: x
    if (.not. on) return
    x = Control_PrecisionG_window(.false.)
    if (x > win_max) then
       win_max = x; win_slice = ntau
    endif
  end Subroutine Nwrap_adapt_note

  !--------------------------------------------------------------------
  !> @brief
  !> The control rule (pure): new Nwrap from the sweep max pg of the Precision Green.
  !> @param[in] pg sweep max of the Precision Green
  !> @param[inout] n Nwrap; q quiet sweeps in a row; c ceiling (lowered by a hard event)
  !> @param[in] nmin, k, low, high, hard floor, quiet sweeps for a step up, thresholds
  !> @param[out] action 'keep', 'up', 'down', 'hard' (and 'floor' / 'hardfloor' when n is already nmin)
  !--------------------------------------------------------------------
  Subroutine Nwrap_adapt_decide(pg, n, q, c, nmin, k, low, high, hard, action)
    Real (Kind=Kind(0.d0)), intent(in)    :: pg, low, high, hard
    Integer,                intent(inout) :: n, q, c
    Integer,                intent(in)    :: nmin, k
    Character (len=*),      intent(out)   :: action
    Integer :: s

    s = max(1, n/8)
    action = 'keep'
    if (.not. (pg <= hard)) then              ! also NaN
       c = max(nmin, min(c, n - 1))
       action = merge('hard     ', 'hardfloor', n > nmin)
       n = max(nmin, n - 2*s); q = 0
    else if (pg > high) then
       action = merge('down ', 'floor', n > nmin)
       n = max(nmin, n - s); q = 0
    else if (pg < low) then
       q = q + 1
       if (q >= k .and. n < c) then
          n = min(c, n + s); q = 0; action = 'up'
       endif
    else
       q = 0
    endif
  end Subroutine Nwrap_adapt_decide

  !--------------------------------------------------------------------
  !> @brief
  !> Start of a sweep (before the walker loop): applies the rule to the last sweep, logs it, and re-lays out all
  !> walkers if Nwrap changed (the first call sets the start Nwrap; the stacks were built for Nwrap_min).
  !> @param[inout] walkers all walkers of the process (none active)
  !--------------------------------------------------------------------
  Subroutine Nwrap_adapt_sweep(walkers)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer :: iw
    Integer (int64) :: c0, c1, cr

    if (.not. on) return
    if (nsweep > 0) call close_window()
    if (nw /= nw_layout) then
       call system_clock(c0, cr)
       do iw = 1, size(walkers)
          call Walker_activate(walkers(iw))
#ifdef ALF_GPU
          call gpu_walker_load(iw, size(walkers))
          call Walker_relayout(walkers(iw), Ltrot, nw, .not. gpu_stab_on)
          call gpu_stab_relayout(walkers(iw))
          call gpu_walker_store(iw, size(walkers))
#else
          call Walker_relayout(walkers(iw), Ltrot, nw, .true.)
#endif
          call Walker_deactivate(walkers(iw))
       enddo
       call system_clock(c1)
       t_relayout = t_relayout + dble(c1 - c0)/dble(cr)
       nw_layout = nw; n_relayout = n_relayout + 1
    endif
    nsweep = nsweep + 1
    nw_sum = nw_sum + nw
    nw_lo_used = min(nw_lo_used, nw); nw_hi_used = max(nw_hi_used, nw)
  end Subroutine Nwrap_adapt_sweep

  !> The rule on the window of the sweep just done, one line in the log.
  Subroutine close_window()
    Integer :: u, n_old
    Real (Kind=Kind(0.d0)) :: pg
    Character (len=16) :: action
    pg = Control_PrecisionG_window(.true.)
    pg_run = max(pg_run, pg)
    n_old = nw
    call Nwrap_adapt_decide(pg, nw, quiet, ceil, nw_min, k_up, pg_low, pg_high, pg_hard, action)
    select case (trim(action))
    case ('up'); n_up = n_up + 1
    case ('down'); n_down = n_down + 1
    case ('hard', 'hardfloor'); n_hard = n_hard + 1
    end select
    open(newunit=u, file=log_file, status='unknown', position='append')
    write(u,'(I7,I6,ES14.5,I7,2X,A9,I6)') nsweep, n_old, pg, win_slice, adjustl(action), nw
    close(u)
    win_max = 0.d0; win_slice = -1
  end Subroutine close_window

  !--------------------------------------------------------------------
  !> @brief End of the run: logs the last sweep and writes the summary line to the info file.
  !> @param[in] file_info info file
  !--------------------------------------------------------------------
  Subroutine Nwrap_adapt_finish(file_info)
    Character (len=*), intent(in) :: file_info
    Integer :: u
    Real (Kind=Kind(0.d0)) :: mean
    Character (len=320) :: line

    if (.not. on) return
    if (nsweep > 0) call close_window()
    mean = 0.d0
    if (nsweep > 0) mean = dble(nw_sum)/dble(nsweep)
    write(line,'(A,I0,A,I0,A,F7.2,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES10.3,A,F9.2,A)') &
         & ' Adaptive Nwrap: start ', nw_start, ', final ', nw, ', mean ', mean, ', range ', nw_lo_used, '..', nw_hi_used, &
         & ', steps up ', n_up, ', down ', n_down, ', hard ', n_hard, ', ceiling ', ceil, ', sweeps ', nsweep, &
         & ', max PG ', pg_run, ', re-layout time ', t_relayout, ' s'
    open(newunit=u, file=log_file, status='unknown', position='append')
    write(u,'(A)') '#'//trim(line)
    close(u)
    if (is_root(comm_world())) then
       open(newunit=u, file=file_info, status='unknown', position='append')
       write(u,'(A)') trim(line)
       close(u)
    endif
  end Subroutine Nwrap_adapt_finish

end Module nwrap_adapt_mod
