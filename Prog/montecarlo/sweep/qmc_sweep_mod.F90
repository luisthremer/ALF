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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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

Module qmc_sweep_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Sequential sweeps of a walker group: local updates slice by slice
  !> (WRAPGRUP/WRAPGRDO), stabilisation at the slices Stab_nt (slot of
  !> stabilisation_mod: Stab_begin, Stabilise), and the equal-time (and, for
  !> Ltau = 1, time-displaced) measurements.
  !>
  !> @details
  !> Walker groups (ticket #31): the sweep runs over the time slices once for the whole group; each algorithm step
  !> of a slice (Wrap_slice, Stabilise_group, Measure_slice, Tau_p_group, Tau_m_group) takes the group and is the one
  !> place of its walker loop, so that a batched variant replaces that loop by one slot call with nw = size(group).
  !> Inside the loop the step activates each walker of a larger group (Walker_select / Walker_release); a group of one
  !> is active for the whole sweep, and the calls are then those of the single-walker sweep.
  !> The measurement calls (slot Measure_eq, Tau_m, Tau_p) are the points where a
  !> device variant may hold the Green function on the device: before each host reader of walker%GR the sweep
  !> calls the synchronisation point Walker_sync_g of the slot walker_sync (the host variant does nothing).
  !--------------------------------------------------------------------

  Use qmc_walker_mod, only: qmc_walker_t, Walker_select, Walker_release
  Use stabilisation_mod, only: Stab_begin, Stabilise
  Use Hamiltonian_main, only: ham, Ltrot, Thtrot, Projector, Ndim, N_FL
  Use Wrapgr_mod, only: WRAPGRUP, WRAPGRDO
  Use Tau_m_mod, only: Tau_m
  Use Tau_p_mod, only: Tau_p
  Use accelerate_mod, only: Measure_eq
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_MEASURE, SYNC_G_TAU_P_STAB, SYNC_G_TAU_P_END, SYNC_G_TAU_M
  Use device_memory_mod, only: G_d
#ifdef ALF_GPU
  Use gpu_uprof_mod, only: st_tic, st_toc, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, ST_TAUM, ST_TAUP
#endif
  Use QMC_runtime_var, only: get_Propose_S0, get_Nt_sequential_start, get_Nt_sequential_end, &
       &                     get_N_Global_tau, get_Sequential_MALA, get_Delta_t_MALA_sequential, &
       &                     get_Max_Force_MALA_sequential, get_N_Global_tau_MALA, &
       &                     get_delta_t_MALA_global_tau, get_Max_Force_MALA_global_tau, &
       &                     get_LOBS_ST, get_LOBS_EN, get_Ltau, get_Nwrap

  Implicit none
  private

  public :: Sweep_up, Sweep_down

  contains

    !--------------------------------------------------------------------
    !> @brief
    !> Sweep of a walker group from time slice 0 up to Ltrot: local updates and
    !> equal-time measurements; at each stabilisation slice the right
    !> propagation is stored and G is recomputed.
    !--------------------------------------------------------------------
    Subroutine Sweep_up(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1

#ifdef ALF_GPU
      Call st_tic(ST_SWEEP)
#endif
      ! Propagation from 1 to Ltrot
      ! Set the right storage to 1
      Call Stab_begin_group(group, +1)

      NST = 1
      DO NTAU = 0, LTROT-1
         NTAU1 = NTAU + 1
         Call Wrap_slice(group, NTAU, +1)

         If (NTAU1 == group(1)%Stab_nt(NST) ) then
            Call Stabilise_group(group, NST, +1)
            NST = NST + 1
         ENDIF

         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1)
      ENDDO
#ifdef ALF_GPU
      Call st_toc(ST_SWEEP)
#endif
    end Subroutine Sweep_up

    !--------------------------------------------------------------------
    !> @brief
    !> Sweep of a walker group from Ltrot down to time slice 0: local updates
    !> and equal-time measurements; at each stabilisation slice the left
    !> propagation is stored and G is recomputed (projector: time-displaced
    !> measurement around Thtrot). Ends with G on slice 0 and, for Ltau = 1, the
    !> time-displaced measurements (Tau_m, or Tau_p in the projector code).
    !--------------------------------------------------------------------
    Subroutine Sweep_down(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: NST, NTAU, NTAU1

#ifdef ALF_GPU
      Call st_tic(ST_SWEEP)
#endif
      Call Stab_begin_group(group, -1)

      NST = group(1)%NSTM-1
      DO NTAU = LTROT,1,-1
         NTAU1 = NTAU - 1
         Call Wrap_slice(group, NTAU, -1)
         IF (NTAU1.GE. get_LOBS_ST() .AND. NTAU1.LE. get_LOBS_EN() ) Call Measure_slice(group, NTAU1)
         IF ( group(1)%Stab_nt(NST) == NTAU1 .AND. NTAU1.NE.0 ) THEN
            Call Stabilise_group(group, NST, -1)
            IF( get_Ltau() == 1 .and. Projector .and. group(1)%Stab_nt(NST)<=THTROT+1 .and. THTROT+1<group(1)%Stab_nt(NST+1) ) &
                 & Call Tau_p_group(group, NST, SYNC_G_TAU_P_STAB)
            NST = NST -1
         ENDIF
      ENDDO

      !Calculate and compare green functions on time slice 0.
      Call Stabilise_group(group, 0, -1)

      IF ( get_Ltau() == 1 .and. .not. Projector ) Call Tau_m_group(group)
      ! When Nwrap > Thtrot+1, the smallest Stab_nt(1)=Nwrap already exceeds
      ! THTROT+1, so the backward-loop condition Stab_nt(NST)<=THTROT+1 was
      ! never met and tau_p was not called above.  At this point GR has just
      ! been recomputed at time 0 = Stab_nt(0) via CGR (line ~991), and
      ! udvl/udvr are set up such that CGRP reproduces GR.  The storage
      ! udvst(1..Nstm) contains fresh left propagations from the backward
      ! sweep, so calling tau_p with NST_IN=0 is correct here.
      IF ( get_LTAU() == 1 .and. Projector .and. group(1)%Stab_nt(1) > THTROT+1 ) Call Tau_p_group(group, 0, SYNC_G_TAU_P_END)
#ifdef ALF_GPU
      Call st_toc(ST_SWEEP)
#endif
    end Subroutine Sweep_down

    !> @brief Start of a sweep (slot stabilisation, Stab_begin) for every walker of the group.
    Subroutine Stab_begin_group(group, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: dir
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
#ifdef ALF_GPU
         Call st_tic(ST_BEGIN)
#endif
         Call Stab_begin(group(iw), dir)
#ifdef ALF_GPU
         Call st_toc(ST_BEGIN)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Stab_begin_group

    !> @brief One time slice of the group, dir = +1 up from slice ntau (WRAPGRUP) or -1 down from slice ntau
    !> (WRAPGRDO): propagation of G and the local updates.
    Subroutine Wrap_slice(group, ntau, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau, dir
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
#ifdef ALF_GPU
         Call st_tic(ST_WRAP)
#endif
         If (dir == +1) then
            CALL WRAPGRUP(group(iw)%GR,NTAU,group(iw)%PHASE,get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         else
            CALL WRAPGRDO(group(iw)%GR,NTAU, group(iw)%PHASE,get_Propose_S0(),get_Nt_sequential_start(), get_Nt_sequential_end(), &
                 &        get_N_Global_tau(), &
                 &        get_Sequential_MALA(), get_Delta_t_MALA_sequential(), get_Max_Force_MALA_sequential(), &
                 &        get_N_Global_tau_MALA(), get_delta_t_MALA_global_tau(), get_Max_Force_MALA_global_tau())
         endif
#ifdef ALF_GPU
         Call st_toc(ST_WRAP)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Wrap_slice

    !> @brief Stabilisation at slice Stab_nt(nst) (Stabilise: slot, precision guard, phase) for every walker of the group.
    Subroutine Stabilise_group(group, nst, dir)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
#ifdef ALF_GPU
         Call st_tic(ST_STAB)
#endif
         Call Stabilise(group(iw), nst, dir)
#ifdef ALF_GPU
         Call st_toc(ST_STAB)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Stabilise_group

    !> @brief Equal-time measurement on slice ntau1 (slot measure: Symm, reconstruction, ham%Obser) of every walker of
    !> the group, each passed as a group of one: the observables read the active walker's fields.
    Subroutine Measure_slice(group, ntau1)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: ntau1
      Integer :: iw
      Real (Kind=Kind(0.d0)) :: Mc_step_weight
      Logical :: on_dev
      Mc_step_weight = 1.d0
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
         ! synchronisation point (slot walker_sync): G current where the measurement reads it
#ifdef ALF_GPU
         Call st_tic(ST_SYNCG)
#endif
         Call Walker_sync_g(group(iw), SYNC_G_MEASURE, on_dev)
#ifdef ALF_GPU
         Call st_toc(ST_SYNCG)
         Call st_tic(ST_MEAS)
#endif
         If (on_dev) then
            Call Measure_eq(G_d, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         else
            Call Measure_eq(group(iw)%GR, Ndim, N_FL, 1, [group(iw)%PHASE], Ntau1, Mc_step_weight)
         Endif
#ifdef ALF_GPU
         Call st_toc(ST_MEAS)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Measure_slice

    !> @brief Projector, Ltau = 1: time-displaced measurement around Thtrot (Tau_p) of every walker of the group, after
    !> the synchronisation point sync (SYNC_G_TAU_P_STAB: the host Tau_p reads udvr and GR, udvst came over at the
    !> exchange; SYNC_G_TAU_P_END: it reads GR, udvr was reset on the host).
    Subroutine Tau_p_group(group, nst, sync)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: nst, sync
      Integer :: iw
      Logical :: on_dev
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
#ifdef ALF_GPU
         Call st_tic(ST_TAUP)
#endif
         Call Walker_sync_g(group(iw), sync, on_dev)
         Call tau_p ( group(iw)%udvl, group(iw)%udvr, group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, &
              &       group(iw)%STAB_NT, NST,  get_LOBS_ST(), get_LOBS_EN() )
#ifdef ALF_GPU
         Call st_toc(ST_TAUP)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Tau_p_group

    !> @brief Finite temperature, Ltau = 1: time-displaced measurements (Tau_m) of every walker of the group, after the
    !> synchronisation point (the host variant of time_displaced reads GR and udvst, exported at the exchange).
    Subroutine Tau_m_group(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Logical :: on_dev
      Do iw = 1, size(group)
         Call Walker_select(group, iw)
#ifdef ALF_GPU
         Call st_tic(ST_TAUM)
#endif
         Call Walker_sync_g(group(iw), SYNC_G_TAU_M, on_dev)
         Call TAU_M( group(iw)%udvst, group(iw)%GR, group(iw)%PHASE, group(iw)%NSTM, get_Nwrap(), group(iw)%STAB_NT, &
              &      get_LOBS_ST(), get_LOBS_EN() )
#ifdef ALF_GPU
         Call st_toc(ST_TAUM)
#endif
         Call Walker_release(group, iw)
      Enddo
    end Subroutine Tau_m_group

end Module qmc_sweep_mod
