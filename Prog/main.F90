!  Copyright (C) 2016 - 2026 The ALF project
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


!--------------------------------------------------------------------
!> @brief
!> Determinant QMC: set-up, the initial Green function, the bin and sweep loop, clean-up.
!>
!> @details
!> One bin = Nsweep sweeps, then the bin averages are written. One sweep of a walker group = tempering exchange,
!> global moves, a continuous-field update and a sequential sweep up and down in imaginary time; every step takes
!> the group (a single walker is a group of one; walker_group_size in the acceleration file).
!> Every call of the algorithm is here; set-up and clean-up are in qmc_init_mod. Tempering_* (tempering_mod) and
!> Device_* (qmc_hooks_mod) do nothing unless the program is built with tempering or a GPU.
!>
!> The parameters of the VAR_QMC namelist (read in QMC_init):
!> @param Nwrap Integer
!> \verbatim
!>  Number of time slices between stabilization (QR)
!>  Has to be specified.
!> \endverbatim
!> @param Nsweep Integer
!> \verbatim
!>  Number of sweeps per bin
!>  Has to be specified.
!> \endverbatim
!> @param Nbin Integer
!> \verbatim
!>  Number of bins
!>  Has to be specified.
!> \endverbatim
!> @param Ltau Integer
!> \verbatim
!>  If Ltau=1 time displaced correlations will be measured.
!>  Has to be specified.
!> \endverbatim
!> @param LOBS_ST LOBS_EN Integer
!> \verbatim
!>  Time slice interval for measurements
!>  Default values:  LOBS_ST = Thtrot +1,  LOBS_ST = Ltrot - Thtrot
!>  Note that Thtrot corresponds to the projection time in units of
!>  the time step  and is equal to zero for the finite temperature code.
!> \endverbatim
!> @param CPU_MAX Real
!> \verbatim
!>  Available Wallclock time. The program will carry as many bins as
!>  possible during this time
!>  If not specified the program will stop after NBIN bins are calculated
!> \endverbatim
!> @param Propose_S0 Logical
!> \verbatim
!>  If true, spin flips are proposed with probability exp(-S_0(C')). See documentation.
!>  Default:  Propose_S0=.false.
!> \endverbatim
!> @param Global_moves Logical
!> \verbatim
!>  If true, global moves will be carried out.
!>  Default: Global_moves=.false.
!> \endverbatim
!> @param N_Global Integer
!> \verbatim
!>  Number of global moves per  sequential sweep.
!>  Default: N_Global=0
!> \endverbatim
!> @param Global_tau_moves Logical
!> \verbatim
!>  If true, global moves on a given time slice will be carried out
!>  Default: Global_tau_moves=.false.
!> \endverbatim
!> @param N_Global_tau Integer
!> \verbatim
!>  Number of global_tau moves that will be carried out per time-slice.
!>  Default: N_Global_tau=0
!> \endverbatim
!> @param Nt_sequential_start  Integer
!> @param Nt_sequential_end  Integer
!> \verbatim
!> Interval over which one will carry out sequential updating on a single time slice.
!> Default: Nt_sequential_start = 1  Nt_sequential_end=size(OP_V,1)). This default is
!> automatically if Global_tau_moves=.false.
!> \endverbatim
!--------------------------------------------------------------------
Program Main
  Use Fields_mod, only: Fields_out

  Use QMC_runtime_var, only: get_cpu_max, get_global_mala_moves, get_global_moves, get_global_tau_moves, get_ltau, &
       &                     get_nbin, get_nsweep, get_sequential, get_HMC, get_Langevin, get_Tune_trial
  Use Hamiltonian_main, only: ham, Group_Comm, Ndim, N_FL, Ltrot
  Use Natural_Constants, only: Eps_small
  Use Control, only: Control_init, make_truncation
  Use Langevin_HMC_mod, only: Langevin_HMC_cache_pack
  Use langevin_step_mod, only: Step_record_begin, Step_record_checkpoint
  Use restart_set_mod, only: Set_writes_v2, Set_publish_walkers, Set_plain_checkpoint
  Use qmc_driver_mod, only: Restore_continuous_cache, Tempering_step, Global_step, Langevin_update, HMC_update, MALA_update
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_assert_ready, &
       &                    Walker_init_GR
  Use qmc_group_mod, only: walker_group_t, Groups_build, Groups_free
  Use qmc_init_mod, only: QMC_init, QMC_finalize, Check_bin_written, file_info
  Use group_schedule_mod, only: Schedule_setup, Schedule_groups
  Use comm_mod, only: is_root
  Use tempering_mod, only: Tempering_init_obs, Tempering_due, Tempering_print
  Use qmc_hooks_mod, only: Engine_begin, Engine_end, Flush_diagnostics

  Implicit none

  ! N_walkers independent Markov chains per process (one by default), advanced in walker groups.
  ! A group points to its walkers and owns their Green functions.
  Type (qmc_walker_t), allocatable, target :: walkers(:)
  Type (walker_group_t), allocatable :: groups(:)
  Integer :: NBC, first, last, iw, NBin_eff
  Logical :: prog_truncation, bin_lost
  Integer (kind=kind(0.d0)) :: count_bin_start, count_bin_end

  ! Parameters, model, fields, observables, update schemes
  Call QMC_init(walkers, NBin_eff)

  ! Walker groups of walker_group_size walkers (acceleration file; default: all walkers)
  Call Groups_build(groups, walkers)

  ! Initial configuration: UDV storage from Ltrot down to 0, then the Green function and phase on time slice 0
  Do iw = 1, size(walkers)
     Call Walker_alloc(walkers(iw))
  Enddo
  Call Engine_begin(groups)
  Do iw = 1, size(walkers)
     Call Walker_init_GR(walkers(iw))
     Call Restore_continuous_cache(walkers(iw))
     Call Walker_assert_ready(walkers(iw))
  Enddo
  Call Schedule_setup(size(groups), file_info, is_root(Group_Comm))
  ! Acceptance and precision statistics start with the first bin
  Call Control_init(Group_Comm,walkers%report)

  ! Each Langevin walker keeps the step of its input and of its last checkpoint beside them (#373).
  ! A restart set carries the step itself.
  If (get_Langevin() .and. .not.Set_writes_v2()) then
     Do iw = 1, size(walkers)
        Call Step_record_begin(walkers(iw)%logical_id, walkers(iw)%Langevin_HMC%get_Delta_t_running())
     Enddo
  Endif

  If (get_Tune_trial()) Call Trial_sweeps()      ! a trial of Auto_tune ends here

  bin_lost = .false.
  DO NBC = 1, get_NBin()
     ! New bin: observables to zero (G is on time slice 0)
     call system_clock(count_bin_start)
     Call ham%Init_obs(get_Ltau())
     Call Tempering_init_obs()

     ! Every step advances a whole walker group; the groups meet at an exchange of replicas and at the end of the bin
     first = 1
     Do while (first <= get_NSweep())
        last = first
        Do while (last < get_NSweep())
           If (Tempering_due(last) .or. Tempering_due(last+1)) exit
           last = last+1
        Enddo
        Call Schedule_groups(groups, first, last, .not. Tempering_due(first), Advance_group)
        first = last+1
     Enddo

     ! Progress of every walker (#373): a bin is complete here
     Do iw = 1, size(walkers)
        walkers(iw)%report%bins = walkers(iw)%report%bins+1
        walkers(iw)%report%sweeps = walkers(iw)%report%sweeps+get_NSweep()
     Enddo

     ! End of bin: normalise and write the bin averages
     Call Flush_diagnostics(walkers)
     Call ham%Pr_obs(get_Ltau())
     Call Tempering_print()
     Call Check_bin_written(bin_lost)
     If (bin_lost) exit

     Call Set_plain_checkpoint(Group_Comm, writing=.true.)
     ! Configurations for a restart (with the Langevin/HMC forces of each walker, KNOWN_ISSUES L4)
     Do iw = 1, size(walkers)
        Call Walker_assert_ready(walkers(iw))
        Call Langevin_HMC_cache_pack(walkers(iw)%Langevin_HMC, &
             &   walkers(iw)%Metropolis_Langevin, walkers(iw)%sigma%f, walkers(iw)%sigma%restart_cache, &
             &   .not. (get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. get_Global_MALA_moves()), get_Ltau())
        If (.not.Set_writes_v2()) Call Fields_out(walkers(iw)%sigma, Group_Comm, walkers(iw)%rng, walkers(iw)%logical_id, &
             & walkers(iw)%parameter_group)
     Enddo
     If (Set_writes_v2()) then
        Call Set_publish_walkers(walkers, NBC)
     Else If (get_Langevin()) then
        Do iw = 1, size(walkers)
           Call Step_record_checkpoint(walkers(iw)%logical_id, walkers(iw)%Langevin_HMC%get_Delta_t_running())
        Enddo
     Endif

     Call Set_plain_checkpoint(Group_Comm, writing=.false.)

     ! CPU_MAX: stop before a bin that would not finish in time
     call system_clock(count_bin_end)
     prog_truncation = .false.
     if (abs(get_CPU_MAX()) > Eps_small) then
        ! Parameter sets that publish one restart set have to stop together.
        Call make_truncation(prog_truncation, get_CPU_MAX(), count_bin_start, count_bin_end, Group_Comm, Set_writes_v2())
     endif
     If (prog_truncation) then
        NBin_eff = NBC
        exit
     Endif
  ENDDO

  ! Finish each complete set before reporting a lost bin to the whole run.
  Call Engine_end(groups)
  Call QMC_finalize(walkers, NBin_eff, bin_lost)
  Call Groups_free(groups)

contains

  !> @brief A trial of Auto_tune: one sweep to warm up, then whole sweeps for at least one second.
  !> If the first sweep is long (Tune_long_sweep), its time counts and there is no second one. Writes no bin and no configuration.
  Subroutine Trial_sweeps()
    Use auto_tune_mod, only: Tune_clock, Tune_trial_done, Tune_long_sweep
    Use QMC_runtime_var, only: get_ham_name
    Real (Kind=Kind(0.d0)) :: t0
    Integer :: n
    Call ham%Init_obs(get_Ltau())
    Call Tempering_init_obs()
    t0 = Tune_clock()
    Call Schedule_groups(groups, 1, 1, .true., Advance_group)
    Call Flush_diagnostics(walkers)                ! waits for the device
    If (Tune_clock()-t0 > Tune_long_sweep()) Call Tune_trial_done(Tune_clock()-t0, get_ham_name(), Ndim, N_FL, Ltrot)
    t0 = Tune_clock()
    n = 0
    Do
       n = n+1
       Call Schedule_groups(groups, 1, 1, .true., Advance_group)
       If (Tune_clock()-t0 >= 1.d0) exit
    Enddo
    Call Flush_diagnostics(walkers)
    Call Tune_trial_done((Tune_clock()-t0)/n, get_ham_name(), Ndim, N_FL, Ltrot)
  End Subroutine Trial_sweeps

  !> @brief One step of a walker group: exchange, collective moves, local sweeps.
  Subroutine Advance_group(group, NSW)
    Type (walker_group_t), intent(inout) :: group
    Integer, intent(in) :: NSW

    ! Parallel tempering: exchange configurations with the neighbouring parameter set
    If (Tempering_due(NSW)) Call Tempering_step(group%walkers)

    ! Global moves on the whole space-time configuration
    If (get_Global_moves()) Call Global_step(group%walkers)

    ! Continuous fields: one Langevin, HMC or MALA step, as chosen by Update_scheme
    If (get_Langevin())          Call Langevin_update(group, NSW)
    If (get_HMC())               Call HMC_update(group, NSW)
    If (get_Global_MALA_moves()) Call MALA_update(group, NSW)

    ! Local updates, sweeping up and down in imaginary time; measurements happen inside the sweep
    If (get_sequential()) then
       Call Sweep_up(group)
       Call Sweep_down(group)
    endif
  End Subroutine Advance_group

end Program Main
