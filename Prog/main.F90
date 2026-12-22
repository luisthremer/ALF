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
       &                     get_nbin, get_nsweep, get_sequential, get_HMC, get_Langevin
  Use Hamiltonian_main, only: ham, Group_Comm
  Use Natural_Constants, only: Eps_small
  Use Control, only: Control_init, make_truncation
  Use Langevin_HMC_mod, only: Langevin_HMC_cache_pack
  Use langevin_step_mod, only: Step_record_begin, Step_record_checkpoint
  Use restart_set_mod, only: Set_writes_v2, Set_publish_walkers
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_bin_failed
  Use program_variant_mod, only: parallel_params_enabled
  Use comm_mod, only: comm_world, comm_rank, comm_barrier, comm_allreduce_sum_i4
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Use qmc_driver_mod, only: Restore_continuous_cache, Tempering_step, Global_step, Langevin_update, HMC_update, MALA_update
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_assert_ready, &
       &                    Walker_init_stack, Walker_init_GR, Walker_group_count, Walker_group_first, &
       &                    Walker_group_last
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Use tempering_mod, only: Tempering_init_obs, Tempering_due, Tempering_print
  Use qmc_hooks_mod, only: Device_setup, Device_upload, Device_load, Device_store, Device_host_sweep, Device_obs_flush, Flush_diagnostics

  Implicit none

  ! N_walkers independent Markov chains per process (one by default), advanced in walker groups
  Type (qmc_walker_t), allocatable :: walkers(:)
  Integer :: NBC, NSW, iw, ig, NBin_eff
  Logical :: prog_truncation
  Integer (kind=kind(0.d0)) :: count_bin_start, count_bin_end

  ! Parameters, model, fields, observables, update schemes
  Call QMC_init(walkers, NBin_eff)

  ! Initial configuration: UDV storage from Ltrot down to 0, then the Green function and phase on time slice 0
  Do iw = 1, size(walkers)
     Call Walker_alloc(walkers(iw))
     Call Device_setup(walkers, iw)
     Call Walker_init_stack(walkers(iw))
     Call Walker_init_GR(walkers(iw))
     Call Device_upload(walkers, iw)
     Call Restore_continuous_cache(walkers(iw))
     Call Walker_assert_ready(walkers(iw))
  Enddo
  ! Acceptance and precision statistics start with the first bin
  Call Control_init(Group_Comm,walkers%report)

  ! Each Langevin walker keeps the step of its input and of its last checkpoint beside them (#373).
  ! Continuous updates run with one walker per process.
  ! A restart set carries the step itself.
  If (get_Langevin() .and. .not.Set_writes_v2()) Call Step_record_begin(walkers(1)%Langevin_HMC%get_Delta_t_running())

  DO NBC = 1, get_NBin()
     ! New bin: observables to zero (G is on time slice 0)
     call system_clock(count_bin_start)
     Call ham%Init_obs(get_Ltau())
     Call Tempering_init_obs()

     DO NSW = 1, get_NSweep()
        ! Walker groups of walker_group_size walkers (acceleration file; default 1): every step advances a whole group
        DO ig = 1, Walker_group_count()
           associate (group => walkers(Walker_group_first(ig):Walker_group_last(ig)))
           Call Device_load(walkers, Walker_group_first(ig), Walker_group_last(ig))

             ! Parallel tempering: exchange configurations with the neighbouring parameter set (host code, bracketed by
             ! the slot walker_sync)
             If (Tempering_due(NSW)) Call Tempering_step(group)

             ! Global moves on the whole space-time configuration (host code, bracketed by walker_sync as above)
             If (get_Global_moves()) Call Global_step(group)

             ! Continuous fields: one Langevin, HMC or MALA step, as chosen by Update_scheme
             If (get_Langevin())          Call Langevin_update(group, NSW)
             If (get_HMC())               Call HMC_update(group, NSW)
             If (get_Global_MALA_moves()) Call MALA_update(group, NSW)

             ! Local updates, sweeping up and down in imaginary time; measurements happen inside the sweep
             Call Device_host_sweep(group, .true.)
             If (get_sequential()) then
                Call Sweep_up(group)
                Call Sweep_down(group)
             endif
             Call Device_host_sweep(group, .false.)

           Call Device_store(walkers, Walker_group_first(ig), Walker_group_last(ig))
           end associate
        ENDDO
     ENDDO

     ! Progress of every walker (#373): a bin is complete here
     Do iw = 1, size(walkers)
        walkers(iw)%report%bins = walkers(iw)%report%bins+1
        walkers(iw)%report%sweeps = walkers(iw)%report%sweeps+get_NSweep()
     Enddo

     ! End of bin: normalise and write the bin averages
     Call Device_obs_flush()
     Call Flush_diagnostics(walkers)
     Call ham%Pr_obs(get_Ltau())
     Call Tempering_print()
     Call Check_bin_written()

     ! Configurations for a restart (with the Langevin/HMC forces for a single walker, KNOWN_ISSUES L4)
     Do iw = 1, size(walkers)
        Call Walker_assert_ready(walkers(iw))
        If (size(walkers) == 1) Call Langevin_HMC_cache_pack(walkers(iw)%Langevin_HMC, &
             &   walkers(iw)%Metropolis_Langevin, walkers(iw)%sigma%f, walkers(iw)%sigma%restart_cache, &
             &   .not. (get_sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. get_Global_MALA_moves()), get_Ltau())
        If (.not.Set_writes_v2()) Call Fields_out(walkers(iw)%sigma, Group_Comm, walkers(iw)%rng, walkers(iw)%logical_id, &
             & walkers(iw)%parameter_group)
     Enddo
     If (Set_writes_v2()) then
        Call Set_publish_walkers(walkers, NBC)
     Else If (get_Langevin()) then
        Call Step_record_checkpoint(walkers(1)%Langevin_HMC%get_Delta_t_running())
     Endif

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

  ! Free everything, close the info file, remove RUNNING
  Call QMC_finalize(walkers, NBin_eff)

contains

  !> @brief No checkpoint may count a bin that data.h5 does not hold (#266). Collective: the other ranks of a
  !> parameter set, and under tempering all sets, would otherwise publish theirs while the writer stops.
  subroutine Check_bin_written()
    Integer :: n, failed, comm

    If (.not.hdf5_enabled) return
    comm = comm_world()
    If (parallel_params_enabled) comm = Group_Comm
    n = merge(1,0,io_hdf5_bin_failed())
    Call comm_allreduce_sum_i4(n, failed, comm)
    If (failed==0) return
    If (comm_rank(comm)==0) Write(error_unit,'(a)') 'ERROR: a bin could not be appended to data.h5; no checkpoint '// &
         & 'is written. The previous checkpoint is kept; data.h5 may hold a part of this bin.'
    Flush(error_unit)
    Call comm_barrier(comm)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine Check_bin_written

end Program Main
