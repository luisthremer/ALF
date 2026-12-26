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
!> Everything a run does before the first bin (QMC_init) and after the last one (QMC_finalize).
!>
!> @details
!> QMC_init: MPI and parameter-set groups, RUNNING lock, info file, parameters, model, fields, observables,
!> update schemes, walker layout. The walkers' initial UDV storage and Green function stay in main.F90.
!> QMC_finalize: frees everything, writes the end of the info file, removes RUNNING, ends MPI.
!> MPI and HDF5 are reached through comm_mod and io_adapter_mod (no preprocessor switch for them here, ticket #10).
!> The program-variant checks and names are in tempering_mod; the GPU switches of the old main program live here now
!> and move to the GPU adapter in the final form (ADR 0007).
!--------------------------------------------------------------------
! git.h defines ALF_YEAR (year of the last commit) for the copyright line of the start-up text
#include "git.h"
module qmc_init_mod

  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_RUNNING_FILE_FOUND
  Use mpi_shared_memory, only: mpi_shared_memory_init, deallocate_all_shared_memory
  Use QMC_runtime_var, only: get_global_mala_moves, get_global_tau_mala_moves, get_ltau, get_mpi_per_parameter_set, &
       &                     get_n_global_tau, get_n_global_tau_mala, get_nbin, get_nwrap, get_sequential_mala, &
       &                     read_and_broadcast_qmc_var_and_ham_name, set_mpi_per_parameter_set, &
       &                     apply_CPU_MAX_policy, get_N_walkers, get_Restart_import_configuration, get_Unstable_threshold
  Use Hamiltonian_main, only: ham, Clear_Ham_state, Set_Group_Comm, Ltrot, Group_Comm, &
       & Setup_observable_owners, Clear_observable_owners
  Use Control, only: Control_init, Control_startup, Control_Print, Control_set_threshold, Control_summary
  Use walker_report_mod, only: control_stats_t
  Use replay_mod, only: Replay_init, Replay_finish
  Use Trace_updates_mod, only: Trace_init, Trace_finish
  Use accel_config_mod, only: Accel_get_real
  Use tempering_mod, only: Tempering_setup, Tempering_folder, Tempering_probe
  Use lowrank_update_mod, only: Lowrank_finalize
  Use entanglement_mod, only: Init_Entanglement_replicas
  Use iso_fortran_env, only: error_unit
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_bin_failed, io_hdf5_bin_keep, io_hdf5_bin_undo
  Use text_bin_mod, only: Text_bin_failed, Text_bin_keep, Text_bin_undo
  Use program_variant_mod, only: parallel_params_enabled
  Use Langevin_HMC_mod, only: Langevin_history_select
  Use fs_mod, only: Remove_path
  Use restart_set_mod, only: Set_writes_v2, Set_present, Set_preflight, Set_accept, set_owner_t
  Use rng_selection_mod, only: rng_selection_t
  Use qmc_setup_mod, only: Init_hdf5_file, Setup_model, Setup_walker_fields, Setup_update_schemes, Setup_continuous, Write_info_parameters, &
       &                   Write_info_start, Write_info_end, Setup_accel
  Use comm_mod, only: is_root, comm_world, comm_world_rank, comm_world_size, comm_size, comm_split, comm_init, comm_finalize, &
       &              comm_abort, mpi_enabled, comm_rank, comm_barrier, comm_allreduce_sum_i4
  Use auto_tune_mod, only: Tune_check
  Use Hamiltonian_main, only: Ndim, N_FL
  Use QMC_runtime_var, only: get_ham_name
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_dealloc, Walker_assert_ready

  Implicit none
  private
  public :: QMC_init, QMC_finalize, Check_bin_written, file_info

  Character (len=64), protected :: file_info    ! info file of this parameter set (also read by qmc_hooks_mod)
  Character (len=64) :: file_git_info
  Real (Kind=Kind(0.d0)) :: chunk_size_gb   ! MPI shared memory chunk (GB); stays 0 without MPI
  Integer :: igroup                          ! index of this process's parameter set (MPI only)

contains

  !> @brief Set-up of a run, up to (not including) the walkers' initial Green function.
  !> @param walkers   allocated here, one per independent walker (N_walkers)
  !> @param NBin_eff  number of bins requested before the CPU_MAX policy; reduced if the run is truncated
  Subroutine QMC_init(walkers, NBin_eff)
    Type (qmc_walker_t), allocatable, intent(out) :: walkers(:)
    Integer, intent(out) :: NBin_eff
    Integer :: N_op, iw
    Type(rng_selection_t) :: selection
    Type(set_owner_t), allocatable :: inputs(:)
    Logical :: published, importing_set

    Call Control_startup()
    chunk_size_gb = 0.d0
    Call Start_parallel()
    Call Check_run_directory()
    published = Set_present()
    If (.not.published) Call Claim_run_directory()
    Call Set_up_groups(published)

    Call Write_info_start(file_info, file_git_info)
    Call read_and_broadcast_QMC_var_and_ham_name(Group_Comm)
    Call Setup_accel()
    importing_set = published .and. get_Restart_import_configuration()
    If (published) then
       Call Set_preflight(igroup,get_N_walkers(),comm_size(Group_Comm),get_Restart_import_configuration(),inputs)
       Call Claim_run_directory()
       If (.not.importing_set) Call Tempering_probe()
    Endif
    Call Init_shared_memory()
    NBin_eff = get_NBin()

    Call Setup_model(N_op)
    Call Tune_check(get_ham_name(), Ndim, N_FL, Ltrot)
    ! CPU_MAX > 0: run until the time limit (NBin is set very large)
    Call apply_CPU_MAX_policy()

    allocate(walkers(get_N_walkers()))
    Call Setup_walker_fields(walkers, N_op, selection, inputs)
    If (.not.importing_set) Call Open_data_file()

    Call Control_set_threshold(get_Unstable_threshold())
    Call Trace_init(comm_world_rank(),comm_world_size())
    Call Replay_init(walkers%report,walkers%parameter_group,walkers%logical_id)
    Call Control_init(Group_Comm,walkers%report)
    Call ham%Alloc_obs(get_Ltau())
    Call Setup_observable_owners(walkers%obs, walkers%logical_id)
    Do iw = 1, size(walkers)
       Call Walker_assert_ready(walkers(iw))
       Call Walker_layout(walkers(iw), Ltrot, get_Nwrap())
    Enddo
    Call Setup_update_schemes(walkers(1)%sigma, N_op, file_info)
    Do iw = 1, size(walkers)
       Call Setup_continuous(walkers(iw))
    Enddo
    Call Write_info_parameters(walkers(1)%sigma, file_info, walkers(1)%NSTM, N_op, chunk_size_gb, selection)

    If (importing_set) Call Tempering_probe()
    If (published) Call Set_accept(importing_set)
    If (importing_set) Call Open_data_file()
  end Subroutine QMC_init

  !> @brief Finish each complete parameter set. Remove RUNNING and end MPI only on success.
  !> @param bin_lost This parameter set had to undo its last bin (#266).
  Subroutine QMC_finalize(walkers, NBin_eff, bin_lost)
    Type (qmc_walker_t), allocatable, intent(inout) :: walkers(:)
    Integer, intent(in) :: NBin_eff
    Logical, intent(in), optional :: bin_lost
    Integer :: iw, n_lost
    Logical :: lost
    Character(len=64) :: scheme
    Type(control_stats_t) :: totals

    lost = .false.
    If (present(bin_lost)) lost = bin_lost
    If (.not.lost) then
       scheme = walkers(1)%Langevin_HMC%get_Update_scheme()
       Call Replay_finish(walkers%report)
       Call Trace_finish(walkers%report)
       Call Control_summary(walkers%report,totals)
       Call Lowrank_finalize(walkers%updates%pending%counts)
       Call Clear_observable_owners(walkers%obs)
       ! Only Group_Comm participates. A short set can report while other sets are still running.
       If (parallel_params_enabled) Call Finish_info()
    Endif

    ! All sets, including a failed one, meet here before clean can exchange Langevin steps.
    ! This vote also keeps RUNNING until every set has closed its files. Only world rank zero
    ! can still write Langevin_time_steps, and it closes that file before releasing RUNNING.
    n_lost = 0
    If (parallel_params_enabled) Call comm_allreduce_sum_i4(merge(1,0,lost), n_lost, comm_world())
    If (.not.lost) then
       If (n_lost>0) Call Langevin_history_select(.false., write_history=.false.)
       Do iw = 1, size(walkers)
          Call walkers(iw)%Langevin_HMC%clean()
          Call walkers(iw)%Metropolis_Langevin%clean()
          ! the history file has one step per rank: that of its first walker (the records hold the step of every walker)
          If (iw==1 .and. size(walkers)>1) Call Langevin_history_select(.false., write_history=.false.)
          Call Walker_dealloc(walkers(iw))
       Enddo
       deallocate(walkers)
       Call Clear_Ham_state()
       if (mpi_enabled) call deallocate_all_shared_memory
       If (.not.parallel_params_enabled) Call Finish_info()
    Endif
    If (n_lost>0) Call Stop_if_a_bin_was_lost(lost)
    Call Release_run_directory()
    Call comm_finalize()

  Contains
    Subroutine Finish_info()
      Call Control_Print(totals,Group_Comm, scheme, get_Global_MALA_moves(), &
           &              get_Sequential_MALA(), get_Global_tau_MALA_moves())
      Call Write_info_end(file_info, NBin_eff, totals)
    End Subroutine Finish_info
  end Subroutine QMC_finalize

  !> @brief No checkpoint may count a bin that the measurement files do not hold (#266, #417). Collective: if any rank
  !> that publishes together with this one could not append, all of them set their data files back to the bins before this one and
  !> the run stops. Under PARALLEL_PARAMS without restart sets every parameter set publishes on its own: its ranks
  !> only return lost = .true., so that the other sets are not killed between an append and their checkpoint.
  !> @param lost  .true.: publish nothing, run no further bin and pass the loss to QMC_finalize.
  Subroutine Check_bin_written(lost)
    Logical, intent(out) :: lost
    Character(:), allocatable :: files
    Integer :: n, failed, comm
    Logical :: all_together

    lost = .false.
    files = 'the measurement files'
    If (hdf5_enabled) files = 'data.h5'
    all_together = .not.parallel_params_enabled .or. Set_writes_v2()
    comm = comm_world()
    If (.not.all_together) comm = Group_Comm
    n = merge(1,0,io_hdf5_bin_failed() .or. Text_bin_failed())
    Call comm_allreduce_sum_i4(n, failed, comm)
    If (failed==0) then
       Call io_hdf5_bin_keep()
       Call Text_bin_keep()
       return
    Endif
    Call io_hdf5_bin_undo()
    Call Text_bin_undo()
    Call comm_barrier(comm)
    If (comm_rank(comm)==0) Write(error_unit,'(a)') 'ERROR: a bin could not be appended to '//files//'; no checkpoint '// &
         & 'is written. The previous checkpoint is kept and '//files//' set back to the bins before this one.'
    Flush(error_unit)
    Call comm_barrier(comm)
    If (all_together) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    lost = .true.
  end Subroutine Check_bin_written

  !> @brief After a failed world vote, leave RUNNING and stop together once healthy sets have finished.
  !> No single step history describes the checkpoints of both the failed and the completed sets.
  Subroutine Stop_if_a_bin_was_lost(lost)
    Logical, intent(in) :: lost

    If (is_root(comm_world())) then
       If (.not.Remove_path('Langevin_time_steps')) Write(error_unit,'(a)') &
            & 'ERROR: cannot remove stale Langevin_time_steps. Remove it before restarting.'
    Endif
    If (.not.lost .and. is_root(Group_Comm)) Write(error_unit,'(a)') 'ERROR: another parameter set could not append '// &
         & 'a bin to its measurement files (see above); the bins of this set are complete.'
    Flush(error_unit)
    Call comm_barrier(comm_world())
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end Subroutine Stop_if_a_bin_was_lost

  !> @brief MPI_INIT (no-op without MPI).
  Subroutine Start_parallel()
    Call comm_init()
  end Subroutine Start_parallel

  !> @brief Claim the run folder after checking the lock and any published set.
  Subroutine Claim_run_directory()
    Integer :: ios, run_unit

    If (.not.is_root(comm_world())) return
    open (newunit=run_unit, file='RUNNING', status='new', action='write', iostat=ios)
    If (ios/=0) then
       Write(error_unit,*) 'ERROR: cannot create RUNNING. Check for another run in this directory.'
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    write (run_unit,*) "ALF is running"
    close (run_unit)
  End Subroutine Claim_run_directory

  !> @brief Print the licence and stop if RUNNING exists (another or a crashed run).
  Subroutine Check_run_directory()
    Logical :: run_file_exists
    If (.not. is_root(comm_world())) return
    write (*,*) "ALF Copyright (C) 2016 - " // ALF_YEAR // " The ALF project contributors"
    write (*,*) "This Program comes with ABSOLUTELY NO WARRANTY; for details see LICENSE"
    write (*,*) "This is free software, and you are welcome to redistribute it under certain conditions."
    inquire (file='RUNNING', exist=run_file_exists)
    if (run_file_exists) then
       write (error_unit,*)
       write (error_unit,*) "ALF is already running or the previous run failed."
       write (error_unit,*) "Please ensure the following:"
       write (error_unit,*) " * Make sure no other simulation is currently running in this directory"
       write (error_unit,*) "   (Wait until the previous run is finished; it will automatically remove RUNNING)"
       write (error_unit,*) " * If the previous run crashed, make sure that"
       write (error_unit,*) "    1) the data files are not corrupted"
       write (error_unit,*) "       (run the analysis)"
       write (error_unit,*) "    2) the configuration files are not corrupted"
       write (error_unit,*) "       (e.g., h5dump confout_*.h5 or check number of lines in confout_*)"
       write (error_unit,*) "    3) check the measurement bins against the checkpoint before resuming"
       write (error_unit,*) "       Keep confout.manifest and its files together. Use a new folder for a fresh run."
       write (error_unit,*) "    4) remove the file RUNNING manually before resubmition"
       write (error_unit,*) "Afterwards, you may rerun the simulation."
       if (mpi_enabled) then
          call comm_abort(comm_world(), 1)
       else
          CALL Terminate_on_error(ERROR_RUNNING_FILE_FOUND,__FILE__,__LINE__)
       endif
    end if
  end Subroutine Check_run_directory

  !> @brief Deletes RUNNING: the run finished normally.
  Subroutine Release_run_directory()
    Integer :: run_unit

    If (is_root(comm_world())) then
       open(newunit=run_unit, file='RUNNING', status='old')
       close(run_unit, status='delete')
    endif
  end Subroutine Release_run_directory

  !> @brief Tempering checks, parameter-set communicators, shared memory, entanglement replicas, info file names.
  Subroutine Set_up_groups(published)
    Logical, intent(in) :: published
    Integer :: Isize, Irank, Isize_g, color, key, comm_sub
    ISIZE = comm_world_size()
    IRANK = comm_world_rank()
    igroup = 0

    Call Tempering_setup(Isize)
    If (.not.published) Call Tempering_probe()

    ! Parameter-set communicators and shared memory exist only with MPI (without it Group_Comm stays unset)
    if (mpi_enabled) then
       color = irank/get_mpi_per_parameter_set()
       key   =  0
       comm_sub = comm_split(comm_world(), color, key)
       call Set_Group_Comm(comm_sub)
       Isize_g = comm_size(Group_Comm)
       igroup = irank/isize_g
    endif
    ! Entanglement replicas (deactivates the entanglement measurements without MPI)
    call Init_Entanglement_replicas(Group_Comm)

    file_info = Tempering_folder(igroup)//"info"
    file_git_info = Tempering_folder(igroup)//"info_git"
  end Subroutine Set_up_groups

  !> @brief Shared memory of the parameter set (MPI only): blocks of shm_chunk_gb of the acceleration file; 0 = plain Fortran
  !> allocation. After the acceleration file is read, before the first shared allocation (Setup_model).
  Subroutine Init_shared_memory()
    If (.not. mpi_enabled) Return
    chunk_size_gb = Accel_get_real('shm_chunk_gb')
    Call mpi_shared_memory_init(Group_Comm, chunk_size_gb)
  end Subroutine Init_shared_memory

  !> @brief Creates the HDF5 data file (Temp_<igroup>/data.h5 with tempering); no-op without HDF5.
  Subroutine Open_data_file()
    Character (len=64) :: file_dat
    file_dat = Tempering_folder(igroup)//"data.h5"
    Call Init_hdf5_file(file_dat)
  end Subroutine Open_data_file

end module qmc_init_mod
