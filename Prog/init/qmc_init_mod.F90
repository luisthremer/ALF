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
!> The program-variant (TEMPERING, PARALLEL_PARAMS) and GPU switches of the old main program live here now; in the
!> final form they move to their modules / the GPU adapter (ADR 0007).
!--------------------------------------------------------------------
module qmc_init_mod

  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_RUNNING_FILE_FOUND
  Use mpi_shared_memory, only: mpi_shared_memory_init, deallocate_all_shared_memory
  Use QMC_runtime_var, only: get_global_mala_moves, get_global_tau_mala_moves, get_ltau, get_mpi_per_parameter_set, &
       &                     get_n_global_tau, get_n_global_tau_mala, get_nbin, get_nwrap, get_sequential_mala, &
       &                     read_and_broadcast_qmc_var_and_ham_name, set_mpi_per_parameter_set, &
       &                     apply_CPU_MAX_policy, get_N_walkers, get_Unstable_threshold
#if defined(TEMPERING)
  Use QMC_runtime_var, only: read_and_broadcast_TEMPERING_var, check_tempering_directories
#endif
  Use Hamiltonian_main, only: ham, Clear_Ham_state, Set_Group_Comm, Ltrot, Group_Comm
  Use Control, only: Control_init, Control_Print, Control_set_threshold
  Use accel_config_mod, only: Accel_get_real
  Use Global_mod, only: Global_Tempering_setup
  Use Wrapgr_mod, only: Wrapgr_dealloc
  Use lowrank_update_mod, only: Lowrank_finalize
  Use entanglement_mod, only: Init_Entanglement_replicas
  Use iso_fortran_env, only: error_unit
  Use Langevin_HMC_mod, only: Langevin_HMC, Metropolis_Langevin
  Use qmc_setup_mod, only: Init_hdf5_file, Setup_model, Setup_walker_fields, Setup_update_schemes, Write_info_parameters, &
       &                   Write_info_start, Write_info_end, Setup_accel
#ifdef ALF_GPU
  Use qmc_setup_mod, only: Finalize_gpu
#endif
  Use comm_mod, only: is_root, comm_world, comm_world_rank, comm_world_size, comm_size, comm_split, comm_init, comm_finalize, &
       &              comm_abort, mpi_enabled
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_dealloc

  Implicit none
  private
  public :: QMC_init, QMC_finalize, file_info

  Character (len=64), protected :: file_info    ! info file of this parameter set (also read by Device_setup)
  Character (len=64) :: file_git_info
  Real (Kind=Kind(0.d0)) :: chunk_size_gb   ! MPI shared memory chunk (GB); stays 0 without MPI
  Integer :: igroup                          ! index of this process's parameter set (MPI only)

contains

  !> @brief Set-up of a run, up to (not including) the walkers' initial Green function.
  !> @param walkers   allocated here, one per independent chain (N_walkers)
  !> @param NBin_eff  number of bins requested before the CPU_MAX policy; reduced if the run is truncated
  Subroutine QMC_init(walkers, NBin_eff)
    Type (qmc_walker_t), allocatable, intent(out) :: walkers(:)
    Integer, intent(out) :: NBin_eff
    Integer :: N_op, iw

    chunk_size_gb = 0.d0
    Call Start_parallel()
    Call Claim_run_directory()
    Call Set_up_groups()

    Call Write_info_start(file_info, file_git_info)
    Call read_and_broadcast_QMC_var_and_ham_name(Group_Comm)
    Call Setup_accel()
    Call Init_shared_memory()
    NBin_eff = get_NBin()

    Call Setup_model(N_op)
    ! CPU_MAX > 0: run until the time limit (NBin is set very large)
    Call apply_CPU_MAX_policy()

    allocate(walkers(get_N_walkers()))
    Call Setup_walker_fields(walkers, N_op)
    Call Open_data_file()

    Call Control_set_threshold(get_Unstable_threshold())
    Call Control_init(Group_Comm)
    Call ham%Alloc_obs(get_Ltau())
    Do iw = 1, size(walkers)
       Call Walker_layout(walkers(iw), Ltrot, get_Nwrap())
    Enddo
    Call Setup_update_schemes(N_op, file_info)
    Call Write_info_parameters(file_info, walkers(1)%NSTM, N_op, chunk_size_gb)

  end Subroutine QMC_init

  !> @brief Clean-up after the last bin: frees all state, closes the info file, removes RUNNING, ends MPI.
  Subroutine QMC_finalize(walkers, NBin_eff)
    Type (qmc_walker_t), allocatable, intent(inout) :: walkers(:)
    Integer, intent(in) :: NBin_eff
    Integer :: iw

#ifdef ALF_GPU
    Call Finalize_gpu()
#endif
    Do iw = 1, size(walkers)
       Call Walker_dealloc(walkers(iw))
    Enddo
    deallocate(walkers)
    If (get_N_Global_tau() > 0 .or. get_N_Global_tau_MALA() > 0 .or. get_Sequential_MALA()) Call Wrapgr_dealloc
    Call Lowrank_finalize()
    Call Clear_Ham_state()
    if (mpi_enabled) call deallocate_all_shared_memory
    Call Control_Print(Group_Comm, Langevin_HMC%get_Update_scheme(), get_Global_MALA_moves(), &
         &              get_Sequential_MALA(), get_Global_tau_MALA_moves())
    Call Write_info_end(file_info, NBin_eff)
    Call Langevin_HMC%clean()
    Call Metropolis_Langevin%clean()
    Call Release_run_directory()
    Call comm_finalize()
  end Subroutine QMC_finalize

  !> @brief MPI_INIT (no-op without MPI).
  Subroutine Start_parallel()
    Call comm_init()
  end Subroutine Start_parallel

  !> @brief Prints the licence and creates the file RUNNING; stops if it exists (another or a crashed run).
  Subroutine Claim_run_directory()
    Logical :: run_file_exists
    If (.not. is_root(comm_world())) return
    write (*,*) "ALF Copyright (C) 2016 - 2026 The ALF project contributors"
    write (*,*) "This Program comes with ABSOLUTELY NO WARRANTY; for details see license.GPL"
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
       write (error_unit,*) "    3) If either data or configuration file are currupted (rare event), either"
       write (error_unit,*) "       * [PREFERED] remove them and start fresh (safe)"
       write (error_unit,*) "       * repair them (if you know what you are doing)"
       write (error_unit,*) "         (difficult or impossible; ensure data and configuration files synced)"
       write (error_unit,*) "    4) remove the file RUNNING manually before resubmition"
       write (error_unit,*) "Afterwards, you may rerun the simulation."
       if (mpi_enabled) then
          call comm_abort(comm_world(), 1)
       else
          CALL Terminate_on_error(ERROR_RUNNING_FILE_FOUND,__FILE__,__LINE__)
       endif
    else
       open (unit=5, file='RUNNING', status='replace', action='write')
       write (5,*) "ALF is running"
       close (5)
    end if
  end Subroutine Claim_run_directory

  !> @brief Deletes RUNNING: the run finished normally.
  Subroutine Release_run_directory()
    If (is_root(comm_world())) then
       open(unit=5, file='RUNNING', status='old')
       close(5, status='delete')
    endif
  end Subroutine Release_run_directory

  !> @brief Tempering checks, parameter-set communicators, shared memory, entanglement replicas, info file names.
  Subroutine Set_up_groups()
    Integer :: Isize, Irank, Isize_g, color, key, comm_sub
    ISIZE = comm_world_size()
    IRANK = comm_world_rank()
    igroup = 0

#if defined(TEMPERING)
    if (.not. mpi_enabled) then
       Write(error_unit,*) 'Mpi has to be defined for tempering runs'
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    call read_and_broadcast_TEMPERING_var()
    if ( mod(ISIZE,get_mpi_per_parameter_set()) .ne. 0 ) then
       Write (error_unit,*) "The number of MPI processes (", ISIZE, ") is not a multiple of mpi_per_parameter_set (", &
            &               get_mpi_per_parameter_set(), ")"
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    ! Exchange_Step pairs the parameter sets: it needs an even number of them (not for PARALLEL_PARAMS)
#if !defined(PARALLEL_PARAMS)
    if ( mod(ISIZE/get_mpi_per_parameter_set(),2) .ne. 0 ) then
       Write (error_unit,*) "Tempering needs an even number (>= 2) of parameter sets (MPI processes / mpi_per_parameter_set)"
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
#endif
    call check_tempering_directories()
    Call Global_Tempering_setup
#else
    if (mpi_enabled) call set_mpi_per_parameter_set(Isize)
#endif
#if defined(PARALLEL_PARAMS) && !defined(TEMPERING)
    Write(error_unit,*) 'TEMPERING has to be defined for PARALLEL_PARAMS'
    CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
#endif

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

#if defined(TEMPERING)
    write(file_info,'(A,I0,A)') "Temp_",igroup,"/info"
    write(file_git_info,'(A,I0,A)') "Temp_",igroup,"/info_git"
#else
    file_info = "info"
    file_git_info = "info_git"
#endif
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
#if defined(TEMPERING)
    write(file_dat,'(A,I0,A)') "Temp_",igroup,"/data.h5"
#else
    file_dat = "data.h5"
#endif
    Call Init_hdf5_file(file_dat)
  end Subroutine Open_data_file

end module qmc_init_mod
