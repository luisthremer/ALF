!  Copyright (C) 2016 - 2026 The ALF project
!  (GPL v3 header as in Prog/main.F90)
!
!  PROTOTYPE B (ticket luisthremer/ALF#8), throwaway: not merged. See prototypes/main/COMPARE.md.

!--------------------------------------------------------------------
!> @brief
!> Everything a run does before the first bin (QMC_init) and after the last one (QMC_finalize).
!>
!> @details
!> QMC_init: MPI and parameter-set groups, RUNNING lock, info file, parameters, model, fields, observables,
!> update schemes, and every walker's initial UDV storage and Green function on time slice 0.
!> QMC_finalize: frees everything, writes the end of the info file, removes RUNNING, ends MPI.
!> The platform (MPI, HDF5, GPU) and program-variant (TEMPERING, PARALLEL_PARAMS) switches of the old main
!> program live here now; in the final form they move to comm_mod / Global_mod / the GPU adapter (ADR 0007).
!--------------------------------------------------------------------
module qmc_init_mod

#ifdef MPI
  Use mpi
#endif
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_RUNNING_FILE_FOUND
  Use mpi_shared_memory, only: mpi_shared_memory_init, deallocate_all_shared_memory
  Use QMC_runtime_var, only: get_global_mala_moves, get_global_tau_mala_moves, get_ltau, get_mpi_per_parameter_set, &
       &                     get_n_global_tau, get_n_global_tau_mala, get_nbin, get_nwrap, get_sequential_mala, &
       &                     read_and_broadcast_qmc_var_and_ham_name, set_mpi_per_parameter_set, &
       &                     apply_CPU_MAX_policy, get_N_walkers
#if defined(TEMPERING)
  Use QMC_runtime_var, only: read_and_broadcast_TEMPERING_var, check_tempering_directories
#endif
  Use Hamiltonian_main, only: ham, Clear_Ham_state, Set_Group_Comm, Ltrot, Group_Comm
  Use Control, only: Control_init, Control_Print
  Use Global_mod, only: Global_Tempering_setup
  Use Wrapgr_mod, only: Wrapgr_dealloc
  Use lowrank_update_mod, only: Lowrank_finalize
  Use entanglement_mod, only: Init_Entanglement_replicas
  Use iso_fortran_env, only: error_unit
  Use Langevin_HMC_mod, only: Langevin_HMC, Metropolis_Langevin
#if defined(HDF5)
  Use qmc_setup_mod, only: Init_hdf5_file
#endif
  Use qmc_setup_mod, only: Setup_model, Setup_walker_fields, Setup_update_schemes, Write_info_parameters, &
       &                   Write_info_start, Write_info_end
#ifdef ALF_GPU
  Use qmc_setup_mod, only: Setup_gpu, Setup_gpu_stack, Finalize_gpu
  Use gpu_stab_mod, only: gpu_walker_store
#endif
  Use comm_mod, only: is_root, comm_world
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, &
       &                    Walker_activate, Walker_deactivate, Walker_init_stack, Walker_init_GR

  Implicit none
  private
  public :: QMC_init, QMC_finalize

  Character (len=64) :: file_info, file_git_info
  Real (Kind=Kind(0.d0)) :: chunk_size_gb   ! MPI shared memory chunk (GB); stays 0 without MPI
  Integer :: igroup                          ! index of this process's parameter set (MPI only)

contains

  !> @brief Set-up of a run, up to the Green function on time slice 0 of every walker.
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
    NBin_eff = get_NBin()

    Call Setup_model(N_op)
    ! CPU_MAX > 0: run until the time limit (NBin is set very large)
    Call apply_CPU_MAX_policy()

    allocate(walkers(get_N_walkers()))
    Call Setup_walker_fields(walkers, N_op)
    Call Open_data_file()

    Call Control_init(Group_Comm)
    Call ham%Alloc_obs(get_Ltau())
    Do iw = 1, size(walkers)
       Call Walker_layout(walkers(iw), Ltrot, get_Nwrap())
    Enddo
    Call Setup_update_schemes(N_op, file_info)
    Call Write_info_parameters(file_info, walkers(1)%NSTM, N_op, chunk_size_gb)

    ! Initial storage from Ltrot down to 0, then the Green function and phase on time slice 0
    Do iw = 1, size(walkers)
       Call Walker_activate(walkers(iw))
       Call Walker_alloc(walkers(iw))
#ifdef ALF_GPU
       If (iw == 1) Call Setup_gpu(walkers(iw), file_info)   ! the model mirror is built once
#endif
       Call Walker_init_stack(walkers(iw))
       Call Walker_init_GR(walkers(iw))
#ifdef ALF_GPU
       Call Setup_gpu_stack(walkers(iw))
       Call gpu_walker_store(iw, size(walkers))
#endif
       Call Walker_deactivate(walkers(iw))
    Enddo

    ! Acceptance and precision statistics start with the first bin
    Call Control_init(Group_Comm)
  end Subroutine QMC_init

  !> @brief Clean-up after the last bin: frees all state, closes the info file, removes RUNNING, ends MPI.
  Subroutine QMC_finalize(walkers, NBin_eff)
    Type (qmc_walker_t), allocatable, intent(inout) :: walkers(:)
    Integer, intent(in) :: NBin_eff
    Integer :: iw
#ifdef MPI
    Integer :: ierr
#endif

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
#if defined(MPI)
    call deallocate_all_shared_memory
#endif
    Call Control_Print(Group_Comm, Langevin_HMC%get_Update_scheme(), get_Global_MALA_moves(), &
         &              get_Sequential_MALA(), get_Global_tau_MALA_moves())
    Call Write_info_end(file_info, NBin_eff)
    Call Langevin_HMC%clean()
    Call Metropolis_Langevin%clean()
    Call Release_run_directory()
#ifdef MPI
    CALL MPI_FINALIZE(ierr)
#endif
  end Subroutine QMC_finalize

  !> @brief MPI_INIT (no-op without MPI).
  Subroutine Start_parallel()
#ifdef MPI
    Integer :: ierr
    CALL MPI_INIT(ierr)
#endif
  end Subroutine Start_parallel

  !> @brief Prints the licence and creates the file RUNNING; stops if it exists (another or a crashed run).
  Subroutine Claim_run_directory()
    Logical :: run_file_exists
#ifdef MPI
    Integer :: ierr
#endif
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
#ifdef MPI
       call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
#else
       CALL Terminate_on_error(ERROR_RUNNING_FILE_FOUND,__FILE__,__LINE__)
#endif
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
#ifdef MPI
    character(64), parameter :: name="ALF_SHM_CHUNK_SIZE_GB"
    character(64) :: chunk_size_str
    Integer :: Isize, Irank, Isize_g, color, key, comm_split, ierr
    CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
    CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
#endif

#if defined(TEMPERING) && defined(MPI)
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
#elif !defined(TEMPERING)  && defined(MPI)
    call set_mpi_per_parameter_set(Isize)
#elif defined(TEMPERING)  && !defined(MPI)
    Write(error_unit,*) 'Mpi has to be defined for tempering runs'
    CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
#endif
#if defined(PARALLEL_PARAMS) && !defined(TEMPERING)
    Write(error_unit,*) 'TEMPERING has to be defined for PARALLEL_PARAMS'
    CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
#endif

#ifdef MPI
    color = irank/get_mpi_per_parameter_set()
    key   =  0
    call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,key,comm_split, ierr)
    call Set_Group_Comm(comm_split)
    call MPI_Comm_size(Group_Comm, Isize_g, ierr)
    igroup = irank/isize_g
    ! ALF_SHM_CHUNK_SIZE_GB > 0: shared memory blocks of that size; unset or <= 0: plain Fortran allocation
    CALL GET_ENVIRONMENT_VARIABLE(Name, VALUE=chunk_size_str, STATUS=ierr)
    if (ierr==0) then
       read(chunk_size_str,*,IOSTAT=ierr) chunk_size_gb
    endif
    if (ierr/=0 .or. chunk_size_gb<0) then
       chunk_size_gb=0
    endif
    CALL mpi_shared_memory_init(Group_Comm, chunk_size_gb)
#endif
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

  !> @brief Creates the HDF5 data file (Temp_<igroup>/data.h5 with tempering); no-op without HDF5.
  Subroutine Open_data_file()
#if defined(HDF5)
    Character (len=64) :: file_dat
#if defined(TEMPERING)
    write(file_dat,'(A,I0,A)') "Temp_",igroup,"/data.h5"
#else
    file_dat = "data.h5"
#endif
    Call Init_hdf5_file(file_dat)
#endif
  end Subroutine Open_data_file

end module qmc_init_mod
