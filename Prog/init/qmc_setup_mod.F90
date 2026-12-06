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

! git.h defines GIT, GIT_COMMIT_HASH and GIT_BRANCH for the info output
#include "git.h"

Module qmc_setup_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Setup steps of a run that main calls once before the bin loop (model,
  !> fields, update schemes, HDF5 file) and the output to the info file.
  !--------------------------------------------------------------------

  Use Hamiltonian_main, only: ham, Alloc_Ham, Validate_Ham_Variables, Setup_flavor_map, &
       &                      N_FL, N_FL_eff, Ltrot, Thtrot, Op_T, Op_V, nsigma, WF_L, WF_R, &
       &                      Calc_Fl, Calc_Fl_map, Projector, Group_Comm, leap_frog_bulk
  Use QMC_runtime_var, only: apply_Langevin_overrides, &
       &                     check_compatibility_reconstruct_greens_function, &
       &                     check_langevin_schemes_and_variables, check_MALA_variables, &
       &                     check_Langevin_HMC_variables, &
       &                     check_projector_Ltau, check_Nt_sequential_range, &
       &                     check_update_schemes_compatibility, get_Amplitude, get_CPU_MAX, &
       &                     get_Delta_t_Langevin_HMC, get_Delta_t_MALA_global, &
       &                     get_Delta_t_MALA_global_tau, get_Delta_t_MALA_sequential, &
       &                     get_Global_MALA_moves, get_Global_moves, get_Global_tau_MALA_moves, &
       &                     get_Global_tau_moves, get_ham_name, get_HMC, get_Langevin, &
       &                     get_Leapfrog_Steps, get_LOBS_EN, get_LOBS_ST, get_Ltau, get_Max_Force, &
       &                     get_MAX_Force_MALA_global, get_Max_Force_MALA_global_tau, &
       &                     get_Max_Force_MALA_sequential, get_N_Global, get_N_Global_MALA_sweeps, &
       &                     get_N_Global_tau, get_N_Global_tau_MALA, get_N_HMC_sweeps, get_NBin, &
       &                     get_NSweep, get_Nt_sequential_end, get_Nt_sequential_start, get_Nwrap, &
       &                     get_Propose_S0, get_sequential, get_Sequential_MALA, &
       &                     get_N_walkers, &
       &                     set_default_global_tau_sampling, &
       &                     set_default_values_measuring_interval, set_N_Global_tau, &
       &                     set_N_Global_tau_MALA, set_Nt_sequential_end, set_Nt_sequential_start
  Use tempering_mod, only: Tempering_write_info, Tempering_warn_langevin, Tempering_langevin_override
  Use runtime_error_mod, only: Terminate_on_error, ERROR_HAMILTONIAN, ERROR_GENERIC
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use measure_mod, only: Measure_declare_settings
  Use Wrapgr_mod, only: Wrapgr_alloc
  Use lowrank_update_mod, only: Lowrank_init, Lowrank_declare_settings
  Use accel_config_mod, only: Accel_check, Accel_get_str, Accel_get_int, Accel_write_info, Accel_declare_real, ACCEL_STABLE
  Use cgr1_mod, only: Cgr_declare_settings, Cgr_apply_settings
  Use householder_qr_mod, only: Householder_qr_declare_settings
  Use stabilisation_mod, only: Stab_declare, Stab_pick
  Use Tau_m_mod, only: Tau_m_declare_settings
  Use time_displaced_mod, only: Tau_step_declare, Tau_step_pick
  Use slot_forces_mod, only: Forces_declare, Forces_pick
  Use slot_walker_sync_mod, only: Walker_sync_declare, Walker_sync_pick, Walker_sync_declare_settings
  Use accelerate_mod, only: Accel_init, Accel_declare_slots, Accel_dispatch, Local_update_on_device
  Use debug_config_mod, only: Debug_banner, Debug_check_env, Debug_write_info
  Use set_random, only: Set_Random_number_Generator
  Use Langevin_HMC_mod, only: Langevin_HMC, Metropolis_Langevin, Langevin_HMC_cache_restore, Langevin_declare_settings
  Use Natural_Constants, only: Eps_small
  Use mpi_shared_memory, only: use_mpi_shm
  Use comm_mod, only: is_root, comm_size, comm_rank, comm_world, mpi_enabled
  Use qmc_walker_mod, only: qmc_walker_t, Walker_deactivate
  Use iso8601_datetime_mod, only: iso8601_datetime
  Use iso_fortran_env, only: output_unit, error_unit
#ifdef ALF_GPU
  Use device_memory_mod, only: nsigma_d, Sync_to_device
  Use gpu_state_mod, only: gpu_state_setup, gpu_state_finalize, gpu_active, Gpu_declare_settings
  Use gpu_wrap_mod, only: gpu_wrap_hook, Wrap_declare_settings
  Use gpu_lowrank_mod, only: gpu_lr_finalize, Gpu_lr_declare_settings
  Use gpu_vxb_mod, only: Vxb_declare_settings
  Use gpu_update_mod, only: gpu_g_host_wrote, gpu_upd_finalize, Gpu_local_declare_settings
  Use householder_qr_device_mod, only: Householder_qr_device_declare_settings
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_setup, gpu_stab_hook, gpu_stab_finalize, gpu_stab_put_udv, gpu_walker_finalize
  Use gpu_measure_mod, only: gpu_measure_setup, gpu_measure_finalize, Obs_declare_settings
  Use gpu_tau_mod, only: gpu_tau_setup, gpu_tau_finalize, Tau_device_declare_settings
  Use gpu_langevin_mod, only: Lang_declare_settings, gpu_lang_check, gpu_lang_finalize
#endif
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_create_data_file

  Implicit none
  private

  public :: Init_hdf5_file
  public :: Write_info_end, Write_info_start, Write_info_parameters, Setup_update_schemes, Setup_fields, Setup_model, &
       &    Setup_walker_fields, Setup_accel
#if defined(ALF_GPU)
  public :: Setup_gpu, Setup_gpu_stack, Finalize_gpu
#endif

  contains


    !--------------------------------------------------------------------
    !> @brief
    !> The acceleration settings (ADR 0004): every variant offers itself to its slot and declares its settings, the slots
    !> are declared, then the acceleration file read with the parameters is checked (stops the run on a bad file) and the
    !> dispatcher fills every slot with the chosen variant. Before Setup_model.
    !> Accel_init first installs the variants of the build's backend (the device la_* of a GPU build).
    !--------------------------------------------------------------------
    Subroutine Setup_accel()
      Call Accel_init()
      If (is_root(comm_world())) Call Debug_banner(output_unit)   ! red banner of a debug build (nothing in production)
      Call Debug_check_env()     ! environment switches that moved to the debug namelist stop the run in every build
      Call Hop_declare_settings()
      Call Measure_declare_settings()
#ifdef ALF_GPU
      Call Gpu_local_declare_settings()           ! device variants of local_update first (plain names, the default); host ones as <name>_host
      Call Lowrank_declare_settings('_host')
#else
      Call Lowrank_declare_settings()
#endif
      Call Cgr_declare_settings()
      Call Householder_qr_declare_settings()   ! stabilisation schemes, then the dispatcher's stab_scheme
#ifdef ALF_GPU
      Call Householder_qr_device_declare_settings()   ! device variant (default variant of the scheme in a GPU build)
#endif
      Call Stab_declare()
      Call Tau_m_declare_settings()            ! slot time_displaced: host variant
#ifdef ALF_GPU
      Call Tau_device_declare_settings()       ! device variant (default in a GPU build)
#endif
      Call Tau_step_declare()
      Call Langevin_declare_settings()         ! slot langevin_forces (host variant)
      Call Walker_sync_declare_settings()      ! slot walker_sync (host variant)
      If (mpi_enabled) Call Accel_declare_real('shm_chunk_gb', 0.d0, 0.d0, 1.d6, ACCEL_STABLE)   ! 0: plain Fortran allocation
#ifdef ALF_GPU
      Call Gpu_declare_settings()
      Call Wrap_declare_settings()
      Call Vxb_declare_settings()
      Call Obs_declare_settings()
      Call Gpu_lr_declare_settings()
      Call Lang_declare_settings()
#endif
      Call Forces_declare()
      Call Walker_sync_declare()
      Call Accel_declare_slots()
      Call Accel_check()
      Call Accel_dispatch()
      Call Stab_pick()           ! stops if stab_scheme does not support this build's STAB storage layout
      Call Tau_step_pick()
      Call Forces_pick()
      Call Walker_sync_pick()
      Call Cgr_apply_settings()
    end Subroutine Setup_accel

    !--------------------------------------------------------------------
    !> @brief
    !> Allocates and sets the Hamiltonian, checks the time-dependent couplings
    !> and the trial wave functions, sets the flavour map, the default
    !> measuring interval and the kinetic propagators (Hop_mod_init).
    !> Returns N_op, the number of interaction operators.
    !--------------------------------------------------------------------
    Subroutine Setup_model(N_op)
      Integer, intent(out) :: N_op
      Integer :: n, i, nf, nf_eff

      Call Fields_init(get_Amplitude())
      Call Alloc_Ham(get_ham_name())
      leap_frog_bulk = .false.
      Call ham%Ham_set()
      Call Validate_Ham_Variables()
      If ( allocated(Calc_Fl) ) then
         if ( any(.not. Calc_Fl) ) call check_compatibility_reconstruct_greens_function()
      endif
      ! Test  if  user  has  specified  correct  array  size  for time dependent Hamiltonians
      N_op = Size(OP_V,1)
      do n = 1, N_op
          do i = 1, N_Fl
              if (Op_V(n,i)%get_g_t_alloc()) then
                  if (size(Op_V(n,i)%g_t,1) /= Ltrot) then
                      write(error_unit,*) "Array size of time-dependent coupling Op_V%g_t has to be Ltrot!"
                      CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
                  endif
              endif
          enddo
      enddo
      do n = 1, size(Op_T,1)
          do i = 1, N_Fl
              if (Op_T(n,i)%get_g_t_alloc()) then
                  if (size(Op_T(n,i)%g_t,1) /= Ltrot) then
                      write(error_unit,*) "Array size of time-dependent coupling Op_T%g_t has to be Ltrot!"
                      CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
                  endif
              endif
          enddo
      enddo


      ! Flavours to compute: Calc_Fl (default all), N_FL_eff, Calc_Fl_map, reconstruction_needed
      Call Setup_flavor_map()

      if(Projector) then
         do nf_eff=1,N_fl_eff
            nf=Calc_Fl_map(nf_eff)
            if (.not. allocated(WF_R(nf)%P) .or. .not. allocated(WF_L(nf)%P)) then
               write(error_unit,*) "Projector is selected but there are no trial wave functions!"
               CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
            endif
         enddo
      endif

      Call check_projector_Ltau(Projector, Thtrot)
      Call set_default_values_measuring_interval(Thtrot, Ltrot, Projector)

      ! Kinetic propagators exp(-Dtau T)
      Call Hop_mod_init
    end Subroutine Setup_model


    !--------------------------------------------------------------------
    !> @brief
    !> Auxiliary fields: types and flip protocols, random number generator
    !> and initial configuration.
    !> With several walkers per process, chain and n_chains select the seed
    !> line and the confin_ file of the chain (Chain_seed in Fields_mod).
    !--------------------------------------------------------------------
    Subroutine Setup_fields(N_op, chain, n_chains)
      Integer, intent(in) :: N_op
      Integer, intent(in), optional :: chain, n_chains
      Integer :: n, Seed_in
      Character (len=64) :: file_seeds
      Complex (Kind=Kind(0.d0)), allocatable, dimension(:,:) :: Initial_field

      call nsigma%make(N_op, Ltrot)
      Do n = 1,N_op
         nsigma%t(n)              = OP_V(n,1)%type
         nsigma%flip_protocol(n)  = OP_V(n,1)%flip_protocol
      Enddo

      File_seeds="seeds"
      Call Set_Random_number_Generator(File_seeds,Seed_in,chain,n_chains)
      !Write(6,*) Seed_in

      Call ham%Hamiltonian_set_nsigma(Initial_field)
      if (allocated(Initial_field)) then
         Call nsigma%in(Group_Comm,Initial_field,chain=chain,n_chains=n_chains)
         deallocate(Initial_field)
      else
         Call nsigma%in(Group_Comm,chain=chain,n_chains=n_chains)
      endif
    end Subroutine Setup_fields


    !--------------------------------------------------------------------
    !> @brief
    !> Fields and random number generator of every walker of this process.
    !> @details
    !> Walker iw of group rank r is chain c = r*N_w + iw - 1 of
    !> C = size*N_w chains; with one walker per process (N_w = 1) this is
    !> Setup_fields as before and c = r. Every walker leaves deactivated.
    !--------------------------------------------------------------------
    Subroutine Setup_walker_fields(walkers, N_op)
      Type (qmc_walker_t), intent(inout) :: walkers(:)
      Integer,             intent(in)    :: N_op
      Integer :: iw, N_w

      N_w = size(walkers)
      Do iw = 1, N_w
         walkers(iw)%chain = comm_rank(Group_Comm)*N_w + iw - 1
         If (N_w == 1) then
            Call Setup_fields(N_op)
         else
            ! types and flip protocols are the same for every chain; Setup_fields makes them anew
            If (iw > 1) deallocate(nsigma%t, nsigma%flip_protocol)
            Call Setup_fields(N_op, walkers(iw)%chain, comm_size(Group_Comm)*N_w)
         endif
         Call Walker_deactivate(walkers(iw))
      Enddo
      ! The Langevin/HMC restart cache (KNOWN_ISSUES L4) is for a single walker only
      If (N_w > 1 .and. allocated(nsigma%restart_cache)) deallocate(nsigma%restart_cache)
    end Subroutine Setup_walker_fields


    !--------------------------------------------------------------------
    !> @brief
    !> Sets up the update schemes: global-tau sampling parameters (and the
    !> Wrapgr work arrays), Langevin/HMC and global MALA; checks their
    !> compatibility.
    !--------------------------------------------------------------------
    Subroutine Setup_update_schemes(N_op, file_info)
      Integer, intent(in) :: N_op
      Character (len=*), intent(in) :: file_info
      Integer :: n
      Integer :: tmp_Nt_sequential_start, tmp_Nt_sequential_end, tmp_N_Global_tau, tmp_N_Global_tau_MALA

      ! Global-tau sampling parameters. This comes before the Langevin
      ! overrides below, which switch Global_tau_moves off.
      If ( .not. ( get_Global_tau_moves() .or. get_Global_tau_MALA_moves() ) )  then
         ! This  corresponds to the default updating scheme
         call set_default_global_tau_sampling(Size(OP_V,1))
      else
         !  Gives the possibility to set parameters in the Hamiltonian file
         tmp_Nt_sequential_start = get_Nt_sequential_start()
         tmp_Nt_sequential_end   = get_Nt_sequential_end()
         tmp_N_Global_tau        = get_N_Global_tau()
         tmp_N_Global_tau_MALA   = get_N_Global_tau_MALA()
         Call ham%Overide_global_tau_sampling_parameters(tmp_Nt_sequential_start,tmp_Nt_sequential_end,tmp_N_Global_tau,tmp_N_Global_tau_MALA)
         call set_Nt_sequential_start(tmp_Nt_sequential_start)
         call set_Nt_sequential_end(tmp_Nt_sequential_end)
         call set_N_Global_tau(tmp_N_Global_tau)
         call set_N_Global_tau_MALA(tmp_N_Global_tau_MALA)
         Call check_Nt_sequential_range(N_op)
      endif
      If (get_N_Global_tau() > 0 .or. get_N_Global_tau_MALA() > 0 .or. get_Sequential_MALA() ) then
         Call Wrapgr_alloc
      endif

    !   Sequential = .true.
      !TODO: check if sequential is done if some fields are discrete (Warning or error termination?)
      Call check_Langevin_HMC_variables()
      if ( get_Langevin() .or.  get_HMC() ) then
         if ( get_Langevin() ) then
              if (is_root(Group_Comm)) then
                  Call check_langevin_schemes_and_variables()
                  Call Tempering_warn_langevin(output_unit)
              endif
             call apply_Langevin_overrides()
             Call Tempering_langevin_override()
         endif
         Call Langevin_HMC%make(get_Langevin(), get_HMC() , get_Global_MALA_moves(), get_Delta_t_Langevin_HMC(), get_Max_Force(), get_Leapfrog_Steps())
      else
         Call Langevin_HMC%set_Update_scheme(get_Langevin(), get_HMC(), .false. )
      endif
      if (get_Global_MALA_moves()) then
         Call Metropolis_Langevin%make(.False., .False., get_Global_MALA_moves(), get_Delta_t_MALA_global(), get_MAX_Force_MALA_global(), get_Leapfrog_Steps())
      else
         Call Metropolis_Langevin%set_Update_scheme(.False., .False., get_Global_MALA_moves() )
      endif 
      ! Forces stored with the configuration (KNOWN_ISSUES L4); only for a single walker, others recompute them
      If (allocated(nsigma%restart_cache)) Call Langevin_HMC_cache_restore(nsigma%restart_cache, get_Ltau())
      Call check_MALA_variables()
      Call check_update_schemes_compatibility()
      !  HE1: HMC alone is not ergodic (KNOWN_ISSUES HE1). Warn on stderr and in the info file, do not stop.
      If ( get_HMC() .and. .not. get_Langevin() .and. .not. get_sequential() .and. .not. get_Global_moves() ) then
         If (is_root(Group_Comm)) then
            Write(error_unit,*) "Warning: HMC without Sequential and without Global_moves is not ergodic"
            Write(error_unit,*) "on the continuous-field models tested (see KNOWN_ISSUES HE1); the results can be wrong."
            Write(error_unit,*) "Set Sequential = .True. or Global_moves = .True. in addition to HMC."
            Open (Unit = 50,file=file_info,status="unknown",position="append")
            Write(50,*) "Warning: HMC without Sequential and without Global_moves is not ergodic"
            Write(50,*) "on the continuous-field models tested (see KNOWN_ISSUES HE1); the results can be wrong."
            Close(50)
         endif
      endif
      ! Delayed/submatrix state for the sequential update; allocates nothing for "standard"
      Call Lowrank_init(Accel_get_str('Sequential_scheme'), Accel_get_int('N_delay'), &
           &            get_Nt_sequential_start(), get_Nt_sequential_end(), file_info=file_info)

      if ( get_Sequential_MALA() .or. get_Global_tau_MALA_moves() ) then
       Do n = 1,N_op
        if ( nsigma%t(n) /= 3 ) then
           write(output_unit,*)
           WRITE(output_unit,*) 'Warning:    Not all fields are of type 3.'
           WRITE(output_unit,*) 'Fields that are not of type 3 will not be updated with MALA updates.'
           write(output_unit,*)
         exit
        endif
       enddo
      endif
    end Subroutine Setup_update_schemes


#if defined(ALF_GPU)
    !--------------------------------------------------------------------
    !> @brief
    !> GPU build only: builds the device mirror for the model and the walker layout, or records in the
    !> info file why the GPU path stays inactive (gpu_state_mod). Called between Walker_alloc and
    !> Walker_init_stack. If the path is active it also runs the gpu_wrap_mod hook (kernel tuning variables, self-test)
    !> and sets up the device stabilisation (gpu_stab_mod; its hook runs the self-test and arms the fault controls).
    !--------------------------------------------------------------------
    Subroutine Setup_gpu(walker, file_info)
      Type (qmc_walker_t), intent(in) :: walker
      Character (len=*),   intent(in) :: file_info

      Call gpu_state_setup(walker, file_info)
      If (gpu_active .and. .not. Local_update_on_device()) then
         Write(error_unit,*) 'Sequential_scheme = ', trim(Accel_get_str('Sequential_scheme')), ' is a host variant: it needs the GPU path off (gpu_disable = .true.)'
         Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
      Endif
      ! P2.6.2: Sequential_scheme = auto on the device path follows the GPU rule (submatrix, or standard with non-diagonal
      ! vertices): re-resolve it here, once the path is known to be active (the CPU rule of Setup_update_schemes stays otherwise)
      If (gpu_active .and. Accel_get_str('Sequential_scheme') == 'auto') &
           & Call Lowrank_init(Accel_get_str('Sequential_scheme'), Accel_get_int('N_delay'), get_Nt_sequential_start(), get_Nt_sequential_end(), &
           &                   file_info=file_info, on_device=.true.)
      ! kernel tuning settings and, with gpu_selftest = 2 of the debug namelist, the device wrap self-test
      If (gpu_active) Call gpu_wrap_hook()
      ! device stabilisation (on iff the device update path is active), then its self-test / fault controls
      Call gpu_stab_setup(walker)
      Call gpu_stab_hook()
      ! one info line: device or host observables (the plans of ham%Obser / ham%ObserT recorded here)
      If (gpu_active) Call gpu_measure_setup()
      ! device tau pass (needs the device stabilisation and the device tau observables): one info line
      If (gpu_active) Call gpu_tau_setup(walker)
    end Subroutine Setup_gpu

    !--------------------------------------------------------------------
    !> @brief
    !> GPU build only: hands the host stacks built by Walker_init_stack and the Green function of Walker_init_GR over to the
    !> device stabilisation. Called once, after Walker_init_GR. Does nothing if the device stabilisation is off.
    !--------------------------------------------------------------------
    Subroutine Setup_gpu_stack(walker)
      Type (qmc_walker_t), intent(in) :: walker

      ! fields of the active walker (gpu_state_setup copied those of walker 1; with N_walkers > 1 every walker has its own)
      If (gpu_active) then
         nsigma_d = nsigma%f
         call Sync_to_device('fields, upload of the walker', size(nsigma_d), nsigma_d)
      Endif
      If (gpu_stab_on) then
         ! H->D of udvst, udvl, udvr: built on the host once per run (Walker_init_stack, Walker_init_GR), the sweeps then keep them on the device;
         ! the wrapper also makes the tracked det(U) of every uploaded U (gpu_stab_mod)
         Call gpu_stab_put_udv(walker)
         ! Walker_init_GR wrote the host GR: the device copy is stale
         Call gpu_g_host_wrote()
      Endif
      ! the host variants of langevin_forces and walker_sync cannot see device data: stop if one is chosen on an active path
      Call gpu_lang_check()
    end Subroutine Setup_gpu_stack

    !--------------------------------------------------------------------
    !> @brief
    !> GPU build only: releases the device state (delayed/submatrix arrays, the stabilisation buffers, then the mirror).
    !> Called before Walker_dealloc.
    !--------------------------------------------------------------------
    Subroutine Finalize_gpu()
      Call gpu_lang_finalize()        ! info line with the device force passes, frees the device force buffers
      Call gpu_tau_finalize()
      Call gpu_measure_finalize()
      Call gpu_lr_finalize()          ! writes the update counts, frees the device arrays of the delayed/submatrix state
      Call gpu_upd_finalize()         ! frees G_st_d and the rank-r scratch of gpu_update_mod
      Call gpu_walker_finalize()
      Call gpu_stab_finalize()
      Call gpu_state_finalize()
    end Subroutine Finalize_gpu
#endif


    !--------------------------------------------------------------------
    !> @brief
    !> Writes the run parameters to the info file (group root only).
    !> chunk_size_gb is read only in MPI builds.
    !--------------------------------------------------------------------
    Subroutine Write_info_parameters(file_info, NSTM, N_op, chunk_size_gb)
      Character (len=*),       intent(in) :: file_info
      Integer,                 intent(in) :: NSTM, N_op
      Real (Kind=Kind(0.d0)),  intent(in) :: chunk_size_gb
      Integer :: n, n1
      Logical :: Toggle, Toggle1

      if (is_root(Group_Comm)) then
         Open (Unit = 50,file=file_info,status="unknown",position="append")
         Write(50,*) 'Sweeps                              : ', get_NSweep()
         If ( abs(get_CPU_MAX()) < Eps_small ) then
            Write(50,*) 'Bins                                : ', get_NBin()
            Write(50,*) 'No CPU-time limitation '
         else
            Write(50,'(" Prog will stop after hours:",2x,F8.4)') get_CPU_MAX()
         endif
         Write(50,*) 'Measure Int.                        : ', get_LOBS_ST(), get_LOBS_EN()
         Write(50,*) 'Stabilization,Wrap                  : ', get_Nwrap()
         Write(50,*) 'Nstm                                : ', NSTM
         If (get_N_walkers() > 1) &
              &  Write(50,*) 'Walkers (chains) per process        : ', get_N_walkers()
         Write(50,*) 'Ltau                                : ', get_Ltau()
         Write(50,*) '# of interacting Ops per time slice : ', Size(OP_V,1)
         If ( get_Propose_S0() ) &
              &  Write(50,*) 'Propose Ising moves according to  bare Ising action'
         if ( get_sequential() ) then
             Write(50,*)  '-------  Space-sequential Time-sequential moves -------' 
             Write(50,*) 'Nt_sequential_start: ', get_Nt_sequential_start()
             Write(50,*) 'Nt_sequential_end  : ', get_Nt_sequential_end()
             If (get_Sequential_MALA()) then 
                Write(50,*) 'MALA Update          '
                Write(50,*) 'delta_t            : ', get_Delta_t_MALA_sequential() 
                Write(50,*) 'Max_force          : ', get_Max_Force_MALA_sequential()
             endif
          endif    
          if ( get_Global_tau_moves() .or. get_Global_tau_MALA_moves() ) Then
             Write(50,*)  '-------  Space-global     Time-sequential moves -------' 
             If ( get_Global_tau_moves() ) Then
                Write(50,*) 'Metropolis'
                Write(50,*) 'N_Global_tau       : ', get_N_Global_tau()
             endif
             If ( get_Global_tau_MALA_moves() ) Then
                Write(50,*) 'MALA'
                Write(50,*) 'N_Global_tau_MALA  : ', get_N_Global_tau_MALA()
                Write(50,*) 'delta_t            : ', get_Delta_t_MALA_global_tau()
                Write(50,*) 'Max_Force          : ', get_Max_Force_MALA_global_tau()
             endif
          endif
          if ( get_Global_moves() .or. get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves() ) then 
             Write(50,*)  '-------  Space-global     Time-global     moves -------' 
             if ( get_HMC() ) then
                Write(50,*) ' HMC '
                Write(50,*) 'Leapfrog_Steps    : ', get_Leapfrog_steps()
                Write(50,*) 'delta _t          : ', get_Delta_t_Langevin_HMC()
                Write(50,*) 'HMC_Sweeps        : ', get_N_HMC_sweeps()
             endif
             if ( get_Global_MALA_moves() ) then
                Write(50,*) 'User Defined MALA '
                Write(50,*) '# moves / sweep    : ', get_N_Global_MALA_sweeps()
                Write(50,*) 'delta_t            : ', get_Delta_t_MALA_global()
                Write(50,*) 'Max_Force          : ', get_MAX_Force_MALA_global()
             endif
             If ( get_Global_moves() ) Then
                Write(50,*) 'User Defined Metropolis   '
                Write(50,*) '#  moves / sweep   :', get_N_Global()
             Endif
             if (get_Langevin() ) then
                Write(50,*) 'Langevin '     
                Write(50,*) 'delta_t            : ', get_Delta_t_Langevin_HMC()
                Write(50,*) 'Max_Force          : ', get_Max_Force()
             endif
          endif


         !Write out info  for  amplitude and flip_protocol
         Toggle  = .false.
         Do n = 1,N_op
            if (nsigma%t(n) == 3 .or. nsigma%t(n) == 4)  Toggle = .true.
         Enddo
         if ( Toggle .and. (.not.get_Sequential_MALA()) ) then
            Write(50,*) 'Amplitude  for  t=3,4  vertices is  set to: ', get_Amplitude()
         endif
         Toggle  = .false.
         Do n = 1,N_op
            if (nsigma%t(n) == 4)  Toggle = .true.
         Enddo
         If (Toggle)  then 
            Write(50,"('Flip protocal  for  t=4  vertices is  set to')",advance="no")
            do n1  =  1,4 
               Toggle1 = .false.
               do n =1,N_op
                  if (nsigma%Flip_protocol(n)  ==  n1  .and. nsigma%t(n) == 4  )  Toggle1 = .true.
               enddo
               if  (Toggle1)   Write(50,"(I2,2x)",advance="no")   n1 
            enddo
            Write(50,*)
         endif

         if (mpi_enabled) then
            Write(50,*) 'Number of mpi-processes : ', comm_size(Group_Comm)
            if(use_mpi_shm) Write(50,*) 'Using mpi-shared memory in chunks of ', chunk_size_gb, 'GB.'
         endif
#if defined(GIT)
         Write(50,*) 'This executable represents commit '&
              &      , GIT_COMMIT_HASH , ' of branch ' , GIT_BRANCH , '.'
#endif
#if defined(STAB1)
         Write(50,*) 'STAB1 is defined '
#endif
#if defined(STAB2)
         Write(50,*) 'STAB2 is defined '
#endif
#if defined(STAB3)
         Write(50,*) 'STAB3 is defined '
#endif
#if defined(STABLOG)
         Write(50,*) 'LOG is defined '
#endif
#if defined(QRREF)
         Write(50,*) 'QRREF is defined '
#endif
         Call Tempering_write_info(50)
         Call Debug_write_info(50)
         Call Accel_write_info(50)
         close(50)
      endif
    end Subroutine Write_info_parameters


    !--------------------------------------------------------------------
    !> @brief
    !> Start time to the info file and the git status to info_git (group root).
    !--------------------------------------------------------------------
    Subroutine Write_info_start(file_info, file_git_info)
      Character (len=*), intent(in) :: file_info, file_git_info

      if (is_root(Group_Comm)) then
         Open (Unit = 50,file=file_info,status="unknown",position="append")
         write(50,*) "START TIME: " // iso8601_datetime()
         close(50)
#if defined(GIT)
         Open (Unit=50, file=file_git_info, status="unknown", position="append")
         write(50,*) "=================================="
#include "git_status.h"
         write(50,*) "=================================="
         close(50)
#endif
      endif
    end Subroutine Write_info_start


    !--------------------------------------------------------------------
    !> @brief
    !> Effective number of bins (CPU_MAX runs) and end time to the info file.
    !--------------------------------------------------------------------
    Subroutine Write_info_end(file_info, NBin_eff)
      Character (len=*), intent(in) :: file_info
      Integer,           intent(in) :: NBin_eff

      If (is_root(Group_Comm)) then
         Open (Unit=50,file=file_info, status="unknown", position="append")
         if ( abs(get_CPU_MAX()) > Eps_small ) then
            Write(50,*)' Effective number of bins   : ', Nbin_eff
         endif
         write(50,*)'FIN TIME: ' // iso8601_datetime()
         Close(50)
      endif
    end Subroutine Write_info_end


    !--------------------------------------------------------------------
    !> @brief
    !> Creates the HDF5 data file if needed and writes the model parameters
    !> to it (group root only). Does nothing without HDF5.
    !--------------------------------------------------------------------
    Subroutine Init_hdf5_file(file_dat)
      Character (len=*), intent(in) :: file_dat

      if (.not. hdf5_enabled) return
      if (is_root(Group_Comm)) then
        call io_hdf5_create_data_file(file_dat)
        call ham%write_parameters_hdf5(file_dat)
      endif
    end Subroutine Init_hdf5_file

end Module qmc_setup_mod
