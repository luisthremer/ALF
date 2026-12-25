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
       &                      N_FL, N_FL_eff, Ltrot, Thtrot, Op_T, Op_V, WF_L, WF_R, &
       &                      Calc_Fl, Calc_Fl_map, Projector, Group_Comm, Ndim
  Use QMC_runtime_var, only: get_Restart_import_configuration
  Use QMC_runtime_var, only: apply_Langevin_overrides, &
       &                     check_compatibility_reconstruct_greens_function, &
       &                     check_langevin_schemes_and_variables, check_MALA_variables, &
       &                     check_Langevin_HMC_variables, &
       &                     check_projector_Ltau, check_Nt_sequential_range, &
       &                     check_update_schemes_compatibility, get_Amplitude, get_CPU_MAX, &
       &                     get_Delta_t_Langevin_HMC, get_Delta_t_MALA_global, &
       &                     get_Delta_t_MALA_global_tau, get_Delta_t_MALA_sequential, &
       &                     get_Global_MALA_moves, get_Global_moves, get_Global_tau_MALA_moves, get_Sequential_MALA, &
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
  Use restart_schema_mod, only: restart_record_t, restart_target_t, Restart_saved_nwrap
  Use restart_set_mod, only: set_owner_t, Set_file, Set_read_record, Set_identity, Set_start, Set_check_manifests, &
       & Set_record_error
  Use model_identity_mod, only: Build_model_id
  Use Random_Wrap, only: rng_state_t
  Use tempering_mod, only: Tempering_write_info, Tempering_warn_langevin, Tempering_langevin_override
  Use runtime_error_mod, only: Terminate_on_error, ERROR_HAMILTONIAN, ERROR_GENERIC
  Use field_state_mod, only: Fields_define_layout
  Use Fields_mod, only: Fields_in, Fields_init, field_input_t, Validate_field_input, Stage_field_input, Field_input_origin, &
       & Field_input_staged
  Use Fields_mod, only: Stage_field_import, Field_input_imported, Field_input_source, Field_input_take_import, &
       & Field_input_use_file, Field_input_stage_record, &
       & Field_input_present, Field_input_same_stream
  Use restart_preflight_mod, only: Restart_check_inventory, Restart_check_step_history, &
       & Restart_refuse_unless_agreed, Restart_check_import_folder
  Use fs_mod, only: Digest_start, Digest_add, Remove_path
  Use Random_Wrap, only: RNG_PHILOX
  Use Langevin_HMC_mod, only: Langevin_history_select, Langevin_cache_layout
  Use langevin_step_mod, only: Step_record_resolve, Step_record_import
  Use rng_selection_mod, only: rng_selection_t, Rng_declare_settings, Rng_requests_philox, Rng_startup, Rng_write_info
  Use Hop_mod, only: Hop_mod_init, Hop_declare_settings
  Use measure_mod, only: Measure_declare_settings
  Use lowrank_update_mod, only: Lowrank_init, Lowrank_declare_settings
  Use accel_coverage_mod, only: Coverage_reset, Coverage_write_host_build
  Use accel_config_mod, only: Accel_get_log, Accel_limit, Accel_check, Accel_get_str, &
       &                      Accel_get_int, Accel_write_info, Accel_declare_real, ACCEL_STABLE
  Use cgr1_mod, only: Cgr_declare_settings, Cgr_apply_settings
  Use householder_qr_mod, only: Householder_qr_declare_settings
  Use stabilisation_mod, only: Stab_declare, Stab_pick
  Use Tau_m_mod, only: Tau_m_declare_settings
  Use time_displaced_mod, only: Tau_step_declare, Tau_step_pick
  Use slot_forces_mod, only: Forces_declare, Forces_pick
  Use slot_walker_sync_mod, only: Walker_sync_declare, Walker_sync_pick, Walker_sync_declare_settings
  Use accelerate_mod, only: Accel_init, Accel_declare_slots, Accel_dispatch, Local_update_on_device
  Use debug_config_mod, only: Debug_banner, Debug_check_env, Debug_write_info
  Use set_random, only: Set_Random_number_Generator, Read_scratch_seed
  Use Langevin_HMC_mod, only: Langevin_declare_settings
  Use Natural_Constants, only: Eps_small
  Use mpi_shared_memory, only: use_mpi_shm
  Use comm_mod, only: is_root, comm_size, comm_rank, comm_world, mpi_enabled, comm_world_rank, comm_world_size, comm_bcast, comm_allreduce_sum_i4, &
       &              comm_barrier
  Use qmc_walker_mod, only: qmc_walker_t, Walker_declare_settings, Walker_group_check, Walker_group_size
  Use qmc_sweep_mod, only: Sweep_group_write_info, Sweep_parallel_setup
  Use iso8601_datetime_mod, only: iso8601_datetime
  Use iso_fortran_env, only: output_unit, error_unit
  Use program_variant_mod, only: Tempering_folder, parallel_params_enabled, tempering_enabled
  Use UDV_State_mod, only: UDV_LAYOUT
  Use Random_wrap, only: RNG_PHILOX
  Use device_path_mod, only: Device_gpu_build, Device_resident_requested, Device_walkers_refused, Device_declare_local_update, Device_declare_stab, Device_declare_tau, Device_declare_other
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_create_data_file, io_hdf5_check_bins

  Implicit none
  private

  public :: Init_hdf5_file
  public :: Write_info_end, Write_info_start, Write_info_parameters, Setup_update_schemes, Setup_fields, Setup_model, &
       &    Setup_walker_fields, Setup_accel, Setup_continuous

  contains


    !--------------------------------------------------------------------
    !> @brief
    !> The acceleration settings (ADR 0004): every variant offers itself to its slot and declares its settings, the slots
    !> are declared, then the acceleration file read with the parameters is checked (stops the run on a bad file) and the
    !> dispatcher fills every slot with the chosen variant. Before Setup_model.
    !> Accel_init first installs the variants of the build's backend (the device la_* of a GPU build).
    !--------------------------------------------------------------------
    Subroutine Setup_accel()
      Character (len=16) :: host_suffix
      Call Coverage_reset()
      Call Accel_init()
      If (is_root(comm_world())) Call Debug_banner(output_unit)   ! red banner of a debug build (nothing in production)
      Call Debug_check_env()     ! environment switches that moved to the debug namelist stop the run in every build
      Call Hop_declare_settings()
      Call Measure_declare_settings()
      Call Device_declare_local_update(host_suffix)   ! device variants of local_update first (plain names, the default); host ones as <name>_host
      Call Lowrank_declare_settings(trim(host_suffix))
      Call Cgr_declare_settings()
      Call Householder_qr_declare_settings()   ! stabilisation schemes, then the dispatcher's stab_scheme
      Call Device_declare_stab()               ! device variant (default variant of the scheme in a GPU build)
      Call Stab_declare()
      Call Tau_m_declare_settings()            ! slot time_displaced: host variant
      Call Device_declare_tau()                ! device variant (default in a GPU build)
      Call Tau_step_declare()
      Call Langevin_declare_settings()         ! slot langevin_forces (host variant)
      Call Walker_sync_declare_settings()      ! slot walker_sync (host variant)
      Call Walker_declare_settings(single=Device_gpu_build())   ! walker_group_size
      If (mpi_enabled) Call Accel_declare_real('shm_chunk_gb', 0.d0, 0.d0, 1.d6, ACCEL_STABLE)   ! 0: plain Fortran allocation
      Call Device_declare_other()              ! device path settings, device variants of langevin_forces and walker_sync
      Call Forces_declare()
      Call Walker_sync_declare()
      Call Accel_declare_slots()
      Call Rng_declare_settings()
      Call Accel_check()
      Call Accel_dispatch()
      Call Stab_pick()           ! stops if stab_scheme does not support this build's STAB storage layout
      Call Tau_step_pick()
      Call Forces_pick()
      Call Walker_sync_pick()
      Call Cgr_apply_settings()
      Call Walker_group_check()  ! stops unless walker_group_size divides N_walkers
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
      Call Fields_define_layout(Op_V(:,1)%type, Op_V(:,1)%flip_protocol)
    end Subroutine Setup_model


    !--------------------------------------------------------------------
    !> @brief
    !> Auxiliary fields: types and flip protocols, random number generator
    !> and initial configuration.
    !> With several walkers per process, chain and n_chains select the seed
    !> line and the confin_ file of the chain (Chain_seed in Fields_mod).
    !--------------------------------------------------------------------
    Subroutine Setup_fields(nsigma, N_op, rng, chain, n_chains, input, algorithm)
      Use Fields_mod, only: Fields
      Use Random_Wrap, only: legacy_rng_t
      Type(Fields), intent(inout) :: nsigma
      Type(legacy_rng_t), intent(inout) :: rng
      Integer, intent(in) :: N_op
      Integer, intent(in), optional :: chain, n_chains
      Type(field_input_t), intent(inout), optional, target :: input
      Integer, intent(in), optional :: algorithm   ! generator of the walker, native if absent
      Type(field_input_t), target :: local_input
      Type(field_input_t), pointer :: source
      Integer :: id, igroup, Seed_in
      Logical :: continuation, seeds_usable
      Character (len=64) :: file_seeds
      Complex (Kind=Kind(0.d0)), allocatable, dimension(:,:) :: Initial_field

      igroup = comm_world_rank()/comm_size(Group_Comm)
      id = comm_rank(Group_Comm)
      If (present(chain)) id = chain
      If (present(input)) then
         source => input
      else
         source => local_input
         Call Validate_field_input(source, Group_Comm, igroup, id, present(chain))
      endif
      Call nsigma%make(N_op, Ltrot, shared=.true.)

      continuation = Field_input_staged(source)
      seeds_usable = .true.
      File_seeds="seeds"
      If (continuation) then
         ! A continuation needs no seeds. The model hook below may draw: it gets the stream of a
         ! fresh start from seeds (or a fixed one), which the saved state replaces; its initial field
         ! is not used.
         Call Read_scratch_seed(File_seeds,Seed_in,seeds_usable,chain,n_chains)
         Call rng%fresh(Seed_in,igroup,id,algorithm)
      else
         Call Set_Random_number_Generator(File_seeds,Seed_in,rng,igroup,id,chain,n_chains,algorithm)
      endif
      !Write(6,*) Seed_in

      Call ham%Hamiltonian_set_nsigma(nsigma, rng, Initial_field)
      ! An import is a fresh start whose initial field is the stored one.
      If (Field_input_imported(source)) Call Field_input_take_import(source, Initial_field)
      If (.not.seeds_usable) then
         If (rng%position()>0) Write(error_unit,'(a,i0,a,i0)') ' WARNING: the model drew in Hamiltonian_set_nsigma, ' &
              & //'but seeds is missing or unreadable: it got a fixed stream (parameter group ', igroup, ', walker ', id
      Endif
      if (allocated(Initial_field)) then
         Call Fields_in(nsigma, Group_Comm,rng,Initial_field,chain=chain,n_chains=n_chains,input=source,algorithm=algorithm)
         deallocate(Initial_field)
      else
         Call Fields_in(nsigma, Group_Comm,rng,chain=chain,n_chains=n_chains,input=source,algorithm=algorithm)
      endif
    end Subroutine Setup_fields


    !--------------------------------------------------------------------
    !> @brief
    !> Fields and random number generator of every walker of this process.
    !> @details
    !> Group-local IDs keep the legacy configuration numbering. Resolve every
    !> input before the first model draw. For one walker per process the
    !> optional seed index stays absent: the world root distributes the seeds.
    Subroutine Setup_walker_fields(walkers, N_op, selection, inputs)
      Type(set_owner_t), intent(in), optional :: inputs(:)
      Type (qmc_walker_t), intent(inout) :: walkers(:)
      Integer,             intent(in)    :: N_op
      Type(rng_selection_t), intent(out), optional :: selection
      Type(rng_selection_t) :: decision
      Logical :: continuation, binary
      Type(field_input_t) :: source(size(walkers))
      Integer :: iw, N_w, parameter_group, first_id, n_import, Seed_in, format_version, algorithm
      Logical :: import, seeds_usable, has_record
      Integer :: n_history, n_langevin
      Logical :: mixed_langevin
      Real(Kind=Kind(0.d0)) :: step
      Character(256) :: fault, problem
      ! Restart sets (#373)
      Logical :: from_set, resume_set, described
      Integer :: length, input_generation, old_nwrap, walker_nwrap, group_nwrap, info_unit
      Character(:), allocatable :: model_id, cache_id, file
      Type(set_owner_t) :: owner
      Type(restart_target_t) :: target
      Type(restart_record_t), allocatable :: record
      Type(rng_state_t) :: stored(size(walkers))
      Logical :: ok
      Real(Kind=Kind(0.d0)), allocatable :: cache(:)
      Integer :: seed_of(size(walkers)), n_philox, i
      Logical :: philox
      Character(256) :: refusal

      N_w = size(walkers)
      If (N_w<1 .or. N_w>huge(0)/comm_size(Group_Comm)) then
         Write(error_unit,*) 'ERROR: walker inventory exceeds the logical ID range'
         Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      Endif
      parameter_group = comm_world_rank()/comm_size(Group_Comm)
      first_id = comm_rank(Group_Comm)*N_w
      ! The walker limits of the backend (several walkers in this build, with these updates) stop the start for
      ! every generator before anything is seeded, renamed or written. The settings are the same on every rank.
      refusal = ''
      If (Device_walkers_refused(refusal)) then
         If (comm_world_rank()==0) Write(error_unit,'(a)') 'ERROR: '//trim(refusal)
         Flush(error_unit)
         ! As the refusals of the restart inventory and of the generator: nothing was run, so the corrected run
         ! must not find RUNNING. Every rank takes this branch.
         If (comm_world_rank()==0) ok = Remove_path('RUNNING')
         Call comm_barrier(comm_world())
         Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      Endif
      ! Preflight: every check of this rank is collected, then all ranks decide together,
      ! before anything is seeded, drawn or written.
      from_set = present(inputs)
      problem = ''
      If (.not.from_set) then
        Call Validate_field_input(source(1), Group_Comm, parameter_group, first_id, skip_agreement=.false., problem=problem)
        Do iw = 2, N_w
           Call Validate_field_input(source(iw), Group_Comm, parameter_group, first_id+iw-1, &
                & skip_agreement=.true., first=source(1), problem=fault)
           If (problem=='') problem = fault
        Enddo
        If (problem=='') Call Restart_check_inventory(Group_Comm, parameter_group, comm_size(Group_Comm)*N_w, problem)
      Endif
      If (comm_rank(Group_Comm)==0) Call io_hdf5_check_bins(Tempering_folder(parameter_group)//'data.h5', problem)
      input_generation = 0
      ! Restart_import_configuration (#373): a new run from the stored fields. All ranks must ask for it.
      import = get_Restart_import_configuration()
      Call comm_allreduce_sum_i4(merge(1,0,import), n_import, comm_world())
      If (n_import/=0 .and. n_import/=comm_world_size() .and. problem=='') &
           & problem = 'Restart_import_configuration differs between parameter sets'
      import = n_import==comm_world_size()
      resume_set = from_set .and. .not.import
      ! Identities of the Markov chain, before any scheme adjusts the parameters.
      ! Langevin switches HMC and global MALA off later (apply_Langevin_overrides).
      Call Langevin_cache_layout(N_op, Ltrot, Ndim, N_FL, get_Langevin(), get_HMC() .and. .not.get_Langevin(), &
           & get_Global_MALA_moves() .and. .not.get_Langevin(), length, cache_id)
      Call Build_model_id(model_id, described)
      If (described) then
         Call Set_identity(length, model_id, cache_id)
      Else
         Call Set_identity(length, cache=cache_id)
         If (resume_set .and. problem=='') problem = 'cannot continue from a restart set: this Hamiltonian does ' &
              & //'not describe itself'
      Endif
      If (import) then
         If (.not.from_set .and. problem=='') Call Restart_check_import_folder(parameter_group, &
              & Field_input_present(source(1)), problem)
         ! The new streams come from seeds, as for any fresh start. Collective for one walker per rank.
         Do iw = 1, N_w
            If (N_w==1) then
               Call Read_scratch_seed('seeds',Seed_in,seeds_usable)
            Else
               Call Read_scratch_seed('seeds',Seed_in,seeds_usable,first_id+iw-1,comm_size(Group_Comm)*N_w)
            Endif
            If (problem=='' .and. .not.seeds_usable) problem = 'a configuration import needs a readable seeds file'
            seed_of(iw) = Seed_in
         Enddo
      Endif
      ! Only continuations of a set and Philox runs publish sets.
      philox = Rng_requests_philox() .and. .not.resume_set
      Call comm_allreduce_sum_i4(merge(1,0,resume_set .or. philox),n_philox,comm_world())
      If (n_philox/=0) Call Check_equal_bins(problem)
      If (n_philox/=0 .and. .not.from_set) Call Set_check_manifests(problem)
      old_nwrap = get_Nwrap()
      If (resume_set .and. described) then
         Do iw = 1, N_w
            owner = inputs(iw)
            file = Set_file(owner)
            target = restart_target_t()
            target%parameter_group = parameter_group
            target%walker_id = first_id+iw-1
            target%ntime = Ltrot
            target%vertex_type = Op_V(:,1)%type
            target%model_id = model_id
            target%allow_nwrap_change = get_Nwrap()>0
            target%cache_length = length
            If (allocated(cache_id)) target%cache_id = cache_id
            Call Set_read_record(owner, file, target, record, problem)
            If (problem/='') exit
            walker_nwrap = get_Nwrap()
            If (record%model_id/=model_id) walker_nwrap = Restart_saved_nwrap(record%model_id,model_id)
            If (iw==1) old_nwrap = walker_nwrap
            If (walker_nwrap/=old_nwrap) then
               problem = Set_record_error(file)
               exit
            Endif
            ! The last step weights the move that produced these fields, even on a new stabilisation grid.
            If (get_Langevin() .and. iw==1) step = record%cache(length)
            cache = [Real(Kind=Kind(0.d0)) ::]
            If (length>0 .and. old_nwrap==get_Nwrap()) then
               cache = record%cache
               If (get_Langevin()) cache = cache(1:length-1)
            Endif
            stored(iw) = record%rng
            If (.not.allocated(record%rng%words)) then
               ! Rng_startup refuses it; no field is taken over.
               Call Field_input_stage_record(source(iw), record%field, cache, [Integer ::])
            Else
               Call Field_input_stage_record(source(iw), record%field, cache, record%rng%words)
            Endif
            Call Field_input_use_file(source(iw), file, owner%suffix=='h5')
            walkers(iw)%report%bins = record%bins
            walkers(iw)%report%sweeps = record%sweeps
            walkers(iw)%report%equal_count = record%equal_count
            walkers(iw)%report%tau_count = record%tau_count
            input_generation = owner%generation
         Enddo
      Else If (problem=='') then
         Do iw = 1, N_w
            If (import) then
               If (from_set) Call Field_input_use_file(source(iw),Set_file(inputs(iw)),inputs(iw)%suffix=='h5')
               Call Stage_field_import(source(iw),N_op,Ltrot,parameter_group,first_id+iw-1,fault)
            Else
               Call Stage_field_input(source(iw),N_op,Ltrot,fault)
            Endif
            If (problem=='') problem = fault
         Enddo
      Endif
      ! Every rank participates even if its own record failed. Different parameter groups are independent.
      If (from_set) then
         group_nwrap = old_nwrap
         Call comm_bcast(group_nwrap,Group_Comm)
         If (problem=='' .and. group_nwrap/=old_nwrap) problem = Set_record_error(Set_file(inputs(1)))
      Endif
      If (import) Call Check_import_sources(source, problem)
      If (import .and. philox .and. problem=='') then
         Do iw = 1, N_w
            If (Field_input_same_stream(source(iw), seed_of(iw))) problem = 'a configuration import would '&
                 & //'repeat the random numbers of the imported run: change the seeds file, and use no seeds '&
                 & //'of an earlier run in this chain of imports'
         Enddo
      Endif
      ! Langevin_time_steps needs one value per world rank, on both read and write (PP1).
      ! Only parallel parameter sets can disagree about the update scheme.
      mixed_langevin = .false.
      If (parallel_params_enabled) then
         Call comm_allreduce_sum_i4(merge(1,0,get_Langevin()), n_langevin, comm_world())
         mixed_langevin = n_langevin>0 .and. n_langevin<comm_world_size()
      Endif
      has_record = .false.
      If (problem=='' .and. get_Langevin()) then
         If (import) then
            Call Step_record_import(parameter_group,first_id)
         Else If (from_set) then
            has_record = .true.
         Else
            Call Step_record_resolve(parameter_group,first_id,Field_input_staged(source(1)),has_record,step,problem)
            If (problem=='' .and. Field_input_staged(source(1)) .and. .not.has_record) then
               If (mixed_langevin) then
                  Write(problem,'(3a,i0,a)') 'Missing ',Tempering_folder(parameter_group),'Langevin_step_',first_id, &
                       & ' in mixed sets. Restore it or start new statistics with Restart_import_configuration=.true.'
               Else
                  Call Restart_check_step_history(problem)
               Endif
            Endif
         Endif
      Endif
      ! In an all-Langevin run every rank joins the read if any walker lacks a record.
      n_history = 0
      If (.not.import .and. .not.mixed_langevin .and. get_Langevin()) then
         Call comm_allreduce_sum_i4(merge(0,1,has_record), n_history, comm_world())
      Endif
      If (has_record) then
         Call Langevin_history_select(n_history>0, step, write_history=.not.mixed_langevin)
      Else
         Call Langevin_history_select(n_history>0, write_history=.not.mixed_langevin)
      Endif
      Call Restart_refuse_unless_agreed(problem)
      ! The collective selection also waits for every rank to finish validation.
      If (import) then
         continuation = .false.
         Call Field_input_source(source(1),format_version,algorithm,binary)
         Call Philox_check(N_op,described,refusal)
         Call Rng_startup(continuation,binary,decision,philox_refusal=refusal)
         If (algorithm==RNG_PHILOX .and. decision%algorithm==RNG_PHILOX .and. comm_world_rank()==0) &
              & Write(error_unit,'(a)') ' WARNING: importing the configuration of a Philox run: the new run '&
              & //'starts new streams from seeds'
         decision%imported_format = format_version
      Else
         Call Field_input_origin(source,continuation,binary)
         Call Philox_check(N_op,described,refusal)
         If (from_set) then
            Call Rng_startup(continuation,binary,decision,stored(1)%algorithm,philox_refusal=refusal)
         Else
            Call Rng_startup(continuation,binary,decision,philox_refusal=refusal)
         Endif
      Endif
      If (old_nwrap/=get_Nwrap() .and. is_root(Group_Comm)) then
         Open(newunit=info_unit, file=Tempering_folder(parameter_group)//'info', status='unknown', &
              & position='append', action='write')
         Write(info_unit,'(a,i0,a,i0)') ' WARNING: restart Nwrap old=',old_nwrap,' new=',get_Nwrap()
         Close(info_unit)
         If (comm_world_rank()==0) Write(error_unit,'(a,i0,a,i0)') ' WARNING: restart Nwrap old=',old_nwrap, &
              & ' new=',get_Nwrap()
      Endif
      ! Only after the start has been accepted. Remove stale history before any rank can
      ! publish a checkpoint, even if the run is killed before cleanup.
      If ((import .or. mixed_langevin) .and. .not.(from_set .and. import)) then
         If (.not.Remove_path('Langevin_time_steps')) then
            Write(error_unit,'(a)') 'ERROR: cannot remove the old Langevin_time_steps'
            Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
         Endif
      Endif
      If (import) then
         If (comm_rank(Group_Comm)==0) Call Write_import_info(parameter_group, source(1), decision)
      Endif
      If (resume_set .or. decision%algorithm==RNG_PHILOX) Call Set_start(input_generation, walkers)
      If (present(selection)) selection = decision
      Do iw = 1, N_w
         walkers(iw)%parameter_group = parameter_group
         walkers(iw)%logical_id = first_id+iw-1
         If (N_w == 1) then
            Call Setup_fields(walkers(iw)%sigma, N_op, walkers(iw)%rng, input=source(iw), algorithm=decision%algorithm)
         else
            Call Setup_fields(walkers(iw)%sigma, N_op, walkers(iw)%rng, walkers(iw)%logical_id, comm_size(Group_Comm)*N_w, &
                 & source(iw), algorithm=decision%algorithm)
            ! Several walkers cannot resume a continuous-update cache (L4).
            If (allocated(walkers(iw)%sigma%restart_cache)) deallocate(walkers(iw)%sigma%restart_cache)
         endif
         ! A continuation restores the position of the stream.
         If (resume_set) then
            Call walkers(iw)%rng%install(stored(iw), parameter_group, walkers(iw)%logical_id, ok)
            If (.not.ok) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
         Endif
      Enddo
    end Subroutine Setup_walker_fields


    !> @brief Why this build and configuration do not run with Philox; empty if they do.
    !> @details Only what a whole-run test covers is opened (testsuite/Prog.tests/restart_philox.py).
    Subroutine Philox_check(N_op, described, refusal)
      Integer, intent(in) :: N_op
      Logical, intent(in) :: described
      Character(*), intent(out) :: refusal
      Integer :: i
      Logical :: continuous, dynamics, individual, type_four

      type_four = .false.
      refusal = ''
      dynamics = get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves()
      continuous = dynamics
      Do i = 1, N_op
         If (Op_V(i,1)%type==3) continuous = .true.
         If (Op_V(i,1)%type==4) type_four = .true.
         If (Op_V(i,1)%type<1 .or. Op_V(i,1)%type>4) refusal = 'Philox requires field types 1 to 4'
      Enddo
      If (refusal=='' .and. Device_gpu_build()) then
         If (Accel_limit('philox', refusal)) then
            return                          ! the backend's own reason
         Endif
         ! A backend checked with Philox in the plain builds only declares philox_builds: its reason stops every other build.
         If (tempering_enabled .or. parallel_params_enabled .or. hdf5_enabled .or. UDV_LAYOUT/='default') then
            If (Accel_limit('philox_builds', refusal)) return
         Endif
         ! Several walkers: the backend's walker limits stop a Philox run here, before its start is accepted.
         If (Device_walkers_refused(refusal)) return
         ! Individual walkers draw from their host streams, including Gaussian pairs.
         ! Only resident groups request Philox windows on target. Keep real backend limits:
         ! a backend whose individual walkers are tested with plain sweeps only declares philox_individual.
         individual = .not.Accel_limit('philox_individual') .and. .not.Device_resident_requested()
         If (type_four .and. .not.individual) then
            refusal = 'Philox is not tested with fields of type 4 on this GPU path'// &
                 & ' (issue #421)'
         Else If ((get_Sequential_MALA() .or. get_Global_tau_MALA_moves()) .and. .not.individual) then
            refusal = 'Philox is not tested with sequential or global-tau MALA moves on this GPU path'// &
                 & ' (issue #421)'
         Else If (continuous .and. .not.individual) then
            refusal = 'Philox is not tested with continuous fields or updates in GPU builds on this path'// &
                 & ' (issue #421)'
         Else If (.not.Accel_get_log('gpu_disable')) then
            If (mpi_enabled .and. Device_resident_requested()) then
               refusal = 'Philox resident execution requires a serial build'// &
                    & ' (issue #421)'
            Else If (mpi_enabled .and. .not.individual) then
               refusal = 'Philox on the device path is tested in serial builds only'// &
                    & ' (issue #421)'
            Else If (individual) then
               If (.not.get_Sequential() .and. .not.dynamics) &
                    & refusal = 'Philox needs sequential sweeps or Langevin, HMC or global MALA to measure a bin'
            Else If (Projector .or. get_Propose_S0() .or. get_Global_moves() .or. get_Global_tau_moves() &
                 & .or. .not.get_Sequential()) then
               refusal = 'Philox on the device path is tested with plain sequential sweeps at finite temperature only'// &
                    & ' (issue #421)'
            Endif
         Endif
      Endif
      If (refusal=='' .and. .not.described) &
           & refusal = 'Philox needs a Hamiltonian that describes itself: its runs write restart sets'
    End Subroutine Philox_check

    !> @brief A set is published by all parameter sets together: they need the same number of bins. Collective.
    Subroutine Check_equal_bins(problem)
      Character(*), intent(inout) :: problem
      Integer :: bins(1)

      bins = get_NBin()
      Call comm_bcast(bins,comm_world())
      If (problem=='' .and. bins(1)/=get_NBin()) &
           & problem = 'NBin differs between parameter sets, which a run from a restart set does not support'
    End Subroutine Check_equal_bins

    !> @brief All records of an import must be of one format, generator and encoding, on all ranks.
    !> @details Collective.
    Subroutine Check_import_sources(source, problem)
      Type(field_input_t), intent(in) :: source(:)
      Character(*), intent(inout) :: problem
      Integer :: iw, code, first, reference(1), format_version, algorithm
      Logical :: binary

      code = 0
      first = 0
      Do iw = 1, size(source)
         If (problem/='') exit
         Call Field_input_source(source(iw),format_version,algorithm,binary)
         code = 100*format_version+10*algorithm+merge(1,0,binary)
         If (iw==1) first = code
         If (code/=first) problem = 'mixed formats or generators in the files to import'
      Enddo
      If (problem/='') first = 0
      reference = first
      Call comm_bcast(reference,comm_world())
      If (problem=='' .and. reference(1)>0 .and. first/=reference(1)) &
           & problem = 'mixed formats or generators in the files to import'
    End Subroutine Check_import_sources

    !> @brief Record in the info file where the fields of an import came from.
    Subroutine Write_import_info(parameter_group, source, decision)
      Integer, intent(in) :: parameter_group
      Type(field_input_t), intent(in) :: source
      Type(rng_selection_t), intent(in) :: decision
      Character(:), allocatable :: model_id
      Character(16) :: digest
      Integer :: unit, format_version, algorithm
      Logical :: binary

      Call Field_input_source(source,format_version,algorithm,binary,model_id)
      Open(newunit=unit, file=Tempering_folder(parameter_group)//'info', status='unknown', position='append')
      Write(unit,'(a)') ' Configuration import: a new run from stored fields (Restart_import_configuration)'
      Write(unit,'(a)') ' Import source: format='//trim(merge('legacy','v2    ',format_version==1)) &
           & //' encoding='//trim(merge('hdf5','text',binary)) &
           & //' generator='//trim(merge('philox ','fortran',algorithm==RNG_PHILOX))
      If (allocated(model_id)) then
         Write(digest,'(z16.16)') Digest_add(Digest_start(),model_id)
         Write(unit,'(a)') ' Import source identity: model digest '//digest//' (not compared)'
      Else
         Write(unit,'(a)') ' Import source identity: cannot be verified'
      Endif
      Write(unit,'(a)') ' Import new generator: ' &
           & //trim(merge('philox ','fortran',decision%algorithm==RNG_PHILOX))//', new streams from seeds'
      Write(unit,'(a)') ' Import discards: RNG state, restart cache and forces, Langevin step sizes, counters'
      Close(unit)
      If (comm_world_rank()==0) Write(error_unit,'(a)') ' WARNING: configuration import: ALF cannot verify that the' &
           & //' seeds differ from those that produced the source files. Use new seeds for independent statistics.'
    End Subroutine Write_import_info


    !--------------------------------------------------------------------
    !> @brief
    !> Sets up the update schemes: global-tau sampling parameters (and the
    !> Wrapgr work arrays), Langevin/HMC and global MALA; checks their
    !> compatibility.
    !--------------------------------------------------------------------
    Subroutine Setup_update_schemes(nsigma, N_op, file_info)
      Use Fields_mod, only: Fields
      Type(Fields), intent(in) :: nsigma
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
      endif
      Call check_MALA_variables()
      Call check_update_schemes_compatibility()
      Call Sweep_parallel_setup()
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

    !> @brief Create the two independent samplers for one walker after model setup.
    !> @details Mixed updates keep distinct integrators, adaptation and cache lifetimes.
    Subroutine Setup_continuous(walker)
      Type(qmc_walker_t), intent(inout) :: walker

      If (get_Langevin() .or. get_HMC()) then
         Call walker%Langevin_HMC%make(walker%sigma, get_Langevin(), get_HMC(), .false., &
              & get_Delta_t_Langevin_HMC(), get_Max_Force(), get_Leapfrog_steps())
      Endif
      If (get_Global_MALA_moves()) then
         Call walker%Metropolis_Langevin%make(walker%sigma, .false., .false., .true., &
              & get_Delta_t_MALA_global(), get_MAX_Force_MALA_global(), get_Leapfrog_steps())
      Endif
    End Subroutine Setup_continuous




    !--------------------------------------------------------------------
    !> @brief
    !> Writes the run parameters to the info file (group root only).
    !> chunk_size_gb is read only in MPI builds.
    !--------------------------------------------------------------------
    Subroutine Write_info_parameters(nsigma, file_info, NSTM, N_op, chunk_size_gb, selection)
      Use Fields_mod, only: Fields
      Type(Fields), intent(in) :: nsigma
      Character (len=*),       intent(in) :: file_info
      Integer,                 intent(in) :: NSTM, N_op
      Real (Kind=Kind(0.d0)),  intent(in) :: chunk_size_gb
      Type(rng_selection_t),   intent(in) :: selection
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
         ! groups of several walkers: one slot call per group or the loop over the walkers, with the reason (#327)
         If (Walker_group_size() > 1 .and. .not.Device_resident_requested()) Call Sweep_group_write_info(50)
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
         Call Rng_write_info(50,selection,hdf5_enabled)
         Call Coverage_write_host_build(50)     ! a GPU build writes its coverage at the end of Device_setup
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
    Subroutine Write_info_end(file_info, NBin_eff, totals)
      Use walker_report_mod, only: control_stats_t
      Type(control_stats_t), intent(in) :: totals
      Character (len=*), intent(in) :: file_info
      Integer,           intent(in) :: NBin_eff

      If (is_root(Group_Comm)) then
         Open (Unit=50,file=file_info, status="unknown", position="append")
         if ( abs(get_CPU_MAX()) > Eps_small ) then
            Write(50,*)' Effective number of bins   : ', Nbin_eff
         endif
         ! the proof that the grouped calls happened (0 if the wrap step looped over the walkers); this process only
         If (Walker_group_size() > 1) then
            Write(50,'(A,I0)') ' Walker groups, slices done in one slot call per group: ', totals%group_slices
            Write(50,'(A,I0)') ' Walker groups, equal-time measurements in one slot call per group: ', &
                 &  totals%group_measurements
         endif
         ! Keep the explicit format after the group counters. Switching back to list-directed
         ! output here can abort during finalization (#337). Preserve the leading space in info.
         Write(50,'(1X,A)') 'FIN TIME: ' // iso8601_datetime()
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
