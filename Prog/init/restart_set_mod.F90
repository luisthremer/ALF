!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
!  LICENSES/LicenseRef-ALF-additional-terms.txt.

!--------------------------------------------------------------------
!> @brief Restart sets of the version 2 format (#373): a manifest and the files it names.
!> @details Every owner (parameter group, walker) writes confout_<id>.g<G>[.h5] in its folder; world rank 0
!> then publishes confout.manifest in the run root and keeps the replaced one as confout.manifest.previous.
!> A file a manifest names is never overwritten. The manifest contains these lines:
!>   ALF-restart-manifest 1
!>   owner <group> <id> <G> <folder or .> <- or h5> <bytes> <digest> <bins> <sweeps> <equal> <tau>
!>   end
!--------------------------------------------------------------------
Module restart_set_mod
  Use iso_fortran_env, only: int64, error_unit
  Use restart_schema_mod, only: restart_record_t, restart_target_t, RESTART_VERSION, RESTART_TEXT, RESTART_HDF5
  Use restart_text_mod, only: Restart_header_text, Restart_read_text, Restart_write_text
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, Restart_header_hdf5, Restart_read_hdf5, Restart_write_hdf5
  Use fs_mod, only: List_directory, File_digest, Sync_path, Rename_path, Remove_path, Read_file, Write_file
  Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_bcast, comm_allreduce_sum_i4, &
       &              comm_send, comm_recv, comm_barrier, comm_rank
  Use program_variant_mod, only: Tempering_folder, parallel_params_enabled
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use qmc_walker_mod, only: qmc_walker_t, Walker_assert_ready
  Use QMC_runtime_var, only: get_Langevin, get_HMC, get_sequential, get_Global_MALA_moves, get_N_HMC_sweeps, &
       &                     get_N_Global_MALA_sweeps, get_NSweep, get_Ltau, get_LOBS_ST, get_LOBS_EN
  Use Hamiltonian_main, only: Ltrot
  Use Random_Wrap, only: RNG_FORTRAN, RNG_PHILOX
  Use accel_config_mod, only: Accel_get_text
  Use restart_preflight_mod, only: Restart_refuse_unless_agreed, Restart_check_import_names
  Implicit none
  Private
  Public :: Set_present, Set_preflight, Set_file, Set_read_record, Set_identity, Set_start, Set_writes_v2, Set_publish_walkers
  Public :: Set_check_manifests, Set_accept, Set_plain_checkpoint, Set_record_error
  Public :: set_owner_t

  Character(*), parameter :: magic = 'ALF-restart-manifest 1'
  Character(*), parameter :: current = 'confout.manifest', previous = current//'.previous', saved_start = current//'.start'

  Character(*), parameter :: imported = current//'.import'
  Character(*), parameter :: old_previous = imported//'.previous', old_start = imported//'.start'
  Logical, save :: have_parked = .false., backups_ready = .true.
  Logical, save :: have_current = .false., have_import = .false.
  Character(:), allocatable, save :: plain_guard

  Character(*), parameter :: incomplete = ' does not describe one complete set of exactly the walkers of this run'

  Type :: set_owner_t
     Integer :: group = -1, id = -1, generation = -1
     Character(64) :: folder = '.'
     Character(2) :: suffix = '-'
     Integer(int64) :: length = -1, bins = -1, sweeps = -1, equal_count = -1, tau_count = -1
     Character(16) :: digest = 'none'
  End Type set_owner_t

  ! This run publishes sets; the generation of the last one, or of its input before the first.
  Logical, save :: write_v2 = .false., first = .true.
  Integer, save :: generation = 0
  Character(:), allocatable, save :: model_id, cache_id
  Integer, save :: cache_length = 0
  ! bins, sweeps, equal_count and tau_count of each walker of this process when it started.
  Integer(int64), allocatable, save :: at_start(:,:)

Contains

  !> @brief Agree on the sole restart-set input before choosing the startup path.
  !> @details A dangling link is a damaged manifest too. INQUIRE alone would miss it.
  !> A recovery copy without the manifest is a run whose state was removed: never start fresh beside it.
  Logical Function Set_present()
    Character(256), allocatable :: names(:)
    Integer :: n_found, i
    Logical :: ok

    ! The listing fails if another program adds a file while it is read.
    Do i = 1, 3
       Call List_directory('.',names,ok)
       If (ok) exit
    Enddo
    Call comm_allreduce_sum_i4(merge(1,0,ok),n_found,comm_world())
    If (n_found/=comm_world_size()) Call Stop_set('cannot list the run folder')
    have_current = any(names==current)
    have_import = any(names==imported)
    have_parked = any(names==old_previous .or. names==old_start)
    Call comm_allreduce_sum_i4(merge(1,0,have_current.or.have_import),n_found,comm_world())
    Set_present = n_found/=0
    If (Set_present) then
       Call comm_allreduce_sum_i4(merge(1,0,have_current),n_found,comm_world())
       If (n_found/=0 .and. n_found/=comm_world_size()) Call Stop_set('not every rank sees '//current)
       Call comm_allreduce_sum_i4(merge(1,0,have_import),n_found,comm_world())
       If (n_found/=0 .and. n_found/=comm_world_size()) Call Stop_set('not every rank sees '//imported)
       Call comm_allreduce_sum_i4(merge(1,0,have_parked),n_found,comm_world())
       If (n_found/=0 .and. n_found/=comm_world_size()) Call Stop_set('not every rank sees the import backups')
       If (have_current .and. .not.have_import) then
          ! The import switch is read later. Only a move to or from the import backups
          ! needs both pairs checked against the directory listing before the first rename.
          backups_ready = Backup_ready(previous,old_previous) .and. Backup_ready(saved_start,old_start)
          return
       Endif
    Endif

    ! Set_accept moves both recovery copies aside before renaming the current manifest.
    ! Even .import cannot excuse a missing current beside .previous or .start.
    ok = .not.any(names==previous .or. names==saved_start) .and. (Set_present .or. .not.have_parked)
    Call comm_allreduce_sum_i4(merge(0,1,ok),n_found,comm_world())
    If (n_found==0) return
    If (have_current) Call Stop_set('unexpected recovery copy beside '//current//' and '//imported//'. Check the backups.')
    Call Stop_set(current//' is missing beside its recovery copy '//previous//' or '//saved_start &
         & //' or an import backup. To continue, restore it or rename a complete copy to '//current &
         & //'. For a new run use a new folder.')

  Contains

    Logical Function Backup_ready(active,parked)
      Character(*), intent(in) :: active, parked

      Backup_ready = .true.
      If (any(names==active)) then
         Inquire(file=active,exist=Backup_ready)
         If (any(names==parked)) Backup_ready = .false.
      Else If (any(names==parked)) then
         Inquire(file=parked,exist=Backup_ready)
      Endif
    End Function Backup_ready

  End Function Set_present

  !> @brief Validate the published set collectively before RUNNING, directory probes and model setup.
  !> @details Keep the checked owner lines for the full, model-dependent read.
  Subroutine Set_preflight(group, n_per_rank, group_size, importing, local)
    Integer, intent(in) :: group, n_per_rank, group_size
    Logical, intent(in) :: importing
    Type(set_owner_t), allocatable, intent(out) :: local(:)
    Type(restart_record_t) :: header
    Type(set_owner_t), allocatable :: owners(:), source(:)
    Character(:), allocatable :: file, request
    Character(256) :: problem
    Integer :: iw, first_id, algorithm, n_import, n_partial
    Logical :: ok, partial
    Character(:), allocatable :: path

    problem = ''
    Call comm_allreduce_sum_i4(merge(1,0,importing),n_import,comm_world())
    If (n_import/=0 .and. n_import/=comm_world_size()) problem = 'Restart_import_configuration differs between parameter sets'
    If (importing .and. have_current .and. have_import) &
         & problem = 'The import has published a set. Set Restart_import_configuration=.false. to continue.'
    If (importing .or. have_import) then
       plain_guard = Tempering_folder(group)//'confout.import.partial'
       Inquire(file=plain_guard,exist=partial)
       If (partial .and. have_current) problem = 'Move away '//plain_guard//' from an interrupted plain run before importing.'
       If (have_import .and. .not.have_current) then
          ! The first rank reporting plain files may be in a group that finished its write.
          Call comm_allreduce_sum_i4(merge(1,0,partial),n_partial,comm_world())
          partial = n_partial/=0
       Endif
       If (partial .and. .not.importing) problem = 'Plain checkpoint interrupted during import. Restore a complete ' &
            & //'checkpoint or move unfinished files away and import again.'
       Call Restart_check_import_names(group,importing,have_current,have_import,partial,problem)
    Endif
    If ((importing .or. have_parked) .and. .not.backups_ready) &
         & problem = 'duplicate or dangling recovery copy. Check '//previous//' and '//saved_start//' and their .import backups.'
    If (n_per_rank>huge(0)/comm_world_size()) problem = 'walker inventory exceeds the logical ID range'
    Call Restart_refuse_unless_agreed(problem, before_lock=.true.)
    path = current
    If (.not.have_current) path = imported
    Call Read_manifest(path,owners,ok)
    If (.not.ok) problem = path//' is damaged or incomplete. Restore a complete backup.'
    If (problem=='') then
       If (size(owners)/=comm_world_size()*n_per_rank) problem = path//incomplete
    Endif
    If (have_current .or. importing) Call Set_check_manifests(problem)
    If (problem=='' .and. have_current .and. have_import) then
       Call Read_manifest(imported,source,ok)
       If (.not.ok) problem = imported//' is damaged or empty. Restore that backup or move it and its files aside.'
       If (ok .and. minval(owners%generation)<=maxval(source%generation)) &
            & problem = current//' must have a later generation than '//imported//'. Check the import source.'
    Endif
    Call Restart_refuse_unless_agreed(problem, before_lock=.true.)
    ! With only .import, switch off requires the complete plain inventory in the same folders.
    If (.not.have_current .and. .not.importing) then
       If (count(owners%folder==Folder_of(group))/=group_size*n_per_rank) problem = imported//' names different folders'
       Call Restart_refuse_unless_agreed(problem, before_lock=.true.)
       return
    Endif
    Allocate(local(n_per_rank))
    first_id = mod(comm_world_rank(),group_size)*n_per_rank
    request = Accel_get_text('rng')
    Do iw = 1, n_per_rank
       Call Set_input_file(path,owners,group,first_id+iw-1,group_size*n_per_rank,local(iw),file,problem)
       If (problem/='') exit
       If (local(iw)%suffix=='h5') then
          Call io_hdf5_open()
          Call Restart_header_hdf5(file,header,ok)
       Else
          Call Restart_header_text(file,header,ok)
       Endif
       If (ok) ok = Matches_header(local(iw),header)
       If (.not.ok) then
          problem = 'cannot continue from '//file//': header disagrees with '//path
          exit
       Endif
       If (importing) cycle
       If (iw==1) algorithm = header%rng%algorithm
       If (algorithm/=RNG_FORTRAN .and. algorithm/=RNG_PHILOX) problem = current//' names an unknown generator'
       If (algorithm/=header%rng%algorithm) problem = current//' names different generators'
       If ((request=='fortran' .and. algorithm/=RNG_FORTRAN) .or. (request=='philox' .and. algorithm/=RNG_PHILOX)) &
            & problem = 'rng conflicts with the saved RNG in '//current//'. Use rng="auto" to continue.'
       If (problem/='') exit
    Enddo
    Call Restart_refuse_unless_agreed(problem, before_lock=.true.)
    If (importing) return
    Call comm_bcast(algorithm,comm_world())
    If (algorithm/=header%rng%algorithm) problem = current//' names different generators across ranks'
    Call Restart_refuse_unless_agreed(problem, before_lock=.true.)
  End Subroutine Set_preflight

  !> @brief For a run that will publish sets: the manifests in the run folder must be readable. No communication.
  !> @details problem is set on world rank 0, so that the start is refused before anything is written. A damaged
  !> manifest may name files of any generation; the publication would only stop after the first bin.
  Subroutine Set_check_manifests(problem)
    Character(*), intent(inout) :: problem

    If (problem/='' .or. comm_world_rank()/=0) return
    Call Check_one(previous)
    Call Check_one(saved_start)
    If (have_parked) then
       Call Check_one(old_previous)
       Call Check_one(old_start)
    Endif

  Contains

    Subroutine Check_one(path)
      Character(*), intent(in) :: path
      Type(set_owner_t), allocatable :: owners(:)
      Logical :: there, ok

      Inquire(file=path, exist=there)
      If (.not.there .or. problem/='') return
      Call Read_manifest(path,owners,ok)
      If (.not.ok) problem = path//' is damaged or empty. Restore that backup or move it and its files aside.'
    End Subroutine Check_one

  End Subroutine Set_check_manifests

  !> @brief Commit an accepted import, or finish a rotation interrupted after publication.
  !> @details All ranks have finished setup. No rank may write measurements before the directory sync.
  Subroutine Set_accept(importing)
    Logical, intent(in) :: importing
    Logical :: ok
    Character(256) :: problem

    If (.not.importing .and. .not.(have_current .and. (have_import .or. have_parked))) return
    Call comm_barrier(comm_world())
    problem = ''
    If (comm_world_rank()==0) then
       ok = .true.
       If (importing) then
          If (have_current) then
             Call Move_backup(previous,old_previous,ok)
             Call Move_backup(saved_start,old_start,ok)
             If (ok) ok = Rename_path(current,imported)
          Endif
          If (ok) ok = Sync_path('.')
       Else If (have_import) then
          ok = Sync_path('.')
          If (ok) Call Finish_import(ok)
       Else
          ! Interrupted before the import rename, or the user explicitly restored the old run.
          Call Move_backup(old_previous,previous,ok)
          Call Move_backup(old_start,saved_start,ok)
          If (ok) ok = Sync_path('.')
       Endif
       If (.not.ok) problem = 'cannot rename or sync '//imported//'. Check the manifests before restarting.'
    Endif
    Call Restart_refuse_unless_agreed(problem)
    If (importing) then
       If (have_import) then
          If (.not.Remove_path(plain_guard)) problem = 'cannot remove '//plain_guard
       Endif
       have_current = .false.
       have_import = .true.
       If (.not.Remove_path('Langevin_time_steps')) problem = 'cannot remove Langevin_time_steps'
       Call Restart_refuse_unless_agreed(problem)
    Else
       have_import = .false.
    Endif

  Contains

    ! Both directions are repeatable after a kill. Never replace a different backup.
    Subroutine Move_backup(from,to,success)
      Character(*), intent(in) :: from, to
      Logical, intent(inout) :: success
      Logical :: there

      If (.not.success) return
      Inquire(file=from,exist=there)
      If (.not.there) return
      Inquire(file=to,exist=there)
      success = .not.there
      If (success) success = Rename_path(from,to)
    End Subroutine Move_backup

  End Subroutine Set_accept

  !> @brief Guard plain checkpoints while .import exists. An interrupted write followed by the
  !> old move script can otherwise leave a complete inventory from two different bins.
  Subroutine Set_plain_checkpoint(group_comm, writing)
    Integer, intent(in) :: group_comm
    Logical, intent(in) :: writing
    Integer :: team, unit, ios, failures
    Logical :: ok

    If (.not.allocated(plain_guard) .or. write_v2) return
    team = comm_world()
    If (parallel_params_enabled) team = group_comm
    ok = .true.
    If (.not.writing) Call comm_barrier(team)
    If (comm_rank(group_comm)==0) then
       If (writing) then
          Open(newunit=unit,file=plain_guard,status='new',action='write',iostat=ios)
          If (ios==0) Close(unit,iostat=ios)
          ok = ios==0
       Else
          ok = Remove_path(plain_guard)
       Endif
    Endif
    Call comm_allreduce_sum_i4(merge(0,1,ok),failures,team)
    If (failures/=0) then
       Write(error_unit,'(a)') 'ERROR: cannot update '//plain_guard
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
  End Subroutine Set_plain_checkpoint

  !> @brief The identities of this run, from the parameters before any scheme adjusts them.
  !> @details No model: the Hamiltonian does not describe itself. No cache: length 0 and no identity.
  Subroutine Set_identity(length, model, cache)
    Integer, intent(in) :: length
    Character(*), intent(in), optional :: model, cache
    cache_length = length
    If (present(model)) model_id = model
    If (present(cache)) cache_id = cache
  End Subroutine Set_identity

  !> @brief From now on checkpoints are restart sets, numbered above that of the input.
  !> @details walkers hold the counters restored from the input, from which the schedule of this run counts on.
  Subroutine Set_start(input_generation, walkers)
    Integer, intent(in) :: input_generation
    Type(qmc_walker_t), intent(in) :: walkers(:)
    Integer :: iw

    If (allocated(at_start)) Deallocate(at_start)
    Allocate(at_start(4,size(walkers)))
    Do iw = 1, size(walkers)
       Associate(r=>walkers(iw)%report)
         at_start(:,iw) = [r%bins, r%sweeps, r%equal_count, r%tau_count]
       End associate
    Enddo
    write_v2 = .true.
    first = .true.
    generation = input_generation
  End Subroutine Set_start

  ! Number of the slices first..last at which equal-time observables are measured.
  Integer(int64) Function Measured(first, last)
    Integer, intent(in) :: first, last
    Measured = max(0, min(last,get_LOBS_EN()) - max(first,get_LOBS_ST()) + 1)
  End Function Measured

  !> @brief Equal-time measurements and time-displaced passes of one walker per sweep, from the settings alone.
  !> @details One line per place that measures (Sweep_up/down, the forces pass, Tau_m/Tau_p), in the order of
  !> the sweep in main. A schedule change that is not repeated here stops the next publication.
  Subroutine Sweep_schedule(equal, tau)
    Integer(int64), intent(out) :: equal, tau
    Integer(int64) :: forces
    Logical :: continuous

    forces = Measured(1,Ltrot)
    continuous = get_Langevin() .or. get_HMC()
    equal = 0
    tau = 0
    If (get_Langevin()) then
       If (get_Ltau()==1) then
          Call Pass()
       Else
          equal = equal+forces
       Endif
    Endif
    If (get_HMC()) then
       ! Between the trajectories of a sweep, and after the last one unless the sequential sweep follows.
       equal = equal+max(get_N_HMC_sweeps()-1,0)*forces
       If (.not.get_sequential()) then
          If (get_Ltau()==1) then
             Call Pass()
          Else
             equal = equal+forces
          Endif
       Endif
    Endif
    If (get_Global_MALA_moves()) then
       equal = equal+max(get_N_Global_MALA_sweeps()-1,0)*forces
       If (.not.get_sequential()) then
          If (get_Ltau()/=1 .or. .not.get_HMC()) equal = equal+forces
          If (get_Ltau()==1) Call Pass()
       Endif
    Endif
    If (get_sequential()) then
       equal = equal+forces+Measured(0,Ltrot-1)
       If (get_Ltau()==1) Call Pass()
    Endif

  Contains

    ! A time-displaced pass; with continuous fields it also measures the equal-time observables.
    Subroutine Pass()
      tau = tau+1
      If (continuous) equal = equal+forces
    End Subroutine Pass

  End Subroutine Sweep_schedule

  !> @brief Stop before anything is written if a counter is not what the schedule of this run gives after
  !> bins_done bins. Collective over the world.
  Subroutine Check_counters(walkers, bins_done)
    Type(qmc_walker_t), intent(in) :: walkers(:)
    Integer, intent(in) :: bins_done
    Integer(int64) :: per_equal, per_tau, sweeps, expected(4)
    Integer :: iw, wrong, n_wrong

    Call Sweep_schedule(per_equal,per_tau)
    sweeps = int(bins_done,int64)*get_NSweep()
    wrong = 0
    Do iw = 1, size(walkers)
       Associate(r=>walkers(iw)%report)
         expected = at_start(:,iw)+[int(bins_done,int64), sweeps, sweeps*per_equal, sweeps*per_tau]
         If (any(expected/=[r%bins, r%sweeps, r%equal_count, r%tau_count])) then
            wrong = 1
            Write(error_unit,'(a,4(1x,i0),a,4(1x,i0))') 'restart set: bins, sweeps, equal and tau counts', &
                 & r%bins, r%sweeps, r%equal_count, r%tau_count, ', schedule', expected
         Endif
       End associate
    Enddo
    Call comm_allreduce_sum_i4(wrong,n_wrong,comm_world())
    If (n_wrong/=0) Call Stop_set('the progress counters of a walker differ from the schedule of this run')
  End Subroutine Check_counters

  Logical Function Set_writes_v2()
    Set_writes_v2 = write_v2
  End Function Set_writes_v2

  !> @brief Path of the generation named by an owner line.
  Function Set_file(owner) result(file)
    Type(set_owner_t), intent(in) :: owner
    Character(:), allocatable :: file
    Character(160) :: name

    Write(name,'(a,a,i0,a,i0)') trim(owner%folder)//'/', 'confout_', owner%id, '.g', owner%generation
    file = trim(name)
    If (owner%suffix=='h5') file = file//'.h5'
  End Function Set_file

  !> @brief All owner lines of a manifest. ok is false for anything but a complete, well formed file.
  Subroutine Read_manifest(path, owners, ok)
    Character(*), intent(in) :: path
    Type(set_owner_t), allocatable, intent(out) :: owners(:)
    Logical, intent(out) :: ok
    Character(512) :: line
    Character(8) :: tag
    Type(set_owner_t) :: owner
    Type(set_owner_t), allocatable :: more(:)
    Integer :: unit, ios, n
    Integer(int64) :: bytes, expected
    Logical :: closed

    Allocate(owners(16))
    n = 0
    closed = .false.
    Open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    ok = ios==0
    If (ok) then
       Inquire(unit=unit,size=bytes,iostat=ios)
       expected = len(magic)+1+len('end')+1
       If (ios==0) Read(unit,'(a)',iostat=ios) line
       ok = ios==0
       If (ok) ok = line==magic
       Do While (ok)
          Read(unit,'(a)',iostat=ios) line
          If (ios/=0) exit
          If (closed) then
             ok = .false.
          Else If (line=='end') then
             closed = .true.
          Else
             Call Parse_line(line,tag,owner,ok)
             If (ok) ok = tag=='owner' .and. line==Owner_line(owner)
             If (.not.ok) exit
             expected = expected+len_trim(line)+1
             n = n+1
             If (n>size(owners)) then
                Allocate(more(2*n))
                more(1:n-1) = owners(1:n-1)
                Call move_alloc(more,owners)
             Endif
             owners(n) = owner
          Endif
       Enddo
       ! Formatted input alone silently pads short records and discards excess columns.
       If (ok) ok = is_iostat_end(ios) .and. bytes==expected
       Close(unit)
    Endif
    ok = ok .and. closed .and. n>0
    If (.not.ok) n = 0
    Allocate(more(n))
    more = owners(1:n)
    Call move_alloc(more,owners)
  End Subroutine Read_manifest

  ! Words split at blanks: list-directed input would end a record at the slash of a folder name.
  Subroutine Parse_line(line, tag, owner, ok)
    Character(*), intent(in) :: line
    Character(8), intent(out) :: tag
    Type(set_owner_t), intent(out) :: owner
    Logical, intent(out) :: ok
    Character(64) :: word(12)
    Integer :: i, a, b, ios

    a = 1
    Do i = 1, 12
       Do While (a<len(line))
          If (line(a:a)/=' ') exit
          a = a+1
       Enddo
       b = index(line(a:),' ')
       ok = b>1 .and. b<=len(word(i))
       If (.not.ok) return
       word(i) = line(a:a+b-2)
       a = a+b
    Enddo
    tag = word(1)
    owner%folder = word(5)
    owner%suffix = word(6)(1:2)
    owner%digest = word(8)(1:16)
    ok = line(a:)=='' .and. (word(6)=='-' .or. word(6)=='h5') .and. len_trim(word(8))==16 .and. &
         & verify(word(8)(1:16),'0123456789ABCDEF')==0
    Do i = 2, 12
       If (i==5 .or. i==6 .or. i==8) cycle
       ok = ok .and. verify(trim(word(i)),'-0123456789')==0
    Enddo
    Read(word(2),*,iostat=ios) owner%group
    If (ios/=0) ok = .false.
    Read(word(3),*,iostat=ios) owner%id
    If (ios/=0) ok = .false.
    Read(word(4),*,iostat=ios) owner%generation
    If (ios/=0) ok = .false.
    Read(word(7),*,iostat=ios) owner%length
    If (ios/=0) ok = .false.
    Read(word(9),*,iostat=ios) owner%bins
    If (ios/=0) ok = .false.
    Read(word(10),*,iostat=ios) owner%sweeps
    If (ios/=0) ok = .false.
    Read(word(11),*,iostat=ios) owner%equal_count
    If (ios/=0) ok = .false.
    Read(word(12),*,iostat=ios) owner%tau_count
    If (ios/=0) ok = .false.
  End Subroutine Parse_line

  !> @brief The input file of one owner, checked against its manifest line. No communication.
  !> @details The manifest must list exactly the walkers of this run, all of one generation, format
  !> and number of bins, and each parameter group one sweep and measurement count.
  Subroutine Set_input_file(path, owners, parameter_group, walker, n_per_group, owner, file, problem)
    Character(*), intent(in) :: path
    Type(set_owner_t), intent(in) :: owners(:)
    Integer, intent(in) :: parameter_group, walker, n_per_group
    Type(set_owner_t), intent(out) :: owner
    Character(:), allocatable, intent(out) :: file
    Character(*), intent(inout) :: problem
    Logical, allocatable :: seen(:)
    Character(16) :: digest
    Integer(int64) :: length
    Integer :: i, j, mine
    Logical :: ok

    file = ''
    If (problem/='') return
    ok = .true.
    Allocate(seen(0:size(owners)-1))
    seen = .false.
    mine = 0
    Do i = 1, size(owners)
       If (.not.ok) exit
       Associate(o=>owners(i))
         ! What a schedule can give, whatever NSweep and the measured slices were in each earlier segment: a
         ! sweep has at most two time-displaced passes.
         If (min(o%bins,o%sweeps,o%equal_count,o%tau_count)<0 .or. o%bins>o%sweeps .or. &
              & (o%sweeps==0 .and. max(o%equal_count,o%tau_count)>0) .or. o%tau_count-o%sweeps>o%sweeps) then
            problem = path//' has impossible counters'
            return
         Endif
         ok = o%group>=0 .and. o%id>=0 .and. o%id<n_per_group .and. o%group<size(owners)/n_per_group .and. o%generation>0
         If (ok) ok = o%folder==Folder_of(o%group)
         If (.not.ok) exit
         j = o%group*n_per_group+o%id
         ok = .not.seen(j)
         seen(j) = .true.
         If (o%group==parameter_group .and. o%id==walker) mine = i
         ok = ok .and. o%generation==owners(1)%generation .and. o%bins==owners(1)%bins .and. o%suffix==owners(1)%suffix
         Do j = 1, i-1
            If (owners(j)%group==o%group) ok = ok .and. owners(j)%sweeps==o%sweeps .and. &
                 & owners(j)%equal_count==o%equal_count .and. owners(j)%tau_count==o%tau_count
         Enddo
       End associate
    Enddo
    If (.not.ok .or. mine==0) then
       problem = path//incomplete
       return
    Endif
    owner = owners(mine)
    file = Set_file(owner)
    If (owner%suffix=='h5' .and. .not.hdf5_enabled) then
       problem = path//' names HDF5 files, but ALF is compiled without HDF5'
       return
    Endif
    Call File_digest(file,digest,length,ok)
    If (.not.ok .or. digest/=owner%digest .or. length/=owner%length) &
         & problem = 'a file of the set named in '//path//' is missing or changed: '//file// &
         & '. Restore a complete backup before continuing or importing with Restart_import_configuration=.true.'
  End Subroutine Set_input_file

  Logical Function Matches_header(owner,record)
    Type(set_owner_t), intent(in) :: owner
    Type(restart_record_t), intent(in) :: record
    Matches_header = record%rng%logical_id==owner%id .and. record%rng%parameter_group==owner%group .and. &
         & record%generation==owner%generation .and. record%bins==owner%bins .and. record%sweeps==owner%sweeps &
         & .and. record%equal_count==owner%equal_count .and. record%tau_count==owner%tau_count
  End Function Matches_header

  !> @brief Decode the named file for continuation and compare it with its manifest line. No communication.
  Subroutine Set_read_record(owner, file, target, record, problem)
    Type(set_owner_t), intent(in) :: owner
    Character(*), intent(in) :: file
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Character(*), intent(inout) :: problem
    Logical :: ok

    If (problem/='') return
    If (owner%suffix=='h5') then
       Call io_hdf5_open()
       Call Restart_read_hdf5(file,target,record,ok)
    Else
       Call Restart_read_text(file,target,record,ok)
    Endif
    If (ok) ok = record%format_version==RESTART_VERSION
    If (ok) ok = Matches_header(owner,record)
    If (.not.ok) problem = Set_record_error(file)
  End Subroutine Set_read_record

  !> @brief Refusal for a record incompatible with this run or another walker in its group.
  Function Set_record_error(file) result(message)
    Character(*), intent(in) :: file
    Character(:), allocatable :: message

    message = 'cannot continue from '//file//': damaged, or written by another model, ' &
         & //'update scheme, build or walker'
  End Function Set_record_error

  !> @brief Publish the checkpoints of this process as part of one set. Collective over the world.
  !> @details Each walker's restart_cache is what the legacy checkpoint would hold; a Langevin set gets the
  !> adaptive step appended.
  Subroutine Set_publish_walkers(walkers, bins_done)
    Type(qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: bins_done
    Type(restart_record_t) :: records(size(walkers))
    Type(restart_target_t) :: targets(size(walkers))
    Integer :: iw, i, n
    Logical :: ok

    If (.not.allocated(model_id)) Call Stop_set('this Hamiltonian does not describe itself')
    Call Check_counters(walkers,bins_done)
    Do iw = 1, size(walkers)
       Associate(w=>walkers(iw), r=>records(iw), t=>targets(iw))
         Call Walker_assert_ready(w)
         t%parameter_group = w%parameter_group
         t%walker_id = w%logical_id
         t%ntime = size(w%sigma%f,2)
         Allocate(t%vertex_type(size(w%sigma%f,1)))
         Do i = 1, size(t%vertex_type)
            t%vertex_type(i) = w%sigma%t(i)
         Enddo
         t%model_id = model_id
         r%model_id = model_id
         Allocate(r%field, source=w%sigma%f)
         If (allocated(cache_id)) then
            n = 0
            If (allocated(w%sigma%restart_cache)) n = size(w%sigma%restart_cache)
            If (get_Langevin()) then
               Allocate(r%cache(n+1))
               r%cache(n+1) = w%Langevin_HMC%get_Delta_t_running()
            Else
               Allocate(r%cache(n))
            Endif
            If (n>0) r%cache(1:n) = w%sigma%restart_cache
            r%cache_id = cache_id
            t%cache_id = cache_id
         Endif
         ! A packed length other than the layout's makes the record invalid, and the writer refuses it.
         t%cache_length = cache_length
         Call w%rng%snapshot(r%rng,ok)
         If (.not.ok) Call Stop_set('the random number stream has a pending decision')
         r%bins = w%report%bins
         r%sweeps = w%report%sweeps
         r%equal_count = w%report%equal_count
         r%tau_count = w%report%tau_count
       End associate
    Enddo
    Call Set_publish(records,targets)
  End Subroutine Set_publish_walkers

  !> @brief Publish one set from the records of this process. Collective over the world.
  !> @details records(i) holds everything but the generation and the encoding.
  Subroutine Set_publish(records, targets)
    Type(restart_record_t), intent(inout) :: records(:)
    Type(restart_target_t), intent(in) :: targets(:)
    Type(set_owner_t) :: owners(size(records))
    Type(set_owner_t), allocatable :: all_owners(:)
    Character(:), allocatable :: file
    Integer :: i, n_bad, failed

    Call Next_generation()
    failed = 0
    Do i = 1, size(records)
       owners(i)%group = targets(i)%parameter_group
       owners(i)%id = targets(i)%walker_id
       owners(i)%generation = generation
       owners(i)%folder = Folder_of(owners(i)%group)
       If (hdf5_enabled) owners(i)%suffix = 'h5'
       owners(i)%bins = records(i)%bins
       owners(i)%sweeps = records(i)%sweeps
       owners(i)%equal_count = records(i)%equal_count
       owners(i)%tau_count = records(i)%tau_count
       records(i)%format_version = RESTART_VERSION
       records(i)%encoding = merge(RESTART_HDF5,RESTART_TEXT,hdf5_enabled)
       records(i)%generation = generation
       file = Set_file(owners(i))
       If (.not.Stage(file,targets(i),records(i),Folder_of(owners(i)%group))) failed = 1
    Enddo
    Call comm_allreduce_sum_i4(failed,n_bad,comm_world())
    If (n_bad/=0) Call Stop_set('cannot write a file of the restart set')

    Call Gather(owners,all_owners)
    failed = 0
    If (comm_world_rank()==0) Call Commit(all_owners,failed)
    Call comm_allreduce_sum_i4(failed,n_bad,comm_world())
    If (n_bad/=0) Call Stop_set('cannot publish confout.manifest or save the start. Check the published generation.')
    first = .false.
  End Subroutine Set_publish

  Function Folder_of(group) result(folder)
    Integer, intent(in) :: group
    Character(64) :: folder
    Character(:), allocatable :: name

    name = Tempering_folder(group)
    folder = '.'
    If (name/='') folder = name(1:len_trim(name)-1)
  End Function Folder_of

  ! Include both recovery copies, even after an intentional rollback to a lower generation.
  Subroutine Next_generation()
    Type(set_owner_t), allocatable :: owners(:)
    Integer :: state(2)
    Logical :: ok, there

    If (first) then
       state = [generation,0]
       If (comm_world_rank()==0) then
          Call Include_manifest(current)
          Call Include_manifest(previous)
          Call Include_manifest(saved_start)
          Call Include_manifest(imported)
          Call Include_manifest(old_previous)
          Call Include_manifest(old_start)
       Endif
       Call comm_bcast(state,comm_world())
       If (state(2)/=0) Call Stop_set('damaged or empty manifest. Nothing is published or removed.')
       generation = state(1)
    Endif
    If (generation==huge(generation)) Call Stop_set('restart generation limit reached')
    generation = generation+1

  Contains

    Subroutine Include_manifest(path)
      Character(*), intent(in) :: path
      Inquire(file=path,exist=there)
      If (.not.there) return
      Call Read_manifest(path,owners,ok)
      If (ok) state(1) = max(state(1),maxval(owners%generation))
      If (.not.ok) state(2) = 1
    End Subroutine Include_manifest

  End Subroutine Next_generation

  !> @brief Write, read back and sync one file. A file of this name is the partial output of a killed run.
  Logical Function Stage(file, target, record, folder)
    Character(*), intent(in) :: file, folder
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(in) :: record

    Stage = .false.
    If (.not.Remove_path(file)) return
    If (record%encoding==RESTART_HDF5) then
       Call io_hdf5_open()
       Call Restart_write_hdf5(file,target,record,Stage)
    Else
       Call Restart_write_text(file,target,record,Stage)
    Endif
    If (Stage) Stage = Sync_path(file)
    If (Stage) Stage = Sync_path(trim(folder))
  End Function Stage

  !> @brief All owner lines on world rank 0. Integers travel as the two halves of their 32 bit words.
  Subroutine Gather(owners, all_owners)
    Type(set_owner_t), intent(in) :: owners(:)
    Type(set_owner_t), allocatable, intent(out) :: all_owners(:)
    Type(set_owner_t), allocatable :: more(:)
    Complex(Kind=Kind(0.d0)) :: packet(6), n_lines(1)
    Integer(int64) :: values(6)
    Integer :: i, k, rank, n

    If (comm_world_rank()/=0) then
       n_lines = cmplx(size(owners),0,Kind(0.d0))
       Call comm_send(n_lines, 0, 2*comm_world_rank()+2048)
       Do i = 1, size(owners)
          values = [int(owners(i)%group,int64), int(owners(i)%id,int64), owners(i)%bins, owners(i)%sweeps, &
               &    owners(i)%equal_count, owners(i)%tau_count]
          Do k = 1, 6
             packet(k) = cmplx(real(values(k)/1073741824_int64,Kind(0.d0)), &
                  &            real(mod(values(k),1073741824_int64),Kind(0.d0)), Kind(0.d0))
          Enddo
          Call comm_send(packet, 0, 2*comm_world_rank()+2049)
       Enddo
       Allocate(all_owners(0))
       return
    Endif
    Allocate(all_owners(size(owners)))
    all_owners = owners
    Do rank = 1, comm_world_size()-1
       Call comm_recv(n_lines, rank, 2*rank+2048)
       Do i = 1, nint(real(n_lines(1)))
          Call comm_recv(packet, rank, 2*rank+2049)
          Do k = 1, 6
             values(k) = nint(real(packet(k)),int64)*1073741824_int64+nint(aimag(packet(k)),int64)
          Enddo
          n = size(all_owners)
          Allocate(more(n+1))
          more(1:n) = all_owners
          more(n+1) = set_owner_t()
          more(n+1)%group = int(values(1))
          more(n+1)%id = int(values(2))
          more(n+1)%bins = values(3)
          more(n+1)%sweeps = values(4)
          more(n+1)%equal_count = values(5)
          more(n+1)%tau_count = values(6)
          more(n+1)%generation = generation
          more(n+1)%folder = Folder_of(int(values(1)))
          If (hdf5_enabled) more(n+1)%suffix = 'h5'
          Call move_alloc(more,all_owners)
       Enddo
    Enddo
  End Subroutine Gather

  !> @brief World rank 0: remove what only the older manifest names, then publish the new one.
  Subroutine Commit(owners, failed)
    Type(set_owner_t), intent(inout) :: owners(:)
    Integer, intent(inout) :: failed
    Type(set_owner_t), allocatable :: dropped(:), kept(:), pinned(:)
    Character(:), allocatable :: text
    Integer :: i
    Logical :: ok, have_dropped, have_kept, have_pin

    failed = 1
    Do i = 1, size(owners)
       Call File_digest(Set_file(owners(i)),owners(i)%digest,owners(i)%length,ok)
       If (.not.ok) return
    Enddo
    Call Read_manifest(previous,dropped,have_dropped)
    Call Read_manifest(current,kept,have_kept)
    Call Read_manifest(saved_start,pinned,have_pin)
    ! Remove obsolete files while a manifest still names them. A kill can leave a partly
    ! pruned previous set. Never prune the current generation or this run's input.
    If (have_dropped .and. have_kept) Call Prune(dropped,kept,pinned)
    If (have_kept) then
       Call Read_file(current,text,ok)
       If (ok .and. first) Call Stage_manifest(saved_start,text,ok)
       If (ok) Call Stage_manifest(previous,text,ok)
       If (ok) ok = Rename_path(previous//'.tmp',previous)
       If (.not.ok) return
    Endif
    text = magic//new_line('a')
    Do i = 1, size(owners)
       text = text//trim(Owner_line(owners(i)))//new_line('a')
    Enddo
    Call Stage_manifest(current, text//'end'//new_line('a'), ok)
    If (.not.ok) return
    If (.not.Rename_path(current//'.tmp',current)) return
    If (.not.Sync_path('.')) return
    ! Until this first publication is durable, keep even the preceding run's start.
    ! During rotation .previous already names this run's input.
    If (first .and. have_import) then
       Call Finish_import(ok)
       If (.not.ok) return
    Else If (first .and. have_kept) then
       ! Retire the obsolete input while still named, so a kill cannot leak a set per start.
       If (have_pin) Call Prune(pinned,kept,owners)
       If (.not.Rename_path(saved_start//'.tmp',saved_start)) return
       If (.not.Sync_path('.')) return
    Endif
    failed = 0
  End Subroutine Commit

  ! World rank zero only. The new manifest is durable. Repeating any prefix is safe.
  Subroutine Finish_import(ok)
    Logical, intent(out) :: ok
    Type(set_owner_t), allocatable :: source(:), published(:)

    Call Read_manifest(current,published,ok)
    If (.not.ok) return
    Call Read_manifest(imported,source,ok)
    If (.not.ok) return
    Call Retire(old_previous)
    Call Retire(old_start)
    If (.not.ok) return
    ok = Rename_path(imported,saved_start)
    If (ok) ok = Sync_path('.')

  Contains

    Subroutine Retire(path)
      Character(*), intent(in) :: path
      Type(set_owner_t), allocatable :: old(:)
      Logical :: there

      If (.not.ok) return
      Inquire(file=path,exist=there)
      If (.not.there) return
      Call Read_manifest(path,old,ok)
      If (.not.ok) return
      Call Prune(old,source,published)
      ok = Remove_path(path)
    End Subroutine Retire

  End Subroutine Finish_import

  ! Discard a stale temporary name first. Writing through an alias could truncate a live file.
  Subroutine Stage_manifest(path,text,ok)
    Character(*), intent(in) :: path, text
    Logical, intent(out) :: ok

    ok = Remove_path(path//'.tmp')
    If (ok) Call Write_file(path//'.tmp',text,ok)
  End Subroutine Stage_manifest

  Subroutine Prune(obsolete,kept,pinned)
    Type(set_owner_t), intent(in) :: obsolete(:), kept(:), pinned(:)
    Integer :: i
    Logical :: removed

    Do i = 1, size(obsolete)
       Associate(o=>obsolete(i))
         If (any(kept%generation==o%generation) .or. any(pinned%generation==o%generation)) cycle
         ! Never follow an arbitrary path from an old manifest.
         If (o%group<0 .or. o%id<0 .or. o%generation<1) cycle
         If (o%folder/=Folder_of(o%group)) cycle
         removed = Remove_path(Set_file(o))
       End associate
    Enddo
  End Subroutine Prune

  Function Owner_line(o) result(line)
    Type(set_owner_t), intent(in) :: o
    Character(256) :: line

    Write(line,'(a,3(1x,i0),4(1x,a),4(1x,i0))') 'owner', o%group, o%id, o%generation, trim(o%folder), &
         & trim(o%suffix), Text_of(o%length), o%digest, o%bins, o%sweeps, o%equal_count, o%tau_count
  End Function Owner_line

  Function Text_of(value) result(text)
    Integer(int64), intent(in) :: value
    Character(:), allocatable :: text
    Character(24) :: buffer

    Write(buffer,'(i0)') value
    text = trim(buffer)
  End Function Text_of

  Subroutine Stop_set(message)
    Character(*), intent(in) :: message

    If (comm_world_rank()==0) Write(error_unit,'(a)') 'ERROR: restart set: '//message
    Flush(error_unit)
    Call comm_barrier(comm_world())
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine Stop_set

End Module restart_set_mod
