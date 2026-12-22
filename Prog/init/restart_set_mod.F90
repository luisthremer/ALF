!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
!  LICENSES/LicenseRef-ALF-additional-terms.txt.

!--------------------------------------------------------------------
!> @brief Restart sets of the version 2 format (#373): a manifest and the files it names.
!> @details Every owner (parameter group, walker) writes confout_<id>.g<G>[.h5] in its folder; world rank 0
!> then publishes confout.manifest in the run root and keeps the replaced one as confout.manifest.previous.
!> A file a manifest names is never overwritten. out_to_in.sh reads the same lines:
!>   ALF-restart-manifest 1
!>   owner <group> <id> <G> <folder or .> <- or h5> <bytes> <digest> <bins> <sweeps> <equal> <tau>
!>   end
!--------------------------------------------------------------------
Module restart_set_mod
  Use iso_fortran_env, only: int64, error_unit
  Use restart_schema_mod, only: restart_record_t, restart_target_t, RESTART_VERSION, RESTART_TEXT, RESTART_HDF5
  Use restart_text_mod, only: Restart_read_text, Restart_write_text
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, Restart_read_hdf5, Restart_write_hdf5
  Use fs_mod, only: File_digest, Sync_path, Rename_path, Remove_path, Read_file, Write_file
  Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_bcast, comm_allreduce_sum_i4, &
       &              comm_send, comm_recv, comm_barrier
  Use program_variant_mod, only: Tempering_folder, tempering_enabled, parallel_params_enabled
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use qmc_walker_mod, only: qmc_walker_t, Walker_assert_ready
  Use QMC_runtime_var, only: get_Langevin, get_HMC, get_sequential, get_Global_MALA_moves, get_N_HMC_sweeps, &
       &                     get_N_Global_MALA_sweeps, get_NSweep, get_Ltau, get_LOBS_ST, get_LOBS_EN
  Use Hamiltonian_main, only: Ltrot
  Implicit none
  Private
  Public :: Set_import_receipt, Set_present, Set_input_file, Set_read_record, Set_identity, Set_start, Set_writes_v2, Set_publish_walkers
  Public :: Set_check_manifests, Set_check_unmoved
  Public :: set_owner_t

  Character(*), parameter :: magic = 'ALF-restart-manifest 1'
  Character(*), parameter :: current = 'confout.manifest', previous = 'confout.manifest.previous'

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

  !> @brief Whether this run starts from a restart set.
  Logical Function Set_present()
    Inquire(file='confin.manifest', exist=Set_present)
  End Function Set_present

  !> @brief Refuse a fresh start beside a published set. Older scripts silently leave it in place.
  !> @details World collective before creating RUNNING or writing anything in a parameter folder.
  Subroutine Set_check_unmoved()
    Character(256) :: problem
    Logical :: refuse

    problem = ''
    If (comm_world_rank()==0) Call Check_output(problem)
    refuse = problem/=''
    Call comm_bcast(refuse,comm_world())
    If (refuse) Call Stop_set(trim(problem))
  End Subroutine Set_check_unmoved

  ! A complete legacy input has walker 0 in every group. Leave mixed groups to the inventory checks.
  Subroutine Check_output(problem)
    Character(*), intent(inout) :: problem
    Character(:), allocatable :: script, input
    Integer :: g, max_groups
    Logical :: there

    Inquire(file=current, exist=there)
    If (.not.there) return
    If (Set_present()) return
    ! The number of ranks per parameter set is not known yet. There is at most one group per rank.
    max_groups = merge(comm_world_size(),1,tempering_enabled)
    Do g = 0, max_groups-1
       input = Tempering_folder(g)//'confin_0'
       Inquire(file=input, exist=there)
       If (there) return
       Inquire(file=input//'.h5', exist=there)
       If (there) return
    Enddo
    ! Do not suggest moving a damaged manifest into place as input.
    Call Set_check_manifests(problem)
    If (problem/='') then
       problem = current//' or '//previous//' is damaged or empty. Restore the complete set from backup or start in a new folder.'
       return
    Endif
    script = 'Start/out_to_in.sh'
    If (tempering_enabled) script = 'Start_Tempering/out_to_in_temper.sh'
    If (parallel_params_enabled) script = 'Start_PP/out_to_in_temper.sh'
    problem = current//' but no input. To avoid repeated bins set ALF_DIR to this ALF source tree. Run here'//new_line('a') &
         & //'bash "$ALF_DIR/Scripts_and_Parameters_files/'//script//'"'//new_line('a') &
         & //'Use rng="auto" and Restart_import_configuration=.false. in all sets.'
  End Subroutine Check_output

  !> @brief For a run that will publish sets: the manifests in the run folder must be readable. No communication.
  !> @details problem is set on world rank 0, so that the start is refused before anything is written. A damaged
  !> manifest may name files of any generation; the publication would only stop after the first bin.
  Subroutine Set_check_manifests(problem)
    Character(*), intent(inout) :: problem

    If (problem/='' .or. comm_world_rank()/=0) return
    Call Check_one(current)
    Call Check_one(previous)

  Contains

    Subroutine Check_one(path)
      Character(*), intent(in) :: path
      Type(set_owner_t), allocatable :: owners(:)
      Logical :: there, ok

      Inquire(file=path, exist=there)
      If (.not.there .or. problem/='') return
      Call Read_manifest(path,owners,ok)
      If (.not.ok) problem = path//' is damaged or empty. Nothing is written. Move it away once you have what you' &
           & //' need from its files.'
    End Subroutine Check_one

  End Subroutine Set_check_manifests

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

  !> @brief Note that the plain output of this run comes from the set of confin.manifest. Collective.
  !> @details out_to_in.sh lets plain output replace a set only if confin.manifest.imported equals confin.manifest.
  Subroutine Set_import_receipt()
    Character(*), parameter :: receipt = 'confin.manifest.imported'
    Character(:), allocatable :: text
    Integer :: failed, n_bad
    Logical :: ok

    failed = 0
    If (comm_world_rank()==0) then
       Call Read_file('confin.manifest',text,ok)
       If (ok) Call Write_file(receipt//'.tmp',text,ok)
       If (ok) ok = Rename_path(receipt//'.tmp',receipt)
       If (.not.ok) failed = 1
    Endif
    Call comm_allreduce_sum_i4(failed,n_bad,comm_world())
    If (n_bad/=0) Call Stop_set('cannot write confin.manifest.imported')
  End Subroutine Set_import_receipt

  Logical Function Set_writes_v2()
    Set_writes_v2 = write_v2
  End Function Set_writes_v2

  Function Set_file(kind, owner) result(file)
    Character(*), intent(in) :: kind
    Type(set_owner_t), intent(in) :: owner
    Character(:), allocatable :: file
    Character(160) :: name

    Write(name,'(a,a,i0,a,i0)') trim(owner%folder)//'/', kind//'_', owner%id, '.g', owner%generation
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
    Logical :: closed

    Allocate(owners(16))
    n = 0
    closed = .false.
    Open(newunit=unit, file=path, status='old', action='read', iostat=ios)
    ok = ios==0
    If (ok) then
       Read(unit,'(a)',iostat=ios) line
       ok = ios==0 .and. line==magic
       Do While (ok)
          Read(unit,'(a)',iostat=ios) line
          If (ios/=0) exit
          If (closed) then
             ok = .false.
          Else If (line=='end') then
             closed = .true.
          Else
             Call Parse_line(line,tag,owner,ok)
             ok = ok .and. tag=='owner'
             If (.not.ok) exit
             n = n+1
             If (n>size(owners)) then
                Allocate(more(2*n))
                more(1:n-1) = owners(1:n-1)
                Call move_alloc(more,owners)
             Endif
             owners(n) = owner
          Endif
       Enddo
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

  !> @brief The input file of one owner, from confin.manifest, checked against its line. No communication.
  !> @details The manifest must list exactly the n_owners walkers of this run, all of one generation, format
  !> and number of bins, and each parameter group one sweep and measurement count.
  Subroutine Set_input_file(parameter_group, walker, n_owners, n_per_group, owner, file, problem)
    Integer, intent(in) :: parameter_group, walker, n_owners, n_per_group
    Type(set_owner_t), intent(out) :: owner
    Character(:), allocatable, intent(out) :: file
    Character(*), intent(inout) :: problem
    Type(set_owner_t), allocatable :: owners(:)
    Logical, allocatable :: seen(:)
    Character(16) :: digest
    Integer(int64) :: length
    Integer :: i, j, mine
    Logical :: ok

    file = ''
    If (problem/='') return
    Call Read_manifest('confin.manifest',owners,ok)
    If (.not.ok) then
       problem = 'confin.manifest is damaged or incomplete'
       return
    Endif
    ok = size(owners)==n_owners
    Allocate(seen(0:n_owners-1))
    seen = .false.
    mine = 0
    Do i = 1, size(owners)
       If (.not.ok) exit
       Associate(o=>owners(i))
         ! What a schedule can give, whatever NSweep and the measured slices were in each earlier segment: a
         ! sweep has at most two time-displaced passes.
         If (min(o%bins,o%sweeps,o%equal_count,o%tau_count)<0 .or. o%bins>o%sweeps .or. &
              & (o%sweeps==0 .and. max(o%equal_count,o%tau_count)>0) .or. o%tau_count-o%sweeps>o%sweeps) then
            problem = 'confin.manifest has impossible counters'
            return
         Endif
         ok = o%group>=0 .and. o%id>=0 .and. o%id<n_per_group .and. o%group<n_owners/n_per_group .and. o%generation>0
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
       problem = 'confin.manifest does not describe one complete set of exactly the walkers of this run'
       return
    Endif
    owner = owners(mine)
    file = Set_file('confin',owner)
    If (owner%suffix=='h5' .and. .not.hdf5_enabled) then
       problem = 'confin.manifest names HDF5 files, but ALF is compiled without HDF5'
       return
    Endif
    Call File_digest(file,digest,length,ok)
    If (.not.ok .or. digest/=owner%digest .or. length/=owner%length) &
         & problem = 'a file of the set named in confin.manifest is missing or changed: '//file &
         & //'. To start a new run from these fields: remove confin.manifest, rename each confin_<n>.g<G> to ' &
         & //'confin_<n> and set Restart_import_configuration=.true.'
  End Subroutine Set_input_file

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
    If (ok) ok = record%generation==owner%generation .and. record%bins==owner%bins .and. record%sweeps==owner%sweeps &
         & .and. record%equal_count==owner%equal_count .and. record%tau_count==owner%tau_count
    If (.not.ok) problem = 'cannot continue from '//file//': damaged, or written by another model, ' &
         & //'update scheme, build or walker'
  End Subroutine Set_read_record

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
       file = Set_file('confout',owners(i))
       If (.not.Stage(file,targets(i),records(i),Folder_of(owners(i)%group))) failed = 1
    Enddo
    Call comm_allreduce_sum_i4(failed,n_bad,comm_world())
    If (n_bad/=0) Call Stop_set('cannot write a file of the restart set')

    Call Gather(owners,all_owners)
    failed = 0
    If (comm_world_rank()==0) Call Commit(all_owners,failed)
    Call comm_allreduce_sum_i4(failed,n_bad,comm_world())
    If (n_bad/=0) Call Stop_set('cannot publish confout.manifest')
  End Subroutine Set_publish

  Function Folder_of(group) result(folder)
    Integer, intent(in) :: group
    Character(64) :: folder
    Character(:), allocatable :: name

    name = Tempering_folder(group)
    folder = '.'
    If (name/='') folder = name(1:len_trim(name)-1)
  End Function Folder_of

  ! One above the input and both manifests, so that no file they name is touched.
  Subroutine Next_generation()
    Type(set_owner_t), allocatable :: owners(:)
    Integer :: highest, state(2)
    Logical :: ok, there(2)

    If (.not.first) then
       generation = generation+1
       return
    Endif
    first = .false.
    highest = generation
    state = 0
    If (comm_world_rank()==0) then
       Inquire(file=current, exist=there(1))
       Call Read_manifest(current,owners,ok)
       If (ok) highest = max(highest,maxval(owners%generation))
       If (there(1) .and. .not.ok) state(2) = 1
       Inquire(file=previous, exist=there(2))
       Call Read_manifest(previous,owners,ok)
       If (ok) highest = max(highest,maxval(owners%generation))
       If (there(2) .and. .not.ok) state(2) = 1
       state(1) = highest
    Endif
    Call comm_bcast(state,comm_world())
    ! A damaged manifest may name files of any generation: nothing is written or removed beside it.
    If (state(2)/=0) Call Stop_set(current//' or '//previous//' is damaged or empty. Nothing is published or ' &
         & //'removed. Move it away once you have what you need from its files.')
    generation = state(1)+1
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
    Type(set_owner_t), allocatable :: dropped(:), kept(:)
    Character(:), allocatable :: text
    Character(256) :: line
    Integer :: i, j
    Logical :: ok, have_dropped, have_kept

    failed = 1
    Do i = 1, size(owners)
       Call File_digest(Set_file('confout',owners(i)),owners(i)%digest,owners(i)%length,ok)
       If (.not.ok) return
    Enddo
    Call Read_manifest(previous,dropped,have_dropped)
    Call Read_manifest(current,kept,have_kept)
    ! First drop what only the older manifest names, while it still names it: a kill never leaves a file that
    ! no manifest names, except the unfinished ones of this generation, which the next run replaces.
    If (have_dropped .and. have_kept) then
       Do i = 1, size(dropped)
          ok = .false.
          Do j = 1, size(kept)
             ok = ok .or. Set_file('confout',dropped(i))==Set_file('confout',kept(j))
          Enddo
          Do j = 1, size(owners)
             ok = ok .or. Set_file('confout',dropped(i))==Set_file('confout',owners(j))
          Enddo
          ! A file that is already gone, or cannot be removed, does not harm the set to publish.
          If (.not.ok) ok = Remove_path(Set_file('confout',dropped(i)))
       Enddo
    Endif
    If (have_kept) then
       Call Read_file(current,text,ok)
       If (ok) Call Write_file(previous//'.tmp',text,ok)
       If (ok) ok = Rename_path(previous//'.tmp',previous)
       If (.not.ok) return
    Endif
    text = magic//new_line('a')
    Do i = 1, size(owners)
       Associate(o=>owners(i))
         Write(line,'(a,3(1x,i0),4(1x,a),4(1x,i0))') 'owner', o%group, o%id, o%generation, trim(o%folder), &
              & trim(o%suffix), Text_of(o%length), o%digest, o%bins, o%sweeps, o%equal_count, o%tau_count
       End associate
       text = text//trim(line)//new_line('a')
    Enddo
    Call Write_file(current//'.tmp', text//'end'//new_line('a'), ok)
    If (.not.ok) return
    If (.not.Rename_path(current//'.tmp',current)) return
    If (.not.Sync_path('.')) return
    failed = 0
  End Subroutine Commit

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
