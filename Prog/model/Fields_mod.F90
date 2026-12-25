!  Copyright (C) 2016 - 2023 The ALF project
!
!  This file is part of the ALF project.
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
!> @author
!> ALF-project
!>
!> @brief
!> Read and write configurations for the specified walker.
!> @details Field storage and local operations are shared with the slot interfaces.
!--------------------------------------------------------------------


     Module Fields_mod
       
       Use iso_fortran_env, only: int64
       Use field_state_mod, only: Fields, Fields_init, Field_Phi, Field_Gama
       Use program_variant_mod, only: Tempering_folder
       
       Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_rank, comm_size, comm_send, comm_recv, &
            &                  comm_allreduce_sum_i4, comm_barrier
       Use restart_text_mod, only: Legacy_read_text, Legacy_write_text, Restart_import_text
       Use restart_schema_mod, only: restart_record_t, restart_target_t
       Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, io_conf_read_h5, io_conf_write_h5, Restart_import_hdf5
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FIELDS, ERROR_FILE_NOT_FOUND, Is_finite
       Use Random_Wrap, only: legacy_rng_t, GET_SEED_LEN
       use iso_fortran_env, only: output_unit, error_unit
       use iso_c_binding, only: c_char, c_int, c_null_char
       Implicit none

       Public Fields, Fields_in, Fields_out
       Public Fields_init
       Public Field_Phi, Field_Gama
       Public Chain_seed, Validate_field_input, Stage_field_input, Field_input_origin, field_input_t
       Public Field_input_staged
       Public Field_input_present, Stage_field_import, Field_input_use_file, Field_input_stage_record, Field_input_imported, Field_input_source, Field_input_take_import, Field_input_same_stream

       Private

       Interface
          ! libc rename(2): atomically replaces the target on POSIX file systems
          Function c_rename(old, new) Bind(C, name="rename") Result(rc)
            Import :: c_char, c_int
            Character (kind=c_char), Intent(in) :: old(*), new(*)
            Integer (c_int) :: rc
          End Function c_rename
       End Interface

       Type field_input_t
          private
          Character(64) :: FILE_TG, FILE_TG_H5, FILE_info
          Logical :: LCONF, LCONF_H5
          ! Owned only until this particular legacy record is installed.
          Type(Fields) :: saved
          Integer, allocatable :: words(:)
          ! Configuration-only import (#373): the record is staged in saved, nothing else is taken over.
          Logical :: imported = .false.
          Integer :: format_version = 0, algorithm = 0
          Character(:), allocatable :: model_id
          Integer(int64) :: philox_key(2) = -1   ! of an imported Philox record
       End Type field_input_t

    Contains

!--------------------------------------------------------------------
!> @brief
!> Seed of chain `chain` (0 .. n_chains-1) from the file File_seeds.
!> @details
!> Chain c reads line n_chains - c, the line an MPI run with n_chains ranks
!> and one walker per rank gives to rank c (Set_Random_number_Generator).
!> Every process reads the file itself.
!--------------------------------------------------------------------
     Integer function Chain_seed(File_seeds, chain, n_chains) result(seed)
       Character (LEN=*), Intent(IN) :: File_seeds
       Integer,           Intent(IN) :: chain, n_chains
       Integer :: i, ierr, iu

       OPEN(NEWUNIT=iu,FILE=File_seeds,STATUS='OLD',ACTION='READ',IOSTAT=IERR)
       IF (IERR /= 0) THEN
          WRITE(error_unit,*) 'Chain_seed: unable to open <seeds>',IERR
          CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
       END IF
       DO i = 1, n_chains - chain
          READ (iu,*,IOSTAT=IERR) seed
          IF (IERR /= 0) THEN
             WRITE(error_unit,*) 'Chain_seed: <seeds> needs ', n_chains, ' lines (one per chain)'
             CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
          END IF
       ENDDO
       CLOSE(iu)
     end function Chain_seed

!-------------------------------------------------------------------
      !> @brief Resolve a legacy input without allocating fields, seeding or drawing.
      !> @details Agree once per rank on fresh or continued and once per group on the format.
      !> Additional local owners use that first decision even if the directory changes.
      !> With problem the routine never stops the run: it reports the first fault of this rank there
      !> (empty otherwise) after taking part in every agreement, so the caller can let all ranks decide.
      Subroutine Validate_field_input(source, Group_Comm, parameter_group, logical_id, skip_agreement, first, problem)
        Type(field_input_t), intent(out) :: source
        Integer, intent(in) :: Group_Comm, parameter_group, logical_id
        Logical, intent(in) :: skip_agreement
        Type(field_input_t), intent(in), optional :: first
        Character(*), intent(out), optional :: problem
        Character(256) :: fault
        Integer :: ISIZE, IRANK, irank_g, igroup, ich, n_have, my_have
        Character(64) :: File1, File1_h5
        Logical :: plain, binary

        ! Without MPI: one rank, group 0
        ISIZE   = comm_world_size()
        IRANK   = comm_world_rank()
        irank_g = comm_rank(Group_Comm)
        igroup = parameter_group
        ich = logical_id

        File1 = Tempering_folder(igroup)//"confin_0"
        write(source%FILE_TG,'(A,I0)') Tempering_folder(igroup)//"confin_",ich
        source%FILE_info = Tempering_folder(igroup)//"info"
        write(FILE1_H5,  '(A,A)') trim(FILE1)  , ".h5"
        write(source%FILE_TG_H5,'(A,A)') trim(source%FILE_TG), ".h5"

        If (present(first)) then
           source%LCONF = first%LCONF
           source%LCONF_H5 = first%LCONF_H5
        Else
           Inquire(file=File1,exist=source%LCONF)
           Inquire(file=File1_h5,exist=source%LCONF_H5)
        Endif
        fault = ''
        IF (source%LCONF .and. source%LCONF_H5) fault = 'Both plain text configuration file confin_0 and HDF5 file ' &
             & //'confin_0.h5 exists in '//trim(Folder_name(igroup))//'. Delete one of them to remove ambiguity.'
        ! Rank 0 sends the seeds of the ranks that start fresh (below): all ranks must agree on whether the run starts
        ! fresh, else the receivers wait for ever (ticket #176: parameter set added to a restarted run).
        if (.not. skip_agreement) then
           my_have = 0
           if (source%LCONF .or. source%LCONF_H5) my_have = 1
           CALL comm_allreduce_sum_i4(my_have, n_have, comm_world())
           if (n_have /= 0 .and. n_have /= ISIZE) then
              if (IRANK == 0) then
                 write(error_unit,*) "ERROR: the configuration file confin_0 exists in some parameter-set folders but not in others."
                 write(error_unit,*) "   Either every folder has confin_0 (restart) or none has (fresh start), program aborted!"
              endif
              if (irank_g == 0) then
                 if (source%LCONF .or. source%LCONF_H5) then
                    write(error_unit,*) "   folder '"//Tempering_folder(igroup)//"' has confin_0"
                 else
                    write(error_unit,*) "   folder '"//Tempering_folder(igroup)//"' has NO confin_0"
                 endif
              endif
              ! Every world rank observed the same mixed count. Let all folder
              ! diagnostics reach their streams before any rank calls MPI_Abort.
              flush(error_unit)
              Call comm_barrier(comm_world())
              If (fault=='') fault = 'the configuration file confin_0 exists in some parameter-set folders but not in others'
           endif
           If (hdf5_enabled .and. comm_size(Group_Comm)>1) then
              Call comm_allreduce_sum_i4(merge(1,0,source%LCONF_H5), n_have, Group_Comm)
              If (n_have/=0 .and. n_have/=comm_size(Group_Comm)) then
                 If (fault=='') fault = 'inconsistent restart formats within a parameter group, folder ' &
                      & //trim(Folder_name(igroup))
              Endif
           Endif
        endif
        If (fault=='' .and. .not. hdf5_enabled .and. source%LCONF_H5) then
           fault = 'HDF5 configuration file confin_0.h5 exists, even though program is compiled without HDF5. ' &
                & //'You cannot mix up HDF5 runs with non-HDF5 runs.'
        Endif
        Inquire(file=source%FILE_TG, exist=plain)
        Inquire(file=source%FILE_TG_H5, exist=binary)
        If (fault=='' .and. ((plain .neqv. source%LCONF) .or. (binary .neqv. source%LCONF_H5))) then
           fault = 'incomplete restart inventory or inconsistent formats at '//trim(source%FILE_TG)
        Endif
        If (present(problem)) then
           problem = fault
        Elseif (fault/='') then
           Call Stop_field_input(fault)
        Endif
      end Subroutine Validate_field_input

      !> @brief Read one legacy input before any owner draws, retaining exactly the data checked.
      !> @details Storage is transferred to the walker after model initialisation. A fresh run allocates nothing here.
      !> With problem a damaged record is reported there instead of stopping the run. No communication.
      Subroutine Stage_field_input(source, N_op, N_tau, problem)
        Type(field_input_t), intent(inout) :: source
        Integer, intent(in) :: N_op, N_tau
        Character(*), intent(out), optional :: problem
        Character(256) :: fault
        If (present(problem)) problem = ''
        If (.not.(source%LCONF .or. source%LCONF_H5)) return
        Call source%saved%make(N_op,N_tau,shared=.true.)
        Call Read_checkpoint(source%saved,source%FILE_TG,source%FILE_TG_H5,source%LCONF_H5,source%words,fault)
        If (fault=='') Call Fields_test(source%saved,fault)
        If (present(problem)) then
           problem = fault
        Elseif (fault/='') then
           Call Stop_field_input(fault)
        Endif
      End Subroutine Stage_field_input

      !> @brief Stage the field of one record for a configuration-only import (#373).
      !> @details Legacy and v2, text and HDF5. Walker, extents and values must match; random number
      !> state, restart cache and counters are not taken. No communication.
      Subroutine Stage_field_import(source, N_op, N_tau, parameter_group, logical_id, problem)
        Type(field_input_t), intent(inout) :: source
        Integer, intent(in) :: N_op, N_tau, parameter_group, logical_id
        Character(*), intent(out) :: problem
        Type(restart_target_t) :: target
        Type(restart_record_t), allocatable :: record
        Character(64) :: file
        Integer :: i
        Logical :: ok

        problem = ''
        Call source%saved%make(N_op,N_tau,shared=.true.)
        target%parameter_group = parameter_group
        target%walker_id = logical_id
        target%ntime = N_tau
        target%cache_length = 0
        Allocate(target%vertex_type(N_op))
        Do i = 1, N_op
           target%vertex_type(i) = source%saved%t(i)
        Enddo
        If (source%LCONF_H5) then
           file = source%FILE_TG_H5
           Call io_hdf5_open()
           Call Restart_import_hdf5(trim(file),target,record,ok)
        Else
           file = source%FILE_TG
           Call Restart_import_text(trim(file),target,record,ok)
        Endif
        If (.not.ok) then
           problem = 'cannot import '//trim(file)//': damaged, of another walker or size, or of an unknown version'
           return
        Endif
        source%saved%f = record%field
        source%FILE_info = Tempering_folder(parameter_group)//'info'
        source%imported = .true.
        source%format_version = record%format_version
        source%algorithm = record%rng%algorithm
        If (allocated(record%model_id)) source%model_id = record%model_id
        If (allocated(record%rng%philox)) source%philox_key = record%rng%philox%key
      End Subroutine Stage_field_import

      !> @brief Whether a fresh Philox stream of this seed is the one the imported record was drawn from.
      !> @details The owner of the record is the walker it is imported into, so the key decides.
      Logical Function Field_input_same_stream(source, seed)
        Type(field_input_t), intent(in) :: source
        Integer, intent(in) :: seed
        Field_input_same_stream = source%philox_key(1)==modulo(int(seed,int64),4294967296_int64) &
             & .and. source%philox_key(2)==0
      End Function Field_input_same_stream

      !> @brief Read this file instead of confin_<id>: the one a restart set names.
      Subroutine Field_input_use_file(source, file, binary)
        Type(field_input_t), intent(inout) :: source
        Character(*), intent(in) :: file
        Logical, intent(in) :: binary
        source%LCONF = .not.binary
        source%LCONF_H5 = binary
        If (binary) then
           source%FILE_TG_H5 = file
        Else
           source%FILE_TG = file
        Endif
      End Subroutine Field_input_use_file

      !> @brief Stage a record that was already decoded and checked, as Stage_field_input stages a file.
      Subroutine Field_input_stage_record(source, field, cache, words)
        Type(field_input_t), intent(inout) :: source
        Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
        Real(Kind=Kind(0.d0)), intent(in) :: cache(:)
        Integer, intent(in) :: words(:)
        Call source%saved%make(size(field,1),size(field,2),shared=.true.)
        source%saved%f = field
        If (size(cache)>0) Allocate(source%saved%restart_cache, source=cache)
        source%words = words
      End Subroutine Field_input_stage_record

      !> @brief True if a confin_ file is there to read.
      Logical Function Field_input_present(source)
        Type(field_input_t), intent(in) :: source
        Field_input_present = source%LCONF .or. source%LCONF_H5
      End Function Field_input_present

      Logical Function Field_input_imported(source)
        Type(field_input_t), intent(in) :: source
        Field_input_imported = source%imported
      End Function Field_input_imported

      !> @brief What a staged import record is: format (1 legacy, 2 v2), generator, encoding, model identity.
      Subroutine Field_input_source(source, format_version, algorithm, binary, model_id)
        Type(field_input_t), intent(in) :: source
        Integer, intent(out) :: format_version, algorithm
        Logical, intent(out) :: binary
        Character(:), allocatable, intent(out), optional :: model_id
        format_version = source%format_version
        algorithm = source%algorithm
        binary = source%LCONF_H5
        If (present(model_id) .and. allocated(source%model_id)) model_id = source%model_id
      End Subroutine Field_input_source

      !> @brief Hand the imported field over as the initial field of a fresh start.
      Subroutine Field_input_take_import(source, field)
        Type(field_input_t), intent(inout) :: source
        Complex(Kind=Kind(0.d0)), allocatable, intent(inout) :: field(:,:)
        If (allocated(field)) Deallocate(field)
        Allocate(field, source=source%saved%f)
        source%LCONF = .false.
        source%LCONF_H5 = .false.
      End Subroutine Field_input_take_import

      !> @brief True if this input holds a staged record, false for a fresh start.
      Logical Function Field_input_staged(source)
        Type(field_input_t), intent(in) :: source
        Field_input_staged = allocated(source%words)
      End Function Field_input_staged

      Function Folder_name(igroup) result(name)
        Integer, intent(in) :: igroup
        Character(:), allocatable :: name
        name = Tempering_folder(igroup)
        If (name=='') name = './'
      End Function Folder_name

      Subroutine Stop_field_input(fault)
        Character(*), intent(in) :: fault
        Write(error_unit,'(2a)') 'ERROR: ', trim(fault)
        Flush(error_unit)
        Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
      End Subroutine Stop_field_input

      !> @brief Summarise the validated inventory without transferring ownership.
      !> @details All expected records must be staged, or none for a fresh start.
      Subroutine Field_input_origin(sources, continuation, binary)
        Type(field_input_t), intent(in) :: sources(:)
        Logical, intent(out) :: continuation,binary
        Integer :: iw
        If (size(sources)==0) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        binary = sources(1)%LCONF_H5
        continuation = sources(1)%LCONF .or. binary
        Do iw=1,size(sources)
           If ((allocated(sources(iw)%words) .neqv. continuation) .or. &
                & (allocated(sources(iw)%saved%f) .neqv. continuation) .or. &
                & (sources(iw)%LCONF_H5 .neqv. binary)) then
              Write(error_unit,*) 'ERROR: incomplete restart inventory'
              Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
           Endif
        Enddo
      End Subroutine Field_input_origin

      Subroutine Read_checkpoint(sigma, text_file, h5_file, binary, words, problem)
        Type(Fields), intent(inout) :: sigma
        Character(64), intent(in) :: text_file, h5_file
        Logical, intent(in) :: binary
        Integer, allocatable, intent(out) :: words(:)
        Character(*), intent(out) :: problem
        problem = ''
        If (hdf5_enabled) Call io_hdf5_open()
        If (binary) then
           ! Without HDF5 an .h5 record was refused by Validate_field_input.
           Call Fields_read_conf_h5(sigma,h5_file,words,problem)
        Else
           If (hdf5_enabled) then
              Write(error_unit,*) "WARNING: READING plain text configuration file confin_0 even though HDF5 support is compiled in."
              Write(error_unit,*) "   This feature is only for switching from plain text to HDF5, please do not mix up both formats!"
           Endif
           Call Fields_read_conf(sigma,text_file,words,problem)
        Endif
      End Subroutine Read_checkpoint





!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Reads in field configuration
!>
!> @details
!> Reads in the field configuration and seeds if present so as to
!> pursue a run. If  the configuration is not present  the
!> routine will generate one randomly. Note that the random number generator is
!> initialized from the  seeds file in the routine Set_Random_number_Generator  of the
!> module random_wrap_mod.F90
!>
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> On input  test%t(:) is set. The operator types are time independent.
!> On output test%f(:,:) is initialized \endverbatim
!>
!> @param [IN] Group_Comm
!> \verbatim
!> Type Integer
!> Communicator for MPI \endverbatim
!>
!> @param [Optional]  Initial_field
!> \verbatim
!> Type Complex
!> Initial field \endverbatim
!--------------------------------------------------------------------
      Subroutine Fields_in(this,Group_Comm,rng,Initial_field,chain,n_chains,input,algorithm,logical_id)

        Implicit none
        Type(field_input_t), Intent(inout), optional :: input
        Type(field_input_t) :: source

        Class (Fields)        , INTENT(INOUT) :: this
        Type(legacy_rng_t), intent(inout) :: rng
        Integer               , INTENT(IN   ) :: Group_Comm
        Complex (Kind=Kind(0.d0)), Dimension(:,:), Optional   :: Initial_field
        ! Several walkers per process: the seed line (Chain_seed), counted over all parameter sets, and the number of the
        ! walker in its set (file confin_<logical_id>)
        Integer               , INTENT(IN   ), Optional :: chain, n_chains, logical_id
        Integer               , INTENT(IN   ), Optional :: algorithm   ! generator of a fresh stream

        ! LOCAL
        Integer                 :: IERR, SEED_IN, I, ISIZE, IRANK, irank_g
        Integer, DIMENSION(:), ALLOCATABLE :: SEED_VEC
        Logical ::   LNEW
        Character (LEN=64) :: FILE_seeds
        Integer :: ich, igroup
        Character(256) :: fault

        ISIZE = comm_world_size()
        IRANK = comm_world_rank()
        irank_g = comm_rank(Group_Comm)
        igroup = IRANK/comm_size(Group_Comm)
        ich = irank_g
        If (present(logical_id)) ich = logical_id
        FILE_seeds = "seeds"
        If (present(input)) then
           If (allocated(input%words)) then
              Call move_alloc(input%saved%f,this%f)
              Call move_alloc(input%saved%restart_cache,this%restart_cache)
              ! A Philox record has no words: its cursor is installed by the caller.
              If (size(input%words)>0) Call rng%restore(input%words,igroup,ich)
              Deallocate(input%words)
              this%from_checkpoint = .true.
              return
           Endif
           source = input
        else
           Call Validate_field_input(source, Group_Comm, igroup, ich, present(chain))
        endif
            LNEW = .not.(source%LCONF .or. source%LCONF_H5)
            If (.not.LNEW) then
               Call Read_checkpoint(this,source%FILE_TG,source%FILE_TG_H5,source%LCONF_H5,SEED_VEC,fault)
               If (fault/='') Call Stop_field_input(fault)
            Else
               If (hdf5_enabled) Call io_hdf5_open()
               if (present(chain)) then
                  SEED_IN = Chain_seed(FILE_seeds, chain, n_chains)
               else
               ! Rank 0 reads one seed per rank and sends it (without MPI: one rank, no sends)
               IF (IRANK == 0) THEN
                  If (source%imported) then
                     WRITE(6,*) 'Importing a stored configuration'
                  Else
                     WRITE(6,*) 'No initial configuration'
                  Endif
                  OPEN(UNIT=5,FILE=FILE_seeds,STATUS='OLD',ACTION='READ',IOSTAT=IERR)
                  IF (IERR /= 0) THEN
                     WRITE(error_unit,*) 'Fields_in: unable to open <seeds>',IERR
                     CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
                  END IF
                  DO I = ISIZE-1,1,-1
                     READ (5,*) SEED_IN
                     CALL comm_send(SEED_IN, I, I+1024)
                  ENDDO
                  READ(5,*) SEED_IN
                  CLOSE(5)
               ELSE
                  CALL comm_recv(SEED_IN, 0, IRANK + 1024)
               ENDIF
               endif
               ! Historically a fresh run restarts this seed line after model initialisation.
               Call rng%fresh(SEED_IN, igroup, ich, algorithm)
               If (Present(Initial_field)) then
                  this%f = Initial_field
               else
                  Call this%set(rng)
               endif
               if (irank_g == 0) then
                  Open (Unit = 50,file=source%FILE_info,status="unknown",position="append")
                  If (source%imported) then
                     WRITE(50,*) 'Imported configuration, Seed_in', SEED_IN
                  Else
                     WRITE(50,*) 'No initial configuration, Seed_in', SEED_IN
                  Endif
                  Close(50)
               endif
            ENDIF
            call Fields_test(this,fault)
            If (fault/='') Call Stop_field_input(fault)
            ! The readers stage all words. Commit only after the field and cache checks.
            If (.not. LNEW) Call rng%restore(SEED_VEC, igroup, ich)
            this%from_checkpoint = .not. LNEW

       end Subroutine Fields_in
!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Writes out the field configuration
!>
!> @details
!
!> @param [IN] this
!> \verbatim
!> Type Fields
!>
!> @param [IN] Group_Comm
!> \verbatim
!> Type Integer
!> Communicator for MPI \endverbatim
!>
!--------------------------------------------------------------------

       SUBROUTINE Fields_out(this,Group_Comm,rng,chain,parameter_group)

         IMPLICIT NONE

         Class (Fields), INTENT(INOUT) :: this
         Integer,        INTENT(IN   ) :: Group_Comm
         Integer,        INTENT(IN   ), Optional :: chain   ! several walkers per process: confout_<chain>

         ! LOCAL
         CHARACTER (LEN=64) :: FILE_TG
         Type(legacy_rng_t), intent(in) :: rng
         Integer, intent(in), optional :: parameter_group
         Integer :: ich, irank_g, igroup

         irank_g = comm_rank(Group_Comm)
         igroup  = comm_world_rank()/comm_size(Group_Comm)
         if (present(parameter_group)) igroup = parameter_group
         ich = irank_g
         if (present(chain)) ich = chain
         write(FILE_TG,'(A,I0)') Tempering_folder(igroup)//"confout_",ich

         if (hdf5_enabled) write(FILE_TG,'(A,A)') trim(FILE_TG), ".h5"
         If (.not.rng%owns(igroup,ich)) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
         call Fields_write_conf(this, FILE_TG, rng)

       END SUBROUTINE Fields_out


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Test if the field values are consistent with the field types.
!>
!> @details
!>
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> \endverbatim
!--------------------------------------------------------------------
       Subroutine  Fields_test(this, problem)

         Implicit none

         Class (Fields), INTENT(INOUT) :: this

         Character(*), intent(out) :: problem   ! empty if every value fits its type
         Integer :: nt, I

         problem = ''

         !Write(6,*) "Fields_set", size(this%f,1), size(this%f,2)
         Do nt = 1,size(this%f,2)
            Do I = 1,size(this%f,1)
               ! NaN passes the comparisons below (e.g. from confin_0.h5) and crashes the run later
               if (.not. (Is_finite(real(this%f(I,nt))) .and. Is_finite(aimag(this%f(I,nt))))) then
                  write(problem, '(A,I0,A,I0,A)') "Field I=", I, " nt=", nt, " is NaN or Inf"
                  return
               endif
               Select Case(this%t(i))
               Case(1)
                  ! Field should be 1 or -1
                  if (abs(abs(this%f(I,nt))-1.d0) > 1e-8 .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(problem, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     return
                  endif
               Case(2)
                  ! Field should be 1, -1, 2, or -2
                  if ((abs(abs(this%f(I,nt))-1.d0) > 1e-8 .and. abs(abs(this%f(I,nt))-2.d0) > 1e-8) .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(problem, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     return
                  endif
               Case(3)
                  ! Field should be real
                  if (abs(aimag(this%f(I,nt))) > 0) then
                     write(problem, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     return
                  endif
               Case(4)
                  ! Real part of Field should be 1, -1, 2, or -2
                  if (abs(abs(real(this%f(I,nt)))-1.d0) > 1e-8 .and. abs(abs(real(this%f(I,nt)))-2.d0) > 1e-8) then
                     write(problem, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Real part of field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     return
                  endif
               Case default
                  write(problem, '(A,I0,A,I0)') "Field ", I, " has unrecongnized type ", this%t(i)
                  return
               end Select
            enddo
         enddo

       end Subroutine Fields_test


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Reads in field configuration for single process, private Subroutine.
!>
!
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> On input  test%t(:) is set. The operator types are time independent.
!> On output test%f(:,:) is initialized \endverbatim
!>
!> @param [IN] filename
!> \verbatim
!> Type CHARACTER (LEN=64)
!> Name of file from which to read configuration and random seed \endverbatim
!--------------------------------------------------------------------
        SUBROUTINE Fields_read_conf(this, filename, SEED_VEC, refusal)
            Class(Fields), intent(inout) :: this
            Character(64), intent(in) :: filename
            Integer, allocatable, intent(out) :: SEED_VEC(:)
            Integer, allocatable :: types(:)
            Character(*), intent(out) :: refusal
            Character(16) :: problem

            refusal = ''
            Call Text_field_types(this,types)
            Call Legacy_read_text(filename,types,this%f,SEED_VEC,this%restart_cache,problem)
            Select case(problem)
            Case('')
               return
            Case('cache')
               refusal = 'Fields_read_conf: '//trim(filename)//' has a damaged #restart_cache block'
            Case('extra')
               Write(refusal,'(a,a,a,i0,a,i0,a)') "Fields_read_conf: ", trim(filename), &
                    & " has more values than the ", size(this%f,1), " x ", size(this%f,2), &
                    & " fields of this run (another lattice size or Beta?)"
            Case default
               refusal = 'Fields_read_conf: invalid legacy '//trim(problem)//' in '//trim(filename)
            End select
        END SUBROUTINE Fields_read_conf
!--------------------------------------------------------------------
        Subroutine Text_field_types(this,types)
            Class(Fields), intent(in) :: this
            Integer, allocatable, intent(out) :: types(:)
            Integer :: i,ios
            Character(256) :: detail

            Allocate(types(size(this%f,1)),stat=ios,errmsg=detail)
            If (ios/=0) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
            Do i=1,size(types)
               types(i)=this%t(i)
            Enddo
        End Subroutine Text_field_types

        !> Reads seed and configuration from an HDF5 file (the file access is in io_adapter_mod).
        SUBROUTINE Fields_read_conf_h5(this, filename, SEED_VEC, refusal)
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER             :: K
            Integer, allocatable, intent(out) :: SEED_VEC(:)
            Character(*), intent(out) :: refusal

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))
            refusal = ''
            CALL io_conf_read_h5(filename, SEED_VEC, this%f, this%restart_cache, refusal)
        END SUBROUTINE Fields_read_conf_h5


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Writes out field configuration for single process, private Subroutine.
!>
!
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!>
!> @param [IN] filename
!> \verbatim
!> Type CHARACTER (LEN=64)
!> Name of file in which to write configuration and random seed \endverbatim
!--------------------------------------------------------------------
        SUBROUTINE Fields_write_conf(this, filename, rng)
            Use, intrinsic :: iso_fortran_env, only: int64
            Class(Fields), intent(inout) :: this
            Character(64), intent(in) :: filename
            Type(legacy_rng_t), intent(in) :: rng
            Integer :: k,ios
            Integer(int64) :: stamp
            Integer, allocatable :: seed_vec(:),types(:)
            Character(72) :: tmpname
            Character(96) :: stage
            Character(256) :: detail
            Logical :: ok

            Call Get_seed_len(k)
            Allocate(seed_vec(k),stat=ios,errmsg=detail)
            If (ios/=0) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
            Call rng%export(seed_vec)
            If (hdf5_enabled) then
               Call io_conf_write_h5(filename,seed_vec,this%f,this%restart_cache)
               return
            Endif

            Call Text_field_types(this,types)
            ! Never truncate an existing temporary path. A stale .tmp may
            ! alias an older checkpoint. Replace its name only after the new
            ! file has passed close and readback, then publish as in #179.
            tmpname=trim(filename)//'.tmp'
            Call system_clock(stamp)
            Write(stage,'(ss,a,".",i0)',iostat=ios,iomsg=detail) trim(tmpname),stamp
            If (ios/=0) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
            Call Legacy_write_text(stage,types,this%f,seed_vec,this%restart_cache,ok)
            If (.not.ok) then
               Write(error_unit,'(a)') 'Fields_write_conf: failed to stage or verify '//trim(stage)
               Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            Endif
            If (c_rename(trim(stage)//c_null_char, trim(tmpname)//c_null_char)/=0) then
               Write(error_unit,'(a)') 'Fields_write_conf: cannot rename '//trim(stage)//' to '//trim(tmpname)
               Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            Endif
            If (c_rename(trim(tmpname)//c_null_char, trim(filename)//c_null_char)/=0) then
               Write(error_unit,'(a)') 'Fields_write_conf: cannot rename '//trim(tmpname)//' to '//trim(filename)
               Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            Endif
        END SUBROUTINE Fields_write_conf
     end Module Fields_Mod
