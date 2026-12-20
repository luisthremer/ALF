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
       
       Use field_state_mod, only: Fields, Fields_init, Field_Phi, Field_Gama
       Use program_variant_mod, only: Tempering_folder
       
       Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_rank, comm_size, comm_send, comm_recv, &
            &                  comm_allreduce_sum_i4, comm_barrier
       Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, io_conf_read_h5, io_conf_write_h5
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FIELDS, ERROR_FILE_NOT_FOUND, Is_finite
       Use Random_Wrap, only: legacy_rng_t, GET_SEED_LEN
       use iso_fortran_env, only: output_unit, error_unit
       use iso_c_binding, only: c_char, c_int, c_null_char
       Implicit none

       Public Fields, Fields_in, Fields_out
       Public Fields_init
       Public Field_Phi, Field_Gama
       Public Chain_seed, Validate_field_input, Stage_field_input, Field_input_origin, field_input_t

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
      Subroutine Validate_field_input(source, Group_Comm, parameter_group, logical_id, skip_agreement, first)
        Type(field_input_t), intent(out) :: source
        Integer, intent(in) :: Group_Comm, parameter_group, logical_id
        Logical, intent(in) :: skip_agreement
        Type(field_input_t), intent(in), optional :: first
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
        IF (source%LCONF .and. source%LCONF_H5) THEN
           write(error_unit,*) "ERROR: Both plain text configuration file confin_0 and HDF5 file confin_0.h5 exists."
           write(error_unit,*) "   Delete one of them to remove ambiguity, program aborted!"
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        ENDIF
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
              CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           endif
           If (hdf5_enabled .and. comm_size(Group_Comm)>1) then
              Call comm_allreduce_sum_i4(merge(1,0,source%LCONF_H5), n_have, Group_Comm)
              If (n_have/=0 .and. n_have/=comm_size(Group_Comm)) then
                 Write(error_unit,*) 'ERROR: inconsistent restart formats within a parameter group'
                 Flush(error_unit)
                 Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
              Endif
           Endif
        endif
        If (.not. hdf5_enabled .and. source%LCONF_H5) then
           write(error_unit,*) "ERROR: HDF5 configuration file confin_0.h5 exists, even though program is compiled"
           write(error_unit,*) "   without HDF5! You cannot mix up HDF5 runs with non-HDF5 runs, program aborted!"
           Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Endif
        Inquire(file=source%FILE_TG, exist=plain)
        Inquire(file=source%FILE_TG_H5, exist=binary)
        If ((plain .neqv. source%LCONF) .or. (binary .neqv. source%LCONF_H5)) then
           Write(error_unit,'(a)') 'ERROR: incomplete restart inventory or inconsistent formats at '//trim(source%FILE_TG)
           Flush(error_unit)
           Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        Endif
      end Subroutine Validate_field_input

      !> @brief Read one legacy input before any owner draws, retaining exactly the data checked.
      !> @details Storage is transferred to the walker after model initialisation. A fresh run allocates nothing here.
      Subroutine Stage_field_input(source, N_op, N_tau)
        Type(field_input_t), intent(inout) :: source
        Integer, intent(in) :: N_op, N_tau
        If (.not.(source%LCONF .or. source%LCONF_H5)) return
        Call source%saved%make(N_op,N_tau,shared=.true.)
        Call Read_checkpoint(source%saved,source%FILE_TG,source%FILE_TG_H5,source%LCONF_H5,source%words)
        Call Fields_test(source%saved)
      End Subroutine Stage_field_input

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

      Subroutine Read_checkpoint(sigma, text_file, h5_file, binary, words)
        Type(Fields), intent(inout) :: sigma
        Character(64), intent(in) :: text_file, h5_file
        Logical, intent(in) :: binary
        Integer, allocatable, intent(out) :: words(:)
        If (hdf5_enabled) Call io_hdf5_open()
        If (binary) then
           Call Fields_read_conf_h5(sigma,h5_file,words)
        Else
           If (hdf5_enabled) then
              Write(error_unit,*) "WARNING: READING plain text configuration file confin_0 even though HDF5 support is compiled in."
              Write(error_unit,*) "   This feature is only for switching from plain text to HDF5, please do not mix up both formats!"
           Endif
           Call Fields_read_conf(sigma,text_file,words)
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
      Subroutine Fields_in(this,Group_Comm,rng,Initial_field,chain,n_chains,input)

        Implicit none
        Type(field_input_t), Intent(inout), optional :: input
        Type(field_input_t) :: source

        Class (Fields)        , INTENT(INOUT) :: this
        Type(legacy_rng_t), intent(inout) :: rng
        Integer               , INTENT(IN   ) :: Group_Comm
        Complex (Kind=Kind(0.d0)), Dimension(:,:), Optional   :: Initial_field
        ! Several walkers per process: chain index (file number confin_<chain>) and number of chains (Chain_seed)
        Integer               , INTENT(IN   ), Optional :: chain, n_chains

        ! LOCAL
        Integer                 :: IERR, SEED_IN, I, ISIZE, IRANK, irank_g
        Integer, DIMENSION(:), ALLOCATABLE :: SEED_VEC
        Logical ::   LNEW
        Character (LEN=64) :: FILE_seeds
        Integer :: ich, igroup

        ISIZE = comm_world_size()
        IRANK = comm_world_rank()
        irank_g = comm_rank(Group_Comm)
        igroup = IRANK/comm_size(Group_Comm)
        ich = irank_g
        If (present(chain)) ich = chain
        FILE_seeds = "seeds"
        If (present(input)) then
           If (allocated(input%words)) then
              Call move_alloc(input%saved%f,this%f)
              Call move_alloc(input%saved%restart_cache,this%restart_cache)
              Call rng%restore(input%words,igroup,ich)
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
               Call Read_checkpoint(this,source%FILE_TG,source%FILE_TG_H5,source%LCONF_H5,SEED_VEC)
            Else
               If (hdf5_enabled) Call io_hdf5_open()
               if (present(chain)) then
                  SEED_IN = Chain_seed(FILE_seeds, chain, n_chains)
               else
               ! Rank 0 reads one seed per rank and sends it (without MPI: one rank, no sends)
               IF (IRANK == 0) THEN
                  WRITE(6,*) 'No initial configuration'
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
               Call rng%fresh(SEED_IN, igroup, ich)
               If (Present(Initial_field)) then
                  this%f = Initial_field
               else
                  Call this%set(rng)
               endif
               if (irank_g == 0) then
                  Open (Unit = 50,file=source%FILE_info,status="unknown",position="append")
                  WRITE(50,*) 'No initial configuration, Seed_in', SEED_IN
                  Close(50)
               endif
            ENDIF
            call Fields_test(this)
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
       Subroutine  Fields_test(this)

         Implicit none

         Class (Fields), INTENT(INOUT) :: this

         Integer :: nt, I

         !Write(6,*) "Fields_set", size(this%f,1), size(this%f,2)
         Do nt = 1,size(this%f,2)
            Do I = 1,size(this%f,1)
               ! NaN passes the comparisons below (e.g. from confin_0.h5) and crashes the run later
               if (.not. (Is_finite(real(this%f(I,nt))) .and. Is_finite(aimag(this%f(I,nt))))) then
                  write(error_unit, '(A,I0,A,I0,A)') "Field I=", I, " nt=", nt, " is NaN or Inf"
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
               endif
               Select Case(this%t(i))
               Case(1)
                  ! Field should be 1 or -1
                  if (abs(abs(this%f(I,nt))-1.d0) > 1e-8 .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(2)
                  ! Field should be 1, -1, 2, or -2
                  if ((abs(abs(this%f(I,nt))-1.d0) > 1e-8 .and. abs(abs(this%f(I,nt))-2.d0) > 1e-8) .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(3)
                  ! Field should be real
                  if (abs(aimag(this%f(I,nt))) > 0) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(4)
                  ! Real part of Field should be 1, -1, 2, or -2
                  if (abs(abs(real(this%f(I,nt)))-1.d0) > 1e-8 .and. abs(abs(real(this%f(I,nt)))-2.d0) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Real part of field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case default
                  write(error_unit, '(A,I0,A,I0)') "Field ", I, " has unrecongnized type ", this%t(i)
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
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
        SUBROUTINE Fields_read_conf(this, filename, SEED_VEC)
            Use, intrinsic :: iso_fortran_env, only: int64
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER                :: K, I, NT, I1, ios, n, comma
            Integer, allocatable, intent(out) :: SEED_VEC(:)
            Integer(int64) :: file_size
            Logical :: finished, have_cache
            Real (Kind=Kind(0.d0)) :: X
            Character (len=256)    :: line, detail

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))

            Open(unit=10,file=filename,status='old',action='read',iostat=ios,iomsg=detail)
            If (ios/=0) Call unreadable('input')
            Call Read_words(SEED_VEC)
            DO NT = 1,SIZE(this%f,2)
               DO I = 1,SIZE(this%f,1)
                  IF (this%t(I) == 1 .or.  this%t(I) == 2) then
                     Call Next_record('field',line)
                     I1 = Native_integer(trim(line),'field')
                     this%f(I,NT) = cmplx(real(I1,kind(0.d0)), 0.d0,kind(0.d0))
                  elseif (this%t(I) == 3)   then
                     Call Next_record('field',line)
                     If (.not.Complete_real(line)) Call unreadable('field')
                     Read(line,*,iostat=ios,iomsg=detail) X
                     If (ios/=0) Call unreadable('field')
                     this%f(I,NT) = cmplx(X,0.d0,kind(0.d0))
                  elseif (this%t(I) == 4)   then
                     Call Next_record('field',line)
                     n = len_trim(line)
                     comma = index(line,',')
                     If (line(1:1)/='(' .or. line(n:n)/=')' .or. comma<=2 .or. comma>=n-1) Call unreadable('field')
                     If (.not.Complete_real(line(2:comma-1)) .or. .not.Complete_real(line(comma+1:n-1))) &
                          & Call unreadable('field')
                     Read(line,*,iostat=ios,iomsg=detail) this%f(I,NT)
                     If (ios/=0) Call unreadable('field')
                  Endif
               ENDDO
            ENDDO
            ! More values than fields: a confin of a larger lattice or of more time slices would be used in part
            ! An optional block "#restart_cache", n, n values follows the configuration (written for Langevin/HMC runs).
            have_cache=.false.
            Do
               Call Next_record('trailer',line,finished)
               If (finished) exit
               If (line=="#restart_cache") then
                  If (have_cache) Call unreadable('cache')
                  have_cache=.true.
                  Call Next_record('cache',line)
                  K=Native_integer(trim(line),'cache')
                  ! Each item needs at least one character in the input.
                  Inquire(unit=10,size=file_size,iostat=ios,iomsg=detail)
                  If (ios/=0) Call unreadable('cache')
                  If (K<0 .or. K==huge(K) .or. (file_size>=0 .and. K>file_size)) Call unreadable('cache')
                  If (allocated(this%restart_cache)) deallocate(this%restart_cache)
                  Allocate(this%restart_cache(K),stat=ios,errmsg=detail)
                  If (ios/=0) Call unreadable('cache')
                  Do I=1,K
                     Call Next_record('cache',line)
                     If (.not.Cache_value(line)) Call unreadable('cache')
                     Read(line,*,iostat=ios,iomsg=detail) this%restart_cache(I)
                     If (ios/=0) Call unreadable('cache')
                  Enddo
               Else
                  write(error_unit,'(A,A,A,I0,A,I0,A)') "Fields_read_conf: ", trim(filename), &
                       & " has more values than the ", SIZE(this%f,1), " x ", SIZE(this%f,2), &
                       & " fields of this run (another lattice size or Beta?)"
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
               ENDIF
            ENDDO
            CLOSE(10)
          Contains
            ! List-directed input alone accepts nulls and slash without assigning
            ! a value, and discards anything after the last requested item.
            Subroutine Next_record(item,row,at_end)
              Character(*), intent(in) :: item
              Character(*), intent(out) :: row
              Logical, intent(out), optional :: at_end
              Integer :: j, used
              If (present(at_end)) at_end=.false.
              Do
                 Read(10,'(A)',advance='no',size=used,iostat=ios,iomsg=detail) row
                 If (present(at_end) .and. is_iostat_end(ios) .and. used==0) then
                    at_end=.true.
                    return
                 Endif
                 If (ios==0) detail='record too long'
                 If (.not.is_iostat_eor(ios)) Call unreadable(item)
                 ! A zero-length record can leave the preceding buffer intact.
                 ! Never count its contents as a word, field or cache value.
                 If (used==0) cycle
                 Do j=1,used
                    If (row(j:j)==achar(9)) row(j:j)=' '
                 Enddo
                 If (len_trim(row)>0) exit
              Enddo
              row=adjustl(row)
              detail='malformed record'
            End Subroutine Next_record

            ! Some list readers accept a null real, a prefix or an extra component.
            ! Check a complete decimal before conversion. A three-digit exponent
            ! can have a sign without an E in legacy output.
            Pure Logical Function Complete_real(token)
              Character(*), intent(in) :: token
              Character(*), parameter :: digits='0123456789'
              Integer :: j, last
              Logical :: point, have_digit
              Complete_real=.false.
              j=verify(token,' ')
              If (j==0) return
              last=len_trim(token)
              If (scan(token(j:j),'+-')/=0) j=j+1
              point=.false.
              have_digit=.false.
              Do while (j<=last)
                 If (scan(token(j:j),digits)/=0) then
                    have_digit=.true.
                 Elseif (token(j:j)=='.' .and. .not.point) then
                    point=.true.
                 Else
                    exit
                 Endif
                 j=j+1
              Enddo
              If (.not.have_digit) return
              If (j<=last) then
                 If (scan(token(j:j),'EeDd')/=0) j=j+1
                 If (j>last) return
                 If (scan(token(j:j),'+-')/=0) j=j+1
                 If (j>last) return
                 If (verify(token(j:last),digits)/=0) return
              Endif
              Complete_real=.true.
            End Function Complete_real

            ! A complete nonfinite cache value still triggers the existing
            ! Langevin/HMC rebuild. A missing value or a second item is invalid.
            Pure Logical Function Cache_value(row)
              Character(*), intent(in) :: row
              Character(8) :: name
              Integer :: j, code
              Cache_value=Complete_real(row)
              If (Cache_value) return
              j=1
              If (scan(row(1:1),'+-')/=0) j=2
              If (len_trim(row)-j+1>len(name)) return
              name=row(j:)
              Do j=1,len_trim(name)
                 code=iachar(name(j:j))
                 If (code>=iachar('A') .and. code<=iachar('Z')) name(j:j)=achar(code+iachar('a')-iachar('A'))
              Enddo
              Cache_value=name=='nan' .or. name=='inf' .or. name=='infinity'
            End Function Cache_value

            ! Some runtimes silently narrow out-of-range list-directed integers.
            ! Bound the decimal input before conversion, including the native minimum.
            Integer Function Native_integer(token,item)
              Character(*), intent(in) :: token, item
              Integer(int64) :: value
              Integer :: first
              If (len(token)==0) Call unreadable(item)
              first=1
              If (scan(token(:1),'+-')/=0) first=2
              If (first>len(token) .or. verify(token(first:),'0123456789')/=0) Call unreadable(item)
              Do while (first<len(token))
                 If (token(first:first)/='0') exit
                 first=first+1
              Enddo
              If (len(token(first:))>range(0)+1) Call unreadable(item)
              Read(token,*,iostat=ios,iomsg=detail) value
              If (ios/=0) Call unreadable(item)
              If (value>huge(0) .or. value < -int(huge(0),int64)-1) Call unreadable(item)
              Native_integer=int(value)
            End Function Native_integer

            ! The writer may wrap the vector across several records. Finish
            ! checking the last record even when all native words are present.
            Subroutine Read_words(words)
              Integer, intent(out) :: words(:)
              Character(max(256,32*size(words))) :: row
              Integer :: filled, first, j, copies, star
              Logical :: need_word
              filled=0
              need_word=.true.
              Do while (filled<size(words))
                 Call Next_record('seed',row)
                 first=1
                 Do j=1,len_trim(row)+1
                    If (row(j:j)==' ' .or. row(j:j)==',') then
                       If (first<j) then
                          copies=1
                          star=index(row(first:j-1),'*')
                          If (star/=0) then
                             If (scan(row(first:first),'+-')/=0) Call unreadable('seed')
                             copies=Native_integer(row(first:first+star-2),'seed')
                             first=first+star
                          Endif
                          If (copies<1 .or. copies>size(words)-filled) Call unreadable('seed')
                          words(filled+1:filled+copies)=Native_integer(row(first:j-1),'seed')
                          filled=filled+copies
                          need_word=.false.
                       Endif
                       If (row(j:j)==',') then
                          If (need_word) Call unreadable('seed')
                          need_word=.true.
                       Endif
                       first=j+1
                    Endif
                 Enddo
              Enddo
              If (need_word) Call unreadable('seed')
            End Subroutine Read_words

            Subroutine unreadable(item)
              Character(*), intent(in) :: item
              If (item=='cache') then
                 Write(error_unit,'(a)') 'Fields_read_conf: '//trim(filename)//' has a damaged #restart_cache block'
              Else
                 Write(error_unit,'(a)') 'Fields_read_conf: invalid legacy '//item//' in '//trim(filename)//' '//trim(detail)
              Endif
              Flush(error_unit)
              Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
            End Subroutine unreadable
        END SUBROUTINE Fields_read_conf
!--------------------------------------------------------------------
        !> Reads seed and configuration from an HDF5 file (the file access is in io_adapter_mod).
        SUBROUTINE Fields_read_conf_h5(this, filename, SEED_VEC)
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER             :: K
            Integer, allocatable, intent(out) :: SEED_VEC(:)

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))
            CALL io_conf_read_h5(filename, SEED_VEC, this%f, this%restart_cache)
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
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER             :: K, I, NT
            INTEGER,ALLOCATABLE :: SEED_VEC(:)
            Type(legacy_rng_t), intent(in) :: rng
            CHARACTER (LEN=72)  :: tmpname
            Character(len=128) :: probe
            Real(Kind=Kind(0.d0)) :: decoded
            Complex(Kind=Kind(0.d0)) :: decoded_pair
            Logical :: short_output, short_complex

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))
            Call rng%export(SEED_VEC)

            if (hdf5_enabled) then
               CALL io_conf_write_h5(filename, SEED_VEC, this%f, this%restart_cache)
               DEALLOCATE(SEED_VEC)
               return
            endif

            ! Write to <filename>.tmp and rename it over <filename> after CLOSE: a kill during the write
            ! leaves the previous configuration intact (issue #179).
            tmpname = trim(filename)//".tmp"
            OPEN (UNIT = 10, FILE=trim(tmpname), STATUS='UNKNOWN', ACTION='WRITE')
            WRITE(10,*) SEED_VEC
            ! List-directed real and complex output can use different precisions.
            ! Probe each once per checkpoint to preserve records that already round-trip.
            Write(probe,*) nearest(1.d0,1.d0)
            Read(probe,*) decoded
            short_output = decoded /= nearest(1.d0,1.d0)
            Write(probe,*) cmplx(1.d0,nearest(1.d0,1.d0),Kind=Kind(0.d0))
            Read(probe,*) decoded_pair
            short_complex = aimag(decoded_pair) /= nearest(1.d0,1.d0)
            DO NT = 1,size(this%f,2)
               DO I = 1,size(this%f,1)
                  if (this%t(i) ==  3 ) then
                     If (short_output) then
                        Write(10,'(ES25.17E3)') real(this%f(I,NT))
                     else
                        WRITE(10,*) real(this%f(I,NT))
                     Endif
                  elseif ( this%t(i) ==  1  .or. this%t(i) ==  2 ) then
                     WRITE(10,*) nint(real(this%f(I,NT)))
                  elseif ( this%t(i) ==  4  ) then
                     If (short_complex) then
                        Write(10,'("(",ES25.17E3,",",ES25.17E3,")")') this%f(I,NT)
                     else
                        Write(10,*) this%f(I,NT)
                     Endif
                  endif
               ENDDO
            ENDDO
            if (allocated(this%restart_cache)) then
               ! Marker line, length, values (18 significant digits: exact on reading back with every compiler).
               WRITE(10,'(A)') "#restart_cache"
               WRITE(10,*) size(this%restart_cache)
               DO I = 1,size(this%restart_cache)
                  WRITE(10,'(ES25.17E3)') this%restart_cache(I)
               ENDDO
            endif
            CLOSE(10)
            if (c_rename(trim(tmpname)//c_null_char, trim(filename)//c_null_char) /= 0) then
               write(error_unit,*) "Fields_write_conf: cannot rename ", trim(tmpname), " to ", trim(filename)
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            DEALLOCATE(SEED_VEC)
            END SUBROUTINE Fields_write_conf
     end Module Fields_Mod
