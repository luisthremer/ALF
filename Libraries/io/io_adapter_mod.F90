!  Copyright (C) 2016 - 2026 The ALF project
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
!> HDF5 adapter of the simulation: every HDF5 call of the simulation tree is made here, so that the code in
!> Prog/ has no HDF5 preprocessor block (ticket luisthremer/ALF#10, spec #2 "Preprocessor classes").
!>
!> @details
!> Without HDF5 the routines do nothing and hdf5_enabled is .false.; the callers decide with hdf5_enabled
!> which format they write. With HDF5 the code is the one that stood in the observables, the field
!> configuration and the Hamiltonian parameter output before.
!--------------------------------------------------------------------
    Module io_adapter_mod
#if defined(HDF5)
      Use hdf5
      Use h5lt
      Use alf_hdf5, only: write_attribute, test_attribute, init_dset, append_dat, write_latt, write_comment
      Use iso_c_binding, only: C_PTR, C_LOC, c_char, c_int, c_null_char
#endif
      Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FIELDS
      Use Lattices_v3, only: Lattice, Unit_cell
      Use iso_fortran_env, only: error_unit
      Use restart_schema_mod, only: restart_record_t, restart_target_t
      Implicit none
      private
      public :: hdf5_enabled, io_hdf5_open, io_hdf5_create_data_file
      public :: io_hdf5_bin_latt, io_hdf5_bin_latt_local, io_hdf5_bin_vec
      public :: io_conf_read_h5, io_conf_write_h5
      public :: io_params_open, io_params_namelist, io_params_attr, io_params_close
      public :: Restart_read_hdf5, Restart_write_hdf5, Restart_h5_fail_at, Restart_h5_fired, Restart_h5_open_count

      ! Test only: the n-th checked HDF5 status reads as failed. 0 (the default) is off; only test drivers set it.
      Integer :: h5_fail_at = 0, h5_calls = 0, h5_open = 0
      Logical :: h5_hit = .false.

      Interface
         Module Subroutine Restart_read_hdf5(path,target,record,ok)
           Character(*), intent(in) :: path
           Type(restart_target_t), intent(in) :: target
           Type(restart_record_t), allocatable, intent(inout) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_read_hdf5
         Module Subroutine Restart_write_hdf5(path,target,record,ok)
           Character(*), intent(in) :: path
           Type(restart_target_t), intent(in) :: target
           Type(restart_record_t), intent(in) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_write_hdf5
      End Interface

#if defined(HDF5)
      Interface
         ! libc rename(2): atomically replaces the target on POSIX file systems
         Function c_rename(old, new) Bind(C, name="rename") Result(rc)
           Import :: c_char, c_int
           Character (kind=c_char), Intent(in) :: old(*), new(*)
           Integer (c_int) :: rc
         End Function c_rename
      End Interface
#endif

#if defined(HDF5)
      Logical, parameter :: hdf5_enabled = .true.
#else
      Logical, parameter :: hdf5_enabled = .false.
#endif

      !> Writes a Hamiltonian parameter as attribute of the open group; an existing attribute must have the same value.
      interface io_params_attr
         module procedure params_attr_r8, params_attr_i4, params_attr_c, params_attr_l
      end interface io_params_attr

#if defined(HDF5)
      INTEGER(HID_T) :: params_file_id, params_group_id
#endif

    contains

      Subroutine Restart_h5_fail_at(n)
        Integer, intent(in) :: n
        h5_fail_at = n
        h5_calls = 0
        h5_hit = .false.
      End Subroutine Restart_h5_fail_at

      Logical Function Restart_h5_fired()
        Restart_h5_fired = h5_hit
      End Function Restart_h5_fired

      Integer Function Restart_h5_open_count()
        Restart_h5_open_count = h5_open
      End Function Restart_h5_open_count

      Subroutine h5_status(status)
        Integer, intent(inout) :: status
        h5_calls = h5_calls + 1
        If (h5_calls == h5_fail_at) then
           status = -1
           h5_hit = .true.
        Endif
      End Subroutine h5_status

      !> h5open_f (no-op without HDF5).
      Subroutine io_hdf5_open()
#if defined(HDF5)
        Integer :: ierr
        CALL h5open_f(ierr)
#endif
      end Subroutine io_hdf5_open

      !> Creates the HDF5 data file if it does not exist; an existing file must open as an HDF5 file.
      Subroutine io_hdf5_create_data_file(file_dat)
        Character (len=*), intent(in) :: file_dat
#if defined(HDF5)
        INTEGER(HID_T) :: file_id
        Logical :: file_exists
        Integer :: ierr

        CALL h5open_f(ierr)
        inquire (file=file_dat, exist=file_exists)
        IF (.not. file_exists) THEN
          ! Create HDF5 file
          CALL h5fcreate_f(file_dat, H5F_ACC_TRUNC_F, file_id, ierr)
          if (ierr /= 0) call data_file_error("cannot be created")
          call h5ltset_attribute_string_f(file_id, '/', 'program_name', 'ALF', ierr)
          call h5fclose_f(file_id, ierr)
        else
          ! An existing file that HDF5 cannot open (truncated, corrupted) would lose every bin of this run
          ! with return code 0 (KNOWN_ISSUES.md, P2.8 input fuzzing)
          CALL h5fopen_f(file_dat, H5F_ACC_RDWR_F, file_id, ierr)
          if (ierr /= 0) call data_file_error("exists but cannot be opened as an HDF5 file (corrupted or truncated?)")
          call h5fclose_f(file_id, ierr)
        endif
      contains
        subroutine data_file_error(what)
          Character (len=*), intent(in) :: what
          write(error_unit,'(A,A,A,A)') "Init_hdf5_file: ", trim(file_dat), " ", what
          Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        end subroutine data_file_error
#endif
      end Subroutine io_hdf5_create_data_file

!--------------------------------------------------------------------
! Observable bins
!--------------------------------------------------------------------
#if defined(HDF5)
      !> Stops the run when the observable file cannot be opened: the bin would be lost with return code 0
      Subroutine Data_file_error(filename)
        Character (len=*), intent(in) :: filename
        write(error_unit,'(A,A,A)') "Print_bin: ", trim(filename), &
             & " cannot be opened as an HDF5 file (corrupted or truncated?); the bin is not saved."
        CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      End Subroutine Data_file_error
#endif

      !> Appends one bin of a lattice observable: data(Ns,Ntau,Norb,Norb), background obs0(Norb), sign.
      Subroutine io_hdf5_bin_latt(filename, groupname, Latt, Latt_unit, dtau, Channel, data, obs0, sgn_in)
        Character (len=*), intent(in) :: filename, groupname, Channel
        Type (Lattice), intent(in) :: Latt
        Type (Unit_cell), intent(in) :: Latt_unit
        Real (Kind=Kind(0.d0)), intent(in) :: dtau, sgn_in
        Complex (Kind=Kind(0.d0)), intent(inout), target, contiguous :: data(:,:,:,:)
        Complex (Kind=Kind(0.d0)), intent(inout), target, contiguous :: obs0(:)
#if defined(HDF5)
        Character (len=64) :: obs_dsetname, bak_dsetname, sgn_dsetname
        INTEGER(HID_T)                :: file_id, group_id
        logical                       :: link_exists
        INTEGER                       :: hdferr
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(bak_dsetname,'(A,A,A)') trim(groupname), "/back"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, hdferr)

        if (hdferr /= 0) Call Data_file_error(filename)

        !Writes the lattice to HDF5 file if it doesn't already exist
        call write_latt(file_id, Latt, Latt_Unit)

        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)
        if ( .not. link_exists ) then
          !Create Group for observable
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          call write_attribute(group_id, '.', "dtau", dtau, hdferr)
          call write_attribute(group_id, '.', "Channel", Channel, hdferr)
          call write_latt(group_id, Latt, Latt_Unit)
          CALL h5gclose_f (group_id, hdferr)

          !Create Dataset for data
          allocate( dims(6) )
          dims = [2, Latt%N, size(data,2), Latt_unit%Norb, Latt_unit%Norb, 0]
          CALL init_dset(file_id, obs_dsetname, dims, .true.)
          deallocate( dims )

          !Create Dataset for background
          allocate( dims(3) )
          dims = [2, Latt_unit%Norb, 0]
          CALL init_dset(file_id, bak_dsetname, dims, .true.)
          deallocate( dims )

          !Create Dataset for sign
          allocate( dims(1) )
          dims = [0]
          CALL init_dset(file_id, sgn_dsetname, dims, .False.)
          deallocate( dims )
        endif

        !Write data
        dat_ptr = C_LOC(data(1,1,1,1))
        CALL append_dat(file_id, obs_dsetname, dat_ptr)

        !Write background
        dat_ptr = C_LOC(obs0(1))
        CALL append_dat(file_id, bak_dsetname, dat_ptr)

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL append_dat(file_id, sgn_dsetname, dat_ptr)

        CALL h5fclose_f(file_id, hdferr)
#endif
      end Subroutine io_hdf5_bin_latt

      !> Appends one bin of a local lattice observable: data(Ns,Ntau,Norb), sign.
      Subroutine io_hdf5_bin_latt_local(filename, groupname, Latt, Latt_unit, dtau, Channel, data, sgn_in)
        Character (len=*), intent(in) :: filename, groupname, Channel
        Type (Lattice), intent(in) :: Latt
        Type (Unit_cell), intent(in) :: Latt_unit
        Real (Kind=Kind(0.d0)), intent(in) :: dtau, sgn_in
        Complex (Kind=Kind(0.d0)), intent(inout), target, contiguous :: data(:,:,:)
#if defined(HDF5)
        Character (len=64) :: obs_dsetname, sgn_dsetname
        INTEGER(HID_T)                :: file_id, group_id
        logical                       :: link_exists
        INTEGER                       :: hdferr
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, hdferr)

        if (hdferr /= 0) Call Data_file_error(filename)

        !Writes the lattice to HDF5 file if it doesn't already exist
        call write_latt(file_id, Latt, Latt_Unit)

        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)
        if ( .not. link_exists ) then
          !Create Group for observable
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          call write_attribute(group_id, '.', "dtau", dtau, hdferr)
          call write_attribute(group_id, '.', "Channel", Channel, hdferr)
          call write_latt(group_id, Latt, Latt_Unit)
          CALL h5gclose_f (group_id, hdferr)

          !Create Dataset for data
          allocate( dims(5) )
          dims = [2, Latt%N, size(data,2), Latt_unit%Norb, 0]
          CALL init_dset(file_id, obs_dsetname, dims, .true.)
          deallocate( dims )

          !Create Dataset for sign
          allocate( dims(1) )
          dims = [0]
          CALL init_dset(file_id, sgn_dsetname, dims, .False.)
          deallocate( dims )
        endif

        !Write data
        dat_ptr = C_LOC(data(1,1,1))
        CALL append_dat(file_id, obs_dsetname, dat_ptr)

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL append_dat(file_id, sgn_dsetname, dat_ptr)

        CALL h5fclose_f(file_id, hdferr)
#endif
      end Subroutine io_hdf5_bin_latt_local

      !> Appends one bin of a vector observable; description (optional) is written when the group is created.
      Subroutine io_hdf5_bin_vec(filename, groupname, analysis_mode, description, data, sgn_in)
        Character (len=*), intent(in) :: filename, groupname, analysis_mode
        Character (len=64), intent(in), optional :: description(:)
        Real (Kind=Kind(0.d0)), intent(in) :: sgn_in
        Complex (Kind=Kind(0.d0)), intent(inout), target, contiguous :: data(:)
#if defined(HDF5)
        Character (len=64) :: obs_dsetname, sgn_dsetname
        INTEGER(HID_T)                :: file_id, group_id
        logical                       :: link_exists
        INTEGER                       :: hdferr
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, hdferr)

        if (hdferr /= 0) Call Data_file_error(filename)

        !Check if observable already exists in hdf5 file
        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)

        if ( .not. link_exists ) then
          !Create Group for observable and write auxiliary info
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          call write_attribute(group_id, '.', "analysis_mode", analysis_mode, hdferr)
          if(present(description)) then
            call write_comment(group_id, '.', "description", description, hdferr)
          endif
          CALL h5gclose_f (group_id, hdferr)

          !Create Dataset for data
          allocate( dims(3) )
          dims = [2, size(data,1), 0]
          CALL init_dset(file_id, obs_dsetname, dims, .true.)
          deallocate( dims )

          !Create Dataset for sign
          allocate( dims(1) )
          dims = [0]
          CALL init_dset(file_id, sgn_dsetname, dims, .false.)
          deallocate( dims )
        endif

        !Write data
        dat_ptr = C_LOC(data(1))
        CALL append_dat(file_id, obs_dsetname, dat_ptr)

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL append_dat(file_id, sgn_dsetname, dat_ptr)

        CALL h5fclose_f(file_id, hdferr)
#endif
      end Subroutine io_hdf5_bin_vec

!--------------------------------------------------------------------
! Field configuration
!--------------------------------------------------------------------
      !> Reads seed_vec, the fields f and (if the file has it) restart_cache from the HDF5 configuration file.
      Subroutine io_conf_read_h5(filename, seed_vec, f, restart_cache)
        Use, intrinsic :: iso_fortran_env, only: int64
        Character (len=*), intent(in) :: filename
        Integer, intent(out) :: seed_vec(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: f(:,:)
        Real (Kind=Kind(0.d0)), allocatable, intent(inout) :: restart_cache(:)
#if defined(HDF5)
        INTEGER             :: K, hdferr
        INTEGER(HID_T)      :: file_id, dset_id, word_type, stored_type
        Integer             :: stored_sign
        Integer(int64)      :: words(size(seed_vec))
        Character (len=64)  :: dset_name
        INTEGER(HSIZE_T), allocatable :: dims(:)
        INTEGER(HSIZE_T)    :: dims_file(3)
        INTEGER(SIZE_T)     :: type_size
        INTEGER             :: type_class
        LOGICAL             :: exists
        Character (len=64)  :: dataset_name_cache

        INTEGER :: rank
        real    (Kind=Kind(0.d0)), allocatable :: f_tmp_real(:,:)
        Complex (Kind=Kind(0.d0)), allocatable, target :: f_tmp_cplx(:,:)
        TYPE(C_PTR)                   :: dat_ptr

        K = size(seed_vec)

        ! Every HDF5 call is checked: an unreadable file, a missing dataset or a dataset of another shape
        ! (e.g. a confin of another lattice size) would otherwise leave the seed or the fields undefined or
        ! overrun the buffers (KNOWN_ISSUES.md, P2.8 input fuzzing).
        CALL h5fopen_f(filename, H5F_ACC_RDONLY_F, file_id, hdferr)
        if (hdferr /= 0) call conf_h5_error("cannot be opened as an HDF5 file")

        ! Never interpret a versioned or ambiguous record as a legacy restart.
        ! No versioned payload is opened or read by the legacy adapter.
        Call h5aexists_f(file_id,"restart_version",exists,hdferr)
        If (hdferr/=0 .or. exists) Call conf_h5_error("unsupported versioned checkpoint metadata")
        Call h5lexists_f(file_id,"restart_version",exists,hdferr)
        If (hdferr/=0 .or. exists) Call conf_h5_error("unsupported versioned checkpoint metadata")
        Call h5lexists_f(file_id,"rng",exists,hdferr)
        If (hdferr/=0 .or. exists) Call conf_h5_error("unsupported versioned checkpoint metadata")

        !Open and read random seed dataset
        dset_name = "seed"
        call dataset_shape(dset_name)
        if (rank /= 1 .or. dims_file(1) /= int(K, HSIZE_T)) call conf_h5_error("dataset 'seed' does not hold the seed")
        ! HDF5 silently rounds reals and saturates integers on overflow.
        ! Stage the complete vector in a wider integer type before narrowing.
        If (type_class/=H5T_INTEGER_F) Call conf_h5_error("dataset 'seed' must hold native signed integers")
        Call h5dopen_f(file_id, dset_name, dset_id, hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' cannot be opened")
        ! Some conversions of unsigned 64-bit data with the opposite
        ! byte order return a negative value instead of reporting overflow.
        Call h5dget_type_f(dset_id, stored_type, hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' type cannot be read")
        Call h5tget_sign_f(stored_type, stored_sign, hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' sign cannot be read")
        Call h5tclose_f(stored_type, hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' type cannot be closed")
        word_type = h5kind_to_type(int64, H5_INTEGER_KIND)
        Call h5dread_f(dset_id, word_type, words, dims_file(1:1), hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' cannot be read")
        Call h5dclose_f(dset_id, hdferr)
        If (hdferr/=0) Call conf_h5_error("dataset 'seed' cannot be closed")
        If ((stored_sign==H5T_SGN_NONE_F .and. any(words<0)) .or. &
           & any(words>huge(0) .or. words < -int(huge(0),int64)-1)) &
           & Call conf_h5_error("dataset 'seed' must hold native signed integers")
        seed_vec = int(words)

        ! ALF omits configuration when there are no fields. An explicit
        ! empty dataset must still match both the field and slice counts.
        dset_name = "configuration"
        exists = .true.
        if (size(f,kind=int64) == 0) then
           call h5lexists_f(file_id, dset_name, exists, hdferr)
           if (hdferr /= 0) call conf_h5_error("dataset 'configuration' cannot be inspected")
        endif
        if (exists) then
           call dataset_shape(dset_name)
           if (rank == 2) then
              allocate( dims(2) )
              dims = [SIZE(f,1), SIZE(f,2)]
           elseif (rank == 3) then
              allocate( dims(3) )
              dims = [2, SIZE(f,1), SIZE(f,2)]
           else
              call conf_h5_error("dataset 'configuration' does not fit the fields")
           endif
           if (any(dims_file(1:rank) /= dims)) call conf_h5_error("dataset 'configuration' does not fit the fields")
           if (size(f,kind=int64) == 0) then
              ! Do not form a C address from an empty complex array.
              deallocate(dims)
           elseif (rank == 2) then
              ! Read real config values
              allocate(f_tmp_real(dims(1), dims(2)))
              CALL h5ltread_dataset_double_f(file_id, dset_name, f_tmp_real, dims, hdferr)
              if (hdferr /= 0) call conf_h5_error("dataset 'configuration' cannot be read")
              f(:,:) = f_tmp_real(:,:)
              deallocate(dims, f_tmp_real)
           else
              ! Read complex config values
              !Open the  dataset.
              CALL h5dopen_f(file_id, dset_name, dset_id, hdferr)
              if (hdferr /= 0) call conf_h5_error("dataset 'configuration' cannot be opened")
              allocate(f_tmp_cplx(SIZE(f,1), SIZE(f,2)))
              dat_ptr = C_LOC(f_tmp_cplx(1,1))
              CALL H5dread_f(dset_id, H5T_NATIVE_DOUBLE, dat_ptr, hdferr)
              if (hdferr /= 0) call conf_h5_error("dataset 'configuration' cannot be read")
              f(:,:) = f_tmp_cplx(:,:)
              deallocate(dims, f_tmp_cplx)
              CALL h5dclose_f(dset_id, hdferr)
           endif
        endif
        ! Optional extra state of Langevin/HMC runs; files without it are valid
        CALL h5lexists_f(file_id, "restart_cache", exists, hdferr)
        if (hdferr == 0 .and. exists) then
           dataset_name_cache = "restart_cache"
           call dataset_shape(dataset_name_cache)
           if (rank /= 1) call conf_h5_error("dataset 'restart_cache' has an unexpected shape")
           if (allocated(restart_cache)) deallocate(restart_cache)
           allocate(restart_cache(dims_file(1)))
           allocate( dims(1) )
           dims(1) = dims_file(1)
           CALL h5ltread_dataset_double_f(file_id, "restart_cache", restart_cache, dims, hdferr)
           if (hdferr /= 0) call conf_h5_error("dataset 'restart_cache' cannot be read")
           deallocate(dims)
        endif
        CALL h5fclose_f(file_id, hdferr)

      contains

        ! rank and dims_file of dataset name; stops if it does not exist
        subroutine dataset_shape(name)
          Character (len=*), intent(in) :: name
          CALL h5lexists_f(file_id, trim(name), exists, hdferr)
          if (hdferr /= 0 .or. .not. exists) call conf_h5_error("has no dataset '" // trim(name) // "'")
          CALL h5ltget_dataset_ndims_f(file_id, trim(name), rank, hdferr)
          if (hdferr /= 0 .or. rank < 1 .or. rank > 3) &
               & call conf_h5_error("dataset '" // trim(name) // "' has an unexpected shape")
          dims_file = 0
          CALL h5ltget_dataset_info_f(file_id, trim(name), dims_file, type_class, type_size, hdferr)
          if (hdferr /= 0) call conf_h5_error("dataset '" // trim(name) // "' cannot be inspected")
        end subroutine dataset_shape

        subroutine conf_h5_error(what)
          Character (len=*), intent(in) :: what
          write(error_unit,'(A,A,A,A)') "Fields_read_conf_h5: ", trim(filename), " ", what
          CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        end subroutine conf_h5_error
#endif
      end Subroutine io_conf_read_h5

      !> Writes seed_vec, the fields f and (if present) restart_cache to the HDF5 configuration file.
      Subroutine io_conf_write_h5(filename, seed_vec, f, restart_cache)
        Character (len=*), intent(in) :: filename
        Integer, intent(in) :: seed_vec(:)
        Complex (Kind=Kind(0.d0)), intent(in) :: f(:,:)
        Real (Kind=Kind(0.d0)), intent(in), optional :: restart_cache(:)
#if defined(HDF5)
        INTEGER             :: K, hdferr, rank
        INTEGER(HSIZE_T), allocatable :: dims(:)
        Character (len=:), allocatable :: tmpname
        Logical             :: tmp_exists
        Integer             :: tmp_unit
        INTEGER(HID_T)      :: file_id, crp_list, space_id, dset_id
        Character (len=64)  :: dset_name
        Complex (Kind=Kind(0.d0)), allocatable, target :: f_tmp(:,:)
        TYPE(C_PTR) :: dat_ptr

        K = size(seed_vec)

        ! Always write a complete new file <filename>.tmp, close it and rename it over <filename>: a kill during the
        ! write leaves the previous configuration intact (issue #179). Layout and dataset names are unchanged.
        tmpname = trim(filename)//".tmp"
        ! a stale .tmp of a killed run is removed first (it may not be a valid HDF5 file)
        inquire (file=tmpname, exist=tmp_exists)
        if (tmp_exists) then
           open (newunit=tmp_unit, file=tmpname, status='old')
           close (tmp_unit, status='delete')
        endif
        IF (.true.) THEN
            CALL h5fcreate_f(tmpname, H5F_ACC_TRUNC_F, file_id, hdferr)
            Call h5_status(hdferr)

            !Create and write dataset for random seed
            dset_name = "seed"
            rank = 1
            allocate( dims(1) )
            dims(1) = K
            CALL  h5ltmake_dataset_int_f(file_id, dset_name, rank, dims, seed_vec, hdferr)
            Call h5_status(hdferr)
            deallocate( dims )


            if (SIZE(f) > 0) then
              !Create and write dataset for configuration
              dset_name = "configuration"
              rank = 3
              allocate( dims(rank) )
              dims = [2, SIZE(f,1), SIZE(f,2)]
              !Create Dataspace
              CALL h5screate_simple_f(rank, dims, space_id, hdferr)
            Call h5_status(hdferr)
              !Modify dataset creation properties, i.e. enable chunking
              CALL h5pcreate_f(H5P_DATASET_CREATE_F, crp_list, hdferr)
            Call h5_status(hdferr)
              CALL h5pset_chunk_f(crp_list, rank, dims, hdferr)
            Call h5_status(hdferr)
#if defined HDF5_ZLIB
              ! Set ZLIB / DEFLATE Compression using compression level HDF5_ZLIB
              CALL h5pset_deflate_f(crp_list, HDF5_ZLIB, hdferr)
            Call h5_status(hdferr)
#endif
              !Create a dataset using cparms creation properties.
              CALL h5dcreate_f(file_id, dset_name, H5T_NATIVE_DOUBLE, space_id, &
                             dset_id, hdferr, crp_list )
            Call h5_status(hdferr)
              !Write configuration
              allocate(f_tmp(SIZE(f,1), SIZE(f,2)))
              f_tmp(:,:) = f(:,:)
              dat_ptr = C_LOC(f_tmp(1,1))
              CALL H5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, dat_ptr, hdferr)
            Call h5_status(hdferr)
              !Close objects
              deallocate(dims, f_tmp)
              CALL h5sclose_f(space_id, hdferr)
            Call h5_status(hdferr)
              CALL h5pclose_f(crp_list, hdferr)
            Call h5_status(hdferr)
              CALL h5dclose_f(dset_id, hdferr)
            Call h5_status(hdferr)
            endif
            call write_restart_cache_h5()
            CALL h5fclose_f(file_id, hdferr)
            Call h5_status(hdferr)
            if (hdferr /= 0) then
               write(error_unit,*) "io_conf_write_h5: cannot write ", tmpname
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
        ENDIF
        if (c_rename(tmpname//c_null_char, trim(filename)//c_null_char) /= 0) then
           write(error_unit,*) "io_conf_write_h5: cannot rename ", tmpname, " to ", trim(filename)
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
      contains
        ! Dataset "restart_cache" (extra state of Langevin/HMC runs, see Fields%restart_cache); replaced if it exists.
        subroutine write_restart_cache_h5()
          Logical :: ex
          INTEGER(HSIZE_T) :: dims1(1), dims_file1(1)
          INTEGER(SIZE_T)  :: tsize
          INTEGER          :: tclass, rank_file1
          INTEGER(HID_T)   :: did
          CALL h5lexists_f(file_id, "restart_cache", ex, hdferr)
            Call h5_status(hdferr)
          if (.not. present(restart_cache)) then
             ! a cache of an earlier run must not survive in a file that now has none
             if (ex) CALL h5ldelete_f(file_id, "restart_cache", hdferr)
             return
          endif
          dims1(1) = size(restart_cache)
          if (ex) then
             ! same size: overwrite in place (deleting and recreating would grow the file with every bin)
             CALL h5ltget_dataset_ndims_f(file_id, "restart_cache", rank_file1, hdferr)
            Call h5_status(hdferr)
             if (hdferr == 0 .and. rank_file1 == 1) CALL h5ltget_dataset_info_f(file_id, "restart_cache", dims_file1, tclass, tsize, hdferr)
             if (hdferr == 0 .and. rank_file1 == 1 .and. dims_file1(1) == dims1(1)) then
                CALL h5dopen_f(file_id, "restart_cache", did, hdferr)
            Call h5_status(hdferr)
                CALL h5dwrite_f(did, H5T_NATIVE_DOUBLE, restart_cache, dims1, hdferr)
            Call h5_status(hdferr)
                CALL h5dclose_f(did, hdferr)
            Call h5_status(hdferr)
                return
             endif
             CALL h5ldelete_f(file_id, "restart_cache", hdferr)
            Call h5_status(hdferr)
          endif
          CALL h5ltmake_dataset_double_f(file_id, "restart_cache", 1, dims1, restart_cache, hdferr)
            Call h5_status(hdferr)
        end subroutine write_restart_cache_h5
#endif
      end Subroutine io_conf_write_h5

!--------------------------------------------------------------------
! Hamiltonian parameters (written by the generated write_parameters_hdf5 of a model)
!--------------------------------------------------------------------
      !> Opens the data file and its group "parameters" (created if missing).
      Subroutine io_params_open(filename)
        Character (len=*), intent(in) :: filename
#if defined(HDF5)
        Logical :: link_exists
        Integer :: ierr

        CALL h5fopen_f (filename, H5F_ACC_RDWR_F, params_file_id, ierr)
        CALL h5lexists_f(params_file_id, "parameters", link_exists, ierr)
        if ( .not. link_exists ) then
          call h5gcreate_f(params_file_id, "parameters", params_group_id, ierr)
        else
          call h5gopen_f (params_file_id, "parameters", params_group_id, ierr)
        endif
#endif
      end Subroutine io_params_open

      !> Creates the subgroup of a namelist in "parameters" if it does not exist.
      Subroutine io_params_namelist(nlist)
        Character (len=*), intent(in) :: nlist
#if defined(HDF5)
        Logical :: link_exists
        INTEGER(HID_T) :: group_id2
        Integer :: ierr
        CALL h5lexists_f(params_group_id, nlist, link_exists, ierr)
        if ( .not. link_exists ) then
          call h5gcreate_f(params_group_id, nlist, group_id2, ierr)
          call h5gclose_f(group_id2, ierr)
        endif
#endif
      end Subroutine io_params_namelist

      Subroutine io_params_close()
#if defined(HDF5)
        Integer :: ierr
        call h5gclose_f(params_group_id, ierr)
        call h5fclose_f(params_file_id, ierr)
#endif
      end Subroutine io_params_close

      Subroutine params_attr_r8(nlist, name, value)
        Character (len=*), intent(in) :: nlist, name
        Real (Kind=Kind(0.d0)), intent(in) :: value
#if defined(HDF5)
        Integer :: ierr
        call test_attribute(params_group_id, nlist, name, value, ierr)
#endif
      end Subroutine params_attr_r8

      Subroutine params_attr_i4(nlist, name, value)
        Character (len=*), intent(in) :: nlist, name
        Integer, intent(in) :: value
#if defined(HDF5)
        Integer :: ierr
        call test_attribute(params_group_id, nlist, name, value, ierr)
#endif
      end Subroutine params_attr_i4

      Subroutine params_attr_c(nlist, name, value)
        Character (len=*), intent(in) :: nlist, name, value
#if defined(HDF5)
        Integer :: ierr
        call test_attribute(params_group_id, nlist, name, value, ierr)
#endif
      end Subroutine params_attr_c

      Subroutine params_attr_l(nlist, name, value)
        Character (len=*), intent(in) :: nlist, name
        Logical, intent(in) :: value
#if defined(HDF5)
        Integer :: ierr
        call test_attribute(params_group_id, nlist, name, value, ierr)
#endif
      end Subroutine params_attr_l

    end Module io_adapter_mod
