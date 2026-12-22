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
      public :: io_hdf5_bin_latt, io_hdf5_bin_latt_local, io_hdf5_bin_vec, io_hdf5_bin_failed, io_hdf5_check_bins
      public :: io_hdf5_bin_keep, io_hdf5_bin_undo
      public :: io_conf_read_h5, io_conf_write_h5
      public :: io_params_restart, io_params_open, io_params_namelist, io_params_attr, io_params_close
      public :: Restart_header_hdf5, Restart_read_hdf5, Restart_import_hdf5, Restart_write_hdf5
      public :: Restart_h5_fail_at, Restart_h5_fired, Restart_h5_open_count, Restart_h5_calls, Restart_h5_real_failure
#if defined(HDF5)
      public :: Restart_h5_written
#endif

      Interface
         !> @brief Read owner, progress and generator before model setup.
         Module Subroutine Restart_header_hdf5(path,record,ok)
           Character(*), intent(in) :: path
           Type(restart_record_t), intent(out) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_header_hdf5
         Module Subroutine Restart_read_hdf5(path,target,record,ok)
           Character(*), intent(in) :: path
           Type(restart_target_t), intent(in) :: target
           Type(restart_record_t), allocatable, intent(inout) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_read_hdf5
         Module Subroutine Restart_import_hdf5(path,target,record,ok)
           Character(*), intent(in) :: path
           Type(restart_target_t), intent(in) :: target
           Type(restart_record_t), allocatable, intent(inout) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_import_hdf5
         Module Subroutine Restart_write_hdf5(path,target,record,ok)
           Character(*), intent(in) :: path
           Type(restart_target_t), intent(in) :: target
           Type(restart_record_t), intent(in) :: record
           Logical, intent(out) :: ok
         End Subroutine Restart_write_hdf5
         ! The legacy format of the production reader and writer below.
         Module Subroutine Legacy_decode_h5(path,n_words,n_op,n_time,words,field,cache,problem)
           Character(*), intent(in) :: path
           Integer, intent(in) :: n_words, n_op, n_time
           Integer, allocatable, intent(out) :: words(:)
           Complex(Kind=Kind(0.d0)), allocatable, intent(out) :: field(:,:)
           Real(Kind=Kind(0.d0)), allocatable, intent(out) :: cache(:)
           Character(*), intent(out) :: problem
         End Subroutine Legacy_decode_h5
         Module Subroutine Legacy_write_h5(path,words,field,cache,created,ok)
           Character(*), intent(in) :: path
           Integer, intent(in) :: words(:)
           Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
           Real(Kind=Kind(0.d0)), intent(in), optional :: cache(:)
           Logical, intent(out) :: created, ok
         End Subroutine Legacy_write_h5
         ! Test only, all of these. The state lives in the submodule: nothing private crosses that
         ! boundary (GCC 12 and 14 do not export private contained procedures).
         ! Make the n-th checked HDF5 status read as failed; 0 (the default) is off. Resets the counts.
         Module Subroutine Restart_h5_fail_at(n)
           Integer, intent(in) :: n
         End Subroutine Restart_h5_fail_at
         ! True if the chosen status was reached.
         Module Logical Function Restart_h5_fired()
         End Function Restart_h5_fired
         ! Identifiers the codec holds open.
         Module Integer Function Restart_h5_open_count()
         End Function Restart_h5_open_count
         ! Statuses checked since the last reset.
         Module Integer Function Restart_h5_calls()
         End Function Restart_h5_calls
         ! Number of the first status that HDF5 itself reported as failed; 0 if none.
         Module Integer Function Restart_h5_real_failure()
         End Function Restart_h5_real_failure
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
      Character(:), allocatable :: params_restart_group
      Logical :: params_model_changed
#endif

      ! Set once a bin could not be appended to the data file (#266), never cleared.
      Logical, save :: bin_failed = .false.

#if defined(HDF5)
      !> What the current bin of all observables changed in the data files, in this order, so that it can be taken
      !> back: a dataset and its number of bins before, or (old_bins = -1) a group created for this bin.
      Type appended_t
         Character (len=64) :: in_file, object_path
         Integer(HSIZE_T) :: old_bins
      End Type appended_t
      Type(appended_t), allocatable, save :: journal(:)
      Integer, save :: n_journal = 0
#endif

    contains

#if defined(HDF5)
      !> True if H5Dget_space_status proves that all n elements of a dataset were written.
      !> one_piece: contiguous, compact or a single chunk; it is written as a whole or not at all, so
      !> everything but "not allocated" is proof. HDF5 1.10.6, 1.10.7 and 1.12.1 compare stored bytes
      !> with the raw size and report a complete compressed chunk as partly allocated; 1.10.11 and
      !> 1.14.6 count chunks. With several chunks only
      !> "allocated" is proof: those versions cannot tell a complete compressed or edge-chunked
      !> dataset from a half-written one. ALF writes one chunk (chunk = dims).
      Pure Logical Function Restart_h5_written(status,one_piece,n)
        Integer, intent(in) :: status
        Logical, intent(in) :: one_piece
        Integer(HSIZE_T), intent(in) :: n
        Restart_h5_written = n==0 .or. status==H5D_SPACE_STS_ALLOCATED_F .or. &
             & (one_piece .and. status==H5D_SPACE_STS_PART_ALLOCATED_F)
      End Function Restart_h5_written
#endif

      !> True once this process could not append a bin; the caller stops the run before it publishes a checkpoint.
      Logical Function io_hdf5_bin_failed()
        io_hdf5_bin_failed = bin_failed
      End Function io_hdf5_bin_failed

#if defined(HDF5)
      Subroutine Journal_add(filename, path, bins)
        Character (len=*), intent(in) :: filename, path
        Integer(HSIZE_T), intent(in) :: bins
        Type(appended_t), allocatable :: grown(:)

        If (.not.allocated(journal)) allocate(journal(64))
        If (n_journal==size(journal)) then
           allocate(grown(2*n_journal))
           grown(1:n_journal) = journal
           Call move_alloc(grown, journal)
        Endif
        n_journal = n_journal+1
        journal(n_journal) = appended_t(filename, path, bins)
      End Subroutine Journal_add

      !> Nothing more is appended after the first failure.
      Subroutine Append_bin(filename, file_id, dsetname, dat_ptr, extents)
        Character (len=*), intent(in) :: filename
        INTEGER(HID_T), intent(in) :: file_id
        Character (len=64), intent(in) :: dsetname
        TYPE(C_PTR), intent(in) :: dat_ptr
        Integer, intent(in) :: extents(:)
        Integer(HSIZE_T) :: old
        Logical :: ok

        If (bin_failed) return
        Call append_dat(file_id, dsetname, dat_ptr, ok=ok, extents=extents, old_bins=old)
        If (old>=0) Call Journal_add(filename, dsetname, old)
        If (.not.ok) bin_failed = .true.
      End Subroutine Append_bin

      !> Opens the data file for one bin of one observable. A file that does not open fails the bin like a failed
      !> write: what this bin already appended has to be taken back before the run stops.
      Subroutine Open_bin_file(filename, file_id, ok)
        Character (len=*), intent(in) :: filename
        INTEGER(HID_T), intent(out) :: file_id
        Logical, intent(out) :: ok
        Integer :: hdferr

        ok = .false.
        If (bin_failed) return
        CALL h5fopen_f (filename, H5F_ACC_RDWR_F, file_id, hdferr)
        ok = hdferr == 0
        If (ok) return
        write(error_unit,'(A,A,A)') "Print_bin: ", trim(filename), &
             & " cannot be opened as an HDF5 file (corrupted or truncated?); the bin is not saved."
        bin_failed = .true.
      End Subroutine Open_bin_file

      !> Sets one dataset back to its number of bins, or removes a group of this bin. .false. if that failed.
      Logical Function Set_back(entry)
        Type(appended_t), intent(in) :: entry
        INTEGER(HID_T) :: file_id, dset_id, space
        INTEGER(HSIZE_T), allocatable :: dims(:), maxdims(:)
        Integer :: rank, hdferr, closeerr

        Set_back = .false.
        CALL h5fopen_f (trim(entry%in_file), H5F_ACC_RDWR_F, file_id, hdferr)
        If (hdferr /= 0) return
        If (entry%old_bins < 0) then
           CALL h5ldelete_f(file_id, trim(entry%object_path), hdferr)
           Set_back = hdferr == 0
        Else
           CALL h5dopen_f(file_id, trim(entry%object_path), dset_id, hdferr)
           If (hdferr == 0) then
              CALL h5dget_space_f(dset_id, space, hdferr)
              If (hdferr == 0) CALL h5sget_simple_extent_ndims_f(space, rank, hdferr)
              If (hdferr == 0 .and. rank >= 1) then
                 allocate(dims(rank), maxdims(rank))
                 CALL h5sget_simple_extent_dims_f(space, dims, maxdims, hdferr)
                 Set_back = hdferr >= 0
                 ! A dataset that did not grow is left alone.
                 If (Set_back .and. dims(rank) /= entry%old_bins) then
                    dims(rank) = entry%old_bins
                    CALL h5dset_extent_f(dset_id, dims, hdferr)
                    Set_back = hdferr == 0
                 Endif
              Endif
              CALL h5sclose_f(space, closeerr)
              CALL h5dclose_f(dset_id, closeerr)
              If (closeerr /= 0) Set_back = .false.
           Endif
        Endif
        CALL h5fclose_f(file_id, closeerr)
        If (closeerr /= 0) Set_back = .false.
      End Function Set_back
#endif

      !> @brief The current bin of all observables is complete on every rank: nothing to take back any more.
      Subroutine io_hdf5_bin_keep()
#if defined(HDF5)
        n_journal = 0
#endif
      End Subroutine io_hdf5_bin_keep

      !> @brief Take back what this process appended since the last io_hdf5_bin_keep (#266): every dataset is set back
      !> to its number of bins and new groups are removed. What cannot be set back is named on error_unit.
      !> No-op without HDF5.
      Subroutine io_hdf5_bin_undo()
#if defined(HDF5)
        Integer :: i

        Do i = n_journal, 1, -1
           If (Set_back(journal(i))) cycle
           If (journal(i)%old_bins < 0) then
              write(error_unit,'(5A)') 'ERROR: ', trim(journal(i)%in_file), ': remove the group ', trim(journal(i)%object_path), &
                   & ' by hand; it could not be removed.'
           Else
              write(error_unit,'(5A,I0,A)') 'ERROR: ', trim(journal(i)%in_file), ': cut ', trim(journal(i)%object_path), ' to ', &
                   & journal(i)%old_bins, ' bins by hand; it could not be set back.'
           Endif
        Enddo
        n_journal = 0
#endif
      End Subroutine io_hdf5_bin_undo

      !> @brief The datasets of an observable hold the same number of bins. No-op without HDF5 or without the file.
      !> @details A run that stopped while appending a bin leaves them unequal, and the next bins would be
      !> paired with the wrong signs. Observables may differ from each other: Ltau can change between runs.
      !> problem is set and nothing is changed. A file that does not open is reported later, as before.
      Subroutine io_hdf5_check_bins(filename, problem)
        Character (len=*), intent(in) :: filename
        Character (len=*), intent(inout) :: problem
#if defined(HDF5)
        Character (len=256) :: name
        Character (len=5), parameter :: member(3) = ['obser', 'sign ', 'back ']
        INTEGER(HID_T) :: file_id
        INTEGER(HSIZE_T) :: bins(3), least, keep
        INTEGER :: members, i, j, object_type, hdferr
        Logical :: there, unequal

        If (problem/='') return
        Inquire (file=filename, exist=there)
        If (.not.there) return
        CALL h5open_f(hdferr)
        CALL h5fopen_f(filename, H5F_ACC_RDONLY_F, file_id, hdferr)
        If (hdferr /= 0) return
        CALL h5gn_members_f(file_id, '/', members, hdferr)
        If (hdferr /= 0) members = 0
        unequal = .false.
        keep = -1    ! the bins of the observable that stopped, -2 if several observables do not agree
        Do i = 0, members-1
          CALL h5gget_obj_info_idx_f(file_id, '/', i, name, object_type, hdferr)
          If (hdferr /= 0 .or. object_type /= H5G_GROUP_F) cycle
          bins = [Bins_of(trim(name)//'/obser'), Bins_of(trim(name)//'/sign'), Bins_of(trim(name)//'/back')]
          ! -1: no such dataset, or not one the append could extend; that stops the run at its first bin.
          If (bins(1)<0 .or. bins(2)<0) cycle
          If (bins(1)/=bins(2) .or. (bins(3)>=0 .and. bins(3)/=bins(1))) then
            problem = filename//': the datasets of an observable hold different numbers of bins; see above.'
            least = minval(bins, mask=bins>=0)
            If (keep==-1) keep = least
            If (keep/=least) keep = -2
            Do j = 1, 3
              If (bins(j)<0) cycle
              If (bins(j)>least) then
                write(error_unit,'(6A,I0,A,I0)') filename, ' ', trim(name), '/', trim(member(j)), ': ', bins(j), &
                     & ' bins, cut to ', least
              Else
                write(error_unit,'(6A,I0,A)') filename, ' ', trim(name), '/', trim(member(j)), ': ', bins(j), ' bins'
              Endif
            Enddo
            unequal = .true.
          Endif
        Enddo
        If (unequal) then
          write(error_unit,'(A)') 'A run stopped while writing a bin. Cut the datasets named above as shown. The' &
               & //' observables written before them in that run hold that bin too: "h5ls -r '//filename//'" lists' &
               & //' the bins of every dataset, as the first number in braces.'
          If (keep>=0) then
            write(error_unit,'(A,I0,A,I0,A)') 'Of the observables measured in the same runs, cut those that hold ', &
                 & keep+1, ' bins to ', keep, '; or move the file away.'
          Else
            write(error_unit,'(A)') 'Cut each observable that holds one bin more than those measured in the same' &
                 & //' runs; or move the file away.'
          Endif
        Endif
        CALL h5fclose_f(file_id, hdferr)
      contains
        INTEGER(HSIZE_T) Function Bins_of(dataset)
          Character (len=*), intent(in) :: dataset
          INTEGER(HID_T) :: dset_id, space
          INTEGER(HSIZE_T) :: dims(32), maxdims(32)
          INTEGER :: rank, err
          Logical :: exists

          Bins_of = -1
          CALL h5lexists_f(file_id, dataset, exists, err)
          If (err /= 0 .or. .not.exists) return
          CALL h5dopen_f(file_id, dataset, dset_id, err)
          If (err /= 0) return
          CALL h5dget_space_f(dset_id, space, err)
          CALL h5sget_simple_extent_ndims_f(space, rank, err)
          If (rank>=1 .and. rank<=size(dims)) then
            CALL h5sget_simple_extent_dims_f(space, dims(1:rank), maxdims(1:rank), err)
            If (err>=0) Bins_of = dims(rank)
          Endif
          CALL h5sclose_f(space, err)
          CALL h5dclose_f(dset_id, err)
        end Function Bins_of
#endif
      end Subroutine io_hdf5_check_bins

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
        Logical                       :: opened
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(bak_dsetname,'(A,A,A)') trim(groupname), "/back"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL Open_bin_file(filename, file_id, opened)
        if (.not.opened) return

        !Writes the lattice to HDF5 file if it doesn't already exist
        call write_latt(file_id, Latt, Latt_Unit)

        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)
        if (hdferr /= 0) then
          bin_failed = .true.
          link_exists = .true.
        endif
        if ( .not. link_exists ) then
          !Create Group for observable
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          if (hdferr == 0) Call Journal_add(filename, groupname, -1_HSIZE_T)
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
        CALL Append_bin(filename, file_id, obs_dsetname, dat_ptr, [2, shape(data)])

        !Write background
        dat_ptr = C_LOC(obs0(1))
        CALL Append_bin(filename, file_id, bak_dsetname, dat_ptr, [2, size(obs0)])

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL Append_bin(filename, file_id, sgn_dsetname, dat_ptr, [Integer ::])

        CALL h5fclose_f(file_id, hdferr)
        if (hdferr /= 0) bin_failed = .true.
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
        Logical                       :: opened
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL Open_bin_file(filename, file_id, opened)
        if (.not.opened) return

        !Writes the lattice to HDF5 file if it doesn't already exist
        call write_latt(file_id, Latt, Latt_Unit)

        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)
        if (hdferr /= 0) then
          bin_failed = .true.
          link_exists = .true.
        endif
        if ( .not. link_exists ) then
          !Create Group for observable
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          if (hdferr == 0) Call Journal_add(filename, groupname, -1_HSIZE_T)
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
        CALL Append_bin(filename, file_id, obs_dsetname, dat_ptr, [2, shape(data)])

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL Append_bin(filename, file_id, sgn_dsetname, dat_ptr, [Integer ::])

        CALL h5fclose_f(file_id, hdferr)
        if (hdferr /= 0) bin_failed = .true.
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
        Logical                       :: opened
        INTEGER(HSIZE_T), allocatable :: dims(:)
        TYPE(C_PTR)                   :: dat_ptr
        real(Kind=Kind(0.d0)), target :: sgn

        write(obs_dsetname,'(A,A,A)') trim(groupname), "/obser"
        write(sgn_dsetname,'(A,A,A)') trim(groupname), "/sign"

        CALL Open_bin_file(filename, file_id, opened)
        if (.not.opened) return

        !Check if observable already exists in hdf5 file
        CALL h5lexists_f(file_id, groupname, link_exists, hdferr)
        if (hdferr /= 0) then
          bin_failed = .true.
          link_exists = .true.
        endif

        if ( .not. link_exists ) then
          !Create Group for observable and write auxiliary info
          CALL h5gcreate_f (file_id, groupname, group_id, hdferr)
          if (hdferr == 0) Call Journal_add(filename, groupname, -1_HSIZE_T)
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
        CALL Append_bin(filename, file_id, obs_dsetname, dat_ptr, [2, shape(data)])

        !Write sign
        sgn = sgn_in
        dat_ptr = C_LOC(sgn)
        CALL Append_bin(filename, file_id, sgn_dsetname, dat_ptr, [Integer ::])

        CALL h5fclose_f(file_id, hdferr)
        if (hdferr /= 0) bin_failed = .true.
#endif
      end Subroutine io_hdf5_bin_vec

!--------------------------------------------------------------------
! Field configuration
!--------------------------------------------------------------------
      !> Reads seed_vec, the fields f and (if the file has it) restart_cache from the HDF5 configuration file.
      !> Nothing is assigned unless the whole file was read and closed; a damaged file stops the run,
      !> or is reported in refusal (empty on success) if the caller passes it.
      Subroutine io_conf_read_h5(filename, seed_vec, f, restart_cache, refusal)
        Character (len=*), intent(in) :: filename
        Integer, intent(out) :: seed_vec(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: f(:,:)
        Real (Kind=Kind(0.d0)), allocatable, intent(inout) :: restart_cache(:)
        Character (len=*), intent(out), optional :: refusal
#if defined(HDF5)
        Integer, allocatable :: words(:)
        Complex (Kind=Kind(0.d0)), allocatable :: field(:,:)
        Real (Kind=Kind(0.d0)), allocatable :: cache(:)
        Character (len=96) :: problem

        if (present(refusal)) refusal = ''
        Call Legacy_decode_h5(filename, size(seed_vec), size(f,1), size(f,2), words, field, cache, problem)
        if (problem /= '') then
           if (present(refusal)) then
              refusal = 'Fields_read_conf_h5: '//trim(filename)//' '//trim(problem)
              seed_vec = 0
              return
           endif
           write(error_unit,'(A,A,A,A)') "Fields_read_conf_h5: ", trim(filename), " ", trim(problem)
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        endif
        seed_vec = words
        f(:,:) = field(:,:)
        ! Optional extra state of Langevin/HMC runs; files without it are valid
        if (allocated(cache)) call move_alloc(cache, restart_cache)
#endif
      end Subroutine io_conf_read_h5

      !> Writes seed_vec, the fields f and (if present) restart_cache to the HDF5 configuration file.
      !> A complete file is staged, read back and renamed over filename; any failure stops the run and
      !> leaves the previous checkpoint (issues #179, #265).
      Subroutine io_conf_write_h5(filename, seed_vec, f, restart_cache)
        Character (len=*), intent(in) :: filename
        Integer, intent(in) :: seed_vec(:)
        Complex (Kind=Kind(0.d0)), intent(in) :: f(:,:)
        Real (Kind=Kind(0.d0)), intent(in), optional :: restart_cache(:)
#if defined(HDF5)
        Character (len=:), allocatable :: tmpname, stage
        Integer (Kind=Kind(0_8)) :: stamp
        Integer :: ios, unit
        Logical :: created, ok

        tmpname = trim(filename)//".tmp"
        ! The stage name is new: an existing path is never truncated or removed, it may alias a checkpoint.
        allocate(character(len=len(tmpname)+24) :: stage, stat=ios)
        if (ios /= 0) CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        call system_clock(stamp)
        write(stage,'(ss,a,".",i0)',iostat=ios) tmpname, stamp
        if (ios /= 0) CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        call Legacy_write_h5(trim(stage), seed_vec, f, restart_cache, created, ok)
        if (.not. ok) then
           if (created) then
              open (newunit=unit, file=trim(stage), status='old', iostat=ios)
              if (ios == 0) close (unit, status='delete', iostat=ios)
              if (ios /= 0) write(error_unit,*) "io_conf_write_h5: cannot remove ", trim(stage)
           endif
           write(error_unit,*) "io_conf_write_h5: cannot write ", trim(stage)
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
        ! The first rename replaces a stale <filename>.tmp by name, the second publishes.
        if (c_rename(trim(stage)//c_null_char, tmpname//c_null_char) /= 0) then
           write(error_unit,*) "io_conf_write_h5: cannot rename ", trim(stage), " to ", tmpname
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
        if (c_rename(tmpname//c_null_char, trim(filename)//c_null_char) /= 0) then
           write(error_unit,*) "io_conf_write_h5: cannot rename ", tmpname, " to ", trim(filename)
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
#endif
      end Subroutine io_conf_write_h5

!--------------------------------------------------------------------
! Hamiltonian parameters (written by the generated write_parameters_hdf5 of a model)
!--------------------------------------------------------------------
      !> @brief Select the parameter metadata for the next accepted continuation.
      !> @details The first segment owns /parameters. Keep each subsequent model's
      !> attributes in its own subgroup and test them again when it resumes.
      Subroutine io_params_restart(label, changed)
        Character(*), intent(in) :: label
        Logical, intent(in) :: changed
#if defined(HDF5)
        params_restart_group = 'parameters/restart_'//label
        params_model_changed = changed
#endif
      End Subroutine io_params_restart

      !> Opens the data file and its group "parameters" (created if missing).
      Subroutine io_params_open(filename)
        Character (len=*), intent(in) :: filename
#if defined(HDF5)
        Logical :: link_exists, have_model
        Integer :: ierr
        Character(:), allocatable :: group_path

        Call h5fopen_f(filename,H5F_ACC_RDWR_F,params_file_id,ierr)
        If (ierr/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        group_path = 'parameters'
        Call h5lexists_f(params_file_id,group_path,link_exists,ierr)
        If (ierr/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        If (link_exists .and. allocated(params_restart_group)) then
           Call h5lexists_f(params_file_id,params_restart_group,have_model,ierr)
           If (ierr/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           If (params_model_changed .or. have_model) then
              group_path = params_restart_group
              link_exists = have_model
           Endif
        Endif
        If (allocated(params_restart_group)) Deallocate(params_restart_group)
        If (link_exists) then
           Call h5gopen_f(params_file_id,group_path,params_group_id,ierr)
        Else
           Call h5gcreate_f(params_file_id,group_path,params_group_id,ierr)
        Endif
        If (ierr/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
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
