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

!> @brief HDF5 checkpoint codec of io_adapter_mod (ADR 0014): legacy and version 2 records.
!> @details Every HDF5 status passes h5_status and every identifier goes on one stack, so any
!> failure closes what was opened. Results are published to the caller only after a checked close.
!> Only calls whose Fortran signature is the same from HDF5 1.10 on are used. Without HDF5 the
!> routines refuse.
Submodule (io_adapter_mod) io_adapter_restart_smod
  Use, intrinsic :: iso_fortran_env, only: int8, int64, compiler_version
  Use Random_Wrap, only: Get_seed_Len, RNG_FORTRAN, RNG_PHILOX, RNG_STATE_VERSION, RNG_FORTRAN_VERSION
  Use restart_schema_mod, only: Restart_extents, Restart_legacy_valid, Restart_legacy_importable, Restart_matches, RESTART_VERSION, RESTART_HDF5
  Implicit none

  ! Test hook and accounting, see the interfaces in io_adapter_mod.
  Integer :: h5_fail_at = 0, h5_calls = 0, h5_open = 0, h5_real = 0
  Logical :: h5_hit = .false.

#if defined(HDF5)
  Integer, parameter :: id_file = 1, id_plist = 2, id_dset = 3, id_space = 4, id_type = 5, id_attr = 6, &
       & id_group = 7, id_object = 8

  Type :: h5_session_t
     Logical :: ok = .true.
     Integer :: n = 0
     Integer(HID_T) :: id(16) = -1
     Integer :: kind(16) = 0
  End type h5_session_t

  ! One member of a checked group: full path from the file root.
  Integer, parameter :: name_len = 32
#endif

Contains

  Module Subroutine Restart_h5_fail_at(n)
    Integer, intent(in) :: n
    h5_fail_at = n
    h5_calls = 0
    h5_real = 0
    h5_hit = .false.
  End Subroutine Restart_h5_fail_at

  Module Logical Function Restart_h5_fired()
    Restart_h5_fired = h5_hit
  End Function Restart_h5_fired

  Module Integer Function Restart_h5_open_count()
    Restart_h5_open_count = h5_open
  End Function Restart_h5_open_count

  Module Integer Function Restart_h5_calls()
    Restart_h5_calls = h5_calls
  End Function Restart_h5_calls

  Module Integer Function Restart_h5_real_failure()
    Restart_h5_real_failure = h5_real
  End Function Restart_h5_real_failure

  Subroutine h5_status(status)
    Integer, intent(inout) :: status
    h5_calls = h5_calls + 1
    If (status < 0 .and. h5_real == 0) h5_real = h5_calls
    If (h5_fail_at > 0 .and. h5_calls == h5_fail_at) then
       status = -1
       h5_hit = .true.
    Endif
  End Subroutine h5_status

  !> @brief Check the header without allocating fields. The full decoder checks the layout later.
  Module Subroutine Restart_header_hdf5(path,record,ok)
    Character(*), intent(in) :: path
    Type(restart_record_t), intent(out) :: record
    Logical, intent(out) :: ok
#if defined(HDF5)
    Type(h5_session_t) :: s
    Integer(HID_T) :: file

    Call Open_file(s,path,.false.,file)
    If (s%ok) then
       Call Read_header(s,file,record)
       record%rng%algorithm = Small(s,file,'rng/algorithm')
    Endif
    Call Close_all(s)
    ok = s%ok
#else
    ok = .false.
#endif
  End Subroutine Restart_header_hdf5

  Module Subroutine Restart_read_hdf5(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok
    Call Read_record(path,target,record,.false.,ok)
  End Subroutine Restart_read_hdf5

  !> Configuration-only import: see Restart_import_text.
  Module Subroutine Restart_import_hdf5(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok
    Call Read_record(path,target,record,.true.,ok)
  End Subroutine Restart_import_hdf5

  Subroutine Read_record(path,target,record,import,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(in) :: import
    Logical, intent(out) :: ok
#if defined(HDF5)
    Type(restart_record_t), allocatable :: staged
    Type(h5_session_t) :: s
    Integer(HID_T) :: file
    Type(restart_target_t) :: source_target
    Logical :: attribute, link
    Integer :: ios, err, k
    Character(96) :: problem
    Integer, allocatable :: words(:)
#endif

    ok = .false.
#if defined(HDF5)
    If (.not.allocated(target%vertex_type)) return
    If (lbound(target%vertex_type,1) /= 1) return
    If (.not.Restart_extents(target,size(target%vertex_type,kind=int64),int(target%ntime,int64), &
         & target%cache_length)) return
    Allocate(staged,stat=ios)
    If (ios /= 0) return

    Call Open_file(s,path,.false.,file)
    attribute = .false.
    link = .false.
    If (s%ok) then
       Call h5aexists_f(file,"restart_version",attribute,err)
       Call Check(s,err)
    Endif
    If (s%ok) then
       Call h5lexists_f(file,"restart_version",link,err)
       Call Check(s,err)
    Endif
    ! A version marker in any form excludes the legacy reader for good.
    If (link) s%ok = .false.
    staged%encoding = RESTART_HDF5
    problem = ''
    If (s%ok) then
       If (attribute) then
          source_target = target
          Call Read_v2(s,file,source_target,import,staged)
       Else
          Call Get_seed_Len(k)
          Call Read_legacy(s,file,k,size(target%vertex_type),target%ntime,words,staged%field,staged%cache,problem)
       Endif
    Endif
    Call Close_all(s)
    If (.not.s%ok .or. problem /= '') return
    If (attribute) then
       If (import) then
          If (.not.staged%importable(target)) return
          If (allocated(staged%cache)) Deallocate(staged%cache)
          If (allocated(staged%cache_id)) Deallocate(staged%cache_id)
       Else
          If (.not.staged%valid(source_target)) return
       Endif
    Else
       ! Legacy metadata is inferred from the run, never proof of its source.
       staged%format_version = 1
       Associate(r=>staged%rng)
         r%logical_id = target%walker_id
         r%parameter_group = target%parameter_group
         r%algorithm = RNG_FORTRAN
         r%state_version = RNG_STATE_VERSION
         r%stream_version = RNG_FORTRAN_VERSION
         r%position = 0
         r%word_bits = storage_size(0)
         Call move_alloc(words,r%words)
         Allocate(character(len(compiler_version())) :: r%runtime,stat=ios)
         If (ios /= 0) return
         r%runtime(:) = compiler_version()
       End associate
       If (import) then
          If (.not.Restart_legacy_importable(staged,target)) return
       Else
          If (.not.Restart_legacy_valid(staged,target)) return
       Endif
    Endif
    ! Move the whole record: deferred lengths and nested allocations go with it.
    Call move_alloc(staged,record)
    ok = .true.
#endif
  End Subroutine Read_record

  Module Subroutine Restart_write_hdf5(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(in) :: record
    Logical, intent(out) :: ok
#if defined(HDF5)
    Type(restart_record_t), allocatable :: readback
    Type(h5_session_t) :: s
    Integer(HID_T) :: file
    Logical :: created
#endif

    ok = .false.
#if defined(HDF5)
    If (len_trim(path) == 0 .or. index(path,achar(0)) /= 0) return
    If (record%encoding /= RESTART_HDF5) return
    If (record%format_version == 1) then
       If (.not.Restart_legacy_valid(record,target)) return
       Call Legacy_write_h5(path,record%rng%words,record%field,record%cache,created,ok)
    Else
       If (.not.record%valid(target)) return
       Call Open_file(s,path,.true.,file)
       If (s%ok) Call Write_v2(s,file,record)
       Call Flush_file(s,file)
       Call Close_all(s)
       ok = s%ok
    Endif
    If (.not.ok) return
    Call Restart_read_hdf5(path,target,readback,ok)
    If (ok) ok = Restart_matches(record,readback)
#endif
  End Subroutine Restart_write_hdf5

  ! Production legacy reader. Values are checked by the caller (Fields_test), a cache of any length
  ! and a nonfinite cache value keep their existing meaning there.
  Module Subroutine Legacy_decode_h5(path,n_words,n_op,n_time,words,field,cache,problem)
    Character(*), intent(in) :: path
    Integer, intent(in) :: n_words, n_op, n_time
    Integer, allocatable, intent(out) :: words(:)
    Complex(Kind=Kind(0.d0)), allocatable, intent(out) :: field(:,:)
    Real(Kind=Kind(0.d0)), allocatable, intent(out) :: cache(:)
    Character(*), intent(out) :: problem
#if defined(HDF5)
    Type(h5_session_t) :: s
    Integer(HID_T) :: file
    Logical :: attribute, link, group
    Integer :: err

    problem = ''
    Call Open_file(s,path,.false.,file)
    If (.not.s%ok) problem = 'cannot be opened as an HDF5 file'
    attribute = .false.
    link = .false.
    group = .false.
    If (s%ok) then
       Call h5aexists_f(file,"restart_version",attribute,err)
       Call Check(s,err)
    Endif
    If (s%ok) then
       Call h5lexists_f(file,"restart_version",link,err)
       Call Check(s,err)
    Endif
    If (s%ok) then
       Call h5lexists_f(file,"rng",group,err)
       Call Check(s,err)
    Endif
    ! Never interpret a versioned or ambiguous record as a legacy restart.
    If (attribute .or. link .or. group) then
       problem = 'unsupported versioned checkpoint metadata'
    Else If (s%ok) then
       Call Read_legacy(s,file,n_words,n_op,n_time,words,field,cache,problem)
    Endif
    Call Close_all(s)
    If (problem == '' .and. .not.s%ok) problem = 'cannot be read'
#else
    problem = 'needs a build with HDF5'
#endif
  End Subroutine Legacy_decode_h5

  ! Write an unused path with the datasets of the legacy format, then read it back and compare every
  ! bit. created says whether the file at path is ours to delete.
  Module Subroutine Legacy_write_h5(path,words,field,cache,created,ok)
    Character(*), intent(in) :: path
    Integer, intent(in) :: words(:)
    Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
    Real(Kind=Kind(0.d0)), intent(in), optional :: cache(:)
    Logical, intent(out) :: created, ok
#if defined(HDF5)
    Type(h5_session_t) :: s
    Integer(HID_T) :: file, space, crp, dset
    Integer(HSIZE_T) :: dims(3), dims1(1)
    Complex(Kind=Kind(0.d0)), allocatable, target :: f_tmp(:,:)
    Type(C_PTR) :: ptr
    Integer :: err, ios
    Integer, allocatable :: back_words(:)
    Complex(Kind=Kind(0.d0)), allocatable :: back_field(:,:)
    Real(Kind=Kind(0.d0)), allocatable :: back_cache(:)
    Character(96) :: problem
    Integer :: i, j
    Logical :: existed, exists
#endif

    created = .false.
    ok = .false.
#if defined(HDF5)
    ! A create can fail after it made the file (full disk). The name was free before, so it is ours.
    Inquire(file=path,exist=existed)
    Call Open_file(s,path,.true.,file)
    Inquire(file=path,exist=exists)
    created = exists .and. .not.existed
    If (s%ok) then
       dims1(1) = size(words)
       Call h5ltmake_dataset_int_f(file,"seed",1,dims1,words,err)
       Call Check(s,err)
    Endif
    ! ALF omits configuration when there are no fields.
    If (s%ok .and. size(field) > 0) then
       dims = [2_HSIZE_T, size(field,1,kind=HSIZE_T), size(field,2,kind=HSIZE_T)]
       Allocate(f_tmp(size(field,1),size(field,2)),stat=ios)
       If (ios /= 0) s%ok = .false.
       If (s%ok) then
          f_tmp(:,:) = field(:,:)
          Call h5screate_simple_f(3,dims,space,err)
          Call Push(s,space,id_space,err)
       Endif
       If (s%ok) then
          Call h5pcreate_f(H5P_DATASET_CREATE_F,crp,err)
          Call Push(s,crp,id_plist,err)
       Endif
       If (s%ok) then
          Call h5pset_chunk_f(crp,3,dims,err)
          Call Check(s,err)
       Endif
#if defined HDF5_ZLIB
       If (s%ok) then
          Call h5pset_deflate_f(crp,HDF5_ZLIB,err)
          Call Check(s,err)
       Endif
#endif
       If (s%ok) then
          Call h5dcreate_f(file,"configuration",H5T_NATIVE_DOUBLE,space,dset,err,crp)
          Call Push(s,dset,id_dset,err)
       Endif
       If (s%ok) then
          ptr = C_LOC(f_tmp(1,1))
          Call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,ptr,err)
          Call Check(s,err)
          Call Release(s)
          Call Release(s)
          Call Release(s)
       Endif
    Endif
    If (s%ok .and. present(cache)) then
       dims1(1) = size(cache)
       Call h5ltmake_dataset_double_f(file,"restart_cache",1,dims1,cache,err)
       Call Check(s,err)
    Endif
    Call Flush_file(s,file)
    Call Close_all(s)
    If (.not.s%ok) return

    Call Legacy_decode_h5(path,size(words),size(field,1),size(field,2),back_words,back_field,back_cache,problem)
    If (problem /= '') return
    If (any(back_words /= words)) return
    Do j = 1, size(field,2)
       Do i = 1, size(field,1)
          If (transfer(real(field(i,j)),0_int64) /= transfer(real(back_field(i,j)),0_int64)) return
          If (transfer(aimag(field(i,j)),0_int64) /= transfer(aimag(back_field(i,j)),0_int64)) return
       Enddo
    Enddo
    If (allocated(back_cache) .neqv. present(cache)) return
    If (present(cache)) then
       If (size(back_cache) /= size(cache)) return
       Do i = 1, size(cache)
          If (transfer(cache(i),0_int64) /= transfer(back_cache(i),0_int64)) return
       Enddo
    Endif
    ok = .true.
#endif
  End Subroutine Legacy_write_h5

#if defined(HDF5)
!--------------------------------------------------------------------
! Status and identifier stack
!--------------------------------------------------------------------
  Subroutine Check(s,err)
    Type(h5_session_t), intent(inout) :: s
    Integer, intent(inout) :: err
    Call h5_status(err)
    If (err < 0) s%ok = .false.
  End Subroutine Check

  ! Register a new identifier before looking at its status: an injected failure must not leak it.
  Subroutine Push(s,id,kind,err)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: id
    Integer, intent(in) :: kind
    Integer, intent(inout) :: err
    If (err >= 0) then
       s%n = s%n + 1
       s%id(s%n) = id
       s%kind(s%n) = kind
       h5_open = h5_open + 1
    Endif
    Call Check(s,err)
  End Subroutine Push

  Subroutine Release(s)
    Type(h5_session_t), intent(inout) :: s
    Integer :: err
    If (s%n == 0) return
    Select case (s%kind(s%n))
    Case (id_file)
       Call h5fclose_f(s%id(s%n),err)
    Case (id_plist)
       Call h5pclose_f(s%id(s%n),err)
    Case (id_dset)
       Call h5dclose_f(s%id(s%n),err)
    Case (id_space)
       Call h5sclose_f(s%id(s%n),err)
    Case (id_type)
       Call h5tclose_f(s%id(s%n),err)
    Case (id_attr)
       Call h5aclose_f(s%id(s%n),err)
    Case (id_group)
       Call h5gclose_f(s%id(s%n),err)
    Case default
       Call h5oclose_f(s%id(s%n),err)
    End select
    If (err >= 0) h5_open = h5_open - 1
    s%n = s%n - 1
    Call Check(s,err)
  End Subroutine Release

  Subroutine Close_all(s)
    Type(h5_session_t), intent(inout) :: s
    Do while (s%n > 0)
       Call Release(s)
    Enddo
  End Subroutine Close_all

  ! Create (exclusively) or open read-only. Semi close degree: closing the file fails while anything
  ! in it is still open.
  Subroutine Open_file(s,path,create,file)
    Type(h5_session_t), intent(inout) :: s
    Character(*), intent(in) :: path
    Logical, intent(in) :: create
    Integer(HID_T), intent(out) :: file
    Integer(HID_T) :: fapl
    Integer :: err

    file = -1
    Call h5open_f(err)
    Call Check(s,err)
    If (.not.s%ok) return
    Call h5pcreate_f(H5P_FILE_ACCESS_F,fapl,err)
    Call Push(s,fapl,id_plist,err)
    If (.not.s%ok) return
    Call h5pset_fclose_degree_f(fapl,H5F_CLOSE_SEMI_F,err)
    Call Check(s,err)
    If (.not.s%ok) return
    If (create) then
       Call h5fcreate_f(path,H5F_ACC_EXCL_F,file,err,access_prp=fapl)
    Else
       Call h5fopen_f(path,H5F_ACC_RDONLY_F,file,err,access_prp=fapl)
    Endif
    Call Push(s,file,id_file,err)
  End Subroutine Open_file

  Subroutine Flush_file(s,file)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Integer :: err
    If (.not.s%ok) return
    Call h5fflush_f(file,H5F_SCOPE_LOCAL_F,err)
    Call Check(s,err)
  End Subroutine Flush_file

!--------------------------------------------------------------------
! Reading: structure
!--------------------------------------------------------------------
  Subroutine Attribute_count(s,id,expected)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: id
    Integer, intent(in) :: expected
    Integer :: n, err
    If (.not.s%ok) return
    n = -1
    Call h5aget_num_attrs_f(id,n,err)
    Call Check(s,err)
    If (n /= expected) s%ok = .false.
  End Subroutine Attribute_count

  Logical Function Has_link(s,loc,name)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc
    Character(*), intent(in) :: name
    Integer :: err
    Has_link = .false.
    If (.not.s%ok) return
    Call h5lexists_f(loc,trim(name),Has_link,err)
    Call Check(s,err)
    If (.not.s%ok) Has_link = .false.
  End Function Has_link

  Integer Function Link_count(s,loc)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc
    Integer :: storage, max_order, err
    Link_count = -1
    If (.not.s%ok) return
    Call h5gget_info_f(loc,storage,Link_count,max_order,err)
    Call Check(s,err)
  End Function Link_count

  Subroutine File_name(s,id,name,length)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: id
    Character(*), intent(out) :: name
    Integer(SIZE_T), intent(out) :: length
    Integer :: err
    name = ''
    length = -1
    If (.not.s%ok) return
    Call h5fget_name_f(id,name,length,err)
    Call Check(s,err)
    If (length > len(name)) s%ok = .false.
  End Subroutine File_name

  ! With an exact set of link names in every group, each object of the file sits under one of these
  ! names. A soft link or a second hard link then repeats the address of another member, a dangling
  ! link does not open and an external link reports another file. names(1) is the root ".".
  Subroutine Own_objects(s,file,names)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(name_len), intent(in) :: names(:)
    Integer(int64), target :: ref
    Integer(int64) :: address(size(names))
    Integer(HID_T) :: object
    Integer(SIZE_T) :: n_own, n_other
    Character(4096) :: own, other
    Type(C_PTR) :: ptr
    Integer :: i, err

    address = -1
    Call File_name(s,file,own,n_own)
    Do i = 1, size(names)
       If (.not.s%ok) return
       ref = -1
       ptr = C_LOC(ref)
       Call h5rcreate_f(file,trim(names(i)),H5R_OBJECT_F,ptr,err)
       Call Check(s,err)
       If (.not.s%ok) return
       address(i) = ref
       If (any(address(1:i-1) == ref)) s%ok = .false.
       If (.not.s%ok) return
       Call h5oopen_f(file,trim(names(i)),object,err)
       Call Push(s,object,id_object,err)
       If (.not.s%ok) return
       Call File_name(s,object,other,n_other)
       If (n_other /= n_own .or. other /= own) s%ok = .false.
       Call Release(s)
    Enddo
  End Subroutine Own_objects

!--------------------------------------------------------------------
! Reading: datasets
!--------------------------------------------------------------------
  ! rank and extents of an open dataspace; rank -1 on failure, 0 for a scalar. A null space fails.
  Subroutine Extents(s,space,rank,dims)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: space
    Integer, intent(out) :: rank
    Integer(HSIZE_T), intent(out) :: dims(3)
    Integer(HSIZE_T) :: maxdims(3)
    Integer :: space_class, err, got

    rank = -1
    dims = 0
    If (.not.s%ok) return
    Call h5sget_simple_extent_type_f(space,space_class,err)
    Call Check(s,err)
    If (.not.s%ok) return
    If (space_class == H5S_SCALAR_F) then
       rank = 0
    Else If (space_class == H5S_SIMPLE_F) then
       Call h5sget_simple_extent_ndims_f(space,got,err)
       Call Check(s,err)
       If (.not.s%ok) return
       If (got < 1 .or. got > 3) then
          s%ok = .false.
          return
       Endif
       ! hdferr returns the rank here, a negative value on failure.
       Call h5sget_simple_extent_dims_f(space,dims(1:got),maxdims(1:got),err)
       err = min(err,0)
       Call Check(s,err)
       rank = got
    Else
       s%ok = .false.
    Endif
  End Subroutine Extents

  ! Stored data must live in this file: written (if there is any), not external, not virtual.
  Subroutine Stored_here(s,dset,dims)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: dset
    Integer(HSIZE_T), intent(in) :: dims(:)
    Integer(HID_T) :: plist
    Integer(HSIZE_T) :: chunk(3)
    Integer :: status, external, layout, rank, err
    Logical :: one_piece

    If (.not.s%ok) return
    Call h5dget_create_plist_f(dset,plist,err)
    Call Push(s,plist,id_plist,err)
    If (.not.s%ok) return
    external = -1
    Call h5pget_external_count_f(plist,external,err)
    Call Check(s,err)
    If (external /= 0) s%ok = .false.
    If (.not.s%ok) return
    Call h5pget_layout_f(plist,layout,err)
    Call Check(s,err)
    If (layout == H5D_VIRTUAL_F) s%ok = .false.
    If (.not.s%ok) return
    one_piece = .true.
    rank = size(dims)
    If (layout == H5D_CHUNKED_F .and. rank > 0) then
       chunk = 0
       ! hdferr returns the chunk rank here, a negative value on failure.
       Call h5pget_chunk_f(plist,rank,chunk(1:rank),err)
       err = min(err,0)
       Call Check(s,err)
       one_piece = all(chunk(1:rank) >= dims)
    Endif
    Call Release(s)
    If (.not.s%ok) return
    If (product(dims) > 0) then
       status = -1
       Call h5dget_space_status_f(dset,status,err)
       Call Check(s,err)
       If (.not.Restart_h5_written(status,one_piece,product(dims))) s%ok = .false.
    Endif
  End Subroutine Stored_here

  ! Open a version 2 dataset: no attributes, the exact stored type and extents (size(want)==0: scalar).
  ! It stays on the stack; the caller reads and releases it.
  Subroutine Open_exact(s,file,name,ftype,want,dset)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file, ftype
    Character(*), intent(in) :: name
    Integer(HSIZE_T), intent(in) :: want(:)
    Integer(HID_T), intent(out) :: dset
    Integer(HID_T) :: stored, space
    Integer(HSIZE_T) :: dims(3)
    Integer :: rank, err
    Logical :: equal

    dset = -1
    If (.not.s%ok) return
    Call h5dopen_f(file,name,dset,err)
    Call Push(s,dset,id_dset,err)
    Call Attribute_count(s,dset,0)
    If (.not.s%ok) return
    Call h5dget_type_f(dset,stored,err)
    Call Push(s,stored,id_type,err)
    If (.not.s%ok) return
    Call h5tequal_f(stored,ftype,equal,err)
    Call Check(s,err)
    If (s%ok) s%ok = equal
    Call Release(s)
    If (.not.s%ok) return
    Call h5dget_space_f(dset,space,err)
    Call Push(s,space,id_space,err)
    Call Extents(s,space,rank,dims)
    Call Release(s)
    If (.not.s%ok) return
    If (rank /= size(want)) then
       s%ok = .false.
    Else If (rank > 0) then
       If (any(dims(1:rank) /= want)) s%ok = .false.
    Endif
    Call Stored_here(s,dset,want)
  End Subroutine Open_exact

  Subroutine Read_data(s,dset,mtype,ptr)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: dset, mtype
    Type(C_PTR), intent(in) :: ptr
    Type(C_PTR) :: buf
    Integer :: err
    If (.not.s%ok) return
    buf = ptr
    Call h5dread_f(dset,mtype,buf,err)
    Call Check(s,err)
  End Subroutine Read_data

  Subroutine Read_ints(s,file,name,values)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer(int64), intent(out), target :: values(:)
    Integer(HID_T) :: dset
    values = -1
    Call Open_exact(s,file,name,H5T_STD_I64LE,[size(values,kind=HSIZE_T)],dset)
    If (.not.s%ok) return
    Call Read_data(s,dset,h5kind_to_type(int64,H5_INTEGER_KIND),C_LOC(values(1)))
    Call Release(s)
  End Subroutine Read_ints

  Integer(int64) Function Number(s,file,name)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer(int64), target :: value
    Integer(HSIZE_T) :: scalar(0)
    Integer(HID_T) :: dset
    Number = -1
    Call Open_exact(s,file,name,H5T_STD_I64LE,scalar,dset)
    If (.not.s%ok) return
    value = -1
    Call Read_data(s,dset,h5kind_to_type(int64,H5_INTEGER_KIND),C_LOC(value))
    Call Release(s)
    If (s%ok) Number = value
  End Function Number

  ! A value that must fit a nonnegative default integer.
  Integer Function Small(s,file,name)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer(int64) :: value
    Small = -1
    value = Number(s,file,name)
    If (value < 0 .or. value > huge(0)) s%ok = .false.
    If (s%ok) Small = int(value)
  End Function Small

  ! Exact identity bytes; the length must equal the expected one before anything is allocated.
  ! The memory type equals the stored one: a signed type would clip bytes above 127.
  Subroutine Read_bytes(s,file,name,length,text)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer, intent(in) :: length
    Character(:), allocatable, intent(out) :: text
    Integer(int8), allocatable, target :: raw(:)
    Integer(HID_T) :: dset
    Integer :: i, ios

    Call Open_exact(s,file,name,H5T_STD_U8LE,[int(length,HSIZE_T)],dset)
    If (.not.s%ok) return
    Allocate(raw(length),stat=ios)
    If (ios == 0) Allocate(character(length) :: text,stat=ios)
    If (ios /= 0) then
       s%ok = .false.
    Else If (length > 0) then
       Call Read_data(s,dset,H5T_STD_U8LE,C_LOC(raw(1)))
       Do i = 1, length
          text(i:i) = achar(iand(int(raw(i)),255))
       Enddo
    Endif
    Call Release(s)
  End Subroutine Read_bytes

  Subroutine Read_header(s,file,record)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Type(restart_record_t), intent(inout) :: record
    record%rng%logical_id = Small(s,file,'walker_id')
    record%rng%parameter_group = Small(s,file,'parameter_group')
    record%generation = Number(s,file,'generation')
    record%bins = Number(s,file,'bins')
    record%sweeps = Number(s,file,'sweeps')
    record%equal_count = Number(s,file,'equal_count')
    record%tau_count = Number(s,file,'tau_count')
  End Subroutine Read_header

  Subroutine Read_v2(s,file,target,import,record)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Type(restart_target_t), intent(inout) :: target
    Logical, intent(in) :: import
    Integer :: length
    Integer(int64) :: count
    Type(restart_record_t), intent(inout) :: record
    Character(name_len), parameter :: common(13) = [Character(name_len) :: 'walker_id', 'parameter_group', &
         & 'generation', 'bins', 'sweeps', 'equal_count', 'tau_count', 'n_op', 'n_time', 'cache_length', &
         & 'model_id', 'configuration', 'rng']
    Character(name_len), parameter :: stream(4) = [Character(name_len) :: 'rng/algorithm', 'rng/state_version', &
         & 'rng/stream_version', 'rng/position']
    Character(name_len), allocatable :: root(:), rng(:), all(:)
    Integer(HID_T) :: attr, stored, space, group, dset
    Integer(HSIZE_T) :: dims(3), scalar(0)
    Integer(int64) :: n_op, n_time, cache_length
    Logical :: with_cache
    Integer(int64), target :: version
    Integer(int64), allocatable :: words(:)
    Integer(int64) :: key(2), counter(4)
    Real(Kind=Kind(0.d0)), allocatable, target :: pairs(:,:,:), cache(:)
    Real(Kind=Kind(0.d0)), target :: spare
    Type(C_PTR) :: ptr
    Integer :: rank, err, i, k, flag, ios
    Logical :: equal

    ! The version: one scalar I64LE root attribute equal to 2.
    Call Attribute_count(s,file,1)
    If (.not.s%ok) return
    Call h5aopen_f(file,"restart_version",attr,err)
    Call Push(s,attr,id_attr,err)
    If (.not.s%ok) return
    Call h5aget_type_f(attr,stored,err)
    Call Push(s,stored,id_type,err)
    If (.not.s%ok) return
    Call h5tequal_f(stored,H5T_STD_I64LE,equal,err)
    Call Check(s,err)
    If (s%ok) s%ok = equal
    Call Release(s)
    If (.not.s%ok) return
    Call h5aget_space_f(attr,space,err)
    Call Push(s,space,id_space,err)
    Call Extents(s,space,rank,dims)
    Call Release(s)
    If (rank /= 0) s%ok = .false.
    If (.not.s%ok) return
    version = -1
    ptr = C_LOC(version)
    Call h5aread_f(attr,h5kind_to_type(int64,H5_INTEGER_KIND),ptr,err)
    Call Check(s,err)
    Call Release(s)
    If (version /= RESTART_VERSION) s%ok = .false.
    If (.not.s%ok) return
    record%format_version = RESTART_VERSION

    ! Exact members of the root, then of the rng group.
    root = common
    ! An import takes the members the file has: its cache is checked and dropped.
    with_cache = target%cache_length > 0
    If (import .or. associated(target%source_layout)) with_cache = Has_link(s,file,'restart_cache')
    If (with_cache) root = [Character(name_len) :: root, 'cache_id', 'restart_cache']
    If (Link_count(s,file) /= size(root)) s%ok = .false.
    Do i = 1, size(root)
       If (.not.Has_link(s,file,root(i))) s%ok = .false.
    Enddo
    If (.not.s%ok) return
    Call h5gopen_f(file,"rng",group,err)
    Call Push(s,group,id_group,err)
    Call Attribute_count(s,group,0)
    If (.not.Has_link(s,file,'rng/algorithm')) s%ok = .false.
    record%rng%algorithm = Small(s,file,'rng/algorithm')
    If (.not.s%ok) return
    Select case (record%rng%algorithm)
    Case (RNG_PHILOX)
       rng = [Character(name_len) :: stream, 'rng/rounds', 'rng/key', 'rng/counter', 'rng/p', 'rng/has_spare', 'rng/spare']
    Case (RNG_FORTRAN)
       rng = [Character(name_len) :: stream, 'rng/runtime', 'rng/word_bits', 'rng/word_count', 'rng/words']
    Case default
       s%ok = .false.
       return
    End select
    If (Link_count(s,group) /= size(rng)) s%ok = .false.
    Do i = 1, size(rng)
       If (.not.Has_link(s,file,rng(i))) s%ok = .false.
    Enddo
    Call Release(s)
    all = [Character(name_len) :: '.', root, rng]
    Call Own_objects(s,file,all)

    Call Read_header(s,file,record)

    ! Stored extents against the target before they size anything.
    n_op = Number(s,file,'n_op')
    n_time = Number(s,file,'n_time')
    cache_length = Number(s,file,'cache_length')
    If (.not.s%ok) return
    ! An import drops the cache, so the file may hold any length.
    If (import .or. associated(target%source_layout)) then
       length = Stored_length(s,file,'model_id')
    Else
       length = Expected_length(s,target%model_id)
    Endif
    Call Read_bytes(s,file,'model_id',length,record%model_id)
    If (.not.s%ok) return
    If (import) then
       target%cache_length = cache_length
    Else
       Call target%resolve_model(record%model_id,s%ok)
       If (.not.s%ok) return
    Endif
    If ((cache_length>0) .neqv. with_cache) s%ok = .false.
    If (.not.Restart_extents(target,n_op,n_time,cache_length)) then
       s%ok = .false.
       return
    Endif
    Call Open_exact(s,file,'configuration',H5T_IEEE_F64LE, &
         & [2_HSIZE_T,int(n_op,HSIZE_T),int(n_time,HSIZE_T)],dset)
    If (.not.s%ok) return
    Allocate(pairs(2,n_op,n_time),record%field(n_op,n_time),stat=ios)
    If (ios /= 0) then
       s%ok = .false.
       return
    Endif
    If (n_op > 0) Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(pairs(1,1,1)))
    Call Release(s)
    If (.not.s%ok) return
    record%field(:,:) = cmplx(pairs(1,:,:),pairs(2,:,:),kind(0.d0))
    If (cache_length > 0) then
       If (import) then
          length = Stored_length(s,file,'cache_id')
       Else
          length = Expected_length(s,target%cache_id)
       Endif
       Call Read_bytes(s,file,'cache_id',length,record%cache_id)
       Call Open_exact(s,file,'restart_cache',H5T_IEEE_F64LE,[int(cache_length,HSIZE_T)],dset)
       If (.not.s%ok) return
       Allocate(cache(cache_length),stat=ios)
       If (ios /= 0) then
          s%ok = .false.
          return
       Endif
       Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(cache(1)))
       Call Release(s)
       Call move_alloc(cache,record%cache)
    Endif

    record%rng%state_version = Small(s,file,'rng/state_version')
    record%rng%stream_version = Small(s,file,'rng/stream_version')
    record%rng%position = Number(s,file,'rng/position')
    If (.not.s%ok) return
    If (record%rng%algorithm == RNG_PHILOX) then
       Allocate(record%rng%philox,stat=ios)
       If (ios /= 0) then
          s%ok = .false.
          return
       Endif
       Associate(p=>record%rng%philox)
         p%rounds = Small(s,file,'rng/rounds')
         Call Read_ints(s,file,'rng/key',key)
         Call Read_ints(s,file,'rng/counter',counter)
         p%key = key
         p%counter = counter
         p%p = Small(s,file,'rng/p')
         flag = Small(s,file,'rng/has_spare')
         If (flag /= 0 .and. flag /= 1) s%ok = .false.
         p%has_spare = flag == 1
         Call Open_exact(s,file,'rng/spare',H5T_IEEE_F64LE,scalar,dset)
         If (.not.s%ok) return
         Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(spare))
         Call Release(s)
         If (s%ok) p%spare = spare
       End associate
    Else
       length = len(compiler_version())
       If (import) length = Stored_length(s,file,'rng/runtime')
       Call Read_bytes(s,file,'rng/runtime',length,record%rng%runtime)
       record%rng%word_bits = Small(s,file,'rng/word_bits')
       Call Get_seed_Len(k)
       count = Number(s,file,'rng/word_count')
       If (import) then
          k = 0
          If (count >= 1 .and. count <= 1024) k = int(count)
          If (k == 0) s%ok = .false.
       Else If (count /= k) then
          s%ok = .false.
       Endif
       If (.not.s%ok) return
       Allocate(words(k),record%rng%words(k),stat=ios)
       If (ios /= 0) then
          s%ok = .false.
          return
       Endif
       Call Read_ints(s,file,'rng/words',words)
       If (.not.s%ok) return
       If (any(words < -int(huge(0),int64)-1 .or. words > huge(0))) s%ok = .false.
       If (s%ok) record%rng%words(:) = int(words)
    Endif
  End Subroutine Read_v2

  ! Length of a stored byte string, for an import. Open_exact checks type and layout afterwards.
  Integer Function Stored_length(s,file,name)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer(HID_T) :: dset, space
    Integer(HSIZE_T) :: dims(3)
    Integer :: rank, err

    Stored_length = 0
    If (.not.s%ok) return
    Call h5dopen_f(file,name,dset,err)
    Call Push(s,dset,id_dset,err)
    If (.not.s%ok) return
    Call h5dget_space_f(dset,space,err)
    Call Push(s,space,id_space,err)
    Call Extents(s,space,rank,dims)
    Call Release(s)
    Call Release(s)
    If (.not.s%ok) return
    If (rank /= 1) then
       s%ok = .false.
    Else If (dims(1) < 1 .or. dims(1) > 2_HSIZE_T**24) then
       s%ok = .false.
    Else
       Stored_length = int(dims(1))
    Endif
  End Function Stored_length

  Integer Function Expected_length(s,text)
    Type(h5_session_t), intent(inout) :: s
    Character(:), allocatable, intent(in) :: text
    Expected_length = 0
    If (allocated(text)) Expected_length = len(text)
    If (Expected_length == 0) s%ok = .false.
  End Function Expected_length

  ! Open a legacy dataset of the given class. It stays on the stack.
  Subroutine Open_legacy(s,file,name,dset,rank,dims,type_class,bytes,unsigned,problem)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: name
    Integer(HID_T), intent(out) :: dset
    Integer, intent(out) :: rank, type_class
    Integer(HSIZE_T), intent(out) :: dims(3)
    Integer(SIZE_T), intent(out) :: bytes
    Logical, intent(out) :: unsigned
    Character(*), intent(inout) :: problem
    Integer(HID_T) :: stored, space
    Integer :: err, sign

    dset = -1
    rank = -1
    type_class = -1
    dims = 0
    bytes = 0
    unsigned = .false.
    If (.not.s%ok) return
    Call h5dopen_f(file,name,dset,err)
    Call Push(s,dset,id_dset,err)
    Call Attribute_count(s,dset,0)
    If (.not.s%ok) then
       problem = "dataset '"//name//"' cannot be opened or has attributes"
       return
    Endif
    Call h5dget_type_f(dset,stored,err)
    Call Push(s,stored,id_type,err)
    If (.not.s%ok) return
    Call h5tget_class_f(stored,type_class,err)
    Call Check(s,err)
    If (s%ok) then
       Call h5tget_size_f(stored,bytes,err)
       Call Check(s,err)
    Endif
    If (s%ok .and. type_class == H5T_INTEGER_F) then
       Call h5tget_sign_f(stored,sign,err)
       Call Check(s,err)
       unsigned = sign == H5T_SGN_NONE_F
    Endif
    Call Release(s)
    If (.not.s%ok) return
    Call h5dget_space_f(dset,space,err)
    Call Push(s,space,id_space,err)
    Call Extents(s,space,rank,dims)
    Call Release(s)
    If (.not.s%ok) problem = "dataset '"//name//"' has an unexpected shape"
  End Subroutine Open_legacy

  ! The legacy structure: seed, configuration (absent without fields) and an optional restart_cache,
  ! nothing else. Kept leniencies: rank-two real configurations, omitted configuration without fields,
  ! any signed or byte order of the seed that fits, and a seed of the length the caller asks for.
  Subroutine Read_legacy(s,file,n_words,n_op,n_time,words,field,cache,problem)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Integer, intent(in) :: n_words, n_op, n_time
    Integer, allocatable, intent(out) :: words(:)
    Complex(Kind=Kind(0.d0)), allocatable, intent(inout) :: field(:,:)
    Real(Kind=Kind(0.d0)), allocatable, intent(inout) :: cache(:)
    Character(*), intent(inout) :: problem
    Character(name_len) :: names(4)
    Integer(HID_T) :: dset
    Integer(HSIZE_T) :: dims(3), elements
    Integer(SIZE_T) :: bytes
    Integer(int64), allocatable, target :: wide(:)
    Real(Kind=Kind(0.d0)), allocatable, target :: real_field(:,:)
    Complex(Kind=Kind(0.d0)), allocatable, target :: complex_field(:,:)
    Real(Kind=Kind(0.d0)), allocatable, target :: values(:)
    Integer :: rank, type_class, n, ios
    Logical :: unsigned, has_seed, has_field, has_cache

    Call Attribute_count(s,file,0)
    If (.not.s%ok) problem = 'has unexpected attributes or contents'
    has_seed = Has_link(s,file,'seed')
    has_field = Has_link(s,file,'configuration')
    has_cache = Has_link(s,file,'restart_cache')
    If (s%ok .and. .not.has_seed) then
       problem = "has no dataset 'seed'"
       s%ok = .false.
    Endif
    If (s%ok .and. .not.has_field .and. int(n_op,int64)*n_time /= 0) then
       problem = "has no dataset 'configuration'"
       s%ok = .false.
    Endif
    n = 1
    names(1) = '.'
    If (has_seed) then
       n = n + 1
       names(n) = 'seed'
    Endif
    If (has_field) then
       n = n + 1
       names(n) = 'configuration'
    Endif
    If (has_cache) then
       n = n + 1
       names(n) = 'restart_cache'
    Endif
    If (s%ok) then
       If (Link_count(s,file) /= n - 1) s%ok = .false.
       Call Own_objects(s,file,names(1:n))
       If (.not.s%ok) problem = 'has unexpected contents or links'
    Endif

    Call Open_legacy(s,file,'seed',dset,rank,dims,type_class,bytes,unsigned,problem)
    If (.not.s%ok) return
    If (rank /= 1 .or. dims(1) /= int(n_words,HSIZE_T)) then
       problem = "dataset 'seed' does not hold the seed"
    ! HDF5 silently rounds reals and saturates integers on overflow: stage the words in int64.
    ! Unsigned 64-bit data of the other byte order can arrive negative instead of overflowing.
    Else If (type_class /= H5T_INTEGER_F .or. bytes > 8) then
       problem = "dataset 'seed' must hold native signed integers"
    Endif
    If (problem /= '') then
       s%ok = .false.
       return
    Endif
    Allocate(wide(n_words),words(n_words),stat=ios)
    If (ios /= 0) then
       s%ok = .false.
       return
    Endif
    Call Stored_here(s,dset,dims(1:1))
    If (n_words > 0) Call Read_data(s,dset,h5kind_to_type(int64,H5_INTEGER_KIND),C_LOC(wide(1)))
    Call Release(s)
    If (.not.s%ok) then
       problem = "dataset 'seed' cannot be read"
       return
    Endif
    If ((unsigned .and. any(wide < 0)) .or. any(wide > huge(0) .or. wide < -int(huge(0),int64)-1)) then
       problem = "dataset 'seed' must hold native signed integers"
       s%ok = .false.
       return
    Endif
    words(:) = int(wide)

    Allocate(field(n_op,n_time),stat=ios)
    If (ios /= 0) then
       s%ok = .false.
       return
    Endif
    field(:,:) = (0.d0,0.d0)
    If (has_field) then
       Call Open_legacy(s,file,'configuration',dset,rank,dims,type_class,bytes,unsigned,problem)
       If (.not.s%ok) return
       If (type_class /= H5T_FLOAT_F .or. bytes /= 8) then
          problem = "dataset 'configuration' must hold binary64 numbers"
       Else If (rank == 2) then
          If (any(dims(1:2) /= [int(n_op,HSIZE_T),int(n_time,HSIZE_T)])) &
               & problem = "dataset 'configuration' does not fit the fields"
       Else If (rank == 3) then
          If (any(dims /= [2_HSIZE_T,int(n_op,HSIZE_T),int(n_time,HSIZE_T)])) &
               & problem = "dataset 'configuration' does not fit the fields"
       Else
          problem = "dataset 'configuration' does not fit the fields"
       Endif
       If (problem /= '') then
          s%ok = .false.
          return
       Endif
       elements = product(dims(1:rank))
       Call Stored_here(s,dset,dims(1:rank))
       ! No C address is formed for an empty array.
       If (s%ok .and. elements > 0) then
          If (rank == 2) then
             Allocate(real_field(n_op,n_time),stat=ios)
             If (ios /= 0) then
                s%ok = .false.
                return
             Endif
             Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(real_field(1,1)))
             If (s%ok) field(:,:) = real_field(:,:)
          Else
             Allocate(complex_field(n_op,n_time),stat=ios)
             If (ios /= 0) then
                s%ok = .false.
                return
             Endif
             Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(complex_field(1,1)))
             If (s%ok) field(:,:) = complex_field(:,:)
          Endif
       Endif
       Call Release(s)
       If (.not.s%ok) then
          problem = "dataset 'configuration' cannot be read"
          return
       Endif
    Endif

    If (.not.has_cache) return
    Call Open_legacy(s,file,'restart_cache',dset,rank,dims,type_class,bytes,unsigned,problem)
    If (.not.s%ok) return
    If (type_class /= H5T_FLOAT_F .or. bytes /= 8 .or. rank /= 1 .or. dims(1) >= huge(0)) then
       problem = "dataset 'restart_cache' has an unexpected shape or type"
       s%ok = .false.
       return
    Endif
    Call Stored_here(s,dset,dims(1:1))
    If (.not.s%ok) then
       problem = "dataset 'restart_cache' cannot be read"
       return
    Endif
    Allocate(values(dims(1)),stat=ios)
    If (ios /= 0) then
       s%ok = .false.
       return
    Endif
    If (size(values) > 0) Call Read_data(s,dset,H5T_NATIVE_DOUBLE,C_LOC(values(1)))
    Call Release(s)
    If (s%ok) then
       Call move_alloc(values,cache)
    Else
       problem = "dataset 'restart_cache' cannot be read"
    Endif
  End Subroutine Read_legacy

!--------------------------------------------------------------------
! Writing version 2
!--------------------------------------------------------------------
  ! One contiguous dataset; size(dims)==0 is a scalar. Nothing is written into an empty one.
  Subroutine Put(s,loc,name,ftype,mtype,dims,ptr)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc, ftype, mtype
    Character(*), intent(in) :: name
    Integer(HSIZE_T), intent(in) :: dims(:)
    Type(C_PTR), intent(in) :: ptr
    Integer(HID_T) :: space, dset
    Type(C_PTR) :: buf
    Integer :: err

    If (.not.s%ok) return
    If (size(dims) == 0) then
       Call h5screate_f(H5S_SCALAR_F,space,err)
    Else
       Call h5screate_simple_f(size(dims),dims,space,err)
    Endif
    Call Push(s,space,id_space,err)
    If (.not.s%ok) return
    Call h5dcreate_f(loc,name,ftype,space,dset,err)
    Call Push(s,dset,id_dset,err)
    If (.not.s%ok) return
    If (product(dims) > 0) then
       buf = ptr
       Call h5dwrite_f(dset,mtype,buf,err)
       Call Check(s,err)
    Endif
    Call Release(s)
    Call Release(s)
  End Subroutine Put

  Subroutine Put_ints(s,loc,name,values)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc
    Character(*), intent(in) :: name
    Integer(int64), intent(in) :: values(:)
    Integer(int64), target :: copy(size(values))
    copy = values
    Call Put(s,loc,name,H5T_STD_I64LE,h5kind_to_type(int64,H5_INTEGER_KIND),[size(copy,kind=HSIZE_T)],C_LOC(copy(1)))
  End Subroutine Put_ints

  Subroutine Put_number(s,loc,name,value)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc
    Character(*), intent(in) :: name
    Integer(int64), intent(in) :: value
    Integer(int64), target :: copy
    Integer(HSIZE_T) :: scalar(0)
    copy = value
    Call Put(s,loc,name,H5T_STD_I64LE,h5kind_to_type(int64,H5_INTEGER_KIND),scalar,C_LOC(copy))
  End Subroutine Put_number

  Subroutine Put_bytes(s,loc,name,text)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: loc
    Character(*), intent(in) :: name, text
    Integer(int8), target :: raw(len(text))
    Integer :: i, b
    Do i = 1, len(text)
       b = iachar(text(i:i))
       If (b > 127) b = b - 256
       raw(i) = int(b,int8)
    Enddo
    Call Put(s,loc,name,H5T_STD_U8LE,H5T_STD_U8LE,[int(len(text),HSIZE_T)],C_LOC(raw(1)))
  End Subroutine Put_bytes

  Subroutine Write_v2(s,file,record)
    Type(h5_session_t), intent(inout) :: s
    Integer(HID_T), intent(in) :: file
    Type(restart_record_t), intent(in) :: record
    Integer(HID_T) :: space, attr, group
    Integer(int64), target :: version
    Real(Kind=Kind(0.d0)), allocatable, target :: pairs(:,:,:), cache(:)
    Real(Kind=Kind(0.d0)), target :: spare
    Integer(HSIZE_T) :: dims(3), scalar(0)
    Type(C_PTR) :: ptr
    Integer :: err, ios

    Call h5screate_f(H5S_SCALAR_F,space,err)
    Call Push(s,space,id_space,err)
    If (.not.s%ok) return
    Call h5acreate_f(file,"restart_version",H5T_STD_I64LE,space,attr,err)
    Call Push(s,attr,id_attr,err)
    If (.not.s%ok) return
    version = RESTART_VERSION
    ptr = C_LOC(version)
    Call h5awrite_f(attr,h5kind_to_type(int64,H5_INTEGER_KIND),ptr,err)
    Call Check(s,err)
    Call Release(s)
    Call Release(s)

    Call Put_number(s,file,'walker_id',int(record%rng%logical_id,int64))
    Call Put_number(s,file,'parameter_group',int(record%rng%parameter_group,int64))
    Call Put_number(s,file,'generation',record%generation)
    Call Put_number(s,file,'bins',record%bins)
    Call Put_number(s,file,'sweeps',record%sweeps)
    Call Put_number(s,file,'equal_count',record%equal_count)
    Call Put_number(s,file,'tau_count',record%tau_count)
    Call Put_number(s,file,'n_op',size(record%field,1,kind=int64))
    Call Put_number(s,file,'n_time',size(record%field,2,kind=int64))
    If (allocated(record%cache)) then
       Call Put_number(s,file,'cache_length',size(record%cache,kind=int64))
    Else
       Call Put_number(s,file,'cache_length',0_int64)
    Endif
    Call Put_bytes(s,file,'model_id',record%model_id)
    If (allocated(record%cache_id)) Call Put_bytes(s,file,'cache_id',record%cache_id)

    dims = [2_HSIZE_T,size(record%field,1,kind=HSIZE_T),size(record%field,2,kind=HSIZE_T)]
    Allocate(pairs(2,size(record%field,1),size(record%field,2)),stat=ios)
    If (ios /= 0) then
       s%ok = .false.
       return
    Endif
    pairs(1,:,:) = real(record%field)
    pairs(2,:,:) = aimag(record%field)
    ptr = C_NULL_PTR
    If (size(pairs) > 0) ptr = C_LOC(pairs(1,1,1))
    Call Put(s,file,'configuration',H5T_IEEE_F64LE,H5T_NATIVE_DOUBLE,dims,ptr)
    If (allocated(record%cache)) then
       cache = record%cache
       Call Put(s,file,'restart_cache',H5T_IEEE_F64LE,H5T_NATIVE_DOUBLE,[size(cache,kind=HSIZE_T)],C_LOC(cache(1)))
    Endif

    If (.not.s%ok) return
    Call h5gcreate_f(file,"rng",group,err)
    Call Push(s,group,id_group,err)
    Associate(r=>record%rng)
      Call Put_number(s,group,'algorithm',int(r%algorithm,int64))
      Call Put_number(s,group,'state_version',int(r%state_version,int64))
      Call Put_number(s,group,'stream_version',int(r%stream_version,int64))
      Call Put_number(s,group,'position',r%position)
      If (r%algorithm == RNG_PHILOX) then
         Call Put_number(s,group,'rounds',int(r%philox%rounds,int64))
         Call Put_ints(s,group,'key',r%philox%key)
         Call Put_ints(s,group,'counter',r%philox%counter)
         Call Put_number(s,group,'p',int(r%philox%p,int64))
         Call Put_number(s,group,'has_spare',int(merge(1,0,r%philox%has_spare),int64))
         spare = r%philox%spare
         Call Put(s,group,'spare',H5T_IEEE_F64LE,H5T_NATIVE_DOUBLE,scalar,C_LOC(spare))
      Else
         Call Put_bytes(s,group,'runtime',r%runtime)
         Call Put_number(s,group,'word_bits',int(r%word_bits,int64))
         Call Put_number(s,group,'word_count',size(r%words,kind=int64))
         Call Put_ints(s,group,'words',int(r%words,int64))
      Endif
    End associate
    If (s%ok) Call Release(s)
  End Subroutine Write_v2
#endif

End Submodule io_adapter_restart_smod
