!  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and
!  LICENSES/LicenseRef-ALF-additional-terms.txt.

!> @brief Test tool of the restart tests (#373): read and edit HDF5 files without Python packages.
!> @details usage (names are paths from the root group):
!>   restart_h5tool dump FILE                 one line per dataset and attribute, C order extents, bytes in hex
!>   restart_h5tool set FILE DATASET INT...   overwrite an integer dataset
!>   restart_h5tool remove FILE NAME          delete a link
!>   restart_h5tool freeze FILE DATASET       recreate the dataset so that it can not be extended
!>   restart_h5tool reshape FILE DATASET N... new empty-valued dataset of these C order extents, the first unlimited
!>   restart_h5tool retype FILE DATASET T     new empty-valued dataset of the same extents, T = int4|int8|real4
!>   restart_h5tool create FILE SPEC          new file: name (quoted), int|byte|real, rank, extents, one per line, values;
!>                                            a name "@..." is an attribute of the root group
Program restart_h5tool
  Use iso_c_binding
  Use iso_fortran_env, only: int64
  Use hdf5
  Implicit none
  Character(4096) :: command, file, name
  Integer(HID_T) :: f
  Integer :: err

  Call get_command_argument(1,command)
  Call get_command_argument(2,file)
  Call get_command_argument(3,name)
  Call h5open_f(err)
  Call Check(err)
  Select Case (command)
  Case ('dump')
     Call h5fopen_f(trim(file),H5F_ACC_RDONLY_F,f,err)
     Call Check(err)
     Call Attributes(f,'/')
     Call Walk(f,'')
  Case ('set','remove','freeze','reshape','retype')
     Call h5fopen_f(trim(file),H5F_ACC_RDWR_F,f,err)
     Call Check(err)
     If (command=='set') Call Set_integers(f,trim(name))
     If (command=='remove') Call h5ldelete_f(f,trim(name),err)
     If (command=='remove') Call Check(err)
     If (command=='freeze') Call Freeze(f,trim(name))
     If (command=='reshape') Call Reshape_dataset(f,trim(name))
     If (command=='retype') Call Retype_dataset(f,trim(name))
  Case ('create')
     Call h5fcreate_f(trim(file),H5F_ACC_EXCL_F,f,err)
     Call Check(err)
     Call Create(f,trim(name))
  Case default
     Error stop 'unknown command'
  End Select
  Call h5fclose_f(f,err)
  Call Check(err)
  Call h5close_f(err)

Contains

  Subroutine Check(status)
    Integer, intent(in) :: status
    If (status<0) Error stop 'HDF5 call failed'
  End Subroutine Check

  Recursive Subroutine Walk(group, prefix)
    Integer(HID_T), intent(in) :: group
    Character(*), intent(in) :: prefix
    Character(256) :: link
    Integer(HID_T) :: object
    Integer(SIZE_T) :: length
    Integer :: storage, count, corder, kind, i, err

    Call h5gget_info_f(group,storage,count,corder,err)
    Call Check(err)
    Do i = 0, count-1
       Call h5lget_name_by_idx_f(group,'.',H5_INDEX_NAME_F,H5_ITER_INC_F,int(i,HSIZE_T),link,err,size=length)
       Call Check(err)
       Call h5oopen_f(group,trim(link),object,err)
       Call Check(err)
       Call h5iget_type_f(object,kind,err)
       Call Check(err)
       Call Attributes(object,prefix//'/'//trim(link))
       If (kind==H5I_GROUP_F) Call Walk(object,prefix//'/'//trim(link))
       If (kind==H5I_DATASET_F) Call Show('D',prefix//'/'//trim(link),object,.false.)
       Call h5oclose_f(object,err)
       Call Check(err)
    Enddo
  End Subroutine Walk

  Subroutine Attributes(object, path)
    Integer(HID_T), intent(in) :: object
    Character(*), intent(in) :: path
    Type(H5O_info_t) :: info
    Integer(HID_T) :: attribute
    Character(256) :: label
    Integer(SIZE_T) :: length
    Integer :: i, err

    Call h5oget_info_f(object,info,err)
    Call Check(err)
    Do i = 0, int(info%num_attrs)-1
       Call h5aopen_by_idx_f(object,'.',H5_INDEX_NAME_F,H5_ITER_INC_F,int(i,HSIZE_T),attribute,err)
       Call Check(err)
       label = ''
       Call h5aget_name_f(attribute,int(len(label),SIZE_T),label,err)
       Call Check(err)
       Call Show('A',path//'@'//trim(label),attribute,.true.)
       Call h5aclose_f(attribute,err)
       Call Check(err)
    Enddo
  End Subroutine Attributes

  !> @brief One line: tag, path, class, element size, rank, extents, bytes. Variable lengths have no bytes.
  Subroutine Show(tag, path, object, attribute)
    Character(*), intent(in) :: tag, path
    Type(c_ptr) :: address
    Integer(HID_T), intent(in) :: object
    Logical, intent(in) :: attribute
    Integer(HID_T) :: type, space
    Integer(HSIZE_T) :: extent(7), most(7)
    Integer(SIZE_T) :: size
    Integer :: class, rank, err, i
    Integer(int64) :: elements
    Logical :: variable
    Character(1), allocatable, target :: bytes(:)
    Character(8) :: what

    If (attribute) then
       Call h5aget_type_f(object,type,err)
       Call Check(err)
       Call h5aget_space_f(object,space,err)
    Else
       Call h5dget_type_f(object,type,err)
       Call Check(err)
       Call h5dget_space_f(object,space,err)
    Endif
    Call Check(err)
    Call h5tget_class_f(type,class,err)
    Call Check(err)
    Call h5tget_size_f(type,size,err)
    Call Check(err)
    Call h5sget_simple_extent_ndims_f(space,rank,err)
    Call Check(err)
    elements = 1
    If (rank>0) then
       Call h5sget_simple_extent_dims_f(space,extent,most,err)
       Call Check(err)
       elements = product(int(extent(1:rank),int64))
    Endif
    variable = class==H5T_VLEN_F
    If (class==H5T_STRING_F) then
       Call h5tis_variable_str_f(type,variable,err)
       Call Check(err)
    Endif
    what = 'other'
    If (class==H5T_INTEGER_F) what = 'int'
    If (class==H5T_FLOAT_F) what = 'real'
    Write(*,'(a,1x,a,1x,a,1x,i0,1x,i0)',advance='no') tag, path, trim(what), int(size), rank
    Do i = rank, 1, -1
       Write(*,'(1x,i0)',advance='no') extent(i)
    Enddo
    Write(*,'(1x)',advance='no')
    If (.not.variable .and. elements>0) then
       Allocate(bytes(elements*int(size,int64)))
       If (attribute) then
          address = c_loc(bytes(1))
    Call h5aread_f(object,type,address,err)
       Else
          address = c_loc(bytes(1))
    Call h5dread_f(object,type,address,err)
       Endif
       Call Check(err)
       Do i = 1, ubound(bytes,1)
          Write(*,'(z2.2)',advance='no') ichar(bytes(i))
       Enddo
    Endif
    Write(*,*)
    Call h5sclose_f(space,err)
    Call h5tclose_f(type,err)
  End Subroutine Show

  Subroutine Set_integers(file, path)
    Type(c_ptr) :: address
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: path
    Integer(HID_T) :: set
    Integer(int64), allocatable, target :: values(:)
    Character(32) :: word
    Integer :: i, n, err

    n = command_argument_count()-3
    Allocate(values(n))
    Do i = 1, n
       Call get_command_argument(3+i,word)
       Read(word,*) values(i)
    Enddo
    Call h5dopen_f(file,path,set,err)
    Call Check(err)
    address = c_loc(values(1))
    Call h5dwrite_f(set,h5kind_to_type(int64,H5_INTEGER_KIND),address,err)
    Call Check(err)
    Call h5dclose_f(set,err)
    Call Check(err)
  End Subroutine Set_integers

  ! The attributes are not kept: ALF does not read them when it appends.
  Subroutine Reshape_dataset(file, path)
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: path
    Integer(HID_T) :: set, space, plist
    Integer(HSIZE_T) :: extent(7), most(7), chunk(7)
    Character(32) :: word
    Integer :: rank, i, err

    rank = command_argument_count()-3
    Do i = 1, rank
       Call get_command_argument(3+i,word)
       Read(word,*) extent(rank-i+1)
    Enddo
    most = extent
    most(rank) = H5S_UNLIMITED_F
    chunk = extent
    chunk(rank) = 1
    Call h5ldelete_f(file,path,err)
    Call Check(err)
    Call h5screate_simple_f(rank,extent(1:rank),space,err,most(1:rank))
    Call h5pcreate_f(H5P_DATASET_CREATE_F,plist,err)
    Call h5pset_chunk_f(plist,rank,chunk(1:rank),err)
    Call h5dcreate_f(file,path,H5T_NATIVE_DOUBLE,space,set,err,plist)
    Call Check(err)
    Call h5dclose_f(set,err)
    Call h5pclose_f(plist,err)
    Call h5sclose_f(space,err)
    Call Check(err)
  End Subroutine Reshape_dataset

  Subroutine Retype_dataset(file, path)
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: path
    Integer(HID_T) :: set, space, plist, filetype
    Integer(HSIZE_T) :: extent(7), most(7)
    Character(32) :: word
    Integer :: rank, err

    Call get_command_argument(4,word)
    Select Case (word)
    Case ('int4')
       filetype = H5T_STD_I32LE
    Case ('int8')
       filetype = H5T_STD_I64LE
    Case ('real4')
       filetype = H5T_IEEE_F32LE
    Case default
       Error stop 'unknown type'
    End Select
    Call h5dopen_f(file,path,set,err)
    Call Check(err)
    Call h5dget_space_f(set,space,err)
    Call h5dget_create_plist_f(set,plist,err)
    Call h5sget_simple_extent_ndims_f(space,rank,err)
    Call h5sget_simple_extent_dims_f(space,extent,most,err)
    Call Check(err)
    Call h5dclose_f(set,err)
    Call h5ldelete_f(file,path,err)
    Call Check(err)
    Call h5dcreate_f(file,path,filetype,space,set,err,plist)
    Call Check(err)
    Call h5dclose_f(set,err)
    Call h5pclose_f(plist,err)
    Call h5sclose_f(space,err)
    Call Check(err)
  End Subroutine Retype_dataset

  Subroutine Freeze(file, path)
    Type(c_ptr) :: address
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: path
    Integer(HID_T) :: set, type, space, fixed, plist, fresh, attribute, copy, atype, aspace
    Integer(HSIZE_T) :: extent(7), most(7)
    Integer(SIZE_T) :: size, asize
    Integer :: rank, err, i, n
    Character(1), allocatable, target :: bytes(:)
    Character(256) :: label(8)
    Type(H5O_info_t) :: info
    Type :: saved_t
       Character(1), allocatable :: value(:)
       Integer(HID_T) :: type, space
    End Type saved_t
    Type(saved_t), target :: saved(8)

    Call h5dopen_f(file,path,set,err)
    Call Check(err)
    Call h5dget_type_f(set,type,err)
    Call h5dget_space_f(set,space,err)
    Call h5dget_create_plist_f(set,plist,err)
    Call Check(err)
    Call h5tget_size_f(type,size,err)
    Call h5sget_simple_extent_ndims_f(space,rank,err)
    Call h5sget_simple_extent_dims_f(space,extent,most,err)
    Call Check(err)
    Allocate(bytes(product(int(extent(1:rank),int64))*int(size,int64)))
    address = c_loc(bytes(1))
    Call h5dread_f(set,type,address,err)
    Call Check(err)
    Call h5oget_info_f(set,info,err)
    Call Check(err)
    n = int(info%num_attrs)
    If (n>8) Error stop 'too many attributes'
    Do i = 1, n
       Call h5aopen_by_idx_f(set,'.',H5_INDEX_NAME_F,H5_ITER_INC_F,int(i-1,HSIZE_T),attribute,err)
       Call Check(err)
       label(i) = ''
       Call h5aget_name_f(attribute,int(len(label(i)),SIZE_T),label(i),err)
       Call h5aget_type_f(attribute,saved(i)%type,err)
       Call h5aget_space_f(attribute,saved(i)%space,err)
       Call h5tget_size_f(saved(i)%type,asize,err)
       Call h5sget_simple_extent_npoints_f(saved(i)%space,most(1),err)
       Call Check(err)
       Allocate(saved(i)%value(int(most(1),int64)*int(asize,int64)))
       Call Read_attribute(attribute,saved(i)%type,saved(i)%value)
       Call h5aclose_f(attribute,err)
    Enddo
    Call h5dclose_f(set,err)
    Call h5ldelete_f(file,path,err)
    Call Check(err)
    Call h5screate_simple_f(rank,extent(1:rank),fixed,err)
    Call h5dcreate_f(file,path,type,fixed,fresh,err,plist)
    Call Check(err)
    address = c_loc(bytes(1))
    Call h5dwrite_f(fresh,type,address,err)
    Call Check(err)
    Do i = 1, n
       Call h5acreate_f(fresh,trim(label(i)),saved(i)%type,saved(i)%space,attribute,err)
       Call Check(err)
       Call Write_attribute(attribute,saved(i)%type,saved(i)%value)
       Call h5aclose_f(attribute,err)
    Enddo
    Call h5dclose_f(fresh,err)
    Call Check(err)
  End Subroutine Freeze

  Subroutine Read_attribute(attribute, type, value)
    Type(c_ptr) :: address
    Integer(HID_T), intent(in) :: attribute, type
    Character(1), intent(inout), target :: value(:)
    Integer :: err
    address = c_loc(value(1))
    Call h5aread_f(attribute,type,address,err)
    Call Check(err)
  End Subroutine Read_attribute

  Subroutine Write_attribute(attribute, type, value)
    Type(c_ptr) :: address
    Integer(HID_T), intent(in) :: attribute, type
    Character(1), intent(in), target :: value(:)
    Integer :: err
    address = c_loc(value(1))
    Call h5awrite_f(attribute,type,address,err)
    Call Check(err)
  End Subroutine Write_attribute

  Subroutine Create(file, spec)
    Integer(HID_T), intent(in) :: file
    Character(*), intent(in) :: spec
    Integer(HID_T) :: set, space, filetype, memtype, root
    Integer(HSIZE_T) :: extent(7), reversed(7)
    Character(128) :: path
    Character(8) :: what
    Integer :: unit, ios, rank, slash, i, err
    Integer(int64) :: n
    Integer(int64), allocatable, target :: integers(:)
    Real(Kind=Kind(0.d0)), allocatable, target :: reals(:)
    Type(c_ptr) :: data
    Logical :: memberexists

    Open(newunit=unit,file=spec,access='stream',form='formatted',status='old',action='read')
    Do
       ! list directed, one item after the other: values may follow over any number of lines
       Read(unit,*,iostat=ios) path
       If (ios/=0) exit
       Read(unit,*) what
       Read(unit,*) rank
       extent = 1
       Do i = 1, rank
          Read(unit,*) extent(i)
       Enddo
       n = product(int(extent(1:max(rank,1)),int64))
       reversed(1:rank) = extent(rank:1:-1)
       Allocate(integers(n), reals(n))
       data = c_null_ptr
       integers = 0
       reals = 0
       If (what=='real') then
          If (n>0) Read(unit,*) reals
          filetype = H5T_IEEE_F64LE
          memtype = H5T_NATIVE_DOUBLE
          If (n>0) data = c_loc(reals(1))
       Else
          If (n>0) Read(unit,*) integers
          filetype = H5T_STD_I64LE
          If (what=='byte') filetype = H5T_STD_U8LE
          memtype = h5kind_to_type(int64,H5_INTEGER_KIND)
          If (n>0) data = c_loc(integers(1))
       Endif
       If (rank==0) then
          Call h5screate_f(H5S_SCALAR_F,space,err)
       Else
          Call h5screate_simple_f(rank,reversed(1:rank),space,err)
       Endif
       Call Check(err)
       If (path(1:1)=='@') then
          Call h5gopen_f(file,'/',root,err)
          Call h5acreate_f(root,trim(path(2:)),filetype,space,set,err)
          Call Check(err)
          Call h5awrite_f(set,memtype,data,err)
          Call Check(err)
          Call h5aclose_f(set,err)
          Call h5gclose_f(root,err)
       Else
          slash = index(path,'/')
          If (slash>0) then
             Call h5lexists_f(file,path(1:slash-1),memberexists,err)
             If (.not.memberexists) then
                Call h5gcreate_f(file,path(1:slash-1),root,err)
                Call Check(err)
                Call h5gclose_f(root,err)
             Endif
          Endif
          Call h5dcreate_f(file,trim(path),filetype,space,set,err)
          Call Check(err)
          If (n>0) then
             Call h5dwrite_f(set,memtype,data,err)
             Call Check(err)
          Endif
          Call h5dclose_f(set,err)
       Endif
       Call h5sclose_f(space,err)
       Deallocate(integers, reals)
    Enddo
    Close(unit)
  End Subroutine Create

End Program restart_h5tool
