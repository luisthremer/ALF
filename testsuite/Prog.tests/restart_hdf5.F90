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
! Drives the HDF5 codec and the production adapter without starting ALF (#372).
! Modes: make <case>|copy|empty|continuous|reject|legacy|legacy-reject|self|sweep-read|sweep-write|collide|limit|prod-write|prod-limit|prod-read
Program restart_hdf5_driver
  Use, intrinsic :: iso_fortran_env, only: int8, int64, error_unit, compiler_version
#if defined(HDF5)
  Use hdf5
#endif
  Use, intrinsic :: iso_c_binding, only: c_ptr, c_loc
  Use Random_Wrap, only: legacy_rng_t, Get_seed_Len, RNG_FORTRAN, RNG_PHILOX
  Use restart_schema_mod, only: restart_record_t, restart_target_t, Restart_matches, RESTART_HDF5
  Use io_adapter_mod, only: io_hdf5_open, io_conf_read_h5, io_conf_write_h5, hdf5_enabled, &
       & Restart_read_hdf5, Restart_write_hdf5, Restart_h5_fail_at, Restart_h5_fired, Restart_h5_open_count
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Interface
     Function Limit_text_file(bytes) Bind(C,name='limit_text_file')
       Use, intrinsic :: iso_c_binding, only: c_int
       Integer(c_int), value, intent(in) :: bytes
       Integer(c_int) :: Limit_text_file
     End Function Limit_text_file
  End Interface
  Type(restart_target_t) :: target
  Type(restart_record_t), allocatable :: record
  Type(legacy_rng_t) :: probe
  Character(32) :: mode, arg
  Complex(Kind=Kind(0.d0)) :: f(3,4)
  Real(Kind=Kind(0.d0)), allocatable :: cache(:)
  Real(Kind=Kind(0.d0)) :: draw
  Integer, allocatable :: seed(:)
  Integer :: i, n, k, limit
  Logical :: ok

  Call get_command_argument(1,mode)
  Call get_command_argument(2,arg)
  limit = 0
  If (len_trim(arg)>0 .and. mode/='make') Read(arg,*) limit
  Call make_target()
  If (hdf5_enabled) Call io_hdf5_open()

  Select case(trim(mode))
  Case('make')
     ! Raw HDF5 calls only: no line of the codec under test takes part.
     Call make_case(trim(arg))
  Case('words')
     Call Get_seed_Len(k)
     Write(*,'(i0)') k
  Case('copy','empty','continuous','legacy')
     Call Restart_read_hdf5('input',target,record,ok)
     If (.not.hdf5_enabled) then
        Call require(.not.ok .and. .not.allocated(record),'disabled build accepted input')
        Write(*,'(a)') 'REFUSED'
     Else
        Call require(ok .and. allocated(record),'refused valid input')
        Call require(record%encoding==RESTART_HDF5,'encoding')
        Call show_record()
        Call Restart_write_hdf5('stage',target,record,ok)
        Call require(ok,'write refused')
        Call show_draws()
     Endif
  Case('reject','legacy-reject')
     Call sentinel()
     Call Restart_read_hdf5('input',target,record,ok)
     Call require(.not.ok,'accepted invalid input')
     Call check_sentinel()
     Write(*,'(a)') 'REFUSED'
  Case('self')
     ! No h5py needed: own round trip, then every checked status fails once.
     Call own_record()
     Call Restart_write_hdf5('input',target,record,ok)
     Call require(ok,'self write')
     Call sweep_read()
     Call sweep_write()
  Case('sweep-read')
     Call sweep_read()
  Case('sweep-write')
     Call own_record()
     Call sweep_write()
  Case('collide','limit')
     Call own_record()
     If (mode=='limit') Call require(Limit_text_file(limit)==0,'set file limit')
     Call Restart_write_hdf5(merge('input','stage',mode=='collide'),target,record,ok)
     Call require(.not.ok,'failed write reported success')
     ! After a real failed flush HDF5 (seen with 1.14.6) cannot close the file and keeps it open;
     ! the handle checks of this case would test the library. Injected failures check them.
     If (mode=='collide') Call require_closed()
     Write(*,'(a)') 'REFUSED'
  Case('prod-limit')
     Call payload(f,cache)
     seed = [0,-9999,2,-3,4,-5,6,-7]
     Call require(Limit_text_file(limit)==0,'set file limit')
     Call io_conf_write_h5('confout_0',seed,f,cache)
     Write(*,'(a)') 'WRITTEN'
  Case('prod-write')
     ! New payload over an existing confout_0; arg>0 fails that status. Python checks exit code and bytes.
     Call payload(f,cache)
     f(2,2) = (-2.d0,0.5d0); cache(2) = 0.5d0
     seed = [0,-9999,2,-3,4,-5,6,-7]
     Call Restart_h5_fail_at(limit)
     Call io_conf_write_h5('confout_0',seed,f,cache)
     Call require_closed()
     Write(*,'(a,1x,l1)') 'WRITTEN', Restart_h5_fired()
  Case('prod-read')
     Allocate(seed(8),cache(1))
     seed = 17; f = (0.25d0,-0.5d0); cache = -9.d0
     Call io_conf_read_h5('input',seed,f,cache)
     Write(*,'(a,*(1x,i0))') 'SEED',seed
     Write(*,'(a,*(1x,z16.16))') 'FIELD',((transfer(real(f(i,n)),0_int64),transfer(aimag(f(i,n)),0_int64),i=1,3),n=1,4)
     Write(*,'(a,*(1x,z16.16))') 'CACHE',(transfer(cache(i),0_int64),i=1,size(cache))
  Case default
     Call require(.false.,'unknown mode')
  End select
Contains
#if defined(HDF5)
  ! B8 paired fixture (restart_fixtures.example(0), docs/ai/DESIGN.md) written member by member,
  ! then one mutation per case.
  Subroutine make_case(name)
    Character(*), intent(in) :: name
    Integer(hid_t) :: file, group, other, space, attr, i64
    Integer(int64), target :: v
    Integer(int64), allocatable :: words(:)
    Real(Kind=Kind(0.d0)), target :: x(2,3,4)
    Real(Kind=Kind(0.d0)), allocatable :: c(:)
    Complex(Kind=Kind(0.d0)) :: z(3,4)
    Type(c_ptr) :: ptr
    Integer :: err, op, t, n_words, j

    i64 = h5kind_to_type(int64,H5_INTEGER_KIND)
    Call payload(z,c)
    Do t=1,4
       Do op=1,3
          x(1,op,t) = real(z(op,t)); x(2,op,t) = aimag(z(op,t))
       Enddo
    Enddo
    ! Native states hold the seed length of this compiler.
    Call Get_seed_Len(n_words)
    words = [(int(j-1,int64),j=1,n_words)]
    If (n_words>1) words(2) = -17
    Call h5fcreate_f('input',H5F_ACC_TRUNC_F,file,err)
    Call made(err)
    If (index(name,'legacy')==1) then
       If (name/='legacy-staged') words = [0_int64,-1_int64,2_int64,-3_int64,4_int64,-5_int64,6_int64,-7_int64]
       Call ints(file,'seed',words,merge(H5T_STD_I32BE,H5T_STD_I32LE,name=='legacy-be'))
       Call reals(file,'configuration',c_loc(x),[2_hsize_t,3_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
       Call doubles(file,'restart_cache',c)
       If (name=='legacy-extra-group') then
          Call h5gcreate_f(file,'unknown',group,err); Call made(err)
          Call h5gclose_f(group,err)
       Endif
       If (name=='legacy-soft') then
          Call h5ldelete_f(file,'restart_cache',err)
          Call h5lcreate_soft_f('/configuration',file,'restart_cache',err); Call made(err)
       Endif
       Call h5fclose_f(file,err); Call made(err)
       return
    Endif

    ! Version attribute
    If (name/='marker-gone') then
       Call h5screate_f(H5S_SCALAR_F,space,err)
       If (name=='version-i32') then
          Call h5acreate_f(file,'restart_version',H5T_STD_I32LE,space,attr,err)
       Else
          Call h5acreate_f(file,'restart_version',H5T_STD_I64LE,space,attr,err)
       Endif
       Call made(err)
       v = 2
       If (name=='version-3') v = 3
       ptr = c_loc(v)
       Call h5awrite_f(attr,i64,ptr,err); Call made(err)
       Call h5aclose_f(attr,err)
       Call h5sclose_f(space,err)
    Endif
    Call scalar(file,'walker_id',0_int64)
    Call scalar(file,'parameter_group',0_int64)
    Call scalar(file,'generation',7_int64)
    Call scalar(file,'bins',3_int64)
    Call scalar(file,'sweeps',9_int64)
    Call scalar(file,'equal_count',18_int64)
    Call scalar(file,'tau_count',9_int64)
    Call scalar(file,'n_op',merge(4294967299_int64,3_int64,name=='huge-n_op'))
    Call scalar(file,'n_time',4_int64)
    Call scalar(file,'cache_length',2_int64)
    Call bytes(file,'model_id',merge('fixture-B','fixture-A',name=='stale-model'))
    Call bytes(file,'cache_id',merge('L4-B','L4-A',name=='stale-cache-id'))
    Call reals(file,'configuration',c_loc(x),[2_hsize_t,3_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
    If (name=='cache-nan') c(2) = transfer(int(z'7FF8000000000000',int64),c(2))
    Call doubles(file,'restart_cache',c)
    Call h5gcreate_f(file,'rng',group,err); Call made(err)
    Call scalar(group,'algorithm',merge(1_int64,2_int64,name=='native'))
    Call scalar(group,'state_version',1_int64)
    Call scalar(group,'stream_version',1_int64)
    Call scalar(group,'position',1_int64)
    If (name=='native') then
       Call bytes(group,'runtime',compiler_version())
       Call scalar(group,'word_bits',int(storage_size(0),int64))
       Call scalar(group,'word_count',int(n_words,int64))
       Call ints(group,'words',words,H5T_STD_I64LE)
    Else
       Call scalar(group,'rounds',10_int64)
       Call ints(group,'key',[0_int64,0_int64],H5T_STD_I64LE)
       Call ints(group,'counter',[0_int64,0_int64,0_int64,0_int64],H5T_STD_I64LE)
       Call scalar(group,'p',2_int64)
       Call scalar(group,'has_spare',0_int64)
       Call double_scalar(group,'spare',0.d0)
    Endif
    Call h5gclose_f(group,err); Call made(err)

    Select case(name)
    Case('base','native','version-3','version-i32','marker-gone','stale-model','stale-cache-id','cache-nan','huge-n_op')
    Case('field-2d')
       Call drop(file,'configuration')
       Call reals(file,'configuration',c_loc(x),[3_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
    Case('field-f32')
       Call drop(file,'configuration')
       Call reals(file,'configuration',c_loc(x),[2_hsize_t,3_hsize_t,4_hsize_t],H5T_IEEE_F32LE)
    Case('key-short')
       Call drop(file,'rng/key')
       Call ints(file,'rng/key',[0_int64],H5T_STD_I64LE)
    Case('scalar-as-vector')
       Call drop(file,'walker_id')
       Call ints(file,'walker_id',[0_int64],H5T_STD_I64LE)
    Case('owner-i32')
       Call drop(file,'walker_id')
       Call scalar(file,'walker_id',0_int64,H5T_STD_I32LE)
    Case('key-bigendian')
       Call drop(file,'rng/key')
       Call ints(file,'rng/key',[0_int64,0_int64],H5T_STD_I64BE)
    Case('no-rng')
       Call drop(file,'rng')
    Case('no-field')
       Call drop(file,'configuration')
    Case('huge-field')
       Call drop(file,'configuration')
       Call empty(file,'configuration',[2_hsize_t,4294967299_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
    Case('huge-cache')
       Call drop(file,'restart_cache')
       Call empty(file,'restart_cache',[4294967298_hsize_t],H5T_IEEE_F64LE)
    Case('unwritten')
       Call drop(file,'restart_cache')
       Call empty(file,'restart_cache',[2_hsize_t],H5T_IEEE_F64LE)
    Case('soft-link')
       Call drop(file,'walker_id')
       Call h5lcreate_soft_f('/parameter_group',file,'walker_id',err); Call made(err)
    Case('alias')
       Call drop(file,'walker_id')
       Call h5lcreate_hard_f(file,'parameter_group',file,'walker_id',err); Call made(err)
    Case('external-link')
       ! The target exists and holds the right value: only the link itself is wrong.
       Call h5fcreate_f('other.h5',H5F_ACC_TRUNC_F,other,err); Call made(err)
       Call scalar(other,'walker_id',0_int64)
       Call h5fclose_f(other,err)
       Call drop(file,'walker_id')
       Call h5lcreate_external_f('other.h5','/walker_id',file,'walker_id',err); Call made(err)
    Case('extra-member')
       Call scalar(file,'unknown',1_int64)
    Case('extra-attr')
       Call h5screate_f(H5S_SCALAR_F,space,err)
       Call h5acreate_f(file,'extra',H5T_STD_I64LE,space,attr,err); Call made(err)
       Call h5aclose_f(attr,err)
       Call h5sclose_f(space,err)
    Case default
       Call require(.false.,'unknown case')
    End select
    Call h5fclose_f(file,err); Call made(err)
  End Subroutine make_case

  Subroutine made(err)
    Integer, intent(in) :: err
    Call require(err==0,'fixture generation')
  End Subroutine made

  Subroutine drop(loc,name)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name
    Integer :: err
    Call h5ldelete_f(loc,name,err); Call made(err)
  End Subroutine drop

  ! Contiguous dataset; without data the storage stays unallocated (huge extents cost nothing).
  Subroutine dataset(loc,name,ftype,dims,mtype,ptr)
    Integer(hid_t), intent(in) :: loc, ftype
    Character(*), intent(in) :: name
    Integer(hsize_t), intent(in) :: dims(:)
    Integer(hid_t), intent(in), optional :: mtype
    Type(c_ptr), intent(in), optional :: ptr
    Integer(hid_t) :: space, dset
    Type(c_ptr) :: buf
    Integer :: err
    If (size(dims)==0) then
       Call h5screate_f(H5S_SCALAR_F,space,err)
    Else
       Call h5screate_simple_f(size(dims),dims,space,err)
    Endif
    Call made(err)
    Call h5dcreate_f(loc,name,ftype,space,dset,err); Call made(err)
    If (present(ptr)) then
       buf = ptr
       Call h5dwrite_f(dset,mtype,buf,err); Call made(err)
    Endif
    Call h5dclose_f(dset,err); Call made(err)
    Call h5sclose_f(space,err); Call made(err)
  End Subroutine dataset

  Subroutine empty(loc,name,dims,ftype)
    Integer(hid_t), intent(in) :: loc, ftype
    Character(*), intent(in) :: name
    Integer(hsize_t), intent(in) :: dims(:)
    Call dataset(loc,name,ftype,dims)
  End Subroutine empty

  Subroutine scalar(loc,name,value,ftype)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name
    Integer(int64), intent(in) :: value
    Integer(hid_t), intent(in), optional :: ftype
    Integer(int64), target :: v
    Integer(hid_t) :: ft
    Integer(hsize_t) :: none(0)
    v = value
    ft = H5T_STD_I64LE
    If (present(ftype)) ft = ftype
    Call dataset(loc,name,ft,none,h5kind_to_type(int64,H5_INTEGER_KIND),c_loc(v))
  End Subroutine scalar

  Subroutine ints(loc,name,values,ftype)
    Integer(hid_t), intent(in) :: loc, ftype
    Character(*), intent(in) :: name
    Integer(int64), intent(in) :: values(:)
    Integer(int64), target :: v(size(values))
    v = values
    Call dataset(loc,name,ftype,[int(size(v),hsize_t)],h5kind_to_type(int64,H5_INTEGER_KIND),c_loc(v))
  End Subroutine ints

  Subroutine bytes(loc,name,text)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name, text
    Integer(int8), target :: v(len(text))
    Integer :: j
    Do j=1,len(text)
       v(j) = int(iachar(text(j:j)),int8)
    Enddo
    Call dataset(loc,name,H5T_STD_U8LE,[int(len(text),hsize_t)],H5T_STD_U8LE,c_loc(v))
  End Subroutine bytes

  Subroutine reals(loc,name,ptr,dims,ftype)
    Integer(hid_t), intent(in) :: loc, ftype
    Character(*), intent(in) :: name
    Type(c_ptr), intent(in) :: ptr
    Integer(hsize_t), intent(in) :: dims(:)
    Call dataset(loc,name,ftype,dims,H5T_NATIVE_DOUBLE,ptr)
  End Subroutine reals

  Subroutine doubles(loc,name,values)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name
    Real(Kind=Kind(0.d0)), intent(in) :: values(:)
    Real(Kind=Kind(0.d0)), target :: v(size(values))
    v = values
    Call dataset(loc,name,H5T_IEEE_F64LE,[int(size(v),hsize_t)],H5T_NATIVE_DOUBLE,c_loc(v))
  End Subroutine doubles

  Subroutine double_scalar(loc,name,value)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name
    Real(Kind=Kind(0.d0)), intent(in) :: value
    Real(Kind=Kind(0.d0)), target :: v
    Integer(hsize_t) :: none(0)
    v = value
    Call dataset(loc,name,H5T_IEEE_F64LE,none,H5T_NATIVE_DOUBLE,c_loc(v))
  End Subroutine double_scalar
#else
  Subroutine make_case(name)
    Character(*), intent(in) :: name
    Call require(.false.,'no HDF5: '//name)
  End Subroutine make_case
#endif

  Subroutine make_target()
    target%walker_id=0; target%parameter_group=0
    target%model_id='fixture-A'
    target%vertex_type=[1,4,2]
    target%ntime=4; target%cache_length=2; target%cache_id='L4-A'
    If (mode=='empty') then
       Deallocate(target%vertex_type,target%cache_id)
       Allocate(target%vertex_type(0))
       target%cache_length=0
    Elseif (mode=='continuous') then
       target%vertex_type=[3]
    Endif
  End Subroutine make_target

  Subroutine payload(field,values)
    Complex(Kind=Kind(0.d0)), intent(out) :: field(3,4)
    Real(Kind=Kind(0.d0)), allocatable, intent(out) :: values(:)
    field(:,1) = [(1.d0,0.d0),(2.d0,-0.5d0),(-1.d0,0.d0)]
    field(:,2) = [(-1.d0,0.d0),(-2.d0,0.25d0),(1.d0,0.d0)]
    field(:,3) = [(1.d0,0.d0),(-1.d0,-0.75d0),(1.d0,0.d0)]
    field(:,4) = [(-1.d0,0.d0),(1.d0,0.375d0),(-1.d0,0.d0)]
    values = [1.25d0,-0.5d0]
  End Subroutine payload

  ! The paired fixture of docs/ai/DESIGN.md, built here so no HDF5 reader is needed.
  Subroutine own_record()
    Integer :: ios
    Allocate(record,stat=ios)
    Call require(ios==0,'allocate')
    record%format_version=2; record%encoding=RESTART_HDF5
    record%generation=7; record%bins=3; record%sweeps=9; record%equal_count=18; record%tau_count=9
    record%model_id=target%model_id; record%cache_id=target%cache_id
    Allocate(record%field(3,4))
    Call payload(record%field,record%cache)
    record%rng%algorithm=RNG_PHILOX; record%rng%state_version=1; record%rng%stream_version=1
    record%rng%parameter_group=0; record%rng%logical_id=0; record%rng%position=1
    Allocate(record%rng%philox)
    record%rng%philox%rounds=10; record%rng%philox%p=2
    Call require(record%valid(target),'own record invalid')
  End Subroutine own_record

  Subroutine sentinel()
    If (allocated(record)) Deallocate(record)
    Allocate(record)
    record%format_version=47
    record%model_id='old'
    record%field = reshape([(0.25d0,-0.5d0)],[1,1])
  End Subroutine sentinel

  Subroutine check_sentinel()
    Call require(allocated(record),'destination lost')
    Call require(record%format_version==47 .and. record%model_id=='old','destination header')
    Call require(all(record%field==(0.25d0,-0.5d0)),'destination payload')
    Call require_closed()
  End Subroutine check_sentinel

  ! Independent HDF5 count for file objects, module count for spaces, types and property lists.
  Subroutine require_closed()
#if defined(HDF5)
    Integer(size_t) :: left
    Integer(hid_t) :: all_files
    Integer :: err
    all_files = H5F_OBJ_ALL_F
    Call h5fget_obj_count_f(all_files,H5F_OBJ_ALL_F,left,err)
    Call require(err==0 .and. left==0,'HDF5 objects left open')
#endif
    Call require(Restart_h5_open_count()==0,'identifiers left open')
  End Subroutine require_closed

  Subroutine sweep_read()
    Integer :: step
    Do step=1,10000
       Call sentinel()
       Call Restart_h5_fail_at(step)
       Call Restart_read_hdf5('input',target,record,ok)
       If (.not.Restart_h5_fired()) exit
       Call require(.not.ok,'ignored read status')
       Call check_sentinel()
    Enddo
    Call require(ok .and. step>20 .and. step<10000,'read sweep did not finish')
    Call Restart_h5_fail_at(0)
    Write(*,'(a,1x,i0)') 'READSWEEP',step-1
  End Subroutine sweep_read

  Subroutine sweep_write()
    Integer :: step,u,ios
    Logical :: exists
    Do step=1,10000
       Inquire(file='stage',exist=exists)
       If (exists) then
          Open(newunit=u,file='stage',status='old',iostat=ios)
          Close(u,status='delete')
       Endif
       Call own_record_again()
       Call Restart_h5_fail_at(step)
       Call Restart_write_hdf5('stage',target,record,ok)
       If (.not.Restart_h5_fired()) exit
       Call require(.not.ok,'ignored write status')
       Call require_closed()
    Enddo
    Call require(ok .and. step>20 .and. step<10000,'write sweep did not finish')
    Call Restart_h5_fail_at(0)
    Write(*,'(a,1x,i0)') 'WRITESWEEP',step-1
  End Subroutine sweep_write

  Subroutine own_record_again()
    If (allocated(record)) Deallocate(record)
    Call own_record()
  End Subroutine own_record_again

  ! Decoded values go to Python, which compares them with the fixture.
  Subroutine show_record()
    Integer :: op,t
    Write(*,'(a,*(1x,i0))') 'META',record%format_version,record%rng%logical_id,record%rng%parameter_group, &
         & record%generation,record%bins,record%sweeps,record%equal_count,record%tau_count,record%rng%position, &
         & record%rng%algorithm
    Write(*,'(a,*(1x,z16.16))') 'FIELD',((transfer(real(record%field(op,t)),0_int64), &
         & transfer(aimag(record%field(op,t)),0_int64),op=1,size(record%field,1)),t=1,size(record%field,2))
    If (allocated(record%cache)) Write(*,'(a,*(1x,z16.16))') 'CACHE',(transfer(record%cache(i),0_int64),i=1,size(record%cache))
  End Subroutine show_record

  Subroutine show_draws()
    Call probe%install(record%rng,0,0,ok)
    Call require(ok,'install')
    If (record%rng%algorithm==RNG_FORTRAN) then
       Call require(allocated(record%rng%words),'words')
       Write(*,'(a,*(1x,i0))') 'WORDS',record%rng%words
    Else If (record%rng%philox%has_spare) then
       draw=probe%gaussian(ok)
       Write(*,'(a,1x,z16.16)') 'SPARE',transfer(draw,0_int64)
    Endif
    Do n=1,4
       draw=probe%uniform(ok)
       If (.not.ok) then
          Write(*,'(a)') 'EXHAUSTED'
          exit
       Endif
       Write(*,'(a,1x,z16.16)') 'UNIFORM',transfer(draw,0_int64)
    Enddo
    If (record%rng%algorithm==RNG_FORTRAN) Call Get_native(k)
  End Subroutine show_draws

  ! The intrinsic generator itself is the independent source of native draws.
  Subroutine Get_native(size_)
    Integer, intent(out) :: size_
    Real(Kind=Kind(0.d0)) :: value
    Integer :: j
    Call random_seed(size=size_)
    Call random_seed(put=record%rng%words)
    Do j=1,4
       Call random_number(value)
       Write(*,'(a,1x,z16.16)') 'INTRINSIC',transfer(value,0_int64)
    Enddo
  End Subroutine Get_native

  Subroutine require(valid,label)
    Logical, intent(in) :: valid
    Character(*), intent(in) :: label
    If (.not.valid) then
       Write(error_unit,*) 'restart hdf5: ',label
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
  End Subroutine require
End Program restart_hdf5_driver
