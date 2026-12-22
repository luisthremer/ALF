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
! Modes: make <case>|copy|empty|continuous|reject|legacy|legacy-reject|<step of 'self', see the python checker>|collide|limit|prod-write|prod-limit|prod-read
Program restart_hdf5_driver
  Use, intrinsic :: iso_fortran_env, only: int8, int64, error_unit, output_unit, compiler_version
#if defined(HDF5)
  Use hdf5
#endif
  Use, intrinsic :: iso_c_binding, only: c_ptr, c_loc
  Use Random_Wrap, only: legacy_rng_t, Get_seed_Len, RNG_FORTRAN, RNG_PHILOX, RNG_STATE_VERSION, &
       & RNG_FORTRAN_VERSION
  Use restart_schema_mod, only: restart_record_t, restart_target_t, Restart_matches, RESTART_HDF5
  Use io_adapter_mod, only: io_hdf5_open, io_conf_read_h5, io_conf_write_h5, hdf5_enabled, &
       & Restart_read_hdf5, Restart_write_hdf5, Restart_h5_fail_at, Restart_h5_fired, Restart_h5_open_count, &
       & Restart_h5_calls, Restart_h5_real_failure
#if defined(HDF5)
  Use io_adapter_mod, only: Restart_h5_written
#endif
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Interface
     Function Limit_text_file(bytes) Bind(C,name='limit_text_file')
       Use, intrinsic :: iso_c_binding, only: c_int
       Integer(c_int), value, intent(in) :: bytes
       Integer(c_int) :: Limit_text_file
     End Function Limit_text_file
     Function C_remove(path) Bind(C,name='remove')
       Use, intrinsic :: iso_c_binding, only: c_int, c_char
       Character(kind=c_char), intent(in) :: path(*)
       Integer(c_int) :: C_remove
     End Function C_remove
     ! Temporary probes, see restart_hdf5_probe.F90.
     Subroutine Probe_record(record,address,version)
       Use, intrinsic :: iso_fortran_env, only: int64
       Use restart_schema_mod, only: restart_record_t
       Type(restart_record_t), intent(in), optional :: record
       Integer(int64), intent(out) :: address
       Integer, intent(out) :: version
     End Subroutine Probe_record
     Subroutine Report_call(allocated_at,record,target,done)
       Use, intrinsic :: iso_fortran_env, only: int64
       Use restart_schema_mod, only: restart_record_t, restart_target_t
       Integer(int64), intent(in) :: allocated_at
       Type(restart_record_t), intent(in), optional :: record
       Type(restart_target_t), intent(in) :: target
       Logical, intent(inout) :: done
     End Subroutine Report_call
  End Interface
  Type(restart_target_t) :: target
  Type(restart_record_t), allocatable :: record
  Type(legacy_rng_t) :: probe
  Character(32) :: mode, arg
  Complex(Kind=Kind(0.d0)) :: f(3,4)
  Real(Kind=Kind(0.d0)), allocatable :: cache(:)
  Real(Kind=Kind(0.d0)) :: draw
  Integer, allocatable :: seed(:)
  Integer :: i, n, k, limit, read_steps = 0
  Logical :: ok
  ! Progress markers go to stderr and are flushed, so they survive a crash. Sweeps mark each iteration only.
  Logical :: stepping = .false., detail = .false.
  Integer :: at_step = 0
  ! Set by the two diagnosis steps.
  Logical :: stale, defaults_ok, fresh_valid
  ! Temporary: the address own_record_again allocated.
  Integer(int64) :: allocated_at = 0
  Integer :: allocated_version
  Character(160) :: wrong = ''

  Call get_command_argument(1,mode)
  Call get_command_argument(2,arg)
  limit = 0
  If (len_trim(arg)>0 .and. mode/='make') Read(arg,*) limit
  Call make_target()
  ! Markers only in the step modes: the other modes' output is parsed.
  Select case(trim(mode))
  Case('write1','refill','write2','hooks','fail','delete-idiom','delete-loop','address-loop','loop-direct', &
       & 'loop-wrapped','fresh-record','round-v2-fortran','round-v2-philox','round-legacy','sweep-read','sweep-write')
     stepping = .true.
  End select
  detail = stepping
  Call mark('start '//trim(mode))
  If (hdf5_enabled .and. mode/='refill' .and. mode/='hooks') Call io_hdf5_open()
  Call mark('setup done')

  Select case(trim(mode))
  Case('make')
     ! Raw HDF5 calls only: no line of the codec under test takes part.
     Call make_case(trim(arg))
  Case('words')
     Call Get_seed_Len(k)
     Write(*,'(i0)') k
  Case('space-status')
     Call space_status()
  Case('copy','empty','continuous','legacy','distinct')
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
  Case('reject','legacy-reject','reject-empty')
     Call sentinel()
     Call Restart_read_hdf5('input',target,record,ok)
     Call require(.not.ok,'accepted invalid input')
     Call check_sentinel()
     Write(*,'(a)') 'REFUSED'
  ! The steps of 'self', one process each. No h5py needed.
  Case('write1')
     Call own_record_again()
     Call mark('write 1')
     Call Restart_write_hdf5('w1',target,record,ok)
     Call mark('write 1 returned')
     Call require_write('w1')
  Case('refill')
     ! Allocate, fill, free and refill the record; no HDF5 call.
     Call own_record_again()
     Call mark('deallocate')
     Deallocate(record)
     Call mark('refill')
     Call own_record()
     Call mark('deallocate again')
     Deallocate(record)
     Call mark('third fill')
     Call own_record()
     Write(*,'(a)') 'REFILLED'
  Case('write2')
     Call own_record_again()
     Call mark('write 1')
     Call Restart_write_hdf5('w1',target,record,ok)
     Call require_write('w1')
     Call mark('deallocate')
     Deallocate(record)
     Call mark('refill')
     Call own_record()
     Call mark('write 2')
     Call Restart_write_hdf5('w2',target,record,ok)
     Call mark('write 2 returned')
     Call require_write('w2')
  Case('hooks')
     Call mark('fail_at 0')
     Call Restart_h5_fail_at(0)
     Call mark('fired')
     Call require(.not.Restart_h5_fired(),'fired after reset')
     Call mark('calls')
     Call require(Restart_h5_calls()==0,'calls after reset')
     Call mark('open_count')
     Call require(Restart_h5_open_count()==0,'open count')
     Call mark('real_failure')
     Call require(Restart_h5_real_failure()==0,'real failure after reset')
     Call mark('fail_at 3')
     Call Restart_h5_fail_at(3)
     Call require(.not.Restart_h5_fired(),'fired without a call')
     Write(*,'(a)') 'HOOKS'
  Case('fail')
     ! The arg-th checked status of a write reads as failed.
     Call own_record_again()
     Call mark('fail_at')
     Call Restart_h5_fail_at(limit)
     Call mark('write')
     Call Restart_write_hdf5('stage',target,record,ok)
     Call mark('fired')
     Call require(Restart_h5_fired(),'hook not reached')
     Call require(.not.ok,'ignored write status')
     Call mark('require_closed')
     Call require_closed()
     Write(*,'(a,1x,i0)') 'INJECTED',limit
  Case('delete-idiom')
     Call delete_idiom()
     Call require(.not.stale,'delete-idiom: the old close did not remove the stage')
  Case('delete-loop')
     Call delete_loop()
  Case('address-loop')
     Call address_loop()
  Case('loop-direct')
     Call loop_direct()
  Case('loop-wrapped')
     Call loop_wrapped()
  Case('fresh-record')
     Call fresh_record()
     Call require(defaults_ok,'fresh-record: a default component is wrong: '//trim(wrong))
     Call require(fresh_valid,'fresh-record: own record invalid')
  Case('round-v2-fortran','round-v2-philox','round-legacy')
     Call round_trip(trim(mode(7:)))
  Case('sweep-read')
     Call own_record_again()
     Call mark('write input')
     Call Restart_write_hdf5('input',target,record,ok)
     Call require_write('input')
     Call sweep_read()
  Case('sweep-write')
     ! arg: the status count of one read, from sweep-read; 0 skips the readback count.
     read_steps = limit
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
  Call mark('end of program')
Contains
#if defined(HDF5)
  ! B8 paired fixture (restart_fixtures.example(0), docs/ai/DESIGN.md) written member by member,
  ! then one mutation per case.
  Subroutine make_case(name)
    Character(*), intent(in) :: name
    Integer(hid_t) :: file, group, other, space, attr, i64
    Integer(int64), target :: v
    Integer(int64), allocatable :: words(:)
    Integer(int64), allocatable, target :: wide(:)
    Real(Kind=Kind(0.d0)), target :: x(2,3,4)
    Real(Kind=Kind(0.d0)), allocatable :: c(:)
    Complex(Kind=Kind(0.d0)) :: z(3,4)
    Type(c_ptr) :: ptr
    Integer :: err, op, t, n_words, j
    Integer(hid_t) :: dcpl, dset, memory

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
       If (name=='legacy-u64be') then
          ! The bits of -1, -3, ... stored as huge unsigned numbers of the other byte order.
          wide = words
          Call dataset(file,'seed',H5T_STD_U64BE,[int(size(wide),hsize_t)],H5T_STD_U64LE,c_loc(wide))
       Else
          Call ints(file,'seed',words,merge(H5T_STD_I32BE,H5T_STD_I32LE,name=='legacy-be'))
       Endif
       Select case(name)
       Case('legacy-chunks','legacy-half','legacy-never')
          ! Two chunks of two time slices each; 'half' writes one of them, 'never' writes nothing.
          Call h5screate_simple_f(3,[2_hsize_t,3_hsize_t,4_hsize_t],space,err); Call made(err)
          Call h5pcreate_f(H5P_DATASET_CREATE_F,dcpl,err); Call made(err)
          Call h5pset_chunk_f(dcpl,3,[2_hsize_t,3_hsize_t,2_hsize_t],err); Call made(err)
          Call h5dcreate_f(file,'configuration',H5T_IEEE_F64LE,space,dset,err,dcpl); Call made(err)
          ptr = c_loc(x)
          If (name=='legacy-chunks') then
             Call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,ptr,err); Call made(err)
          Elseif (name=='legacy-half') then
             Call h5sselect_hyperslab_f(space,H5S_SELECT_SET_F,[0_hsize_t,0_hsize_t,0_hsize_t], &
                  & [2_hsize_t,3_hsize_t,2_hsize_t],err); Call made(err)
             Call h5screate_simple_f(3,[2_hsize_t,3_hsize_t,2_hsize_t],memory,err); Call made(err)
             Call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,ptr,err,memory,space); Call made(err)
             Call h5sclose_f(memory,err)
          Endif
          Call h5dclose_f(dset,err); Call made(err)
          Call h5pclose_f(dcpl,err)
          Call h5sclose_f(space,err)
       Case default
          Call reals(file,'configuration',c_loc(x),[2_hsize_t,3_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
       End select
       Select case(name)
       Case('legacy-external-link')
          Call h5fcreate_f('other.h5',H5F_ACC_TRUNC_F,other,err); Call made(err)
          Call doubles(other,'restart_cache',c)
          Call h5fclose_f(other,err)
          Call h5lcreate_external_f('other.h5','/restart_cache',file,'restart_cache',err); Call made(err)
       Case('legacy-external-store')
          Call external_doubles(file,'restart_cache',c)
       Case default
          Call doubles(file,'restart_cache',c)
       End select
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
    Call scalar(file,'walker_id',merge(5_int64,0_int64,name=='distinct'))
    Call scalar(file,'parameter_group',merge(3_int64,0_int64,name=='distinct'))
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
       If (name=='distinct') then
          ! Six different words (key 2 is zero in stream version 1; counter 3 and 4 name the owner).
          Call ints(group,'key',[11256099_int64,0_int64],H5T_STD_I64LE)
          Call ints(group,'counter',[1000000007_int64,42_int64,5_int64,3_int64],H5T_STD_I64LE)
          Call scalar(group,'p',0_int64)
       Else
          Call ints(group,'key',[0_int64,0_int64],H5T_STD_I64LE)
          Call ints(group,'counter',[0_int64,0_int64,0_int64,0_int64],H5T_STD_I64LE)
          Call scalar(group,'p',2_int64)
       Endif
       Call scalar(group,'has_spare',0_int64)
       Call double_scalar(group,'spare',0.d0)
    Endif
    Call h5gclose_f(group,err); Call made(err)

    Select case(name)
    Case('external-store')
       Call drop(file,'restart_cache')
       Call external_doubles(file,'restart_cache',c)
    Case('empty-record','empty-length')
       ! No fields and no cache. 'length' lies about the cache: nothing but the extent check reads it.
       Call drop(file,'n_op')
       Call scalar(file,'n_op',0_int64)
       Call drop(file,'cache_length')
       Call scalar(file,'cache_length',merge(-1_int64,0_int64,name=='empty-length'))
       Call drop(file,'cache_id')
       Call drop(file,'restart_cache')
       Call drop(file,'configuration')
       Call empty(file,'configuration',[2_hsize_t,0_hsize_t,4_hsize_t],H5T_IEEE_F64LE)
    Case('distinct','base','native','version-3','version-i32','marker-gone','stale-model','stale-cache-id','cache-nan','huge-n_op')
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

  ! Contiguous binary64 whose bytes live in another file.
  Subroutine external_doubles(loc,name,values)
    Integer(hid_t), intent(in) :: loc
    Character(*), intent(in) :: name
    Real(Kind=Kind(0.d0)), intent(in) :: values(:)
    Real(Kind=Kind(0.d0)), target :: v(size(values))
    Integer(hid_t) :: space, plist, dset
    Type(c_ptr) :: buf
    Integer :: err
    v = values
    Call h5screate_simple_f(1,[int(size(v),hsize_t)],space,err); Call made(err)
    Call h5pcreate_f(H5P_DATASET_CREATE_F,plist,err); Call made(err)
    Call h5pset_external_f(plist,'external.bin',int(0,off_t),int(8*size(v),hsize_t),err); Call made(err)
    Call h5dcreate_f(loc,name,H5T_IEEE_F64LE,space,dset,err,plist); Call made(err)
    buf = c_loc(v)
    Call h5dwrite_f(dset,H5T_NATIVE_DOUBLE,buf,err); Call made(err)
    Call h5dclose_f(dset,err); Call made(err)
    Call h5pclose_f(plist,err)
    Call h5sclose_f(space,err)
  End Subroutine external_doubles

  ! The values HDF5 reports, so libraries that are not here can be asked about.
  Subroutine space_status()
    Integer(hsize_t), parameter :: n = 96, none = 0
    Integer :: all_, part, not_
    all_ = H5D_SPACE_STS_ALLOCATED_F
    part = H5D_SPACE_STS_PART_ALLOCATED_F
    not_ = H5D_SPACE_STS_NOT_ALLOCATED_F
    ! 1.10.6 to 1.12.1 report PART for a complete compressed chunk (measured on 1.12.1).
    Call require(Restart_h5_written(part,.true.,n),'one complete compressed chunk refused')
    Call require(Restart_h5_written(all_,.true.,n),'allocated data refused')
    Call require(.not.Restart_h5_written(not_,.true.,n),'never written data accepted')
    Call require(.not.Restart_h5_written(part,.false.,n),'partly written chunks accepted')
    Call require(Restart_h5_written(all_,.false.,n),'allocated chunks refused')
    Call require(.not.Restart_h5_written(not_,.false.,n),'never written chunks accepted')
    Call require(Restart_h5_written(not_,.true.,none),'empty dataset refused')
    Call require(.not.Restart_h5_written(-1,.true.,n),'unknown status accepted')
    Write(*,'(a)') 'SPACE'
  End Subroutine space_status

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
  Subroutine space_status()
    Call require(.false.,'no HDF5')
  End Subroutine space_status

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
    If (mode=='distinct') then
       target%walker_id=5; target%parameter_group=3
    Endif
    If (mode=='empty' .or. mode=='reject-empty') then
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
  Subroutine mark(text)
    Character(*), intent(in) :: text
    If (.not.detail) return
    Write(error_unit,'(2a)') 'MARK ',text
    Flush(error_unit)
  End Subroutine mark

  Subroutine sweep_mark(text)
    Character(*), intent(in) :: text
    If (.not.stepping) return
    Write(error_unit,'(a,i0,1x,a)') 'MARK sweep ',at_step,text
    Flush(error_unit)
  End Subroutine sweep_mark

  Subroutine require_write(path)
    Character(*), intent(in) :: path
    If (ok) return
    Call report_write(path)
    Call require(.false.,'write refused: '//path)
  End Subroutine require_write

  Subroutine own_record()
    Call mark('fill_record')
    Call fill_record(.false.)
    Call mark('valid')
    Call require(record%valid(target),'own record invalid')
  End Subroutine own_record

  ! check: note every default-initialised component that is wrong before anything is assigned.
  Subroutine fill_record(check)
    Logical, intent(in) :: check
    Integer :: ios
    Call mark('allocate record')
    Allocate(record,stat=ios)
    Call require(ios==0,'allocate')
    If (check) then
       Call note(record%format_version==0 .and. record%encoding==0,'format_version/encoding')
       Call note(all([record%generation,record%bins,record%sweeps,record%equal_count,record%tau_count]==-1),'counts')
       Call note(.not.(allocated(record%model_id) .or. allocated(record%cache_id)),'ids')
       Call note(.not.(allocated(record%field) .or. allocated(record%cache)),'field/cache')
       Call note(record%rng%state_version==0 .and. record%rng%algorithm==0 .and. record%rng%stream_version==0,'versions')
       Call note(record%rng%parameter_group==-1 .and. record%rng%logical_id==-1,'owner')
       Call note(record%rng%position==-1 .and. record%rng%word_bits==0,'position/word_bits')
       Call note(.not.(allocated(record%rng%runtime) .or. allocated(record%rng%words) .or. allocated(record%rng%philox)), &
            & 'rng allocations')
    Endif
    record%format_version=2; record%encoding=RESTART_HDF5
    record%generation=7; record%bins=3; record%sweeps=9; record%equal_count=18; record%tau_count=9
    Call mark('assign ids')
    record%model_id=target%model_id; record%cache_id=target%cache_id
    Call mark('allocate field')
    Allocate(record%field(3,4))
    Call payload(record%field,record%cache)
    Call mark('allocate philox')
    record%rng%algorithm=RNG_PHILOX; record%rng%state_version=1; record%rng%stream_version=1
    record%rng%parameter_group=0; record%rng%logical_id=0; record%rng%position=1
    Allocate(record%rng%philox)
    If (check) then
       Associate(p=>record%rng%philox)
         Call note(p%rounds==0,'philox rounds')
         Call note(all(p%key==0),'philox key')
         Call note(all(p%counter==0),'philox counter')
         Call note(p%p==0,'philox p')
         Call note(.not.p%has_spare,'philox has_spare')
         Call note(transfer(p%spare,0_int64)==0,'philox spare')
       End associate
    Endif
    record%rng%philox%rounds=10; record%rng%philox%p=2
  End Subroutine fill_record

  Subroutine note(good,name)
    Logical, intent(in) :: good
    Character(*), intent(in) :: name
    If (good) return
    defaults_ok = .false.
    wrong = trim(wrong)//' '//name//';'
  End Subroutine note

  ! Allocate, use and free the record as the sweep does, then look at the next allocation.
  Subroutine fresh_record()
    Logical :: done
    defaults_ok = .true.
    wrong = ''
    Call own_record_again()
    Call delete_file('fresh')
    Call Restart_h5_fail_at(0)
    Call mark('write fresh')
    Call Restart_write_hdf5('fresh',target,record,done)
    Call mark('deallocate')
    Deallocate(record)
    Call mark('refill with checks')
    Call fill_record(.true.)
    Call mark('valid')
    fresh_valid = record%valid(target)
    If (defaults_ok) wrong = ' none'
    Write(*,'(a,2(a,l1),2a)') 'DIAG fresh-record',' defaults_ok=',defaults_ok,' valid=',fresh_valid, &
         & ' wrong:',trim(wrong)
    Flush(output_unit)
  End Subroutine fresh_record

  ! The stage cleanup of io_conf_write_h5, once, on a stage left by the failure of status 4.
  Subroutine delete_idiom()
    Integer :: u,ios1,ios2
    Logical :: done,exists
    Call own_record_again()
    Call mark('fail_at 4')
    Call Restart_h5_fail_at(4)
    Call mark('write')
    Call Restart_write_hdf5('stage',target,record,done)
    Call mark('fired')
    Call require(Restart_h5_fired(),'hook not reached')
    Call mark('reset hook')
    Call Restart_h5_fail_at(0)
    Call mark('inquire')
    Inquire(file='stage',exist=exists)
    Call mark('stage checked')
    Call require(exists,'the injected failure left no stage')
    ios1 = -999; ios2 = -999
    Call mark('open')
    Open(newunit=u,file='stage',status='old',iostat=ios1)
    Call mark('close')
    If (ios1==0) Close(u,status='delete',iostat=ios2)
    Call mark('inquire again')
    Inquire(file='stage',exist=exists)
    Call mark('cleanup done')
    stale = exists
    Write(*,'(a,2(a,i0),a,l1)') 'DIAG delete-idiom',' open_iostat=',ios1,' close_iostat=',ios2,' still_exists=',exists
    Flush(output_unit)
  End Subroutine delete_idiom

  ! Temporary, for one CI run (NVHPC crash in this loop); remove before merge.
  Subroutine delete_loop()
    Integer :: step
    Logical :: done,exists
    exists = .false.
    Do step=1,10000
       at_step = step
       Call sweep_mark('delete_file')
       Call delete_file('stage')
       Call sweep_mark('deleted; refill')
       Call own_record_again()
       Call sweep_mark('fail_at')
       Call Restart_h5_fail_at(step)
       Call sweep_mark('write')
       Call Report_call(allocated_at,record,target,done)
       Call Restart_write_hdf5('stage',target,record,done)
       Call sweep_mark('fired')
       If (.not.Restart_h5_fired()) exit
       Call sweep_mark('inquire')
       Inquire(file='stage',exist=exists)
       Call sweep_mark('inquired')
       If (exists) exit
    Enddo
    Call require(exists,'no stage was left')
    Call sweep_mark('final delete_file')
    Call delete_file('stage')
    Call sweep_mark('final deleted')
    Write(*,'(a,i0)') 'DIAG delete-loop stage_left_at=',step
    Flush(output_unit)
  End Subroutine delete_loop

  ! Temporary: the shape of delete_loop without a codec call. Does the address the caller passes
  ! follow what own_record_again allocated?
  Subroutine address_loop()
    Integer :: step,version,differ
    Integer(int64) :: address
    differ = 0
    Do step=1,10000
       at_step = step
       Call delete_file('stage')
       Call own_record_again()
       Call Probe_record(record,address,version)
       Write(*,'(a,i0,2(a,z0),a,i0)') 'DIAG address-loop step=',step,' passed=',address, &
            & ' allocated=',allocated_at,' format_version=',version
       Flush(output_unit)
       If (address/=allocated_at) differ = differ+1
       If (step==3) exit
    Enddo
    Call require(differ==0,'the caller passed a stale record address')
  End Subroutine address_loop

  ! Temporary: delete_loop with the deallocation and the fill visible in the loop body.
  Subroutine loop_direct()
    Integer :: step
    Logical :: done,exists
    exists = .false.
    Do step=1,10000
       at_step = step
       Call sweep_mark('delete_file')
       Call delete_file('stage')
       Call sweep_mark('deleted; refill')
       If (allocated(record)) Deallocate(record)
       Call fill_record(.false.)
       Call require(record%valid(target),'own record invalid')
       Call sweep_mark('fail_at')
       Call Restart_h5_fail_at(step)
       Call sweep_mark('write')
       Call Restart_write_hdf5('stage',target,record,done)
       Call sweep_mark('fired')
       If (.not.Restart_h5_fired()) exit
       Inquire(file='stage',exist=exists)
       If (exists) exit
    Enddo
    Call require(exists,'no stage was left')
    Call delete_file('stage')
    Write(*,'(a,i0)') 'DIAG loop-direct stage_left_at=',step
    Flush(output_unit)
  End Subroutine loop_direct

  ! Temporary: delete_loop with the write in an internal procedure that refers to record itself.
  Subroutine loop_wrapped()
    Integer :: step
    Logical :: done,exists
    exists = .false.
    Do step=1,10000
       at_step = step
       Call sweep_mark('delete_file')
       Call delete_file('stage')
       Call sweep_mark('deleted; refill')
       Call own_record_again()
       Call sweep_mark('fail_at')
       Call Restart_h5_fail_at(step)
       Call sweep_mark('write')
       Call write_own(done)
       Call sweep_mark('fired')
       If (.not.Restart_h5_fired()) exit
       Inquire(file='stage',exist=exists)
       If (exists) exit
    Enddo
    Call require(exists,'no stage was left')
    Call delete_file('stage')
    Write(*,'(a,i0)') 'DIAG loop-wrapped stage_left_at=',step
    Flush(output_unit)
  End Subroutine loop_wrapped

  Subroutine write_own(done)
    Logical, intent(out) :: done
    Call Restart_write_hdf5('stage',target,record,done)
  End Subroutine write_own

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
    detail = .false.
    Do step=1,10000
       at_step = step
       Call sweep_mark('sentinel')
       Call sentinel()
       Call sweep_mark('read')
       Call Restart_h5_fail_at(step)
       Call Restart_read_hdf5('input',target,record,ok)
       Call sweep_mark('read returned')
       If (.not.Restart_h5_fired()) exit
       Call require(.not.ok,'ignored read status')
       Call check_sentinel()
    Enddo
    Call require(.not.Restart_h5_fired(),'read sweep did not finish')
    Call require(ok,'read sweep: the read without injected failure was refused')
    Call require(step>20,'read sweep ended too early')
    Call Restart_h5_fail_at(0)
    read_steps = step-1
    detail = stepping
    Write(*,'(a,1x,i0)') 'READSWEEP',step-1
  End Subroutine sweep_read

  Subroutine sweep_write()
    Integer :: step,complete
    Logical :: exists,whole,valid_before,existed
    Type(restart_record_t), allocatable :: left
    complete = 0
    detail = .false.
    Do step=1,10000
       at_step = step
       Call sweep_mark('delete stage')
       Call delete_file('stage')
       Call sweep_mark('deallocate and fill')
       If (allocated(record)) Deallocate(record)
       Call fill_record(.false.)
       valid_before = record%valid(target)
       Inquire(file='stage',exist=existed)
       Call sweep_mark('write')
       Call Restart_h5_fail_at(step)
       Call Restart_write_hdf5('stage',target,record,ok)
       Call sweep_mark('write returned')
       If (.not.Restart_h5_fired()) exit
       Call require(.not.ok,'ignored write status')
       Call require_closed()
       Call Restart_h5_fail_at(0)
       Inquire(file='stage',exist=exists)
       If (exists) then
          Call sweep_mark('read stage')
          Call Restart_read_hdf5('stage',target,left,whole)
          Call sweep_mark('free readback')
          If (whole) complete = complete+1
          If (allocated(left)) Deallocate(left)
       Endif
    Enddo
    detail = stepping
    Call mark('sweep left')
    If (Restart_h5_fired() .or. .not.ok .or. step<=20) then
       Write(*,'(a,i0,4(a,l1))') 'DIAG write-sweep stopped step=',step,' ok=',ok,' fired=',Restart_h5_fired(), &
            & ' valid_before=',valid_before,' stage_existed_before=',existed
       Call report_write('stage')
    Endif
    Call require(.not.Restart_h5_fired(),'write sweep did not finish')
    Call require(ok,'write sweep: the write without injected failure was refused')
    Call require(step>20,'write sweep ended too early')
    Call Restart_h5_fail_at(0)
    ! The writer reads its file back: each status of that read fails with a complete file on disk.
    If (read_steps>0) Call require(complete>=read_steps,'write without a checked readback')
    Write(*,'(a,1x,i0)') 'WRITESWEEP',step-1
  End Subroutine sweep_write

  ! A fresh file of one kind, written and compared. The writer reads it back itself.
  Subroutine round_trip(kind_)
    Character(*), intent(in) :: kind_
    Type(restart_record_t), allocatable :: back
    Logical :: done
    Integer :: j,n_words,ios

    Call own_record_again()
    If (kind_/='v2-philox') then
       Deallocate(record%rng%philox)
       record%rng%algorithm = RNG_FORTRAN
       record%rng%state_version = RNG_STATE_VERSION
       record%rng%stream_version = RNG_FORTRAN_VERSION
       record%rng%word_bits = storage_size(0)
       Call Get_seed_Len(n_words)
       Allocate(record%rng%words(n_words),stat=ios)
       Call require(ios==0,'allocate words')
       record%rng%words = [(j-1,j=1,n_words)]
       If (n_words>1) record%rng%words(2) = -17
       Allocate(character(len(compiler_version())) :: record%rng%runtime,stat=ios)
       Call require(ios==0,'allocate runtime')
       record%rng%runtime(:) = compiler_version()
    Endif
    If (kind_=='legacy') then
       record%format_version = 1
       record%rng%position = 0
       Deallocate(record%model_id,record%cache_id)
    Endif
    Call delete_file(kind_)
    Call Restart_h5_fail_at(0)
    Call mark('write '//kind_)
    Call Restart_write_hdf5(kind_,target,record,done)
    Call mark('write returned')
    If (.not.done) then
       Write(error_unit,'(2a)') 'restart hdf5: round trip refused: ',kind_
       Call report_write(kind_)
       Call require(.false.,'round trip '//kind_)
    Endif
    Call mark('read back')
    Call Restart_read_hdf5(kind_,target,back,done)
    Call mark('compare')
    Call require(done,'round trip read '//kind_)
    Call require(Restart_matches(record,back),'round trip differs '//kind_)
    Call require_closed()
    Write(*,'(2a)') 'ROUNDTRIP ',kind_
    Flush(output_unit)
    Call mark('free back')
    Deallocate(back)
  End Subroutine round_trip

  ! Only on failure: what the last write left behind.
  Subroutine report_write(path)
    Character(*), intent(in) :: path
    Type(restart_record_t), allocatable :: back
    Integer :: calls,real_failure
    Logical :: exists,decodes,valid_

    calls = Restart_h5_calls()
    real_failure = Restart_h5_real_failure()
    Inquire(file=path,exist=exists)
    valid_ = .false.
    If (record%format_version==2) valid_ = record%valid(target)
    Write(error_unit,'(2(a,i0),2(a,l1))') 'restart hdf5: statuses checked=',calls, &
         & ' first real HDF5 failure=',real_failure,' file exists=',exists,' v2 record valid=',valid_
    If (.not.exists) return
    Call Restart_h5_fail_at(0)
    Call Restart_read_hdf5(path,target,back,decodes)
    Write(error_unit,'(a,l1,2(a,i0))') 'restart hdf5: file decodes=',decodes,' read statuses=', &
         & Restart_h5_calls(),' first real read failure=',Restart_h5_real_failure()
    If (decodes) Write(error_unit,'(2a)') 'restart hdf5: first difference: ',trim(first_difference(record,back))
  End Subroutine report_write

  Character(32) Function first_difference(a,b)
    Type(restart_record_t), intent(in) :: a,b
    Integer :: op,t,j

    first_difference = 'format_version or encoding'
    If (a%format_version/=b%format_version .or. a%encoding/=b%encoding) return
    first_difference = 'progress counts'
    If (a%format_version==2 .and. (a%generation/=b%generation .or. a%bins/=b%bins .or. a%sweeps/=b%sweeps &
         & .or. a%equal_count/=b%equal_count .or. a%tau_count/=b%tau_count)) return
    first_difference = 'rng algorithm or position'
    If (a%rng%algorithm/=b%rng%algorithm .or. (a%format_version==2 .and. a%rng%position/=b%rng%position)) return
    If (a%rng%algorithm==RNG_FORTRAN) then
       first_difference = 'rng words'
       If (any(a%rng%words/=b%rng%words)) return
    Else
       first_difference = 'philox key'
       If (any(a%rng%philox%key/=b%rng%philox%key)) return
       first_difference = 'philox counter or p'
       If (any(a%rng%philox%counter/=b%rng%philox%counter) .or. a%rng%philox%p/=b%rng%philox%p) return
       first_difference = 'philox has_spare'
       If (a%rng%philox%has_spare .neqv. b%rng%philox%has_spare) return
       first_difference = 'philox spare bits'
       If (transfer(a%rng%philox%spare,0_int64)/=transfer(b%rng%philox%spare,0_int64)) return
    Endif
    first_difference = 'field shape'
    If (any(shape(a%field)/=shape(b%field))) return
    Do t=1,size(a%field,2)
       Do op=1,size(a%field,1)
          Write(first_difference,'(a,i0,1x,i0)') 'field ',op,t
          If (transfer(real(a%field(op,t)),0_int64)/=transfer(real(b%field(op,t)),0_int64)) return
          If (transfer(aimag(a%field(op,t)),0_int64)/=transfer(aimag(b%field(op,t)),0_int64)) return
       Enddo
    Enddo
    first_difference = 'cache presence or size'
    If (allocated(a%cache) .neqv. allocated(b%cache)) return
    If (allocated(a%cache)) then
       If (size(a%cache)/=size(b%cache)) return
       Do j=1,size(a%cache)
          Write(first_difference,'(a,i0)') 'cache ',j
          If (transfer(a%cache(j),0_int64)/=transfer(b%cache(j),0_int64)) return
       Enddo
    Endif
    first_difference = 'none found'
  End Function first_difference

  Subroutine delete_file(path)
    Character(*), intent(in) :: path
    Logical :: exists
    Inquire(file=path,exist=exists)
    If (.not.exists) return
    Call require(C_remove(path//achar(0))==0,'cannot remove '//path)
  End Subroutine delete_file

  Subroutine own_record_again()
    If (allocated(record)) Deallocate(record)
    Call mark('deallocated')
    Call own_record()
    Call Probe_record(record,allocated_at,allocated_version)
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
    Call probe%install(record%rng,target%parameter_group,target%walker_id,ok)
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
