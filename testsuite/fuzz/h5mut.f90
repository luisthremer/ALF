! Corrupt an ALF confin_0.h5 for fuzz_inputs.py (built with ALF's own h5fc).
! Usage: h5mut FILE OP (see the cases below)
program h5mut
  use hdf5
  use h5lt
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  character(len=256) :: fn, op
  integer(hid_t) :: fid, did, sid, dtype
  integer(hsize_t) :: dims(3), d1(1)
  integer(size_t) :: tsize
  integer :: err, rank, tclass, n
  real(kind(0.d0)), allocatable :: x(:)
  integer, allocatable :: iv(:)
  integer(int64), allocatable :: bits(:)

  call get_command_argument(1, fn)
  call get_command_argument(2, op)
  call h5open_f(err)
  call h5fopen_f(trim(fn), H5F_ACC_RDWR_F, fid, err)
  if (err /= 0) stop "h5mut: cannot open file"
  dims = 1
  if (op(1:4) == "conf") then
     call h5ltget_dataset_ndims_f(fid, "configuration", rank, err)
     call h5ltget_dataset_info_f(fid, "configuration", dims, tclass, tsize, err)
     n = int(product(dims(1:rank)))
  endif
  select case (trim(op))
  case ("del_conf")
     call h5ldelete_f(fid, "configuration", err)
  case ("del_seed")
     call h5ldelete_f(fid, "seed", err)
  case ("short_seed")
     call h5ldelete_f(fid, "seed", err)
     d1 = 1   ! one value: shorter than the seed of gfortran (8+) and Intel (2)
     call h5ltmake_dataset_int_f(fid, "seed", 1, d1, [12345], err)
  case ("seed_float", "seed_unsigned", "seed_wide", "seed_low", "seed_wide_ok", "seed_u64be", "seed_u64le")
     ! Preserve rank and length. Invalid values would be rounded or saturated by a native integer read.
     call h5ltget_dataset_info_f(fid, "seed", d1, tclass, tsize, err)
     if (err /= 0) goto 100
     allocate(x(d1(1)))
     call h5ltread_dataset_double_f(fid, "seed", x, d1, err)
     if (err /= 0) goto 100
     dtype = H5T_STD_I64BE
     select case (trim(op))
     case ("seed_u64be", "seed_u64le")
        ! Use the same unsigned type in memory and on disk. All one bits
        ! mean the unsigned maximum in either byte order.
        dtype = H5T_STD_U64BE
        if (op == "seed_u64le") dtype = H5T_STD_U64LE
        allocate(bits(d1(1)))
        bits = 0_int64
        bits(d1(1)) = not(0_int64)
     case ("seed_float")
        dtype = H5T_IEEE_F64LE
        x(1) = 0.5d0
     case ("seed_unsigned")
        dtype = H5T_STD_U32LE
        x(1) = 4294967295.d0
     case ("seed_wide")
        x(1) = 2147483648.d0
     case ("seed_low")
        x(1) = -2147483649.d0
     end select
     call h5ldelete_f(fid, "seed", err)
     if (err == 0) call h5screate_simple_f(1, d1, sid, err)
     if (err == 0) call h5dcreate_f(fid, "seed", dtype, sid, did, err)
     if (allocated(bits)) then
        if (err == 0) call h5dwrite_f(did, dtype, bits, d1, err)
     else
        if (err == 0) call h5dwrite_f(did, H5T_NATIVE_DOUBLE, x, d1, err)
     endif
     if (err == 0) call h5dclose_f(did, err)
     if (err == 0) call h5sclose_f(sid, err)
  case ("version_marker")
     call h5ltset_attribute_int_f(fid, "/", "restart_version", [-1], 1_size_t, err)
  case ("rng", "restart_version")
     call h5gcreate_f(fid, trim(op), did, err)
     if (err == 0) call h5gclose_f(did, err)
  case ("conf_zero", "conf_nan")
     allocate(x(n))
     x = 0.d0
     if (op == "conf_nan") x = ieee_value(1.d0, ieee_quiet_nan)
     call h5dopen_f(fid, "configuration", did, err)
     call h5dwrite_f(did, H5T_NATIVE_DOUBLE, x, dims(1:rank), err)
     call h5dclose_f(did, err)
  case ("conf_int")
     allocate(iv(n))
     iv = 1
     call h5ldelete_f(fid, "configuration", err)
     call h5ltmake_dataset_int_f(fid, "configuration", rank, dims(1:rank), iv, err)
  case default
     stop "h5mut: unknown op"
  end select
100 if (err /= 0) stop "h5mut: HDF5 call failed"
  call h5fclose_f(fid, err)
  call h5close_f(err)
end program h5mut
