!> Probe stubs for the restart codec (B10). HDF5 code goes under #if defined(HDF5).
Submodule (io_adapter_mod) io_adapter_restart_smod
  Implicit none
Contains
  Module Subroutine Restart_read_hdf5(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok
    ok = .false.
#if defined(HDF5)
    Block
      Integer :: err
      Integer(HID_T) :: file_id
      ! host association: parent's use of hdf5 and its private test counter
      If (h5_open < 0) Call h5fopen_f(path, H5F_ACC_RDONLY_F, file_id, err)
    End Block
#endif
  End Subroutine Restart_read_hdf5
  Module Subroutine Restart_write_hdf5(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(in) :: record
    Logical, intent(out) :: ok
    ok = .false.
  End Subroutine Restart_write_hdf5
End Submodule io_adapter_restart_smod
