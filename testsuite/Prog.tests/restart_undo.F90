!> @brief Test tool of restart_append.py (#266): a dataset that grew more than once in a bin is set back to the
!> length it had before the bin, and a group of the bin is removed. Writes undo.h5 in the current folder.
Program restart_undo
  Use io_adapter_mod, only: io_hdf5_open, io_hdf5_create_data_file, io_hdf5_bin_vec, io_hdf5_bin_keep, &
       & io_hdf5_bin_undo, io_hdf5_bin_failed
  Implicit none

  Character(*), parameter :: file = 'undo.h5'
  Complex(Kind=Kind(0.d0)), target :: value(1)

  value = (1.d0,0.d0)
  Call io_hdf5_open()
  Call io_hdf5_create_data_file(file)
  Call io_hdf5_bin_vec(file,'kept','identity',data=value,sgn_in=1.d0)
  Call io_hdf5_bin_keep()
  Call io_hdf5_bin_vec(file,'kept','identity',data=value,sgn_in=1.d0)
  Call io_hdf5_bin_vec(file,'kept','identity',data=value,sgn_in=1.d0)
  Call io_hdf5_bin_vec(file,'new','identity',data=value,sgn_in=1.d0)
  Call io_hdf5_bin_vec(file,'new','identity',data=value,sgn_in=1.d0)
  If (io_hdf5_bin_failed()) Error stop 'a bin could not be appended'
  Call io_hdf5_bin_undo()

End Program restart_undo
