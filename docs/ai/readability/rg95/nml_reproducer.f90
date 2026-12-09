! Reproducer for KNOWN_ISSUES RG1: how each Fortran runtime reads three nonconforming namelist inputs.
program nml
  implicit none
  integer :: L1, NSweep, ierr
  logical :: Mz
  real(8) :: Beta
  character(len=256) :: msg, f
  namelist /VAR_QMC/ NSweep, Beta
  namelist /VAR_lattice/ L1
  namelist /VAR_Hubbard/ Mz
  call get_command_argument(1, f)
  NSweep = -1; Beta = -1; L1 = -1; Mz = .false.
  msg = ''
  open(5, file=trim(f), status='old')
  read(5, nml=VAR_QMC, iostat=ierr, iomsg=msg); print *, 'VAR_QMC ierr', ierr, NSweep, Beta, trim(msg)
  msg = ''
  rewind(5); read(5, nml=VAR_lattice, iostat=ierr, iomsg=msg); print *, 'VAR_lattice ierr', ierr, L1, trim(msg)
  msg = ''
  rewind(5); read(5, nml=VAR_Hubbard, iostat=ierr, iomsg=msg); print *, 'VAR_Hubbard ierr', ierr, Mz, trim(msg)
end program
