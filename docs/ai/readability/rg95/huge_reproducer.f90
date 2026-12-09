! Reproducer: list-directed read of 99999999999 into a default integer (fuzz case seeds_huge)
program huge_read
  implicit none
  integer :: i, ierr
  character(len=256) :: msg
  msg = ''
  open(5, file='huge.txt', status='old')
  read(5, *, iostat=ierr, iomsg=msg) i
  print *, 'ierr', ierr, 'value', i, trim(msg)
end program
