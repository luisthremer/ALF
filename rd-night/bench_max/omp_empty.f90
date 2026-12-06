program omp_empty
  use omp_lib
  implicit none
  integer, parameter :: NL = 10000
  integer :: i, r, dummy
  real(8) :: t, v(5), tmp
  dummy = 0
  !$omp target map(tofrom:dummy)
  dummy = dummy + 1
  !$omp end target
  do r = 0, 5
    t = omp_get_wtime()
    do i = 1, NL
      !$omp target map(tofrom:dummy)
      dummy = dummy + 1
      !$omp end target
    end do
    t = (omp_get_wtime() - t) / NL
    if (r > 0) v(r) = t
  end do
  do i = 1, 4
    do r = i+1, 5
      if (v(r) < v(i)) then; tmp = v(i); v(i) = v(r); v(r) = tmp; end if
    end do
  end do
  print '(A,F8.2,A,F8.2,A,F8.2,A,I0)', 'M1c OpenMP target region (map dummy) us: med ', v(3)*1e6, ' min ', v(1)*1e6, ' max ', v(5)*1e6, ' dummy ', dummy
end program
