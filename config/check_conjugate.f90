! T344-2. Keep the product in a variable-length loop, as in the two operator wraps.
! For u(j) = j + i, (3 + 2i) * conjg(u(j)) = (3j + 2) + (2j - 3)i.
program check_conjugate
  implicit none
  integer, parameter :: dp = kind(0.d0)
  complex(dp) :: u(4), expected(4), result(4)
  integer :: j
  external column_product

  do j = 1, size(u)
     u(j) = cmplx(j, 1, dp)
     expected(j) = cmplx(3*j + 2, 2*j - 3, dp)
  enddo
  call column_product(size(u), (3.d0, 2.d0), u, result)
  if (all(abs(result - expected) < epsilon(1.d0))) then
     print '(a)', 'PASS'
  else
     print '(a)', 'WRONG'
  endif
end program check_conjugate

subroutine column_product(n, factor, u, result)
  implicit none
  integer, intent(in) :: n
  complex(kind(0.d0)), intent(in) :: factor, u(n)
  complex(kind(0.d0)), intent(out) :: result(n)

  result(:) = factor * conjg(u(:))
end subroutine column_product
