! #387. Complete one vertex in each direction, starting from the same non-Hermitian G.
! H is Hermitian as required by Op_set. Complex coupling makes exp(z H) non-Hermitian.
program test_op_wrap_dense
  use Operator_mod, only: Operator, Op_make, Op_set, Op_clear, Op_Wrapup, Op_Wrapdo
  use Fields_mod, only: Fields_init
  use runtime_error_mod, only: Is_finite, Terminate_on_error, ERROR_GENERIC
  use, intrinsic :: iso_fortran_env, only: output_unit
  implicit none
  integer, parameter :: dp = kind(0.d0), n = 4, sites(2) = [4, 1]
  complex(dp), parameter :: h(2,2) = reshape([(1.d0,0.d0), (2.d0,-2.d0), &
                                               (2.d0,2.d0), (-1.d0,0.d0)], [2,2])/3.d0
  complex(dp) :: g(n,n)
  integer :: i, j
  logical :: failed

  failed = .false.
  call Fields_init()
  do j = 1, n
     do i = 1, n
        g(i,j) = cmplx(0.13d0*i - 0.07d0*j, 0.09d0*j + 0.02d0*i*j, dp)
     enddo
     g(j,j) = g(j,j) + 0.4d0
  enddo
  ! Raw fields for the wraps, analytic phi for the independent dense reference.
  call vertex(2, (-2.d0,0.d0), -sqrt(2.d0*(3.d0+sqrt(6.d0))))
  call vertex(1, (1.d0,0.d0), 1.d0, g_t=(-0.31d0,0.27d0))
  call vertex(3, (-0.75d0,0.d0), -0.75d0)
  call vertex(4, (1.d0,0.44d0), 1.2d0*sqrt(2.d0*(3.d0-sqrt(6.d0))))
  if (failed) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)

contains

  subroutine vertex(t, field, phi, g_t)
    integer, intent(in) :: t
    complex(dp), intent(in) :: field
    real(dp), intent(in) :: phi
    complex(dp), optional, intent(in) :: g_t
    complex(dp), parameter :: coupling = (0.17d0,-0.23d0)
    type(Operator) :: op
    complex(dp) :: z, b(n,n), inv(n,n), actual(n,n)

    call Op_make(op, 2)
    op%P = sites
    op%O = h
    op%type = t
    op%g = coupling
    z = phi*coupling
    if (present(g_t)) then
       allocate(op%g_t(2))
       op%g_t = [coupling, g_t]
       z = phi*g_t
    endif
    call Op_set(op)
    b = propagator(z)
    inv = propagator(-z)

    actual = g
    call Op_Wrapup(actual, op, field, n, 1, 2)
    call Op_Wrapup(actual, op, field, n, 2, 2)
    call check('up', t, actual, b, inv)
    actual = g
    call Op_Wrapdo(actual, op, field, n, 2, 2)
    call Op_Wrapdo(actual, op, field, n, 1, 2)
    call check('down', t, actual, inv, b)
    call Op_clear(op, 2)
  end subroutine vertex

  function propagator(z) result(b)
    complex(dp), intent(in) :: z
    complex(dp) :: b(n,n)
    integer :: k

    ! H squared is the identity on its two sites. The other sites see the identity.
    b = 0.d0
    do k = 1, n
       b(k,k) = 1.d0
    enddo
    b(sites,sites) = cosh(z)*b(sites,sites) + sinh(z)*h
  end function propagator

  subroutine check(direction, t, actual, left, right)
    character(*), intent(in) :: direction
    integer, intent(in) :: t
    complex(dp), intent(in) :: actual(:,:), left(:,:), right(:,:)
    complex(dp) :: expected(n,n), wrong(n,n)
    real(dp) :: scale, err, gap

    expected = matmul(left, matmul(g,right))
    ! Reversing the complex phase of H gives its transpose at fixed coupling.
    wrong = matmul(transpose(left), matmul(g,transpose(right)))
    scale = maxval(abs(expected))
    err = maxval(abs(actual-expected))/scale
    gap = maxval(abs(wrong-expected))/scale
    write(output_unit,*) direction, ' type ', t, ' relative error ', err, ' transpose gap ', gap
    if (.not. all(Is_finite(abs(actual))) .or. .not. all(Is_finite(abs(expected))) .or. &
         err > 1.d-12 .or. gap < 1.d-2) failed = .true.
  end subroutine check

end program test_op_wrap_dense
