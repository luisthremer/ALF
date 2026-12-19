! #345. Two independent owners are live at once. Each call checks G and the
! complex phase against a closed form, including reuse after a different solve.
program test_cgr_workspace
  use cgr1_mod, only: CGR_workspace, CGR, CGRP
  use UDV_State_mod, only: UDV_State
  use Control, only: Control_Is_Finite
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  implicit none
  integer, parameter :: dp = kind(0.d0)
  type(CGR_workspace) :: a, b
  character(len=24) :: mode

  call get_command_argument(1, mode)
  if (mode == 'invalid') then
     call a%alloc(0)
  else if (mode == 'overflow') then
     call a%alloc(1000000000)
  else
     call a%alloc(2)
     select case (mode)
     case ('')
        call finite(a, 2, 1, 1)
        call b%alloc(3)
        call a%reset(2)
        call finite(b, 3, -1, 2)
        call a%complete()
        call finite(a, 2, 1, 2)
        call finite(b, 3, -1, 1)
        call a%dealloc()
        call projector(b, 1)
        call a%alloc(3)
        call projector(a, 2)
        call finite(b, 3, 1, 1)
        call b%dealloc()
        call finite(a, 3, -1, 2)
        call a%dealloc()
        write(output_unit,*) 'PASS: CGR independent workspaces'
     case ('reuse')
        call a%reset(2)
        call finite(a, 2, 1, 1)
     case ('release')
        call a%reset(2)
        call a%dealloc()
     case ('completion')
        call a%complete()
     case ('already')
        call a%alloc(2)
     case ('size')
        call finite(a, 3, -1, 1)
     case ('stale')
        call a%dealloc()
        call finite(a, 2, 1, 2)
     case default
        call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
     end select
  endif
  if (mode /= '') write(error_unit,*) 'NOT STOPPED'

contains

  subroutine finite(ctx, n, sign_im, direction)
    type(CGR_workspace), intent(inout) :: ctx
    integer, intent(in) :: n, sign_im, direction
    type(UDV_State) :: left, right
    complex(dp) :: g(n,n), expected(n,n), phase, z, diag

    call left%init(n, 'L')
    call right%init(n, 'R')
    call right%setscale((2.d0,0.d0), 1)
    call right%setscale((0.25d0,0.d0), 2)
    call left%setscale((0.5d0,0.d0), 1)
    call left%setscale((2.d0,0.d0), 2)
    z = cmplx(0.d0, sign_im, dp)
    right%V(1,1) = z
    right%V(1,2) = (1.d0 + z)/4.d0
    ! I + DR VR DL is triangular, with leading block [1+z,1+z ; 0,3/2].
    diag = 1.d0 + z
    expected = 0.d0
    expected(1,1) = 1.d0/diag
    expected(1,2) = -2.d0/3.d0
    expected(2,2) = 2.d0/3.d0
    if (n == 3) expected(n,n) = 0.5d0
    call CGR(phase, direction, g, right, left, ctx)
    call check(g, expected, phase, diag/abs(diag))
  end subroutine finite

  subroutine projector(ctx, particles)
    type(CGR_workspace), intent(inout) :: ctx
    integer, intent(in) :: particles
    type(UDV_State) :: left, right
    complex(dp) :: g(3,3), expected(3,3), phase, l(3,2), r(3,2), det
    complex(dp), parameter :: eye = (0.d0,1.d0)

    l = 0.d0
    l(1,1) = 1.d0
    l(3,2) = 1.d0
    r = l
    r(1,1) = eye
    r(2,1) = 1.d0
    r(3,2) = -1.d0
    call left%init(3, 'L', l(:,:particles))
    call right%init(3, 'R', r(:,:particles))
    ! L^dagger R is i, or diag(i,-1). G = I - R (L^dagger R)^-1 L^dagger.
    expected = 0.d0
    expected(2,1) = eye
    expected(2,2) = 1.d0
    if (particles == 1) then
       expected(3,3) = 1.d0
       det = eye
       call CGRP(phase, g, right, left, ctx)
    else
       det = -eye
       call CGR(phase, 1, g, right, left, ctx)
    endif
    call check(g, expected, phase, det)
  end subroutine projector

  subroutine check(g, expected, phase, det)
    complex(dp), intent(in) :: g(:,:), expected(:,:), phase, det
    integer :: i, j
    do j = 1, size(g,2)
       do i = 1, size(g,1)
          call check_value(g(i,j), expected(i,j))
       enddo
    enddo
    call check_value(phase, det)
  end subroutine check

  subroutine check_value(value, expected)
    complex(dp), intent(in) :: value, expected
    if (.not. Control_Is_Finite(real(value,dp)) .or. .not. Control_Is_Finite(aimag(value)) .or. &
         .not. Control_Is_Finite(real(expected,dp)) .or. .not. Control_Is_Finite(aimag(expected)) .or. &
         abs(value-expected) > 1.d-13) then
       write(error_unit,*) 'CGR mismatch', value, expected
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
  end subroutine check_value
end program test_cgr_workspace
