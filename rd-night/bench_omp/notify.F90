! 3 regions with 10 present arrays (as bench b), for NVCOMPILER_ACC_NOTIFY / NV_ACC_TIME
program notify
  implicit none
  integer, parameter :: dp = kind(0.d0), N = 256
  complex(dp), allocatable :: a(:,:), b(:,:), c(:,:), d(:,:), e(:,:), f(:,:), g(:,:), h(:,:), p(:,:), q(:,:)
  integer :: i
  allocate(a(N,N), b(N,N), c(N,N), d(N,N), e(N,N), f(N,N), g(N,N), h(N,N), p(N,N), q(N,N))
  a=1; b=1; c=1; d=1; e=1; f=1; g=1; h=1; p=1; q=1
  !$omp target enter data map(to: a, b, c, d, e, f, g, h, p, q)
  do i = 1, 3
     call k10(N, N, a, b, c, d, e, f, g, h, p, q)
  enddo
  !$omp target exit data map(delete: a, b, c, d, e, f, g, h, p, q)
contains
  subroutine k10(nd, ncol, a, b, c, d, e, f, g, h, p, q)
    integer, intent(in) :: nd, ncol
    complex(dp), intent(inout) :: a(nd,ncol), b(nd,ncol), c(nd,ncol), d(nd,ncol), e(nd,ncol)
    complex(dp), intent(inout) :: f(nd,ncol), g(nd,ncol), h(nd,ncol), p(nd,ncol), q(nd,ncol)
    integer :: j, l
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, 1
       do l = 1, 1
          a(l,j) = a(l,j)*1.0d0 + b(l,j) - b(l,j) + c(l,j) - c(l,j) + d(l,j) - d(l,j) + e(l,j) - e(l,j) &
               & + f(l,j) - f(l,j) + g(l,j) - g(l,j) + h(l,j) - h(l,j) + p(l,j) - p(l,j) + q(l,j) - q(l,j)
       enddo
    enddo
  end subroutine
end program
