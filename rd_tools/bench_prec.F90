! RD mixed precision: device speed of complex FP32 vs FP64 on the Intel Max 1550 (one tile).
!  (1) GEMM N x N x N: oneMKL zgemm vs cgemm (OpenMP dispatch), the class of decompose / CGR / submatrix flush
!  (2) memory-bound checkerboard bond kernel on an N x N matrix (what one hopping group of a wrap does): 2x2 real element on row
!      pairs, complex data FP64 vs FP32 storage (arithmetic in the storage precision; FP64 arithmetic on FP32 data costs the same
!      on PVC, FP64 and FP32 vector rates are equal)
! Build: ifx -O3 -fiopenmp -fopenmp-targets=spir64_gen -Xopenmp-target-backend "-device pvc" -I$MKLROOT/include bench_prec.F90 \
!        -qmkl -lmkl_sycl_blas -lsycl -lstdc++   Run: ./bench_prec N
program bench_prec
  use onemkl_blas_omp_offload_lp64, only: zgemm, cgemm
  use omp_lib, only: omp_get_wtime
  implicit none
  integer, parameter :: dp = kind(0.d0), sp = kind(0.e0)
  integer :: n, i, j, r, nrep
  character(len=16) :: arg
  complex(dp), allocatable :: A8(:,:), B8(:,:), C8(:,:)
  complex(sp), allocatable :: A4(:,:), B4(:,:), C4(:,:)
  real(dp) :: t0, t1, tz, tc, tb8, tb4, fl
  real(dp) :: ch8, sh8
  real(sp) :: ch4, sh4
  n = 784
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) n
  endif
  allocate(A8(n,n), B8(n,n), C8(n,n), A4(n,n), B4(n,n), C4(n,n))
  do j = 1, n
     do i = 1, n
        A8(i,j) = cmplx(sin(real(i+2*j,dp)), cos(real(3*i-j,dp)), dp)
        B8(i,j) = cmplx(cos(real(i*j,dp)), sin(real(i-j,dp)), dp)
     enddo
  enddo
  C8 = 0; A4 = A8; B4 = B8; C4 = 0
  !$omp target enter data map(to: A8, B8, C8, A4, B4, C4)
  nrep = 20
  do r = 0, nrep
     if (r == 1) t0 = omp_get_wtime()
     !$omp dispatch
     call zgemm('N', 'N', n, n, n, (1.d0,0.d0), A8, n, B8, n, (0.d0,0.d0), C8, n)
  enddo
  t1 = omp_get_wtime(); tz = (t1 - t0) / nrep
  do r = 0, nrep
     if (r == 1) t0 = omp_get_wtime()
     !$omp dispatch
     call cgemm('N', 'N', n, n, n, (1.e0,0.e0), A4, n, B4, n, (0.e0,0.e0), C4, n)
  enddo
  t1 = omp_get_wtime(); tc = (t1 - t0) / nrep
  fl = 8.d0 * real(n,dp)**3
  write(*,'(A,I6,A,F9.3,A,F7.2,A,F9.3,A,F7.2,A,F6.2)') 'GEMM N=', n, '  zgemm ', tz*1d3, ' ms (', fl/tz*1d-12, ' TF)  cgemm ', &
       & tc*1d3, ' ms (', fl/tc*1d-12, ' TF)  z/c ', tz/tc
  ! bond kernel: rows (2i-1, 2i) of every column: (x, y) <- (ch x + sh y, sh x + ch y)
  ch8 = cosh(0.1d0); sh8 = sinh(0.1d0); ch4 = real(ch8, sp); sh4 = real(sh8, sp)
  nrep = 400
  do r = 0, nrep
     if (r == 1) t0 = omp_get_wtime()
     call bond8(A8, n, ch8, sh8)
  enddo
  t1 = omp_get_wtime(); tb8 = (t1 - t0) / nrep
  do r = 0, nrep
     if (r == 1) t0 = omp_get_wtime()
     call bond4(A4, n, ch4, sh4)
  enddo
  t1 = omp_get_wtime(); tb4 = (t1 - t0) / nrep
  write(*,'(A,I6,A,F9.1,A,F7.0,A,F9.1,A,F7.0,A,F6.2)') 'BOND N=', n, '  FP64 ', tb8*1d6, ' us (', 32.d0*n*n/tb8*1d-9, &
       & ' GB/s)  FP32 ', tb4*1d6, ' us (', 16.d0*n*n/tb4*1d-9, ' GB/s)  64/32 ', tb8/tb4
  !$omp target exit data map(delete: A8, B8, C8, A4, B4, C4)
contains
  subroutine bond8(M, n, c, s)
    integer, intent(in) :: n
    complex(dp), intent(inout) :: M(n,n)
    real(dp), intent(in) :: c, s
    integer :: i, j
    complex(dp) :: x, y
    !$omp target teams distribute parallel do collapse(2) private(x, y)
    do j = 1, n
       do i = 1, n/2
          x = M(2*i-1,j); y = M(2*i,j)
          M(2*i-1,j) = c*x + s*y; M(2*i,j) = s*x + c*y
       enddo
    enddo
  end subroutine bond8
  subroutine bond4(M, n, c, s)
    integer, intent(in) :: n
    complex(sp), intent(inout) :: M(n,n)
    real(sp), intent(in) :: c, s
    integer :: i, j
    complex(sp) :: x, y
    !$omp target teams distribute parallel do collapse(2) private(x, y)
    do j = 1, n
       do i = 1, n/2
          x = M(2*i-1,j); y = M(2*i,j)
          M(2*i-1,j) = c*x + s*y; M(2*i,j) = s*x + c*y
       enddo
    enddo
  end subroutine bond4
end program bench_prec
