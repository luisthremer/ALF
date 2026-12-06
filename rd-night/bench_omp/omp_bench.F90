! Microbenchmark of OpenMP target-region overhead (nvfortran -mp=gpu), ALF directive style.
module kern
  use, intrinsic :: iso_c_binding
  implicit none
  integer, parameter :: dp = kind(0.d0)
contains
  ! (a) empty region, no arrays
  subroutine k_empty()
    !$omp target
    !$omp end target
  end subroutine
  ! (a2) empty region, ALF style loop with 0 iterations of work, no arrays, scalar arg
  subroutine k_empty_loop(n)
    integer, intent(in) :: n
    integer :: i
    !$omp target teams distribute parallel do
    do i = 1, n
    enddo
  end subroutine
  ! (b) ALF style (implicit map of dummies, collapse(2), scalar args); touches 1 element of each array
  subroutine k_ref1(nd, ncol, a)
    integer, intent(in) :: nd, ncol
    complex(dp), intent(inout) :: a(nd,ncol)
    integer :: j, l
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, 1
       do l = 1, 1
          a(l,j) = a(l,j) * 1.0d0
       enddo
    enddo
  end subroutine
  subroutine k_ref5(nd, ncol, a, b, c, d, e)
    integer, intent(in) :: nd, ncol
    complex(dp), intent(inout) :: a(nd,ncol), b(nd,ncol), c(nd,ncol), d(nd,ncol), e(nd,ncol)
    integer :: j, l
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, 1
       do l = 1, 1
          a(l,j) = a(l,j)*1.0d0 + b(l,j) - b(l,j) + c(l,j) - c(l,j) + d(l,j) - d(l,j) + e(l,j) - e(l,j)
       enddo
    enddo
  end subroutine
  subroutine k_ref10(nd, ncol, a, b, c, d, e, f, g, h, p, q)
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
  ! (b2) explicit map(present, alloc) form with a serial-ish plain target, 10 arrays
  subroutine k_ref10_expl(a, b, c, d, e, f, g, h, p, q)
    complex(dp), intent(inout) :: a(:,:), b(:,:), c(:,:), d(:,:), e(:,:), f(:,:), g(:,:), h(:,:), p(:,:), q(:,:)
    !$omp target map(alloc: a, b, c, d, e, f, g, h, p, q)
    a(1,1) = a(1,1) + b(1,1) - b(1,1) + c(1,1) - c(1,1) + d(1,1) - d(1,1) + e(1,1) - e(1,1) &
         & + f(1,1) - f(1,1) + g(1,1) - g(1,1) + h(1,1) - h(1,1) + p(1,1) - p(1,1) + q(1,1) - q(1,1)
    !$omp end target
  end subroutine
  ! (c) checkerboard-group like kernel: one multiply per element
  subroutine k_mul(nd, ncol, a, b)
    integer, intent(in) :: nd, ncol
    complex(dp), intent(in) :: a(nd,ncol)
    complex(dp), intent(inout) :: b(nd,ncol)
    integer :: j, l
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, ncol
       do l = 1, nd
          b(l,j) = 1.0001d0 * a(l,j)
       enddo
    enddo
  end subroutine
  subroutine k_mul_nw(nd, ncol, a, b)
    integer, intent(in) :: nd, ncol
    complex(dp), intent(in) :: a(nd,ncol)
    complex(dp), intent(inout) :: b(nd,ncol)
    integer :: j, l
    !$omp target teams distribute parallel do collapse(2) nowait
    do j = 1, ncol
       do l = 1, nd
          b(l,j) = 1.0001d0 * a(l,j)
       enddo
    enddo
  end subroutine
  subroutine k_empty_nw()
    !$omp target nowait
    !$omp end target
  end subroutine
end module kern

program omp_bench
  use kern
  use omp_lib
  use openacc, only: acc_get_cuda_stream, acc_async_sync
  implicit none
  integer, parameter :: NREP = 10000, NR5 = 5
  interface
    integer(c_int) function cublasCreate_v2(h) bind(C, name='cublasCreate_v2')
      import :: c_ptr, c_int; type(c_ptr) :: h
    end function
    integer(c_int) function cublasSetStream_v2(h, s) bind(C, name='cublasSetStream_v2')
      import :: c_ptr, c_int; type(c_ptr), value :: h, s
    end function
    integer(c_int) function cublasZgemm_v2(h, ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc) bind(C, name='cublasZgemm_v2')
      import :: c_ptr, c_int
      type(c_ptr), value :: h, alpha, a, b, beta, c
      integer(c_int), value :: ta, tb, m, n, k, lda, ldb, ldc
    end function
  end interface
  complex(dp), allocatable, target :: x(:,:), y(:,:), z(:,:), w(:,:), A1(:,:), A2(:,:), A3(:,:), A4(:,:), A5(:,:), A6(:,:), A7(:,:), &
       & A8(:,:), A9(:,:), A10(:,:), GA(:,:), GB(:,:), s64(:,:)
  complex(dp), allocatable, target :: cab(:)
  type(c_ptr) :: hb, hs
  integer :: N, ia, rep, i, ierr
  real(dp) :: t(NR5), t0

  write(*,'(a,i0)') '# default device ', omp_get_default_device()
  do ia = 1, 2
     N = merge(256, 1024, ia == 1)
     allocate(x(N,N), y(N,N), z(N,N), w(N,N), A1(N,N), A2(N,N), A3(N,N), A4(N,N), A5(N,N), A6(N,N), A7(N,N), A8(N,N), A9(N,N), A10(N,N))
     allocate(GA(N,32), GB(32,N), s64(64,64), cab(2))
     x = 1; y = 1; z = 1; w = 1; A1 = 1; A2 = 1; A3 = 1; A4 = 1; A5 = 1; A6 = 1; A7 = 1; A8 = 1; A9 = 1; A10 = 1; GA = 1; GB = 1; s64 = 1
     cab(1) = (1.d0, 0.d0); cab(2) = (0.d0, 0.d0)
     !$omp target enter data map(to: x, y, z, w, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, GA, GB, s64, cab)
     write(*,'(a,i0)') '## N = ', N; flush(6)
     ierr = cublasCreate_v2(hb); hs = transfer(acc_get_cuda_stream(acc_async_sync), c_null_ptr); ierr = cublasSetStream_v2(hb, hs)

     write(*,*) 'cublas ok', ierr; flush(6)
     ! warmup
     do i = 1, 200
        call k_empty(); call k_ref10(N, N, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10); call k_mul(N, N, x, y)
     enddo

     call rep5('a  empty target (no arrays)', 1)
     call rep5('a2 empty teams-dist-par-do (n=0 loop, scalar arg)', 2)
     call rep5('b  1 array, ALF style', 3)
     call rep5('b  5 arrays, ALF style', 4)
     call rep5('b  10 arrays, ALF style', 5)
     call rep5('b2 10 arrays, map(present,alloc) explicit', 6)
     call rep5('c  mul N x N (sync)', 7)
     call rep5('d  mul N x N nowait x16 + taskwait (per region)', 8)
     call rep5('d2 empty target nowait x16 + taskwait (per region)', 9)
     call rep5('d3 mul_nw 1x1 elem, nowait x16 + taskwait (per region)', 10)
     call rep5('e  update from x(1:3)', 11)
     call rep5('e  update to   x(1:3)', 12)
     call rep5('e  update from s64 (64x64)', 13)
     call rep5('e  update to   s64 (64x64)', 14)
     call rep5('e  update from x(1:N,1) (N elems)', 15)
     call rep5('e  update to   x(1:N,1) (N elems)', 16)
     call rep5('f0 zgemm Nx32x N alone, then stream sync each', 17)
     call rep5('f1 zgemm alone, async, one sync at end', 18)
     call rep5('f2 mul + zgemm + mul (sync regions)', 19)
     call rep5('f3 mul + mul (reference for f2, no zgemm)', 20)
     !$omp target exit data map(delete: x, y, z, w, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, GA, GB, s64, cab)
     deallocate(x, y, z, w, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, GA, GB, s64, cab)
     !$omp target exit data map(delete: x)
  enddo
contains
  subroutine getarg_n()
  end subroutine
  subroutine rep5(label, which)
    character(*), intent(in) :: label
    integer, intent(in) :: which
    integer :: r, i, k, ng
    real(dp) :: tt(NR5), med
    ng = NREP / 16
    do r = 1, NR5
       t0 = omp_get_wtime()
       select case (which)
       case (1)
          do i = 1, NREP; call k_empty(); enddo
       case (2)
          do i = 1, NREP; call k_empty_loop(0); enddo
       case (3)
          do i = 1, NREP; call k_ref1(N, N, A1); enddo
       case (4)
          do i = 1, NREP; call k_ref5(N, N, A1, A2, A3, A4, A5); enddo
       case (5)
          do i = 1, NREP; call k_ref10(N, N, A1, A2, A3, A4, A5, A6, A7, A8, A9, A10); enddo
       case (6)
          do i = 1, NREP; call k_ref10_expl(A1, A2, A3, A4, A5, A6, A7, A8, A9, A10); enddo
       case (7)
          do i = 1, NREP; call k_mul(N, N, x, y); enddo
       case (8)
          do k = 1, ng
             do i = 1, 16; call k_mul_nw(N, N, x, y); enddo
             !$omp taskwait
          enddo
       case (9)
          do k = 1, ng
             do i = 1, 16; call k_empty_nw(); enddo
             !$omp taskwait
          enddo
       case (10)
          do k = 1, ng
             do i = 1, 16; call k_mul_nw(1, 1, x, y); enddo
             !$omp taskwait
          enddo
       case (11)
          do i = 1, NREP
             !$omp target update from(x(1:3,1))
          enddo
       case (12)
          do i = 1, NREP
             !$omp target update to(x(1:3,1))
          enddo
       case (13)
          do i = 1, NREP
             !$omp target update from(s64)
          enddo
       case (14)
          do i = 1, NREP
             !$omp target update to(s64)
          enddo
       case (15)
          do i = 1, NREP
             !$omp target update from(x(1:N,1))
          enddo
       case (16)
          do i = 1, NREP
             !$omp target update to(x(1:N,1))
          enddo
       case (17)
          do i = 1, NREP; call zg(); call k_empty_sync(); enddo
       case (18)
          do i = 1, NREP; call zg(); enddo
          call k_empty_sync()
       case (19)
          do i = 1, NREP; call k_mul(N, N, x, y); call zg(); call k_mul(N, N, y, z); enddo
       case (20)
          do i = 1, NREP; call k_mul(N, N, x, y); call k_mul(N, N, y, z); enddo
       end select
       tt(r) = (omp_get_wtime() - t0) * 1.d6 / merge(real(ng*16, dp), real(NREP, dp), which >= 8 .and. which <= 10)
       if (which == 19 .or. which == 20) tt(r) = tt(r)   ! per iteration (two regions [+ zgemm])
    enddo
    call sortr(tt)
    write(*,'(a,i0,a,a,a,f9.2,a,f9.2,a,f9.2)') 'N=', N, ' | ', label, ' | med us ', tt(3), '  min ', tt(1), '  max ', tt(NR5); flush(6)
  end subroutine
  subroutine k_empty_sync()
    ! stream sync via an empty target region (blocking)
    !$omp target
    !$omp end target
  end subroutine
  subroutine zg()
    integer :: ierr
    !$omp target data use_device_addr(GA, GB, w)
    ierr = cublasZgemm_v2(hb, 0, 0, N, N, 32, c_loc(cab(1)), c_loc(GA(1,1)), N, c_loc(GB(1,1)), 32, c_loc(cab(2)), c_loc(w(1,1)), N)
    !$omp end target data
  end subroutine
  subroutine sortr(v)
    real(dp), intent(inout) :: v(:)
    integer :: i, j; real(dp) :: tmp
    do i = 2, size(v)
       do j = i, 2, -1
          if (v(j) < v(j-1)) then; tmp = v(j); v(j) = v(j-1); v(j-1) = tmp; endif
       enddo
    enddo
  end subroutine
end program
