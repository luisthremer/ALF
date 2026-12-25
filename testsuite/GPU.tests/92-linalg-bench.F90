!> @brief
!> Time of each la_* operation of the build's backend on mapped data: 92-linalg-bench <n> <members> <repetitions> [single].
!> @details
!> The same program runs in every GPU build, so the vendor-free backend and a vendor library are compared on one card.
!> A grouped call that the backend refuses, and every call with "single", is one single call per member (method -1).
!> The time is the median over the repetitions after one warm-up call. It ends when a device kernel has read the last
!> element of each output, because a backend may only queue its work and la_device_sync does not wait in every backend.
!> No result is checked here (55-linalg-offload does that) and no limit is set. Square matrices; triangles and LU input have
!> a dominant diagonal.
program linalg_bench
  use iso_fortran_env, only: int64
  use omp_lib, only: omp_get_wtime, omp_is_initial_device
  use accelerate_mod, only: Accel_init, Accel_backend
  use accel_config_mod, only: Accel_check
  use comm_mod, only: comm_init, comm_finalize
  use linalg_mod, only: la_zgemm, la_ztrsm, la_zgeqrf, la_zunmqr, la_zqrpp, la_zgetrf, la_zgetri, la_zgemm_batch, &
       &                la_ztrsm_batch, la_zgeqrf_batch, la_zgetrf_batch, la_zgetri_batch, la_batch_reserve, la_device_sync, &
       &                la_device_finalize
  implicit none
  integer, parameter :: dp = kind(0.d0)
  complex(dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)
  character(len=10), parameter :: ops(10) = [character(len=10) :: 'gemm NN', 'gemm CN', 'gemm NC', 'trsm LUN', 'trsm LUC', &
       &                                     'trsm RUC', 'geqrf', 'unmqr LC', 'qrpp', 'getrf']
  complex(dp), allocatable :: a(:,:,:), a0(:,:,:), b(:,:,:), c(:,:,:), tau(:,:), work(:)
  real(dp), allocatable :: re(:,:,:), t(:)
  integer, allocatable :: ip(:,:), info(:)
  integer :: n, nw, nrep, i, w, r, op, method, inf
  integer(int64) :: s
  logical :: initial, single
  character(len=32) :: arg
  n = 64; nw = 16; nrep = 5
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg); read(arg,*) n
  endif
  if (command_argument_count() >= 2) then
     call get_command_argument(2, arg); read(arg,*) nw
  endif
  if (command_argument_count() >= 3) then
     call get_command_argument(3, arg); read(arg,*) nrep
  endif
  arg = ''
  if (command_argument_count() >= 4) call get_command_argument(4, arg)
  single = trim(arg) == 'single'
  call comm_init()
  call Accel_init()
  call Accel_check()
  !$omp target map(from: initial)
  initial = omp_is_initial_device()
  !$omp end target
  write(*,'(3A,L1,A,I0,A,I0)') 'backend = ', trim(Accel_backend()), ' initial device=', initial, ' n=', n, ' members=', nw
  s = int(n,int64)*n
  allocate(a(n,n,nw), a0(n,n,nw), b(n,n,nw), c(n,n,nw), tau(n,nw), work(64*n), re(n,n,nw), ip(n,nw), info(nw), t(nrep))
  call random_number(re); a0 = re - 0.5d0
  call random_number(re); a0 = a0 + (0.d0,1.d0)*(re - 0.5d0)
  b = a0
  do w = 1, nw
     do i = 1, n
        a0(i,i,w) = a0(i,i,w) + n
     enddo
  enddo
  a = a0; c = b; tau = zero; ip = 1
  !$omp target enter data map(to: a, a0, b, c, tau, ip)
  call la_batch_reserve(nw, n, .false.)
  do op = 1, size(ops)
     do r = 0, nrep
        if (op /= 8) call copy(a, a0)                    ! unmqr uses the factors geqrf left in a
        if (op /= 8 .or. r == 0) call copy(c, b)
        call finish()
        if (r > 0) t(r) = -omp_get_wtime()
        call run(op)
        call finish()
        if (r > 0) t(r) = t(r) + omp_get_wtime()
     enddo
     write(*,'(2A,ES12.4,A,I3)') ops(op), ' median s = ', median(t), '  method', method
  enddo
  method = -1
  do r = 0, nrep                                         ! inverse from the factors of the last getrf
     if (r > 0) t(r) = -omp_get_wtime()
     if (.not. single) call la_zgetri_batch(n, a, n, s, ip, c, n, s, nw, info, method)
     if (method < 0) then
        do w = 1, nw
           call la_zgetri(n, a(1,1,w), n, ip(1,w), work, size(work), inf)
        enddo
     endif
     call finish()
     if (r > 0) t(r) = t(r) + omp_get_wtime()
  enddo
  write(*,'(2A,ES12.4,A,I3)') 'getri     ', ' median s = ', median(t), '  method', method
  call la_device_finalize()
  write(*,'(A)') 'linalg bench done'
  call comm_finalize()
contains
  !> the work queued so far is complete
  subroutine finish()
    real(dp) :: x
    call la_device_sync()
    !$omp target map(from: x)
    x = dble(a(n,n,nw)) + dble(c(n,n,nw)) + dble(tau(n,nw))
    !$omp end target
    if (x /= x) write(*,'(A)') 'NaN in an output'
  end subroutine finish
  subroutine run(op)
    integer, intent(in) :: op
    character(len=1), parameter :: ta(3) = ['N', 'C', 'N'], tb(3) = ['N', 'N', 'C']
    character(len=1), parameter :: sd(3) = ['L', 'L', 'R'], tr(3) = ['N', 'C', 'C']
    method = -1
    select case (op)
    case (1:3)
       if (.not. single) call la_zgemm_batch(ta(op), tb(op), n, n, n, one, a, n, s, b, n, s, zero, c, n, s, nw, method)
       if (method >= 0) return
       do w = 1, nw
          call la_zgemm(ta(op), tb(op), n, n, n, one, a(1,1,w), n, b(1,1,w), n, zero, c(1,1,w), n)
       enddo
    case (4:6)
       if (.not. single) call la_ztrsm_batch(sd(op-3), tr(op-3), n, a, n, s, c, n, s, nw, method)
       if (method >= 0) return
       do w = 1, nw
          call la_ztrsm(sd(op-3), 'U', tr(op-3), 'N', n, n, one, a(1,1,w), n, c(1,1,w), n)
       enddo
    case (7)
       if (.not. single) call la_zgeqrf_batch(n, a, n, s, tau, int(n,int64), nw, info, method)
       if (method >= 0) return
       do w = 1, nw
          call la_zgeqrf(n, n, a(1,1,w), n, tau(1,w), work, size(work), inf)
       enddo
    case (8)
       do w = 1, nw
          call la_zunmqr('L', 'C', n, n, n, a(1,1,w), n, tau(1,w), c(1,1,w), n, work, size(work), inf)
       enddo
    case (9)
       do w = 1, nw
          call la_zqrpp(n, n, a(1,1,w), n, ip(1,w), tau(1,w), work, size(work), inf)
       enddo
    case (10)
       if (.not. single) call la_zgetrf_batch(n, a, n, s, ip, nw, info, method)
       if (method >= 0) return
       do w = 1, nw
          call la_zgetrf(n, n, a(1,1,w), n, ip(1,w), inf)
       enddo
    end select
  end subroutine run
  subroutine copy(x, y)
    complex(dp), intent(inout) :: x(n,n,nw)
    complex(dp), intent(in) :: y(n,n,nw)
    integer :: i, j, k
    !$omp target teams distribute parallel do collapse(3)
    do k = 1, nw
       do j = 1, n
          do i = 1, n
             x(i,j,k) = y(i,j,k)
          enddo
       enddo
    enddo
  end subroutine copy
  real(dp) function median(x)
    real(dp), intent(in) :: x(:)
    real(dp) :: y(size(x)), v
    integer :: i, j
    y = x
    do i = 2, size(y)
       v = y(i); j = i - 1
       do while (j >= 1)
          if (y(j) <= v) exit
          y(j+1) = y(j); j = j - 1
       enddo
       y(j+1) = v
    enddo
    median = y((size(y)+1)/2)
  end function median
end program linalg_bench
