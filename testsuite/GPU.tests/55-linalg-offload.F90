!> @brief
!> The vendor-free la_* variants (backend openmp_offload) against BLAS and LAPACK on the host, operation by operation.
!> @details
!> Random complex matrices of order 1, 2, 7, 16, 64 and 100, with np = n and np < n for rectangular shapes, groups of 1, 3
!> and 16 members, padded columns and a padded distance between members. The reference is the external BLAS/LAPACK routine on
!> unmapped copies, never a la_* routine.
!> Bound, fixed before the first run and the one of the vendor tests 55-linalg-hip and 86-batched-linalg: 1e-12 for
!> max |x - y| / max |y| over the entries of each member that
!> the call works on (without padding, stricter than those tests); pivots equal; everything else bit for bit unchanged.
!> The matrices are built so that this bound is a statement about the code and not about the condition: triangles and LU
!> input have a dominant diagonal n (LU: rows exchanged, so there is something to pivot).
!> Modes: "compare" (default; a GPU=offload build needs a device), "host" (the same checks with the target
!> regions on the host, asked for with Offload_on_host; what a GPU=host build always does), "mixed" (one operand not mapped: must stop; needs a
!> device) and "grouped" (a grouped call without a device: must stop).
program linalg_offload_test
  use iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  use omp_lib, only: omp_is_initial_device
  use accelerate_mod, only: Accel_init, Accel_backend
  use comm_mod, only: comm_init, comm_finalize
  use linalg_offload_mod, only: Offload_table, Offload_on_host, Offload_norm_order
  use linalg_mod, only: la_set_device, la_zgemm, la_zgemm_cr, la_ztrsm, la_zgeqrf, la_zunmqr, la_zqrpp, la_zgetrf, la_zgetri, &
       &                la_zgemm_batch, la_ztrsm_batch, la_zgeqrf_batch, la_zgetrf_batch, la_zgetri_batch, la_qrpp_order, &
       &                la_batch_available, la_batch_reserve, la_batch_workspace, la_not_finite, la_device_sync, la_device_finalize, &
       &                LA_BATCH_SINGLE, LA_BATCH_GROUP
  implicit none
  integer, parameter :: dp = kind(0.d0), i8 = int64
  real(dp), parameter :: TOL = 1.d-12
  complex(dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0), pad = (-7.d0,32.d0)
  complex(dp), parameter :: alpha = (0.7d0,-0.2d0), beta = (0.3d0,0.1d0)
  integer, parameter :: sizes(6) = [1, 2, 7, 16, 64, 100], groups(3) = [1, 3, 16], NOPS = 13
  character(len=12), parameter :: opname(NOPS) = [character(len=12) :: 'gemm', 'gemm batch', 'gemm_cr', 'trsm', 'trsm batch', &
       & 'geqrf', 'geqrf batch', 'unmqr', 'order', 'qrpp', 'getrf', 'getri', 'extreme QR']
  real(dp) :: worst(NOPS)
  integer :: checks(NOPS), bad(NOPS), is, ig, shape_no, i, seed_size
  character(len=16) :: mode
  logical :: initial
  external :: zgemm, ztrsm, zgeqrf, zunmqr, zgetrf, zgetri

  call comm_init()
  mode = 'compare'
  if (command_argument_count() >= 1) call get_command_argument(1, mode)
  call Accel_init()
  if (trim(Accel_backend()) == 'host') then
     call la_set_device(Offload_table())
     call Offload_on_host(.true.)
  else if (trim(mode) == 'host') then
     call Offload_on_host(.true.)
  endif
  !$omp target map(from: initial)
  initial = omp_is_initial_device()
  !$omp end target
  write(*,'(3A,L1)') 'backend = ', trim(Accel_backend()), ' initial device=', initial
  call random_seed(size=seed_size)
  call random_seed(put=[(17*i, i=1,seed_size)])
  worst = 0.d0; checks = 0; bad = 0
  if (trim(mode) == 'mixed') then
     call mixed()
  else if (trim(mode) == 'grouped') then
     call grouped()
  else if (initial .and. trim(Accel_backend()) /= 'host' .and. trim(mode) /= 'host') then
     write(*,'(A)') 'linalg offload test FAILED: no offload device, the target regions run on the host'
  else
     if (.not. la_batch_available()) call note(2, 1.d0, 'the batch interface is incomplete')
     do is = 1, size(sizes)
        call order_case(sizes(is), 3)
        do ig = 1, size(groups)
           do shape_no = 1, 2
              call products(sizes(is), max(1, sizes(is)/shape_no), groups(ig))
              call solves(sizes(is), max(1, sizes(is)/shape_no), groups(ig))
              call qr(sizes(is), max(1, sizes(is)/shape_no), groups(ig))
              call lu(sizes(is), max(1, sizes(is)/shape_no), groups(ig))
           enddo
        enddo
     enddo
     call special()
     call la_device_finalize()
     do i = 1, NOPS
        write(*,'(A,A,I7,A,I5,A,ES10.3)') opname(i), ': checks', checks(i), ' failed', bad(i), '  largest difference', worst(i)
     enddo
     if (all(bad == 0) .and. all(checks > 0)) then
        write(*,'(A)') 'linalg offload test PASSED'
     else
        write(*,'(A)') 'linalg offload test FAILED'
     endif
  endif
  call comm_finalize()

contains

  subroutine note(op, diff, what)
    integer, intent(in) :: op
    real(dp), intent(in) :: diff
    character(len=*), intent(in) :: what
    checks(op) = checks(op) + 1
    if (diff <= TOL) then
       worst(op) = max(worst(op), diff)
       return
    endif
    bad(op) = bad(op) + 1
    worst(op) = max(worst(op), diff)
    if (diff /= diff) worst(op) = huge(1.d0)
    if (bad(op) <= 5) write(*,'(4A,ES10.3)') 'FAIL: ', trim(opname(op)), ' ', what, diff
  end subroutine note

  subroutine note_exact(op, ok, what)
    integer, intent(in) :: op
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    call note(op, merge(0.d0, 1.d0, ok), what)
  end subroutine note_exact

  function text(what, n, np, nw) result(s)
    character(len=*), intent(in) :: what
    integer, intent(in) :: n, np, nw
    character(len=60) :: s
    write(s,'(A,3(1X,I0))') what, n, np, nw
  end function text

  !> bit test: a comparison x /= x is folded away with -ffast-math
  logical function not_finite(x)
    complex(dp), intent(in) :: x(:,:,:)
    integer :: i, j, w
    not_finite = .true.
    do w = 1, size(x,3)
       do j = 1, size(x,2)
          do i = 1, size(x,1)
             if (la_not_finite(dble(x(i,j,w))) .or. la_not_finite(aimag(x(i,j,w)))) return
          enddo
       enddo
    enddo
    not_finite = .false.
  end function not_finite

  !> largest difference in rows x cols of a member over the largest reference entry there, worst member; huge if an entry is
  !> NaN or if anything outside rows x cols (padding, columns the call does not touch) differs in a single bit
  real(dp) function dist(x, y, rows, cols)
    complex(dp), intent(in) :: x(:,:,:), y(:,:,:)
    integer, intent(in) :: rows, cols
    real(dp) :: diff, ref
    integer :: w
    dist = huge(1.d0)
    if (not_finite(x)) return
    if (any(x(rows+1:,:,:) /= y(rows+1:,:,:)) .or. any(x(:,cols+1:,:) /= y(:,cols+1:,:))) return
    dist = 0.d0
    do w = 1, size(x,3)
       diff = maxval(abs(x(1:rows,1:cols,w) - y(1:rows,1:cols,w)))
       ref = maxval(abs(y(1:rows,1:cols,w)))
       if (ref > 0.d0) then
          dist = max(dist, diff/ref)
       else if (diff > 0.d0) then
          dist = huge(1.d0)
       endif
    enddo
  end function dist

  !> random entries in rows x cols of each member, the padding elsewhere
  subroutine fill(x, rows, cols)
    complex(dp), intent(out) :: x(:,:,:)
    integer, intent(in) :: rows, cols
    real(dp), allocatable :: re(:,:,:), im(:,:,:)
    allocate(re(rows,cols,size(x,3)), im(rows,cols,size(x,3)))
    call random_number(re)
    call random_number(im)
    x = pad
    x(1:rows,1:cols,:) = cmplx(re - 0.5d0, im - 0.5d0, dp)
  end subroutine fill

  subroutine products(n, np, nw)
    integer, intent(in) :: n, np, nw
    character(len=1), parameter :: ops(3) = ['N', 'T', 'C']
    complex(dp), allocatable :: a(:,:,:), b(:,:,:), c(:,:,:), c0(:,:,:), ref(:,:,:)
    real(dp), allocatable :: r(:,:,:)
    integer :: ld, nc, ia, ib, w, method, ib2
    integer(i8) :: pitch
    complex(dp) :: bt
    ld = n + 3; nc = n + 2; pitch = int(ld,i8)*nc
    allocate(a(ld,nc,nw), b(ld,nc,nw), c(ld,nc,nw), c0(ld,nc,nw), ref(ld,nc,nw), r(ld,nc,nw))
    call fill(a, n, n); call fill(b, n, n); call fill(c0, n, n)
    call random_number(r)
    !$omp target enter data map(to: a, b, r) map(alloc: c)
    do ia = 1, 3
       do ib = 1, 3
          do ib2 = 1, 2                                  ! the products n x np (inner n) and np x n (inner np), beta /= 0 and 0
             bt = merge(beta, zero, ib2 == 1)
             ref = c0
             do w = 1, nw
                if (ib2 == 1) then
                   call zgemm(ops(ia), ops(ib), n, np, n, alpha, a(1,1,w), ld, b(1,1,w), ld, bt, ref(1,1,w), ld)
                else
                   call zgemm(ops(ia), ops(ib), np, n, np, alpha, a(1,1,w), ld, b(1,1,w), ld, bt, ref(1,1,w), ld)
                endif
             enddo
             c = c0
             if (ib2 == 2) c(1:np,1:n,:) = cmplx(ieee_value(1.d0, ieee_quiet_nan), 0.d0, dp)   ! beta = 0: C must not be read
             !$omp target update to(c)
             do w = 1, nw
                if (ib2 == 1) then
                   call la_zgemm(ops(ia), ops(ib), n, np, n, alpha, a(1,1,w), ld, b(1,1,w), ld, bt, c(1,1,w), ld)
                else
                   call la_zgemm(ops(ia), ops(ib), np, n, np, alpha, a(1,1,w), ld, b(1,1,w), ld, bt, c(1,1,w), ld)
                endif
             enddo
             !$omp target update from(c)
             call note(1, dist(c, ref, merge(n,np,ib2==1), merge(np,n,ib2==1)), text(ops(ia)//ops(ib), n, np, nw))
             c = c0
             !$omp target update to(c)
             if (ib2 == 1) then
                call la_zgemm_batch(ops(ia), ops(ib), n, np, n, alpha, a, ld, pitch, b, ld, pitch, bt, c, ld, pitch, nw, method)
             else
                call la_zgemm_batch(ops(ia), ops(ib), np, n, np, alpha, a, ld, pitch, b, ld, pitch, bt, c, ld, pitch, nw, method)
             endif
             call la_device_sync()
             !$omp target update from(c)
             call note(2, dist(c, ref, merge(n,np,ib2==1), merge(np,n,ib2==1)), text(ops(ia)//ops(ib), n, np, nw))
             call note_exact(2, method == merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, nw == 1), 'method')
          enddo
       enddo
    enddo
    ref = c0
    do w = 1, nw
       ref(1:n,1:np,w) = matmul(a(1:n,1:n,w), cmplx(r(1:n,1:np,w), 0.d0, dp))
    enddo
    c = c0
    !$omp target update to(c)
    do w = 1, nw
       call la_zgemm_cr(n, np, n, a(1,1,w), ld, r(1,1,w), ld, c(1,1,w), ld)
    enddo
    !$omp target exit data map(from: c) map(delete: a, b, r)
    call note(3, dist(c, ref, n, np), text('N real', n, np, nw))
  end subroutine products

  subroutine solves(n, np, nw)
    integer, intent(in) :: n, np, nw
    character(len=1), parameter :: ops(3) = ['N', 'T', 'C'], sides(2) = ['L', 'R'], tri(2) = ['U', 'L'], dia(2) = ['N', 'U']
    complex(dp), allocatable :: a(:,:,:), u(:,:,:), b0(:,:,:), b(:,:,:), ref(:,:,:)
    integer :: ld, nc, w, j, s, t, k, d, m1, n1, method
    integer(i8) :: pitch
    ld = n + 2; nc = n + 1; pitch = int(ld,i8)*nc
    allocate(a(ld,nc,nw), u(ld,nc,nw), b0(ld,nc,nw), b(ld,nc,nw), ref(ld,nc,nw))
    call fill(a, n, n); call fill(b0, n, n)
    u = a
    do w = 1, nw
       do j = 1, n
          a(j,j,w) = a(j,j,w) + n                        ! both triangles are present: the wrong one must not be read
          u(:,j,w) = a(:,j,w)/n                          ! the same with a dominant unit diagonal
       enddo
    enddo
    !$omp target enter data map(to: a, u) map(alloc: b)
    do s = 1, 2
       m1 = merge(n, np, s == 1)
       n1 = merge(np, n, s == 1)
       do k = 1, 3
          do t = 1, 2
             do d = 1, 2
                ref = b0
                b = b0
                !$omp target update to(b)
                do w = 1, nw
                   if (d == 1) then
                      call ztrsm(sides(s), tri(t), ops(k), dia(d), m1, n1, alpha, a(1,1,w), ld, ref(1,1,w), ld)
                      call la_ztrsm(sides(s), tri(t), ops(k), dia(d), m1, n1, alpha, a(1,1,w), ld, b(1,1,w), ld)
                   else
                      call ztrsm(sides(s), tri(t), ops(k), dia(d), m1, n1, alpha, u(1,1,w), ld, ref(1,1,w), ld)
                      call la_ztrsm(sides(s), tri(t), ops(k), dia(d), m1, n1, alpha, u(1,1,w), ld, b(1,1,w), ld)
                   endif
                enddo
                !$omp target update from(b)
                call note(4, dist(b, ref, m1, n1), text(sides(s)//tri(t)//ops(k)//dia(d), n, np, nw))
             enddo
          enddo
          ref = b0
          do w = 1, nw
             call ztrsm(sides(s), 'U', ops(k), 'N', n, n, one, a(1,1,w), ld, ref(1,1,w), ld)
          enddo
          b = b0
          !$omp target update to(b)
          call la_ztrsm_batch(sides(s), ops(k), n, a, ld, pitch, b, ld, pitch, nw, method)
          call la_device_sync()
          !$omp target update from(b)
          call note(5, dist(b, ref, n, n), text(sides(s)//ops(k), n, n, nw))
          call note_exact(5, method == merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, nw == 1), 'method')
       enddo
    enddo
    !$omp target exit data map(delete: a, u, b)
  end subroutine solves

  !> factors, Q and the pre-pivoted form of n x np (tall) and np x n (wide) matrices; groups are square
  subroutine qr(n, np, nw)
    integer, intent(in) :: n, np, nw
    character(len=1), parameter :: ops(2) = ['N', 'C'], sides(2) = ['L', 'R']
    complex(dp), allocatable :: a(:,:,:), a0(:,:,:), f(:,:,:), tau(:,:), th(:,:), c0(:,:,:), c(:,:,:), ref(:,:,:), work(:)
    real(dp) :: nrm(n)
    integer, allocatable :: ip(:,:)
    integer :: ld, nc, w, j, info, infos(nw), method, s, k, m1, n1, wide, iph(n)
    integer(i8) :: pitch
    real(dp), external :: dznrm2
    ld = n + 3; nc = n + 1; pitch = int(ld,i8)*nc
    allocate(a(ld,nc,nw), a0(ld,nc,nw), f(ld,nc,nw), tau(n+2,nw), th(n+2,nw), c0(ld,nc,nw), c(ld,nc,nw), ref(ld,nc,nw))
    allocate(work(64*ld), ip(n,nw))
    call fill(a0, n, n); call fill(c0, n, n)
    !$omp target enter data map(alloc: a, tau, c, f, th, ip)
    do wide = 0, 1
       m1 = merge(n, np, wide == 0)
       n1 = merge(np, n, wide == 0)
       f = a0; th = pad
       a = a0; tau = pad
       !$omp target update to(a, tau)
       do w = 1, nw
          call zgeqrf(m1, n1, f(1,1,w), ld, th(1,w), work, size(work), info)
          call la_zgeqrf(m1, n1, a(1,1,w), ld, tau(1,w), work, size(work), info)
          call note_exact(6, info == 0, 'info')
       enddo
       !$omp target update from(a, tau)
       call note(6, dist(a, f, m1, n1), text('factors', m1, n1, nw))
       call note(6, dist(reshape(tau,[n+2,1,nw]), reshape(th,[n+2,1,nw]), np, 1), text('tau', m1, n1, nw))
    enddo
    ! Q of the tall factorisation, from LAPACK's factors on both sides of the comparison
    f = a0; th = pad
    do w = 1, nw
       call zgeqrf(n, np, f(1,1,w), ld, th(1,w), work, size(work), info)
    enddo
    !$omp target update to(f, th)
    do s = 1, 2
       m1 = merge(n, max(1, np/2), s == 1)
       n1 = merge(max(1, np/2), n, s == 1)
       do k = 1, 2
          ref = c0
          c = c0
          !$omp target update to(c)
          do w = 1, nw
             call zunmqr(sides(s), ops(k), m1, n1, np, f(1,1,w), ld, th(1,w), ref(1,1,w), ld, work, size(work), info)
             call la_zunmqr(sides(s), ops(k), m1, n1, np, f(1,1,w), ld, th(1,w), c(1,1,w), ld, work, size(work), info)
             call note_exact(8, info == 0, 'info')
          enddo
          !$omp target update from(c)
          call note(8, dist(c, ref, m1, n1), text(sides(s)//ops(k), n, np, nw))
       enddo
    enddo
    ! group of square matrices
    f = a0; th = pad
    a = a0; tau = pad
    !$omp target update to(a, tau)
    do w = 1, nw
       call zgeqrf(n, n, f(1,1,w), ld, th(1,w), work, size(work), info)
    enddo
    call la_zgeqrf_batch(n, a, ld, pitch, tau, int(n+2,i8), nw, infos, method)
    call la_device_sync()
    !$omp target update from(a, tau)
    call note(7, dist(a, f, n, n), text('factors', n, n, nw))
    call note(7, dist(reshape(tau,[n+2,1,nw]), reshape(th,[n+2,1,nw]), n, 1), text('tau', n, n, nw))
    call note_exact(7, all(infos == 0) .and. method == merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, nw == 1), 'status')
    ! pre-pivoted QR; columns of very different size in a random order
    do j = 1, n
       call random_number(nrm(1))
       a0(1:n,j,:) = a0(1:n,j,:)*10.d0**(8.d0*(nrm(1) - 0.5d0))
    enddo
    f = a0; th = pad
    a = a0; tau = pad; ip = -1
    !$omp target update to(a, tau, ip)
    do w = 1, nw
       do j = 1, np
          nrm(j) = dznrm2(n, a0(1,j,w), 1)
       enddo
       call la_qrpp_order(np, nrm, iph)                  ! the host order, the specification of the integers
       do j = 1, np
          f(1:n,j,w) = a0(1:n,iph(j),w)
       enddo
       call zgeqrf(n, np, f(1,1,w), ld, th(1,w), work, size(work), info)
       call la_zqrpp(n, np, a(1,1,w), ld, ip(1,w), tau(1,w), work, size(work), info)
       call note_exact(10, info == 0 .and. all(ip(1:np,w) == iph(1:np)), 'host pivots')
       if (.not. initial) ip(:,w) = -1                   ! without a device both copies are the same memory
       !$omp target update from(ip)
       call note_exact(10, all(ip(1:np,w) == iph(1:np)), 'device pivots')
    enddo
    !$omp target update from(a, tau)
    call note(10, dist(a, f, n, np), text('factors', n, np, nw))
    call note(10, dist(reshape(tau,[n+2,1,nw]), reshape(th,[n+2,1,nw]), np, 1), text('tau', n, np, nw))
    !$omp target exit data map(delete: a, tau, c, f, th, ip)
  end subroutine qr

  subroutine lu(n, np, nw)
    integer, intent(in) :: n, np, nw
    complex(dp), allocatable :: a(:,:,:), a0(:,:,:), f(:,:,:), c(:,:,:), work(:)
    integer, allocatable :: ip(:,:), iph(:,:)
    integer :: ld, nc, w, j, info, infos(nw), method, wide, m1, n1
    integer(i8) :: pitch
    ld = n + 1; nc = n + 2; pitch = int(ld,i8)*nc
    allocate(a(ld,nc,nw), a0(ld,nc,nw), f(ld,nc,nw), c(ld,nc,nw), ip(n,nw), iph(n,nw), work(64*ld))
    call fill(a0, n, n)
    do w = 1, nw
       do j = 1, n
          a0(1+mod(j*3+w,n),j,w) = a0(1+mod(j*3+w,n),j,w) + n    ! large entries off the diagonal (n = 3 k: LU still exists)
       enddo
    enddo
    !$omp target enter data map(alloc: a, c, ip)
    do wide = 0, 1
       m1 = merge(n, np, wide == 0)
       n1 = merge(np, n, wide == 0)
       a = a0; f = a0; ip = -1; iph = -1
       !$omp target update to(a, ip)
       do w = 1, nw
          call zgetrf(m1, n1, f(1,1,w), ld, iph(1,w), info)
          call la_zgetrf(m1, n1, a(1,1,w), ld, ip(1,w), info)
          call note_exact(11, info == 0, 'info')
       enddo
       !$omp target update from(a, ip)
       call note(11, dist(a, f, m1, n1), text('factors', m1, n1, nw))
       call note_exact(11, all(ip == iph), text('pivots', m1, n1, nw))
    enddo
    a = a0; f = a0; c = pad
    !$omp target update to(a, c)
    call la_zgetrf_batch(n, a, ld, pitch, ip, nw, infos, method)
    call la_device_sync()
    call note_exact(11, all(infos == 0) .and. method == merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, nw == 1), 'group status')
    call la_zgetri_batch(n, a, ld, pitch, ip, c, ld, pitch, nw, infos, method)
    call la_device_sync()
    call note_exact(12, all(infos == 0) .and. method == merge(LA_BATCH_SINGLE, LA_BATCH_GROUP, nw == 1), 'group status')
    !$omp target update from(a, ip, c)
    do w = 1, nw
       call zgetrf(n, n, f(1,1,w), ld, iph(1,w), info)
    enddo
    call note(11, dist(a, f, n, n), text('group factors', n, n, nw))
    call note_exact(11, all(ip == iph), text('group pivots', n, n, nw))
    do w = 1, nw
       call zgetri(n, f(1,1,w), ld, iph(1,w), work, size(work), info)
       call la_zgetri(n, a(1,1,w), ld, ip(1,w), work, size(work), info)
       call note_exact(12, info == 0, 'info')
    enddo
    !$omp target update from(a)
    call note(12, dist(a, f, n, n), text('inverse', n, n, nw))
    f(n+1:,:,:) = pad
    call note(12, dist(c, f, n, n), text('group inverse', n, n, nw))
    !$omp target exit data map(delete: a, c, ip)
  end subroutine lu

  !> the order of la_qrpp_order for norms with many ties, and the refusal of a NaN or Inf norm
  subroutine order_case(n, nw)
    integer, intent(in) :: n, nw
    real(dp) :: nrm(n,nw)
    integer :: ip(n,nw), iph(n,nw), w
    call random_number(nrm)
    nrm(:,1) = anint(4*nrm(:,1))
    nrm(:,2) = 1.d0
    do w = 1, nw
       call la_qrpp_order(n, nrm(1,w), iph(1,w))
    enddo
    !$omp target enter data map(to: nrm) map(alloc: ip)
    call Offload_norm_order(nw, n, nrm, ip)
    !$omp target exit data map(from: ip) map(delete: nrm)
    call note_exact(9, all(ip == iph), text('order', n, n, nw))
    nrm(n,2) = ieee_value(1.d0, ieee_quiet_nan)
    nrm(1,3) = ieee_value(1.d0, ieee_positive_inf)
    !$omp target enter data map(to: nrm) map(alloc: ip)
    call Offload_norm_order(nw, n, nrm, ip)
    !$omp target exit data map(from: ip) map(delete: nrm)
    call note_exact(9, all(ip(:,1) == iph(:,1)) .and. all(ip(:,2:3) == 0), text('not finite', n, n, nw))
  end subroutine order_case

  !> entries near the ends of the exponent range, zero columns, the unit matrix, NaN input, singular members
  subroutine special()
    integer, parameter :: n = 40
    complex(dp) :: a(n,n,2), f(n,n,2), tau(n,2), th(n,2), work(64*n), c(n,n,2)
    real(dp) :: scale
    integer :: j, k, info, ip(n,2), iph(n), infos(2), method
    call fill(a, n, n)
    do j = 1, n
       scale = 10.d0**(merge(160, -160, mod(j,2) == 0))
       a(:,j,1) = a(:,j,1)*scale
    enddo
    a(:,:,2) = zero
    do j = 1, n
       if (j /= 5) a(j,j,2) = one                        ! unit matrix with one zero column: every tau is 0
    enddo
    f = a
    do k = 1, 2
       call zgeqrf(n, n, f(1,1,k), n, th(1,k), work, size(work), info)
    enddo
    !$omp target enter data map(to: a) map(alloc: tau)
    call la_zgeqrf_batch(n, a, n, int(n*n,i8), tau, int(n,i8), 2, infos, method)
    call la_device_sync()
    !$omp target exit data map(from: a, tau)
    do j = 1, n                                          ! R above the diagonal has the size of the column
       scale = 10.d0**(merge(160, -160, mod(j,2) == 0))
       a(1:j,j,1) = a(1:j,j,1)/scale
       f(1:j,j,1) = f(1:j,j,1)/scale
    enddo
    call note(13, dist(a, f, n, n), 'columns of size 1e+-160 and a unit matrix')
    call note(13, dist(reshape(tau,[n,1,2]), reshape(th,[n,1,2]), n, 1), 'tau')
    call fill(a, n, n)
    a(3,7,1) = cmplx(0.d0, ieee_value(1.d0, ieee_quiet_nan), dp)
    a(4,8,2) = cmplx(ieee_value(1.d0, ieee_positive_inf), 0.d0, dp)
    !$omp target enter data map(to: a) map(alloc: tau, ip)
    do k = 1, 2
       call la_zqrpp(n, n, a(1,1,k), n, ip(1,k), tau(1,k), work, size(work), info)
       call note_exact(10, info == -101, 'NaN or Inf not reported')
    enddo
    !$omp target exit data map(delete: a, tau, ip)
    ! one singular member of two
    call fill(a, n, n)
    a(:,2,2) = zero
    f = a
    c = zero
    !$omp target enter data map(to: a, c) map(alloc: ip)
    call la_zgetrf_batch(n, a, n, int(n*n,i8), ip, 2, infos, method)
    call zgetrf(n, n, f(1,1,2), n, iph, info)
    call note_exact(11, infos(1) == 0 .and. infos(2) == info .and. info == 2, 'singular member')
    call la_zgetri_batch(n, a, n, int(n*n,i8), ip, c, n, int(n*n,i8), 2, infos, method)
    call note_exact(12, infos(1) == 0 .and. infos(2) == 2, 'singular member')
    !$omp target exit data map(delete: a, c, ip)
    ! a NaN in the input reaches the result: it is not lost in the search for the largest entry and does not stop the run
    do k = 1, 3
       call fill(a, n, n)
       call fill(c, n, n)
       a(merge(20, 9, k < 3),9,1) = cmplx(ieee_value(1.d0, ieee_quiet_nan), 0.d0, dp)
       tau = zero
       !$omp target enter data map(to: a, c, tau) map(alloc: ip)
       if (k == 1) call la_zgeqrf(n, n, a(1,1,1), n, tau(1,1), work, size(work), info)
       if (k == 2) call la_zgetrf(n, n, a(1,1,1), n, ip(1,1), info)
       if (k == 3) call la_ztrsm('L', 'U', 'N', 'N', n, n, one, a(1,1,1), n, c(1,1,1), n)
       !$omp target exit data map(from: a, c, tau) map(delete: ip)
       if (k == 1) call note_exact(6, la_not_finite(dble(tau(9,1))) .and. not_finite(a(9:9,9:9,1:1)), 'NaN lost')
       if (k == 2) call note_exact(11, not_finite(a(9:9,9:9,1:1)), 'NaN lost')
       if (k == 3) call note_exact(4, not_finite(c(1:9,1:1,1:1)), 'NaN lost')
    enddo
    ! inner size 0: C = beta C
    call fill(c, n, n)
    f = beta*c
    !$omp target enter data map(to: a, c)
    call la_zgemm('N', 'N', n, n, 0, alpha, a(1,1,1), n, a(1,1,2), n, beta, c(1,1,1), n)
    call la_zgemm('N', 'N', n, n, 0, alpha, a(1,1,1), n, a(1,1,2), n, beta, c(1,1,2), n)
    !$omp target exit data map(from: c) map(delete: a)
    call note(1, dist(c, f, n, n), 'inner size 0')
    ! the reservation covers the calls it is made for
    call la_batch_reserve(2, n, .true.)
    call note_exact(2, la_batch_workspace(2, n, .true.) > la_batch_workspace(2, n, .false.), 'work space')
  end subroutine special

  subroutine grouped()
    complex(dp) :: a(4,4,2), tau(4,2)
    integer :: info(2), method
    a = one; tau = zero
    call la_zgeqrf_batch(4, a, 4, 16_i8, tau, 4_i8, 2, info, method)
    write(*,'(A)') 'linalg offload test: NOT STOPPED'
  end subroutine grouped

  subroutine mixed()
    complex(dp) :: a(4,4), b(4,4), c(4,4)
    a = one; b = one; c = zero
    !$omp target enter data map(to: a)
    call la_zgemm('N', 'N', 4, 4, 4, one, a, 4, b, 4, zero, c, 4)
    write(*,'(A)') 'linalg offload test: NOT STOPPED'
  end subroutine mixed
end program linalg_offload_test
