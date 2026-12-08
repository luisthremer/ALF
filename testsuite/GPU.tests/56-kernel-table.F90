!> @brief
!> S3, every GPU build: the kernel table (accel_kernels_mod) against the generic bodies, on the device.
!> @details Accel_start fills the table (Backend_start); every kernel tested here runs twice on the same device data, once
!> with an empty table (the generic OpenMP body of the device variant) and once with the installed table (the backend's
!> kernel); results must agree to TOL relative (a backend kernel may sum in another order). The "installed:" line says which
!> entries were tested. A table with none of them installed FAILS (it would compare the generic body with itself, #93):
!> CMakeLists.txt registers the test only for the backends that install some (oneMKL/SYCL, HIP), so on such a build an
!> empty table means the backend did not install its kernels.
!> Kernels: k_phase (cs(1), cs(2) and the S1 det cs(6), sgn +-1, cj T/F, tau from the device QR including tau = 0 entries),
!> k_det_phase (cs(4) normalised, cs(5) raw, pivot swaps, a zero pivot), k_cgr_phase (nvar 1/2, dev 0/1, bad 1), k_scale_cols,
!> k_rowdiv, k_colinv, k_tpup (default build), k_perm_rows, k_iperm_cols, k_triu, k_testscale (an Inf entry), and the
!> equal-time correlations k_corr (kinds Green, SpinSUN, Den, SpinMz).  Orders 37 and 200 (not multiples of the wave size
!> 64).  Negative control: a perturbed tau(2) must change cs(6) beyond TOL.
!> Prints "kernel table test PASSED" or "... FAILED".
program kernel_table_test
  use gpu_stab_mod, only: k_phase, k_det_phase, k_cgr_phase, k_scale_cols, k_rowdiv, k_colinv, k_perm_rows, k_iperm_cols, &
       &                  k_triu, k_testscale
#if !defined(STABLOG)
  use gpu_stab_mod, only: k_tpup
#endif
  use gpu_measure_mod, only: k_corr
  use device_memory_mod, only: o_jc, acc, acc0, ob_ti, ob_te, ob_tc, ob_tg, ob_vacc, Dev_map_obs, Dev_unmap_obs, &
       &                       Sync_to_device, Sync_to_host
  use accel_kernels_mod, only: accel_kernels_t, Kernels_get, Kernels_install
  use linalg_mod, only: la_zgeqrf
  use accelerate_mod, only: Accel_init, Accel_start
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
  use gpu_test_debug_mod, only: Test_accel_from_env
  use accel_config_mod, only: Accel_check
  implicit none
  integer, parameter :: dp = kind(0.d0)
  real(dp), parameter :: TOL = 1.d-12
  integer :: nfail, k, n
  integer, parameter :: ns(2) = [37, 200]
  complex(dp), allocatable :: A(:,:), A0(:,:), B(:,:), R(:,:), X1(:,:), X2(:,:), tau(:), D(:), D2(:)
  complex(dp) :: cs(8)
  integer, allocatable :: ipiv(:), perm(:)
  type(accel_kernels_t) :: full, none

  call Accel_init()                ! device variants of the la_* and the backend settings
  call Test_accel_from_env()
  call Accel_check()
  call Accel_start()               ! the backend fills the kernel table (not with generic_kernels = .true.)
  full = Kernels_get()
  nfail = 0
  call show_installed()
  do k = 1, 2
     call run_order(ns(k))
  enddo
  call run_corr()
  if (nfail == 0) then
     write(*,'(A)') 'kernel table test PASSED'
  else
     write(*,'(A,I0,A)') 'kernel table test FAILED (', nfail, ' checks)'
  endif

contains

  subroutine rnd(X)
    complex(dp), intent(out) :: X(:,:)
    real(dp) :: re(size(X,1),size(X,2)), im(size(X,1),size(X,2))
    call random_number(re); call random_number(im)
    X = cmplx(re - 0.5d0, im - 0.5d0, dp)
  end subroutine rnd

  subroutine run_order(nn)
    integer, intent(in) :: nn
    complex(dp) :: c1(8), c2(8), c0(8), wq(1)
    complex(dp), allocatable :: wk(:)
    real(dp) :: rs(16), rs1(16)
    real(dp), allocatable :: dre(:)
    integer :: i, j, kk, info, sgn, nvar, dev, cjl
    logical :: cj
    character(len=40) :: lab

    n = nn
    if (allocated(A)) deallocate(A, A0, B, R, X1, X2, tau, D, D2, ipiv, perm)
    allocate(A(n,n), A0(n,n), B(n,n), R(n,n), X1(n,n), X2(n,n), tau(n), D(n), D2(n), ipiv(n), perm(n), dre(n))
    call rnd(A0); call rnd(B)
    do i = 1, n
       A0(i,i) = A0(i,i) + 3.d0
    enddo
    call random_number(dre)
    D = cmplx(dre + 0.5d0, 0.d0, dp)                         ! real positive scales (as the D of a UDV state)
    call rnd(R)
    D2(:) = D(:) * cmplx(1.d0, 0.3d0, dp)                    ! complex divisors for k_rowdiv
    do i = 1, n
       perm(i) = i
    enddo
    do i = n, 2, -1                                          ! deterministic shuffle
       j = 1 + mod(7*i + 3, i)
       call swap_i(perm(i), perm(j))
    enddo
    ipiv = [(i, i=1,n)]
    ipiv(2) = 5; ipiv(7) = 9; ipiv(n) = n                     ! three pivot swaps (one is the identity)
    !$omp target enter data map(alloc: A, B, R, X1, tau, D, D2, cs, rs, ipiv, perm)

    ! ---- tau and R from the device QR, with a tau = 0 column ----
    A = A0
    A(2:n,1) = (0.d0, 0.d0); A(1,1) = (2.d0, 0.d0)            ! real alpha and zero x: zlarfg gives tau(1) = 0
    !$omp target update to(A)
    call la_zgeqrf(n, n, A, n, tau, wq, -1, info)
    allocate(wk(max(1,int(dble(wq(1))))))
    call la_zgeqrf(n, n, A, n, tau, wk, size(wk), info)
    !$omp target update from(tau)
    if (info /= 0 .or. tau(1) /= (0.d0,0.d0)) call fail('setup: device QR (info or tau(1) = 0 case)')
    !$omp target update to(D, D2, R, ipiv, perm, B)

    ! ---- k_phase ----
    do sgn = -1, 1, 2
       do cjl = 0, 1
          cj = (cjl == 1)
          write(lab,'(A,I0,A,I2,A,L1)') 'k_phase n=', n, ' sgn=', sgn, ' cj=', cj
          call k_on(.false.); call k_phase(n, A, n, sgn, cj, cs, tau); call get_cs(c1)
          call k_on(.true.);  call k_phase(n, A, n, sgn, cj, cs, tau); call get_cs(c2)
          call cmp_c(trim(lab)//' cs(1,2,6)', [c1(1), c1(2), c1(6)], [c2(1), c2(2), c2(6)])
       enddo
    enddo
    ! negative control: tau(2) perturbed in the second run must change cs(6)
    call k_phase(n, A, n, 1, .false., cs, tau); call get_cs(c0)
    tau(2) = tau(2) * cmplx(1.d0, 1.d-3, dp)
    !$omp target update to(tau)
    call k_phase(n, A, n, 1, .false., cs, tau); call get_cs(c2)
    if (abs(c2(6) - c0(6)) <= TOL) call fail('k_phase negative control (perturbed tau not seen in cs(6))')
    tau(2) = tau(2) / cmplx(1.d0, 1.d-3, dp)
    !$omp target update to(tau)

    ! ---- k_det_phase (LU-like diagonal of A0, pivot swaps; then a zero pivot) ----
    do kk = 1, 2
       A = A0
       if (kk == 2) A(3,3) = (0.d0, 0.d0)
       !$omp target update to(A)
       call k_on(.false.); call k_det_phase(n, A, n, ipiv, cs); call get_cs(c1)
       call k_on(.true.);  call k_det_phase(n, A, n, ipiv, cs); call get_cs(c2)
       write(lab,'(A,I0,A,I0)') 'k_det_phase n=', n, ' case ', kk
       call cmp_c(trim(lab)//' cs(4,5)', [c1(4), c1(5)], [c2(4), c2(5)])
       if (kk == 2 .and. abs(c2(4)) /= 0.d0) call fail('k_det_phase: zero pivot must give cs(4) = 0')
    enddo

    ! ---- k_cgr_phase (T = R factor of the QR, tau of the QR; tracked phase in cs(7)) ----
    A = A0
    !$omp target update to(A)
    call la_zgeqrf(n, n, A, n, tau, wk, size(wk), info)
    do nvar = 1, 2
       do dev = 0, 1
          cs = (0.d0, 0.d0); cs(7) = exp(cmplx(0.d0, 0.7d0, dp))
          !$omp target update to(cs)
          call k_on(.false.); call k_cgr_phase(n, A, n, tau, cs, nvar, -1, 0, exp(cmplx(0.d0, -0.4d0, dp)), dev); call get_cs(c1)
          call k_on(.true.);  call k_cgr_phase(n, A, n, tau, cs, nvar, -1, 0, exp(cmplx(0.d0, -0.4d0, dp)), dev); call get_cs(c2)
          write(lab,'(A,I0,A,I0,A,I0)') 'k_cgr_phase n=', n, ' nvar=', nvar, ' dev=', dev
          call cmp_c(trim(lab), [c1(3)], [c2(3)])
       enddo
    enddo
    call k_on(.false.); call k_cgr_phase(n, A, n, tau, cs, 1, 1, 1, (1.d0,0.d0), 0); call get_cs(c1)
    call k_on(.true.);  call k_cgr_phase(n, A, n, tau, cs, 1, 1, 1, (1.d0,0.d0), 0); call get_cs(c2)
    call cmp_c('k_cgr_phase bad=1', [c1(3)], [c2(3)])

    ! ---- element-wise kernels ----
    call mat2('k_scale_cols', 1); call mat2('k_rowdiv', 2); call mat2('k_colinv', 3); call mat2('k_triu', 4)
    call mat2('k_perm_rows', 5); call mat2('k_iperm_cols', 6)
#if !defined(STABLOG)
    call mat2('k_tpup', 7)
#endif

    ! ---- k_testscale (one Inf scale) ----
    D(n/2) = cmplx(ieee_value(1.d0, ieee_positive_inf), 0.d0, dp)
    !$omp target update to(D)
    call k_on(.false.)
    call k_testscale(n, D, rs)
    !$omp target update from(rs(1:3))
    rs1 = rs
    call k_on(.true.)
    call k_testscale(n, D, rs)
    !$omp target update from(rs(1:3))
    if (any(rs(1:3) /= rs1(1:3)) .or. nint(rs(1)) /= 1) call fail('k_testscale (Inf count, D(1), D(n))')
    write(*,'(A,I0,A,3ES12.4)') 'k_testscale n=', n, ': ', rs(1:3)

    !$omp target exit data map(delete: A, B, R, X1, tau, D, D2, cs, rs, ipiv, perm)
    call k_on(.true.)
  end subroutine run_order

    !> on: the table filled by the backend; off: an empty table (the generic bodies)
    subroutine k_on(on)
      logical, intent(in) :: on
      if (on) then
         call Kernels_install(full)
      else
         call Kernels_install(none)
      endif
    end subroutine k_on

  subroutine show_installed()
    character(len=400) :: line
    line = ''
    if (associated(full%phase)) line = trim(line)//' phase'
    if (associated(full%det_phase)) line = trim(line)//' det_phase'
    if (associated(full%cgr_phase)) line = trim(line)//' cgr_phase'
    if (associated(full%scale_cols)) line = trim(line)//' scale_cols'
    if (associated(full%rowdiv)) line = trim(line)//' rowdiv'
    if (associated(full%colinv)) line = trim(line)//' colinv'
    if (associated(full%tpup)) line = trim(line)//' tpup'
    if (associated(full%perm)) line = trim(line)//' perm'
    if (associated(full%triu)) line = trim(line)//' triu'
    if (associated(full%testscale)) line = trim(line)//' testscale'
    if (associated(full%corr)) line = trim(line)//' corr'
    if (len_trim(line) == 0) then
       write(*,'(A)') 'installed: none (generic bodies only)'
       call fail('no kernel of this test installed: the generic body would be compared with itself')
    else
       write(*,'(2A)') 'installed:', trim(line)
    endif
  end subroutine show_installed

  !> k_corr, all four kinds, generic body against the installed kernel (vend = .true.: the pool layout fits)
  subroutine run_corr()
    integer, parameter :: NN = 37, NO = 2, NFL = 2, ND = NN*NO, NK = 3
    complex(dp), allocatable :: Gm(:,:,:), a1(:,:,:,:,:), b1(:,:)
    integer :: inv(NN,NO), I, J, no1, kind_k, nfl_k, pass
    character(len=40) :: lab
    real(dp) :: re(ND,ND), im(ND,ND)

    allocate(Gm(ND,ND,NFL), o_jc(NN,NN), acc(NN,1,NO,NO,NK), acc0(NO,NK))
    allocate(ob_ti(1), ob_te(1,1), ob_tc(1), ob_tg(1,1), ob_vacc(1)); ob_ti = 0; ob_te = 0; ob_tc = 0; ob_tg = 0; ob_vacc = 0
    do nfl_k = 1, NFL
       call random_number(re); call random_number(im)
       Gm(:,:,nfl_k) = cmplx(re - 0.5d0, im - 0.5d0, dp)
    enddo
    do I = 1, NN
       do J = 1, NN
          o_jc(I,J) = 1 + mod(I + J + 3*I*J, NN)                ! a partner table (any map into 1..N)
       enddo
    enddo
    do no1 = 1, NO
       do I = 1, NN
          inv(I,no1) = (no1 - 1)*NN + mod(5*I, NN) + 1
       enddo
    enddo
    acc = 0; acc0 = 0
    call Dev_map_obs()                                       ! the owner maps o_jc and the accumulators
    !$omp target enter data map(to: Gm, inv)
    do kind_k = 1, 4
       nfl_k = merge(1, NFL, kind_k == 2)
       do pass = 1, 2
          call k_on(pass == 2)
          acc = (0.1d0, -0.2d0); acc0 = (0.3d0, 0.1d0)
          call Sync_to_device('test', size(acc), acc); call Sync_to_device('test', size(acc0), acc0)
          call k_corr(1, kind_k, NN, NO, nfl_k, 1.d0, sqrt(3.d0), 0.7d0, -0.4d0, ND, Gm, inv, .true.)
          call Sync_to_host('test', size(acc), acc); call Sync_to_host('test', size(acc0), acc0)
          if (pass == 1) then
             a1 = acc; b1 = acc0
          endif
       enddo
       write(lab,'(A,I0)') 'k_corr kind=', kind_k
       call cmp_c(trim(lab)//' acc', reshape(a1, [size(a1)]), reshape(acc, [size(acc)]))
       call cmp_c(trim(lab)//' acc0', reshape(b1, [size(b1)]), reshape(acc0, [size(acc0)]))
    enddo
    !$omp target exit data map(delete: Gm, inv)
    call Dev_unmap_obs()
    deallocate(o_jc, acc, acc0, ob_ti, ob_te, ob_tc, ob_tg, ob_vacc)
    call k_on(.true.)
  end subroutine run_corr

    subroutine get_cs(c)
      complex(dp), intent(out) :: c(8)
      !$omp target update from(cs)
      c = cs
    end subroutine get_cs

    ! one element-wise kernel, generic then installed, on X1 (device) started from B
    subroutine mat2(nm, kind)
      character(len=*), intent(in) :: nm
      integer, intent(in) :: kind
      integer :: pass
      do pass = 1, 2
         call k_on(pass == 2)
         X1 = B
         !$omp target update to(X1)
         select case (kind)
         case (1); call k_scale_cols(n, X1, n, D)
         case (2); call k_rowdiv(n, X1, n, D2)
         case (3); call k_colinv(n, X1, n, D)
         case (4); call k_triu(n, B, n, X1, n)
         case (5); call k_perm_rows(n, B, n, perm, X1, n)
         case (6); call k_iperm_cols(n, B, n, perm, X1, n)
#if !defined(STABLOG)
         case (7); call k_tpup(n, X1, R, D, D2)
#endif
         end select
         !$omp target update from(X1)
         if (pass == 1) X2 = X1
      enddo
      call cmp_m(nm, X1, X2, n)
    end subroutine mat2

  subroutine cmp_c(what, x, y)
    character(len=*), intent(in) :: what
    complex(dp), intent(in) :: x(:), y(:)
    real(dp) :: d
    d = maxval(abs(x - y)) / max(1.d0, maxval(abs(x)))
    write(*,'(2A,ES10.3)') what, ': max rel diff installed vs generic ', d
    if (.not. (d <= TOL)) then
       write(*,'(A,4ES12.4)') '   generic:   ', x(1:min(2,size(x)))
       write(*,'(A,4ES12.4)') '   installed: ', y(1:min(2,size(y)))
       call fail(what)
    endif
  end subroutine cmp_c

  subroutine cmp_m(what, x, y, n)
    character(len=*), intent(in) :: what
    integer, intent(in) :: n
    complex(dp), intent(in) :: x(n,n), y(n,n)
    real(dp) :: d
    d = maxval(abs(x - y)) / max(1.d0, maxval(abs(y)))
    write(*,'(A,A,I0,A,ES10.3)') what, ' n=', n, ': max rel diff installed vs generic ', d
    if (.not. (d <= TOL)) call fail(what)
  end subroutine cmp_m

  subroutine swap_i(a, b)
    integer, intent(inout) :: a, b
    integer :: t
    t = a; a = b; b = t
  end subroutine swap_i

  subroutine fail(what)
    character(len=*), intent(in) :: what
    write(*,'(2A)') 'FAIL: ', what
    nfail = nfail + 1
  end subroutine fail

end program kernel_table_test
