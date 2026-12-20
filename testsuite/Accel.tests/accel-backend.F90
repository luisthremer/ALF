!> @brief
!> The device table of linalg_mod and the dispatcher of accelerate_mod (ticket luisthremer/ALF#19).
!> @details
!> linalg_mod is vendor-free: a la_* routine runs the device variant the accelerate layer installed, and the host
!> BLAS/LAPACK call when there is none or when the variant declines (operands not on the device). Checked here with a
!> fake device variant: an installed variant that accepts replaces the host call, one that declines leaves the host
!> result bit for bit, and Accel_init installs the backend of the build without changing host results. Prints
!> "accel-backend: OK".
module accel_backend_fake
  Implicit none
  Integer :: n_sync = 0
contains
  !> accepts only m = 7 and writes a marker instead of the product
  logical function fake_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    fake_zgemm = (m == 7)
    if (fake_zgemm) c(1,1) = (-42.d0, 0.d0)
  end function fake_zgemm

  !> always declines: the host path must run
  logical function fake_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    fake_zgeqrf = .false.
  end function fake_zgeqrf

  !> accepts and reports a marker info, A untouched
  logical function fake_zqrpp(m, n, a, lda, ipvt, tau, work, lwork, info)
    integer, intent(in) :: m, n, lda, lwork
    complex(kind=kind(0.d0)), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipvt(*)
    complex(kind=kind(0.d0)), intent(inout) :: tau(*), work(*)
    integer, intent(out) :: info
    info = -55
    fake_zqrpp = .true.
  end function fake_zqrpp

  subroutine fake_sync()
    n_sync = n_sync + 1
  end subroutine fake_sync
end module accel_backend_fake

program accel_backend_test
  Use linalg_mod, only: la_device_t, la_set_device, la_zgemm, la_zgeqrf, la_zqrpp, la_device_sync
  Use accelerate_mod, only: Accel_init, Accel_backend
  Use accel_coverage_mod, only: Coverage_declare_assisted, Coverage_assisted, Coverage_use_routine, &
       & Coverage_reset, Coverage_set_path
  Use accel_backend_fake, only: fake_zgemm, fake_zgeqrf, fake_zqrpp, fake_sync, n_sync
  Implicit none
  Integer, parameter :: N = 6
  Complex (kind=kind(0.d0)) :: A(N,N), B(N,N), C(N,N), Cref(N,N), Q(N,N), tau(N), tref(N), work(64*N)
  Integer :: ipvt(N), info, info_ref
  Type (la_device_t) :: dev
  external :: zgemm, zgeqrf

  ! A backend declares one host-assisted solver. Only an active second
  ! caller inherits the note. A reset discards callers, not the backend.
  Call Coverage_declare_assisted('first','test_solver','pivot order on the host')
  If (.not.Coverage_assisted('first').or.Coverage_assisted('second')) Call fail('wrong initial callers')
  Call Coverage_use_routine('second','other_solver')
  If (Coverage_assisted('second')) Call fail('unrelated assistance')
  Call Coverage_use_routine('second','test_solver')
  If (.not.Coverage_assisted('second')) Call fail('lost assisted solver')
  Call Coverage_set_path(.false.)
  If (Coverage_assisted('second')) Call fail('inactive assistance')
  Call Coverage_reset()
  Call Coverage_set_path(.true.)
  If (.not.Coverage_assisted('first').or.Coverage_assisted('second')) Call fail('stale assistance')
  Call fill(A, 1); Call fill(B, 2)

  ! no device variant: the host call, bit for bit
  C = 0.d0; Cref = 0.d0
  Call la_zgemm('N', 'C', N, N, N, (1.d0,0.5d0), A, N, B, N, (0.d0,0.d0), C, N)
  Call zgemm('N', 'C', N, N, N, (1.d0,0.5d0), A, N, B, N, (0.d0,0.d0), Cref, N)
  If (any(C /= Cref)) Call fail('host zgemm without a device variant')

  ! installed variants: an accepting one replaces the host call, a declining one leaves it
  dev%gemm => fake_zgemm
  dev%geqrf => fake_zgeqrf
  dev%qrpp => fake_zqrpp
  dev%sync => fake_sync
  Call la_set_device(dev)
  C = 0.d0
  Call la_zgemm('N', 'N', 7, 1, 1, (1.d0,0.d0), A, N, B, N, (0.d0,0.d0), C, N)
  If (C(1,1) /= (-42.d0,0.d0)) Call fail('accepting device variant not called')
  C = 0.d0
  Call la_zgemm('N', 'C', N, N, N, (1.d0,0.5d0), A, N, B, N, (0.d0,0.d0), C, N)
  If (any(C /= Cref)) Call fail('declining device variant changed the host result')
  Q = A; tref = 0.d0
  Call zgeqrf(N, N, Q, N, tref, work, size(work), info_ref)
  C = A; tau = 0.d0
  Call la_zgeqrf(N, N, C, N, tau, work, size(work), info)
  If (any(C /= Q) .or. any(tau /= tref) .or. info /= info_ref) Call fail('declining zgeqrf changed the host result')
  C = A
  Call la_zqrpp(N, N, C, N, ipvt, tau, work, size(work), info)
  If (info /= -55 .or. any(C /= A)) Call fail('accepting zqrpp variant not called')
  Call la_device_sync()
  If (n_sync /= 1) Call fail('sync variant not called')

  ! an empty table: the host path again
  Call la_set_device(la_device_t())
  Call la_device_sync()
  If (n_sync /= 1) Call fail('sync variant called after the reset')
  C = A
  Call la_zqrpp(N, N, C, N, ipvt, tau, work, size(work), info)
  If (info /= 0) Call fail('host zqrpp after the reset')

  ! the dispatcher installs the backend of this build; host arrays still take the host call
  Call Accel_init()
  Call Accel_init()
  C = 0.d0
  Call la_zgemm('N', 'C', N, N, N, (1.d0,0.5d0), A, N, B, N, (0.d0,0.d0), C, N)
  If (any(C /= Cref)) Call fail('host zgemm after Accel_init')
  Write(*,'(A)') 'backend = '//Accel_backend()
  Write(*,'(A)') 'accel-backend: OK'

contains

  Subroutine fill(X, s)
    Complex (kind=kind(0.d0)), intent(out) :: X(:,:)
    Integer, intent(in) :: s
    Integer :: i, j
    Do j = 1, size(X,2)
       Do i = 1, size(X,1)
          X(i,j) = cmplx(sin(dble(i + 3*j + s)), cos(dble(2*i - j + s)), kind(0.d0))
       Enddo
    Enddo
  end Subroutine fill

  Subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    Write(*,'(A)') 'accel-backend FAILED: '//msg
    Error stop 1
  end Subroutine fail
end program accel_backend_test
