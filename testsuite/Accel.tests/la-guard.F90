!> @brief
!> A la_* routine without a device variant must not run on the host copy of data that is mapped on a device (M5.07).
!> @details
!> The device table is emptied after Accel_init. With an offload device the operands are really mapped and the probe of
!> the build decides; without one a probe of this test reports the arrays named here as mapped. Mode <routine>: the call
!> must stop (the last line of this program is then never printed). Mode "host": nothing is mapped, an empty size and a
!> workspace query are asked with mapped data, and an installed variant takes mapped data: no stop, host results.
module la_guard_probe
  use iso_c_binding, only: c_ptr, c_associated, c_loc
  implicit none
  complex(kind=kind(0.d0)), target :: mapped(8,8)
  real(kind=kind(0.d0)), target :: mapped_r(8,8)
  integer, target :: mapped_i(8)
contains
  logical function fake_probe(p)
    type(c_ptr), intent(in) :: p
    fake_probe = c_associated(p, c_loc(mapped(1,1))) .or. c_associated(p, c_loc(mapped_r(1,1))) .or. &
         &       c_associated(p, c_loc(mapped_i(1)))
  end function fake_probe
  logical function variant(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    character(len=1), intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(kind=kind(0.d0)), intent(in) :: alpha, beta
    complex(kind=kind(0.d0)), intent(in) :: a(lda,*), b(ldb,*)
    complex(kind=kind(0.d0)), intent(inout) :: c(ldc,*)
    c(1,1) = (42.d0, 0.d0)
    variant = .true.
  end function variant
end module la_guard_probe

program la_guard
  use la_guard_probe, only: mapped, mapped_r, mapped_i, fake_probe, variant
  use omp_lib, only: omp_get_num_devices
  use iso_fortran_env, only: int64
  use accelerate_mod, only: Accel_init
  use linalg_mod, only: la_device_t, la_set_device, la_set_mapped_probe, la_zgemm, la_zgemm_cr, la_ztrsm, la_zgetrf, &
       &                la_zgetri, la_zgeqrf, la_zunmqr, la_zqrpp, la_zgemm_batch, la_ztrsm_batch, la_zgeqrf_batch, &
       &                la_zgetrf_batch, la_zgetri_batch
  use comm_mod, only: comm_init, comm_finalize
  implicit none
  integer, parameter :: dp = kind(0.d0), n = 8
  complex(dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)
  complex(dp) :: b(n,n), c(n,n), tau(n), work(64*n), tau3(n,2), u3(n,n,2), v3(n,n,2)
  real(dp) :: r(n,n)
  integer :: ip(n), ip2(n,2), i, info, info2(2), method
  type(la_device_t) :: t
  character(len=24) :: mode

  call comm_init()
  call get_command_argument(1, mode)
  mapped = zero; b = zero; c = zero; r = 0.d0; tau = zero; u3 = zero; v3 = zero; tau3 = zero
  do i = 1, n
     mapped(i,i) = (2.d0,0.d0); b(i,i) = one; r(i,i) = 1.d0; ip(i) = i; ip2(i,:) = i
     u3(i,i,:) = one; v3(i,i,:) = one
  enddo
  mapped_r = r; mapped_i = ip
  call Accel_init()
  call la_set_device(la_device_t())
  if (omp_get_num_devices() > 0) then
     !$omp target enter data map(to: mapped, mapped_r, mapped_i)
  else
     call la_set_mapped_probe(fake_probe)
  endif
  write(*,'(2A)') 'la-guard mode ', trim(mode)
  select case (trim(mode))
  case ('host')
     call la_zgemm('N', 'N', n, n, n, (3.d0,0.d0), b, n, b, n, zero, c, n)
     if (abs(c(2,2) - 3.d0) > 0.d0) error stop 'host product'
     call la_zgemm('N', 'N', 0, n, n, one, mapped, n, b, n, zero, c, n)
     call la_zgeqrf(n, n, mapped, n, tau, work, -1, info)
     call la_zunmqr('L', 'N', n, n, n, mapped, n, tau, b, n, work, -1, info)
     call la_zqrpp(n, n, mapped, n, ip, tau, work, -1, info)
     call la_zgetri(n, mapped, n, ip, work, -1, info)
     t%gemm => variant
     call la_set_device(t)
     call la_zgemm('N', 'N', n, n, n, one, mapped, n, b, n, zero, c, n)
     if (abs(c(1,1) - 42.d0) > 0.d0) error stop 'variant not used'
     write(*,'(A)') 'la-guard: OK'
     call comm_finalize()
     stop
  case ('zgemm');    call la_zgemm('N', 'N', n, n, n, one, b, n, b, n, zero, mapped, n)
  case ('zgemm_cr'); call la_zgemm_cr(n, n, n, mapped, n, r, n, c, n)
  case ('ztrsm');    call la_ztrsm('L', 'U', 'N', 'N', n, n, one, mapped, n, b, n)
  case ('zgetrf');   call la_zgetrf(n, n, mapped, n, ip, info)
  case ('zgetri');   call la_zgetri(n, mapped, n, ip, work, size(work), info)
  case ('zgeqrf');   call la_zgeqrf(n, n, mapped, n, tau, work, size(work), info)
  case ('zunmqr');   call la_zunmqr('L', 'N', n, n, n, b, n, tau, mapped, n, work, size(work), info)
  case ('zqrpp');    call la_zqrpp(n, n, mapped, n, ip, tau, work, size(work), info)
  ! only the operand that is not complex is mapped
  case ('zgemm_cr-b');   call la_zgemm_cr(n, n, n, b, n, mapped_r, n, c, n)
  case ('zgetrf-ipiv');  call la_zgetrf(n, n, b, n, mapped_i, info)
  case ('zgetri-ipiv');  call la_zgetri(n, b, n, mapped_i, work, size(work), info)
  case ('zqrpp-ipvt');   call la_zqrpp(n, n, b, n, mapped_i, tau, work, size(work), info)
  case ('batch');    call batches()
  case default;      error stop 'unknown mode'
  end select
  write(*,'(A)') 'la-guard: NOT STOPPED'
contains
  ! the grouped calls without a grouped variant run the scalar routines, one member after the other
  subroutine batches()
    complex(dp) :: m3(n,n,1)
    call la_zgemm_batch('N', 'N', n, n, n, one, u3, n, 64_int64, v3, n, 64_int64, zero, u3, n, 64_int64, 0, method)
    call la_zgetrf_batch(n, u3, n, 64_int64, ip2, 2, info2, method)
    call la_zgetri_batch(n, u3, n, 64_int64, ip2, v3, n, 64_int64, 2, info2, method)
    call la_zgeqrf_batch(n, u3, n, 64_int64, tau3, 8_int64, 2, info2, method)
    call la_ztrsm_batch('L', 'N', n, u3, n, 64_int64, v3, n, 64_int64, 2, method)
    m3(:,:,1) = b
    call grouped(mapped, m3)
  end subroutine batches
  subroutine grouped(x, y)
    complex(dp), intent(inout) :: x(n,n,1), y(n,n,1)
    call la_ztrsm_batch('L', 'N', n, x, n, 64_int64, y, n, 64_int64, 1, method)
  end subroutine grouped
end program la_guard
