! Device memory helpers (device_memory_mod): the round trip of an array through map, copy in and copy out, from a program unit
! whose target regions do not name it (the case of KNOWN_ISSUES G14), for complex, real and integer arrays, and the Sync_* copies.
! On a device the copies must bring back the uploaded values (a lost update leaves the host values, G14) and a host value that
! was not uploaded must not arrive on the device. On the host backend host and device copy are the same memory: the host values
! stay. Prints "device-memory test PASSED"; exits with code 1 otherwise.
Program Test_device_memory
  Use device_memory_mod, only: Dev_new_z, Dev_map_z, Dev_map_d, Dev_map_i, Dev_put_z, Dev_get_z, Dev_put_d, Dev_get_d, Dev_put_i, &
       &                       Dev_get_i, Sync_to_host_r, Sync_to_host_i, Sync_to_device_i
  Use, intrinsic :: iso_fortran_env, only: int64
  Use omp_lib, only: omp_is_initial_device
  Implicit none
  Integer, parameter :: n = 10
  Integer :: n_fail, k
  Logical :: on_device
  Complex (Kind=Kind(0.d0)) :: z(n), zup(n), zlo(n)
  Real (Kind=Kind(0.d0)) :: r(n), rup(n), rlo(n)
  Integer :: iv(n), iup(n), ilo(n)

  n_fail = 0
  on_device = .false.
  !$omp target map(tofrom: on_device)
  on_device = .not. omp_is_initial_device()
  !$omp end target
  Write(*,'(A,L1)') ' device: ', on_device
  zup = [(cmplx(k, -k, kind(0.d0)), k = 1, n)]
  rup = [(1.5d0*k, k = 1, n)]
  iup = [(7*k, k = 1, n)]

  ! enter data copies the values in; a download brings them back
  z = zup; r = rup; iv = iup
  Call Dev_map_z(.true., int(n,int64), z)
  Call Dev_map_d(.true., int(n,int64), r)
  Call Dev_map_i(.true., int(n,int64), iv)
  z = 0; r = 0; iv = 0
  Call Dev_get_z(n, z)
  Call Dev_get_d(n, r)
  Call Dev_get_i(n, iv)
  Call check(all(z == expected_z(zup)) .and. all(r == expected_d(rup)) .and. all(iv == expected_i(iup)), 'map and download (G14)')

  ! upload, host overwritten without upload, download: the uploaded values, not the later host values
  z = 2*zup; r = 2*rup; iv = 2*iup
  Call Dev_put_z(n, z)
  Call Dev_put_d(n, r)
  Call Dev_put_i(n, iv)
  zlo = -zup; rlo = -rup; ilo = -iup
  z = zlo; r = rlo; iv = ilo
  Call Dev_get_z(n, z)
  Call Dev_get_d(n, r)
  Call Dev_get_i(n, iv)
  If (on_device) then
     Call check(all(z == 2*zup) .and. all(r == 2*rup) .and. all(iv == 2*iup), 'upload and download')
  Else
     Call check(all(z == zlo) .and. all(r == rlo) .and. all(iv == ilo), 'host backend changed the host values')
  Endif

  ! the named copies of single arrays
  iv = 3*iup
  Call Sync_to_device_i(n, iv)
  iv = 0; r = 0
  Call Sync_to_host_i(n, iv)
  Call Sync_to_host_r(n, r)
  If (on_device) then
     Call check(all(iv == 3*iup) .and. all(r == 2*rup), 'Sync_to_device / Sync_to_host')
  Else
     Call check(all(iv == 0) .and. all(r == 0), 'host backend changed the host values (Sync_*)')
  Endif

  Call Dev_map_z(.false., int(n,int64), z)
  Call Dev_map_d(.false., int(n,int64), r)
  Call Dev_map_i(.false., int(n,int64), iv)

  ! an array of the device only: zero there, the host array not touched
  z = zup
  Call Dev_new_z(int(n,int64), z)
  If (on_device) Call check(all(z == zup), 'Dev_new_z touched the host array')
  Call Dev_get_z(n, z)
  Call check(all(z == 0), 'Dev_new_z is not zero')
  Call Dev_map_z(.false., int(n,int64), z)

  If (n_fail == 0) then
     Write(*,'(A)') 'device-memory test PASSED'
  Else
     Write(*,'(A,I0,A)') 'device-memory test FAILED (', n_fail, ')'
     Stop 1
  Endif

Contains

  ! after the first download: the uploaded values on a device, the zeros written on the host on the host backend
  function expected_z(a) result(e)
    Complex (Kind=Kind(0.d0)), intent(in) :: a(n)
    Complex (Kind=Kind(0.d0)) :: e(n)
    e = 0
    If (on_device) e = a
  end function expected_z

  function expected_d(a) result(e)
    Real (Kind=Kind(0.d0)), intent(in) :: a(n)
    Real (Kind=Kind(0.d0)) :: e(n)
    e = 0
    If (on_device) e = a
  end function expected_d

  function expected_i(a) result(e)
    Integer, intent(in) :: a(n)
    Integer :: e(n)
    e = 0
    If (on_device) e = a
  end function expected_i

  Subroutine check(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    If (ok) Return
    n_fail = n_fail + 1
    Write(*,'(2A)') ' FAIL: ', what
  End Subroutine check

End Program Test_device_memory
