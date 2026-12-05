! Owner of the device memory (ticket luisthremer/ALF#21): the counters of the synchronisation points, the round trip of an owner
! array through them from a program unit whose target regions do not name it (the case of KNOWN_ISSUES G14), and the debug
! switch sync_skip (debug builds).
! On a device the round trip must bring back the uploaded values (a lost update leaves the host values, G14); a skipped upload
! must leave the device copy stale. On the host backend host and device copy are the same memory: the host values stay.
! Prints "device-memory test PASSED"; exits with code 1 otherwise.
Program Test_device_memory
  Use device_memory_mod, only: dev_test, Dev_map_test, Dev_unmap_test, Sync_to_device, Sync_to_host, Sync_to_device_r, &
       &                       Sync_to_host_i, Sync_sweep, Sync_reset, Sync_bytes, Sync_skipped, Sync_write_info, SYNC_SETUP, &
       &                       SYNC_RUN
#ifdef ALF_DEBUG
  Use debug_config_mod, only: Debug_load
#endif
  Use omp_lib, only: omp_is_initial_device
  Use iso_fortran_env, only: int64, error_unit
  Implicit none
  Integer :: n_fail, u
  Logical :: on_device
  Real (Kind=Kind(0.d0)) :: r(4)
  Integer :: iv(3)
  Character (len=200) :: line
  Integer(int64) :: per

  n_fail = 0
#ifdef ALF_DEBUG
  ! before the first synchronisation point: the owner reads the switch once
  Call Debug_load('&DEBUG'//new_line('a')//'sync_skip = "skipped, on purpose"'//new_line('a')//'/'//new_line('a'), 'test')
#endif
  on_device = .false.
  !$omp target map(tofrom: on_device)
  on_device = .not. omp_is_initial_device()
  !$omp end target
  Write(*,'(A,L1)') ' device: ', on_device

  ! round trip of an owner array (10 complex numbers)
  Call Sync_reset()
  Call Dev_map_test(5, 2)
  dev_test = (7.d0, -7.d0)
  Call Sync_to_device('upload', size(dev_test), dev_test)
  dev_test = (0.d0, 0.d0)
  Call Sync_to_host('download', size(dev_test), dev_test)
  If (on_device) then
     Call check(all(dev_test == (7.d0, -7.d0)), 'round trip: the device copy did not come back (lost update, G14)')
  Else
     Call check(all(dev_test == (0.d0, 0.d0)), 'round trip on the host backend changed the host values')
  Endif
  Call check(Sync_bytes(SYNC_SETUP, '') == 320, 'set-up bytes: 2 x 10 x 16')
  Call check(Sync_bytes(SYNC_RUN, '') == 0, 'no sweep bytes before the first sweep')

  ! one sweep: a column, 4 reals, 3 integers
  !$omp target enter data map(alloc: r, iv)
  r = 1.d0; iv = 1
  Call Sync_sweep()
  Call Sync_to_host('download', 5, dev_test(1,2))
  Call Sync_to_device_r('reals', 4, r)
  Call Sync_to_host_i('integers', 3, iv)
  Call check(Sync_bytes(SYNC_RUN, 'download') == 80, 'sweep bytes of one column: 5 x 16')
  Call check(Sync_bytes(SYNC_RUN, 'reals') == 32, 'sweep bytes of 4 reals')
  Call check(Sync_bytes(SYNC_RUN, 'integers') == 12, 'sweep bytes of 3 integers')
  Call check(Sync_bytes(SYNC_SETUP, 'download') == 160, 'set-up bytes of download unchanged by the sweep')
  !$omp target exit data map(delete: r, iv)

  ! the box of the info file: bytes per sweep = 124
  Open(newunit=u, status='scratch')
  Call Sync_write_info(u)
  Rewind(u)
  per = -1
  Do
     Read(u, '(A)', end=10) line
     If (index(line, 'Bytes per sweep') > 0) Read(line(index(line, ':')+1:), *) per
  Enddo
10 Close(u)
  Call Sync_write_info(6)
  Call check(per == 124, 'Bytes per sweep in the info box')

#ifdef ALF_DEBUG
  ! sync_skip: the upload of the point "skipped, on purpose" is counted, not copied
  dev_test = (3.d0, 0.d0)
  Call Sync_to_device('upload', size(dev_test), dev_test)
  dev_test = (5.d0, 0.d0)
  Call Sync_to_device('skipped, on purpose', size(dev_test), dev_test)
  dev_test = (0.d0, 0.d0)
  Call Sync_to_host('download', size(dev_test), dev_test)
  If (on_device) then
     Call check(all(dev_test == (3.d0, 0.d0)), 'sync_skip: the device copy is not stale')
  Else
     Call check(all(dev_test == (0.d0, 0.d0)), 'sync_skip on the host backend changed the host values')
  Endif
  Call check(Sync_skipped() == 1, 'sync_skip: one copy skipped')
  Call check(Sync_bytes(SYNC_RUN, 'skipped, on purpose') == 160, 'sync_skip: the skipped copy is counted')
#endif
  Call Dev_unmap_test()

  If (n_fail == 0) then
     Write(*,'(A)') 'device-memory test PASSED'
  Else
     Write(*,'(A,I0,A)') 'device-memory test FAILED (', n_fail, ')'
     Stop 1
  Endif

Contains

  Subroutine check(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    If (.not. ok) then
       n_fail = n_fail + 1
       Write(error_unit,'(2A)') 'FAILED: ', what
    Endif
  end Subroutine check

end Program Test_device_memory
