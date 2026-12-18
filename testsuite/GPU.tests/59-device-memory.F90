! Owner of the device memory (ticket luisthremer/ALF#21): the counters of the synchronisation points, the round trip of an owner
! array through them from a program unit whose target regions do not name it (the case of KNOWN_ISSUES G14), and the debug
! switch sync_skip (debug builds).
! On a device the round trip must bring back the uploaded values (a lost update leaves the host values, G14); a skipped upload
! must leave the device copy stale. On the host backend host and device copy are the same memory: the host values stay.
! Prints "device-memory test PASSED"; exits with code 1 otherwise.
Program Test_device_memory
  Use device_memory_mod, only: dev_test, Dev_map_test, Dev_unmap_test, Sync_to_device, Sync_to_host, Sync_to_device_r, &
       &                       Sync_to_host_i, Sync_sweep, Sync_reset, Sync_bytes, Sync_skipped, Sync_write_info, SYNC_SETUP, &
       &                       SYNC_RUN, G_d, Dev_map_g, Dev_unmap_g, Dev_require_free_slot, G_mirror_t
#ifdef ALF_DEBUG
  Use debug_config_mod, only: Debug_load
#endif
  Use linalg_mod, only: la_device_t, la_set_device
  Use omp_lib, only: omp_is_initial_device
  Use iso_fortran_env, only: int64, error_unit
  Implicit none
  Integer :: n_fail, u, n_sync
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
  Call test_g_mirror()

  If (n_fail == 0) then
     Write(*,'(A)') 'device-memory test PASSED'
  Else
     Write(*,'(A,I0,A)') 'device-memory test FAILED (', n_fail, ')'
     Stop 1
  Endif

Contains

  ! Count completion through the backend interface, even on GPU=host.
  Subroutine count_sync()
    n_sync = n_sync + 1
  End Subroutine count_sync

  ! One physical mapping, two distinguishable host Gs. Exercise the same
  ! lazy single-flavour transfers and counts as g_in and gpu_g_host.
  Subroutine test_g_mirror()
    Type(G_mirror_t) :: mirror, old, other
    Integer :: slot, old_slot, copies
    Type(la_device_t) :: backend
    Complex (Kind=Kind(0.d0)), target :: a(2,2,2), b(2,2,2)
    Character (len=*), parameter :: up = 'G, before the device update', down = 'G, after the device update'
    Character (len=32) :: mode
    Logical :: copied

    Call get_command_argument(1, mode)
    n_sync = 0
    backend%sync => count_sync
    Call la_set_device(backend)
    a(:,:,1) = (1.d0, 3.d0)
    a(:,:,2) = (2.d0, 4.d0)
    b = (-7.d0, 9.d0)
    Allocate(G_d(2,2,2))
    Call Dev_map_g(mirror)
    Call Sync_reset()
    Call Sync_sweep()
    If (mode == 'map-twice') Call Dev_map_g(old)
    If (mode == 'bad-layout') Call mirror%acquire(0, a(:,:,1:1))
    Call mirror%acquire(0, a)
    If (mode == 'skip-upload') Call mirror%to_device(0, 1, a, 'skipped, on purpose')
    If (mode == 'bad-flavour') Call mirror%device_read(0, 3)
    If (mode == 'wrong-host') Call mirror%to_device(0, 1, b, up)
    If (mode == 'unmap') Call Dev_unmap_g(mirror)
    Call mirror%to_device(0, 1, a, up, copied)
    Call check(copied, 'first G upload')
    Call mirror%to_device(0, 1, a, up, copied)
    Call check(.not. copied, 'reused device G')
    Call mirror%to_device(0, 2, a, up)
    Call mirror%device_read(0, 1)
    If (mode == 'early-release') Call mirror%release(0)
    !$omp target
    G_d(1,2,1) = G_d(1,2,1) + (10.d0, -1.d0)
    !$omp end target
    Call mirror%device_wrote(0, 1)
    If (mode == 'rebind') Call mirror%acquire(1, b)
    If (mode == 'skip-fetch') Call mirror%fetch(0,0,[1,2],a,'skipped, on purpose',copies)
    If (mode == 'pending-fetch') Call mirror%fetch(0,1,[1,2],a,down,copies)
    If (mode == 'early-download') Call mirror%to_host(0, 1, a, down)
    If (mode == 'pending') Call mirror%complete(0, 1)
    Call mirror%complete(0, 0)
    Call check(n_sync == 1, 'one completion for both device accesses')
    ! Park A with one device-only and one coherent flavour, as wk_c does.
    ! B acquires the same physical storage without writing it in this test.
    ! The production walker test also exercises the actual D2D copies.
    slot = 1
    If (mode == 'busy') Call other%acquire(1,b)
    Call mirror%park(0,slot)
    If (mode == 'copied-ticket' .or. mode == 'copied-retire') then
       old=mirror
       old_slot=slot
    Endif
    If (mode == 'parked') Call mirror%device_read(0,1)
    Call other%acquire(1,b)
    If (mode == 'busy-load') Call mirror%resume(0,a,slot)
    If (mode == 'new-stale') Call other%device_read(1,1)
    Call other%release(1)
    If (mode == 'unmap-parked') Call Dev_unmap_g(other)
    If (mode == 'wrong-slot') slot=slot+1
    Call mirror%resume(0,a,slot)
    Call Dev_require_free_slot(slot)
    If (mode == 'stale-load') Call mirror%resume(0,a,slot)
    If (mode == 'parked-host') Call mirror%host_read(0,1)
    Call mirror%host_read(0,2)
    Call check(mirror%device_valid(0,1) .and. mirror%device_valid(0,2), 'restored flavour validity')
    If (mode == 'skip-download') Call mirror%to_host(0, 1, a, 'skipped, on purpose')
    If (mode == 'stale-host') Call mirror%host_read(0, 1)
    If (mode == 'discard') Call mirror%release(0)
    Call mirror%host_read(0, 2)
    Call mirror%to_host(0, 2, a, down, copied)
    Call check(.not. copied, 'device write kept the other host flavour current')
    Call mirror%to_host(0, 1, a, down)
    Call mirror%host_read(0, 1)
    Call check(same(a(1,2,1),(11.d0, 2.d0)) .and. same(a(2,1,1),(1.d0, 3.d0)), 'first G round trip')
    Call check(all(same(a(:,:,2),(2.d0, 4.d0))), 'other flavour undisturbed')

    a(:,:,2) = (-1.d0, 5.d0)
    Call mirror%host_wrote(0, 2)
    If (mode == 'stale-device') Call mirror%device_read(0, 2)
    Call mirror%to_device(0, 1, a, up, copied)
    Call check(.not. copied, 'host write kept the other device flavour current')
    If (mode == 'old-context') old = mirror
    Call mirror%release(0)
    Call mirror%acquire(1, b)
    If (mode == 'old-context') Call old%device_read(0, 1)
    If (mode == 'wrong-owner') Call mirror%host_read(0, 1)
    If (mode == 'stale-mirror') Call mirror%device_read(1, 1)
    Call mirror%to_device(1, 1, b, up)
    Call mirror%device_read(1, 1)
    !$omp target
    G_d(2,1,1) = -G_d(2,1,1)
    !$omp end target
    Call mirror%device_wrote(1, 1)
    Call mirror%complete(1, 0)
    Call mirror%to_host(1, 1, b, down)
    Call check(same(b(2,1,1),(7.d0, -9.d0)) .and. same(a(1,2,1),(11.d0, 2.d0)), 'second walker used its own G')
    Call check(Sync_bytes(SYNC_RUN, up) == 192 .and. Sync_bytes(SYNC_RUN, down) == 128, 'three G uploads and two downloads')
    Call check(Sync_bytes(SYNC_RUN, '') == 320, 'no extra G copies')
    Call mirror%release(1)
    ! A deep copy of A's parked metadata and slot number must no longer work
    ! after A resumed and B overwrote that physical device allocation.
    If (mode == 'copied-retire') Call old%retire(0,0)
    If (mode == 'copied-ticket') then
       Call old%resume(0,a,old_slot)
       Call old%device_read(0,1)
       Call old%complete(0,0)
       Call old%to_host(0,1,a,down)
       Write(error_unit,*) 'NOT STOPPED: stale A(2,1,1) = ',a(2,1,1)
    Endif
    Call Dev_unmap_g(mirror)
    Deallocate(G_d)

    Allocate(G_d(2,2,1))
    Call Dev_map_g(mirror)
    Call mirror%acquire(0, a(:,:,1:1))
    Call mirror%to_device(0, 1, a(:,:,1:1), up, copied)
    Call check(copied, 'remapping discarded prior device validity')
    Call mirror%release(0)
    Call Dev_unmap_g(mirror)
    Deallocate(G_d)
    Call check(n_sync == 2, 'no extra wait for a synchronous transfer or unmap')
    Call la_set_device(la_device_t())
    If (len_trim(mode) > 0) Write(error_unit,'(2A)') 'NOT STOPPED: ', trim(mode)
  End Subroutine test_g_mirror

  ! Bitwise checks for exact sentinels, also under fast-math.
  Elemental logical function same(value,want)
    Complex(Kind=Kind(0.d0)), intent(in) :: value,want
    same=all(transfer(value,[0_int64])==transfer(want,[0_int64]))
  End function same

  Subroutine check(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    If (.not. ok) then
       n_fail = n_fail + 1
       Write(error_unit,'(2A)') 'FAILED: ', what
    Endif
  end Subroutine check

end Program Test_device_memory
