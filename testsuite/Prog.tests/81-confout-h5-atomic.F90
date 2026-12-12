! 81-confout-h5-atomic (issue #179, HDF5 path): io_conf_write_h5 writes a complete <file>.tmp and renames it over <file>.
! Checks: (1) no .tmp is left, also when a stale (not HDF5) .tmp of a killed run existed; (2) the file has the datasets seed,
! configuration, restart_cache and io_conf_read_h5 returns what the second write stored (the first content is replaced);
! (3) a write without restart_cache leaves no restart_cache dataset behind.
! usage: 81-confout-h5-atomic [control]; control: one value is changed after the read, the comparison must detect it.
Program Confout_h5_atomic
  Use hdf5
  Use io_adapter_mod, only: io_conf_read_h5, io_conf_write_h5
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Integer :: s(4), s2(4), i, u, ierr
  Complex (dp) :: f(3,5), g(3,5)
  Real (dp) :: rc(6), fr(3,5)
  Real (dp), allocatable :: rc2(:)
  Logical :: ex, control
  Character (len=64) :: arg, fn
  Call get_command_argument(1, arg)
  control = trim(arg) == 'control'
  Call h5open_f(ierr)
  fn = "confout_0"
  Do i = 1, 4; s(i) = i; Enddo
  Call random_number(fr); f = cmplx(fr, 0.d0, dp)   ! no f%re actual argument: nvfortran 24.9 rejects it
  Call random_number(rc)
  Call io_conf_write_h5(fn, s, f, rc)
  Open(newunit=u, file=trim(fn)//".tmp", status='replace'); Write(u,*) 'stale'; Close(u)
  f = f + 1; s = s + 10; rc = rc + 1
  Call io_conf_write_h5(fn, s, f, rc)
  Inquire(file=trim(fn)//".tmp", exist=ex)
  If (ex) error stop 'tmp left behind'
  g = 0
  Call io_conf_read_h5(fn, s2, g, rc2)
  If (control) g(2,3) = g(2,3) + 1.d-3
  If (any(s2 /= s) .or. maxval(abs(g-f)) > 1.d-14 .or. maxval(abs(rc-rc2)) > 1.d-14) then
     If (control) then
        Write(*,*) 'PASS: 81-confout-h5-atomic control detected'
        Stop
     endif
     error stop 'mismatch after restart read'
  endif
  If (control) error stop 1
  Call io_conf_write_h5(fn, s, f)
  Deallocate(rc2)
  Call io_conf_read_h5(fn, s2, g, rc2)
  If (allocated(rc2)) then; If (size(rc2) > 0) error stop 'restart_cache survived'; endif
  Write(*,*) 'PASS: 81-confout-h5-atomic'
End Program Confout_h5_atomic
