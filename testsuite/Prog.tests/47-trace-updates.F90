! Trace_updates_mod (Prog/debug/Trace_updates_mod.F90): one row per decision in trace_updates.txt with
! walker, group, index, move, nt, vertex, Re(R), Im(R), Weight, ranf, decision (0/1), Re(phase), Im(phase).
! The test removes the file, writes rows of two walkers and reads them back. A double must survive exactly, also one that
! needs 17 digits or a three-digit exponent (ES24.16 drops the letter E there). A number the caller does not have is NaN.
Program trace_updates_test
  Use Trace_updates_mod
  Use walker_report_mod, only: walker_report_t
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Type(walker_report_t) :: report(2)
  Real (dp), parameter :: third = 1.d0/3.d0, big = 1.7d0*2.d0**700, small = third*2.d0**(-700)
  Character (len=300) :: line
  Character (len=24) :: word(13)
  Character (len=12) :: move
  Integer :: u, st, id, group, idx, nt, n_op, itog
  Real (dp) :: re, im, w, r, pre, pim
  open(newunit=u, file="trace_updates.txt", status="unknown")
  close(u, status="delete")
  report%logical_id = [4, 7]
  report%parameter_group = 2
  call Trace_update_write(report(1), MOVE_LOCAL, 3, 7, cmplx(third, -0.25d0, dp), big, 0.125d0, .true., cmplx(0.d0, -third, dp))
  call Trace_update_write(report(2), MOVE_HMC, 0, 0, cmplx(-small, 0.d0, dp), 0.0625d0, 0.5d0, .false., (1.d0,0.d0))
  call Trace_block_write(report(1), 4, 1, third, .true.)
  call Trace_block_write(report(1), 4, 2, 0.5d0, .false., (0.d0,1.d0))
  call Trace_update_write(report(2), MOVE_TEMPERING, 0, 0, (2.d0,0.d0), 2.d0, 0.5d0, .true.)
  report(2)%last%draw = 0.375d0   ! a replay keeps the uniform here and hands on the forced comparison
  call Trace_update_write(report(2), MOVE_GLOBAL, 0, 0, (2.d0,0.d0), 2.d0, -huge(1.d0), .true., (1.d0,0.d0))
  Call Trace_finish(report)
  open(newunit=u, file="trace_updates.txt", status="old", action="read")

  read(u, *, iostat=st) id, group, idx, move, nt, n_op, re, im, w, r, itog, pre, pim
  call check(st == 0 .and. id == 4 .and. group == 2 .and. idx == 1 .and. move == 'local' .and. nt == 3 .and. n_op == 7, 1)
  call check(re == third .and. im == -0.25d0 .and. w == big .and. r == 0.125d0 .and. itog == 1, 1)
  call check(pre == 0.d0 .and. pim == -third, 1)

  read(u, '(A)', iostat=st) line
  call check(st == 0 .and. index(line, 'E-') > 0, 2)
  read(line, *, iostat=st) id, group, idx, move, nt, n_op, re, im, w, r, itog, pre, pim
  call check(st == 0 .and. id == 7 .and. idx == 1 .and. move == 'hmc' .and. nt == 0 .and. n_op == 0, 2)
  call check(re == -small .and. w == 0.0625d0 .and. itog == 0 .and. pre == 1.d0, 2)

  read(u, *, iostat=st) word
  call check(st == 0 .and. word(3) == '2' .and. word(4) == 'vertex_block' .and. all(word([7,8,9,12,13]) == 'NaN'), 3)
  read(word(10), *) r
  call check(r == third .and. word(11) == '1', 3)

  read(u, *, iostat=st) word
  call check(st == 0 .and. word(3) == '3' .and. word(6) == '2' .and. all(word(7:9) == 'NaN') .and. word(11) == '0', 4)
  read(word(13), *) pim
  call check(pim == 1.d0, 4)

  read(u, *, iostat=st) word
  call check(st == 0 .and. word(1) == '7' .and. word(3) == '2' .and. word(4) == 'tempering' .and. all(word(12:13) == 'NaN'), 5)
  read(u, *, iostat=st) word
  call check(st == 0 .and. word(4) == 'global', 6)
  read(word(10), *) r
  call check(r == 0.375d0, 6)
  read(u, *, iostat=st) word
  call check(st /= 0, 7)
  close(u)
  write(*,*) 'PASS: trace lines written and read back'
Contains
  Subroutine check(ok, row)
    Logical, intent(in) :: ok
    Integer, intent(in) :: row
    if (ok) return
    write(*,*) 'FAIL: line', row
    error stop 1
  end Subroutine check
end Program trace_updates_test
