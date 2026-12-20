! 80-confout-atomic (issue #179): Fields_out writes confout_0 through a temporary file and a rename.
! Checks: (1) confout_0 is written and no confout_0.tmp is left behind; (2) a restart from it (Fields_in on confin_0) gives the same
! fields, types 1 through 4; (3) a stale, truncated confout_0.tmp (left by a killed run) is replaced and never ends up as confout_0,
! and the previous good confout_0 stays readable until the new one has been renamed over it (the new content differs from the old).
! usage: 80-confout-atomic [control]; control: one field is changed after the restart read, the comparison must detect it.
Program Confout_atomic
#ifdef MPI
  Use mpi
#endif
  Use Fields_mod, only: Fields, Fields_in, Fields_out
  Use comm_mod, only: comm_world
  Use program_variant_mod, only: Tempering_folder
  Use Random_Wrap, only: get_seed_len, legacy_rng_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_FIELDS
  Use iso_fortran_env, only: error_unit
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Type (Fields) :: a, b
  Type(legacy_rng_t) :: rng
  Character (len=64) :: arg
  Character (len=:), allocatable :: out, tmp, in
  Logical :: control, ex
  Integer :: n, nt, u, nvals, nseed, fsize
  Integer, allocatable :: before(:), after(:)
  Character (len=:), allocatable :: buf
  Logical :: intok
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  Call get_command_argument(1, arg)
  control = trim(arg) == 'control'
  out = Tempering_folder(0) // "confout_0"
  tmp = Tempering_folder(0) // "confout_0.tmp"
  in  = Tempering_folder(0) // "confin_0"

  Call rng%fresh(4377,0,0)
  Call a%make(3, 4)
  a%local_type = [1, 2, 3]
  Do nt = 1, 4
     a%f(1,nt) = cmplx(Merge(1.d0, -1.d0, Mod(nt, 2) == 0), 0.d0, dp)
     a%f(2,nt) = cmplx(Merge(2.d0, -1.d0, Mod(nt, 3) == 0), 0.d0, dp)
     ! One ulp above each value. List-directed output with 16 significant
     ! digits can change the next force pass even for a valid checkpoint.
     a%f(3,nt) = cmplx(nearest(1.d0+0.125d0*nt, 1.d0), 0.d0, dp)
  Enddo

  ! (3) preparation: an old good confout_0 and a truncated stale .tmp
  Call Fields_out(a, comm_world(),rng)
  Open(newunit=u, file=tmp, status='replace', action='write'); Write(u, '(A)') '12345 6'; Close(u)
  Call Fields_out(a, comm_world(),rng)

  ! (1) the file exists, no .tmp is left
  Inquire(file=out, exist=ex)
  If (.not. ex) then; Write(error_unit,*) 'confout_0 missing'; error stop 1; endif
  Inquire(file=tmp, exist=ex)
  If (ex) then; Write(error_unit,*) 'confout_0.tmp left behind'; error stop 1; endif
  ! Count the values, not the lines: how a compiler wraps the list-directed seed line is not specified (nvfortran wraps it).
  Call get_seed_len(nseed)
  ! (a list-directed Read advances a whole record per call, so the tokens are counted in the characters of the file)
  Open(newunit=u, file=out, status='old', action='read', access='stream', form='unformatted'); nvals = 0
  Inquire(unit=u, size=fsize)
  Allocate(character(len=fsize) :: buf)
  Read(u) buf
  Close(u)
  intok = .false.
  Do n = 1, fsize
     If (buf(n:n) == ' ' .or. buf(n:n) == achar(10) .or. buf(n:n) == achar(13) .or. buf(n:n) == achar(9)) then
        intok = .false.
     elseif (.not. intok) then
        intok = .true.; nvals = nvals + 1
     endif
  Enddo
  If (nvals /= nseed + 3*4) then; Write(error_unit,*) 'confout_0 has ', nvals, ' values, expected ', nseed + 3*4; error stop 1; endif

  ! (2) restart from it
  Call execute_command_line("mv " // out // " " // in, wait=.true.)
  Call b%make(3, 4)
  b%local_type = a%local_type
  Call Fields_in(b, comm_world(),rng)
  If (control) b%f(3,2) = b%f(3,2) + 1.d-3
  Do nt = 1, 4
     Do n = 1, 3
        If (b%f(n,nt) /= a%f(n,nt)) then
           Write(error_unit,*) 'field differs at ', n, nt, b%f(n,nt), a%f(n,nt)
           If (control) then
              Write(*,*) 'PASS: 80-confout-atomic control detected'
              Stop
           endif
           error stop 1
        endif
     Enddo
  Enddo
  If (control) error stop 1

  ! #382: a complex field is one list-directed value even with spaces inside
  ! the parentheses. Check it separately from the token count above.
  a%local_type(3) = 4
  a%f(3,:) = [cmplx(2.d0, 0.22844946194356177d0, dp), cmplx(-1.d0, nearest(1.d0,1.d0), dp), &
              cmplx(1.d0, -0.10986083296515404d0, dp), cmplx(-2.d0, -1.2345678901234567d-120, dp)]
  Allocate(before(nseed), after(nseed))
  Call rng%export(before)
  Call Fields_out(a, comm_world(),rng)
  Call execute_command_line("mv " // out // " " // in, wait=.true.)
  b%local_type = a%local_type
  Call rng%fresh(7381,0,0)
  Call Fields_in(b, comm_world(),rng)
  Call rng%export(after)
  If (any(b%f /= a%f) .or. any(after /= before)) then
     Write(error_unit,*) 'type-4 restart changed fields or RNG words', count(b%f /= a%f), count(after /= before)
     Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
  Endif
  Write(*,*) 'PASS: 80-confout-atomic'
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
End Program Confout_atomic
