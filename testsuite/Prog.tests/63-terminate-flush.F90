! Terminate_on_error under MPI must flush stdout and stderr before MPI_ABORT (KNOWN_ISSUES.md, CI1):
! text written without a newline-flush must still reach a pipe (ctest PASS_REGULAR_EXPRESSION).
Program Test_terminate_flush

  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
#ifdef MPI
  Use mpi
#endif
  Implicit none
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif

  write(*,*) "MARKER-STDOUT-BEFORE-ABORT"
  Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)

  write(*,*) "ERROR: Terminate_on_error returned"
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
end Program Test_terminate_flush
