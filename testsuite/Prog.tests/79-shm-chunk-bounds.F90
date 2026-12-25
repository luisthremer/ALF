! Ticket #180: an array larger than one shared memory chunk (shm_chunk_gb) must stop the run, not be mapped past
! the end of the window. Run with 2 MPI ranks and a tiny chunk (0.0001 GB = 13421 reals = 6710 complex numbers).
! Argument: case "fit" (an array that fits must still be allocated, prints PASS) or "<real|cmplx><1|2|3|4>d" (an array
! of more than 13421 elements: the run must stop with the shm_chunk_gb message, judged by proc_run.py as set in
! CMakeLists.txt; "NOT STOPPED" means the oversized array was accepted).
Program shm_chunk_bounds_test
#ifdef MPI
  Use mpi
  Use mpi_shared_memory, only: mpi_shared_memory_init, allocate_shared_memory
  Implicit none
  Real    (Kind=Kind(0.d0)), pointer :: r1(:), r2(:,:), r3(:,:,:), r4(:,:,:,:)
  Complex (Kind=Kind(0.d0)), pointer :: c1(:), c2(:,:), c3(:,:,:), c4(:,:,:,:)
  Integer :: ierr, win, rank_shm
  Character (len=16) :: mode

  Call get_command_argument(1, mode)
  Call MPI_Init(ierr)
  Call mpi_shared_memory_init(MPI_COMM_WORLD, 0.0001d0)

  Select Case (trim(mode))
  Case ("fit")   ! 100*100 reals = 10000 < 13421; 20*20 complex = 400 < 6710
     Call allocate_shared_memory(r2, win, rank_shm, [100, 100])
     Call allocate_shared_memory(c2, win, rank_shm, [20, 20])
     If (rank_shm == 0) then
        r2 = 1.d0
        c2 = cmplx(1.d0, 1.d0, kind(0.d0))
     endif
     Call MPI_Barrier(MPI_COMM_WORLD, ierr)
     If (size(r2) == 10000 .and. size(c2) == 400) Write(*,*) 'PASS: fit'
  Case ("real1d");  Call allocate_shared_memory(r1, win, rank_shm, [20000])
  Case ("real2d");  Call allocate_shared_memory(r2, win, rank_shm, [200, 200])
  Case ("real3d");  Call allocate_shared_memory(r3, win, rank_shm, [30, 30, 30])
  Case ("real4d");  Call allocate_shared_memory(r4, win, rank_shm, [10, 10, 10, 20])
  Case ("cmplx1d"); Call allocate_shared_memory(c1, win, rank_shm, [10000])
  Case ("cmplx2d"); Call allocate_shared_memory(c2, win, rank_shm, [100, 100])
  Case ("cmplx3d"); Call allocate_shared_memory(c3, win, rank_shm, [20, 20, 20])
  Case ("cmplx4d"); Call allocate_shared_memory(c4, win, rank_shm, [10, 10, 10, 10])
  Case default
     Write(*,*) 'unknown case ', trim(mode)
  End Select
  If (trim(mode) /= "fit") Write(*,*) 'NOT STOPPED: an array larger than shm_chunk_gb was accepted (', trim(mode), ')'
  ! No deallocate_all_shared_memory / MPI_Finalize: on the MacBook (mpich 5.0.1) MPI_Finalize of any program hangs,
  ! so the case "fit" would run into the ctest timeout. The ranks end after the marker line is printed.
  Call MPI_Barrier(MPI_COMM_WORLD, ierr)
  Stop
#else
  Implicit none
  Write(*,*) 'shared memory needs an MPI build'
#endif
end Program shm_chunk_bounds_test
