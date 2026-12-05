! Unit test for comm_mod. Works for any number of MPI ranks; without MPI the
! routines must behave like a single rank.
Program Test_comm_mod

  Use comm_mod, only: comm_rank, comm_size, is_root, comm_world, comm_world_rank, comm_world_size, &
       &              comm_reduce_sum, comm_reduce_max, comm_bcast, comm_reduce_mean, &
       &              comm_reduce_mean_array, comm_alltoall, comm_allreduce_prod, mpi_enabled
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
#ifdef MPI
  Use mpi
#endif
  Implicit none

  Integer :: n_fail, comm, rank_ref, size_ref
  Real (Kind=Kind(0.d0)) :: x
  Integer (Kind=8) :: n8
  Complex (Kind=Kind(0.d0)) :: c(2,3), zin, zout, zref
  Complex (Kind=Kind(0.d0)), allocatable :: sbuf(:,:), rbuf(:,:)
  Integer :: i, j, k
  Logical :: flag, vl(3)
  Character (len=64) :: text
  Character (len=5) :: vc(3)
  Real (Kind=Kind(0.d0)) :: va(3)
  Integer :: vi(3)
#ifdef MPI
  Logical, parameter :: mpi_flag = .true.
#else
  Logical, parameter :: mpi_flag = .false.
#endif
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  comm = MPI_COMM_WORLD
  Call MPI_Comm_rank(comm, rank_ref, ierr)
  Call MPI_Comm_size(comm, size_ref, ierr)
#else
  comm = 0
  rank_ref = 0
  size_ref = 1
#endif
  n_fail = 0

  Call check_i("comm_rank", comm_rank(comm), rank_ref)
  Call check_i("comm_size", comm_size(comm), size_ref)
  Call check_l("is_root",   is_root(comm),   rank_ref == 0)
  Call check_i("comm_world_rank", comm_world_rank(), rank_ref)
  Call check_i("comm_world_size", comm_world_size(), size_ref)
  Call check_i("comm_size(comm_world())", comm_size(comm_world()), size_ref)

  ! Rank r contributes r+1: sum = n(n+1)/2, max = n on rank 0.
  x = dble(rank_ref + 1)
  Call comm_reduce_sum(x, comm)
  If (rank_ref == 0) Call check_r("comm_reduce_sum r8", x, dble(size_ref*(size_ref+1)/2))
  n8 = int(rank_ref + 1, 8)
  Call comm_reduce_sum(n8, comm)
  If (rank_ref == 0) Call check_i("comm_reduce_sum i8", int(n8), size_ref*(size_ref+1)/2)
  x = dble(rank_ref + 1)
  Call comm_reduce_max(x, comm)
  If (rank_ref == 0) Call check_r("comm_reduce_max r8", x, dble(size_ref))

  ! Means over ranks: scalar and a rank-2 complex array (passed with its size).
  x = dble(rank_ref + 1)
  Call comm_reduce_mean(x, comm)
  If (rank_ref == 0) Call check_r("comm_reduce_mean r8", x, dble(size_ref+1)/2.d0)
  Do j = 1, 3
     Do i = 1, 2
        c(i,j) = cmplx(dble(rank_ref + 1), dble(i + 10*j), kind(0.d0))
     enddo
  enddo
  Call comm_reduce_mean_array(c, size(c), comm)
  If (rank_ref == 0) then
     Do j = 1, 3
        Do i = 1, 2
           Call check_r("comm_reduce_mean_array re", dble(c(i,j)), dble(size_ref+1)/2.d0)
           Call check_r("comm_reduce_mean_array im", aimag(c(i,j)), dble(i + 10*j))
        enddo
     enddo
  endif

  ! Broadcast from rank 0 reaches every rank.
  x = 0.d0
  If (rank_ref == 0) x = 42.d0
  Call comm_bcast(x, comm)
  Call check_r("comm_bcast r8", x, 42.d0)

  ! The other overloads (ticket #10): integer, logical, character, rank-1 arrays.
  k = 0
  If (rank_ref == 0) k = 7
  Call comm_bcast(k, comm)
  Call check_i("comm_bcast i4", k, 7)
  flag = .false.
  If (rank_ref == 0) flag = .true.
  Call comm_bcast(flag, comm)
  Call check_l("comm_bcast logical", flag, .true.)
  text = ""
  If (rank_ref == 0) text = "Hubbard"
  Call comm_bcast(text, comm)
  If (text /= "Hubbard") then
     Write(error_unit,*) "FAIL comm_bcast character: ", text
     n_fail = n_fail + 1
  endif
  va = 0.d0
  vi = 0
  vl = .false.
  vc = ""
  If (rank_ref == 0) then
     va = [1.5d0, 2.5d0, 3.5d0]
     vi = [4, 5, 6]
     vl = [.true., .false., .true.]
     vc = ["alpha", "beta ", "gamma"]
  endif
  Call comm_bcast(va, comm)
  Call comm_bcast(vi, comm)
  Call comm_bcast(vl, comm)
  Call comm_bcast(vc, comm)
  Do i = 1, 3
     Call check_r("comm_bcast r8 array", va(i), 0.5d0 + dble(i))
     Call check_i("comm_bcast i4 array", vi(i), 3 + i)
  enddo
  Call check_l("comm_bcast logical array 1", vl(1), .true.)
  Call check_l("comm_bcast logical array 2", vl(2), .false.)
  Call check_l("comm_bcast logical array 3", vl(3), .true.)
  If (vc(1) /= "alpha" .or. vc(2) /= "beta" .or. vc(3) /= "gamma") then
     Write(error_unit,*) "FAIL comm_bcast character array: ", vc
     n_fail = n_fail + 1
  endif
  Call check_l("mpi_enabled", mpi_enabled, mpi_flag)

  ! Ticket #14: all-to-all of complex blocks (block j of rank r goes to rank j) and the complex product over ranks.
  Allocate(sbuf(2, size_ref), rbuf(2, size_ref))
  Do j = 1, size_ref
     sbuf(1,j) = cmplx(dble(10*rank_ref + j - 1), dble(rank_ref), kind(0.d0))
     sbuf(2,j) = -sbuf(1,j)
  enddo
  rbuf = 0.d0
  Call comm_alltoall(sbuf, rbuf, 2, comm)
  Do j = 1, size_ref
     zref = cmplx(dble(10*(j-1) + rank_ref), dble(j-1), kind(0.d0))
     Call check_r("comm_alltoall re", dble(rbuf(1,j)), dble(zref))
     Call check_r("comm_alltoall im", aimag(rbuf(1,j)), aimag(zref))
     Call check_r("comm_alltoall block 2", dble(rbuf(2,j)), -dble(zref))
  enddo
  Deallocate(sbuf, rbuf)
  zin = cmplx(dble(rank_ref + 1), 0.5d0, kind(0.d0))
  zref = (1.d0, 0.d0)
  Do j = 1, size_ref
     zref = zref*cmplx(dble(j), 0.5d0, kind(0.d0))
  enddo
  Call comm_allreduce_prod(zin, zout, comm)
  Call check_r("comm_allreduce_prod re", dble(zout), dble(zref))
  Call check_r("comm_allreduce_prod im", aimag(zout), aimag(zref))

  If (n_fail > 0) then
     Write(error_unit,*) "comm_mod test: ", n_fail, " failure(s)"
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  If (rank_ref == 0) Write(*,*) "comm_mod test passed"

contains

  Subroutine check_i(label, got, expected)
    Character(len=*), intent(in) :: label
    Integer, intent(in) :: got, expected
    If (got /= expected) then
       Write(error_unit,*) "FAIL ", label, ": got ", got, " expected ", expected
       n_fail = n_fail + 1
    endif
  end Subroutine check_i

  Subroutine check_r(label, got, expected)
    Character(len=*), intent(in) :: label
    Real (Kind=Kind(0.d0)), intent(in) :: got, expected
    If (got /= expected) then
       Write(error_unit,*) "FAIL ", label, ": got ", got, " expected ", expected
       n_fail = n_fail + 1
    endif
  end Subroutine check_r

  Subroutine check_l(label, got, expected)
    Character(len=*), intent(in) :: label
    Logical, intent(in) :: got, expected
    If (got .neqv. expected) then
       Write(error_unit,*) "FAIL ", label, ": got ", got, " expected ", expected
       n_fail = n_fail + 1
    endif
  end Subroutine check_l

end Program Test_comm_mod
