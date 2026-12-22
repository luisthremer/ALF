!  Copyright (C) 2026 The ALF project
! 
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
! 
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
! 
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!     
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!     
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!       
!     - We require the preservation of the above copyright notice and this license in all original files.
!     
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain 
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
! 
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Thin communication layer. The callers pass the communicator explicitly and
!> do not need any #ifdef MPI: without MPI the routines behave like a single
!> rank (rank 0, size 1, root).
!--------------------------------------------------------------------

    Module comm_mod
#ifdef MPI
      Use mpi
      Use runtime_error_mod, only: alf_exit
#endif
      Implicit none
      private
      public :: comm_rank, comm_size, is_root
      public :: comm_world, comm_world_rank, comm_world_size, comm_barrier
      public :: comm_reduce_sum, comm_reduce_max, comm_bcast
      public :: comm_sendrecv_replace, comm_send, comm_recv, comm_init, comm_finalize, comm_abort, comm_split, mpi_enabled

      !> True if ALF was compiled with MPI. For the few places that must behave differently without it.
#ifdef MPI
      Logical, parameter :: mpi_enabled = .true.
#else
      Logical, parameter :: mpi_enabled = .false.
#endif

      !> MPI_SUM to rank 0; the result is only meaningful on rank 0.
      interface comm_reduce_sum
         module procedure reduce_sum_r8, reduce_sum_i8
      end interface comm_reduce_sum

      !> MPI_MAX to rank 0; the result is only meaningful on rank 0.
      interface comm_reduce_max
         module procedure reduce_max_r8
      end interface comm_reduce_max

      !> Broadcast from rank 0: scalars and rank-1 arrays of real(8), integer, logical and character (whole length).
      !> A no-op without MPI.
      interface comm_bcast
         module procedure bcast_r8, bcast_i4, bcast_l, bcast_c
         module procedure bcast_r8_1, bcast_i4_1, bcast_l_1, bcast_c_1
      end interface comm_bcast

      !> MPI_Sendrecv_replace within MPI_COMM_WORLD: sends buf to dest and replaces it with the data from source.
      !> A no-op without MPI.
      interface comm_sendrecv_replace
         module procedure sr_c16_3d, sr_c16_2d, sr_c16_1d, sr_r8_1d, sr_c16, sr_l, sr_i4
      end interface comm_sendrecv_replace

      !> Point-to-point send / receive of one value (or a complex rank-1 array) within MPI_COMM_WORLD (not callable without MPI: never needed
      !> when comm_world_size() == 1).
      interface comm_send
         module procedure send_r8, send_i4, send_c16_1d, send_l
      end interface comm_send
      interface comm_recv
         module procedure recv_r8, recv_i4, recv_c16_1d, recv_l
      end interface comm_recv

      public :: comm_reduce_mean, comm_reduce_mean_array, comm_alltoall, comm_allreduce_prod, comm_allreduce_sum_i4

      !> MPI_SUM to rank 0, then division by the number of processes in comm.
      !> The result is only meaningful on rank 0.
      interface comm_reduce_mean
         module procedure reduce_mean_r8
      end interface comm_reduce_mean

    contains

      !> Rank of the calling process in comm (0 without MPI).
      Integer function comm_rank(comm)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Comm_rank(comm, comm_rank, ierr)
#else
        comm_rank = 0
#endif
      end function comm_rank

      !> Number of processes in comm (1 without MPI).
      Integer function comm_size(comm)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Comm_size(comm, comm_size, ierr)
#else
        comm_size = 1
#endif
      end function comm_size

      !> True on rank 0 of comm (always true without MPI).
      Logical function is_root(comm)
        Integer, intent(in) :: comm
        is_root = (comm_rank(comm) == 0)
      end function is_root


      !> Handle of MPI_COMM_WORLD (0 without MPI), for callers without "use mpi".
      Integer function comm_world()
#ifdef MPI
        comm_world = MPI_COMM_WORLD
#else
        comm_world = 0
#endif
      end function comm_world

      !> Rank in MPI_COMM_WORLD (0 without MPI).
      Integer function comm_world_rank()
#ifdef MPI
        Integer :: ierr
        call MPI_Comm_rank(MPI_COMM_WORLD, comm_world_rank, ierr)
#else
        comm_world_rank = 0
#endif
      end function comm_world_rank

      !> Number of processes in MPI_COMM_WORLD (1 without MPI).
      Integer function comm_world_size()
#ifdef MPI
        Integer :: ierr
        call MPI_Comm_size(MPI_COMM_WORLD, comm_world_size, ierr)
#else
        comm_world_size = 1
#endif
      end function comm_world_size

      Subroutine reduce_sum_r8(x, comm)
        Real (Kind=Kind(0.d0)), intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Real (Kind=Kind(0.d0)) :: tmp
        Integer :: ierr
        tmp = 0.d0
        call MPI_Reduce(x, tmp, 1, MPI_REAL8, MPI_SUM, 0, comm, ierr)
        x = tmp
#endif
      end Subroutine reduce_sum_r8

      Subroutine reduce_sum_i8(n, comm)
        Integer (Kind=8), intent(inout) :: n
        Integer, intent(in) :: comm
#ifdef MPI
        Integer (Kind=8) :: tmp
        Integer :: ierr
        tmp = 0
        call MPI_Reduce(n, tmp, 1, MPI_INTEGER8, MPI_SUM, 0, comm, ierr)
        n = tmp
#endif
      end Subroutine reduce_sum_i8

      Subroutine reduce_max_r8(x, comm)
        Real (Kind=Kind(0.d0)), intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Real (Kind=Kind(0.d0)) :: tmp
        Integer :: ierr
        tmp = x
        call MPI_Reduce(x, tmp, 1, MPI_REAL8, MPI_MAX, 0, comm, ierr)
        x = tmp
#endif
      end Subroutine reduce_max_r8

      Subroutine bcast_r8(x, comm)
        Real (Kind=Kind(0.d0)), intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, 1, MPI_REAL8, 0, comm, ierr)
#endif
      end Subroutine bcast_r8


      Subroutine reduce_mean_r8(x, comm)
        Real (Kind=Kind(0.d0)), intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Real (Kind=Kind(0.d0)) :: tmp
        Integer :: ierr
        tmp = 0.d0
        call MPI_Reduce(x, tmp, 1, MPI_REAL8, MPI_SUM, 0, comm, ierr)
        x = tmp/dble(comm_size(comm))
#endif
      end Subroutine reduce_mean_r8

      !> Same as comm_reduce_mean for a complex array of any rank, passed with its
      !> number of elements as in MPI (not a generic: a generic name would require
      !> a fixed array rank).
      Subroutine comm_reduce_mean_array(buf, n, comm)
        Complex (Kind=Kind(0.d0)), intent(inout) :: buf(*)
        Integer, intent(in) :: n, comm
#ifdef MPI
        Complex (Kind=Kind(0.d0)), allocatable :: tmp(:)
        Integer :: ierr
        allocate(tmp(n))
        tmp = cmplx(0.d0, 0.d0, kind(0.d0))
        call MPI_Reduce(buf, tmp, n, MPI_COMPLEX16, MPI_SUM, 0, comm, ierr)
        buf(1:n) = tmp/dble(comm_size(comm))
        deallocate(tmp)
#endif
      end Subroutine comm_reduce_mean_array

      Subroutine bcast_i4(x, comm)
        Integer, intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, 1, MPI_INTEGER, 0, comm, ierr)
#endif
      end Subroutine bcast_i4

      Subroutine bcast_l(x, comm)
        Logical, intent(inout) :: x
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, 1, MPI_LOGICAL, 0, comm, ierr)
#endif
      end Subroutine bcast_l

      Subroutine bcast_c(x, comm, root)
        Character (len=*), intent(inout) :: x
        Integer, intent(in) :: comm
        Integer, intent(in), optional :: root   ! sending rank, default 0
#ifdef MPI
        Integer :: ierr, from
        from = 0
        If (present(root)) from = root
        call MPI_Bcast(x, len(x), MPI_CHARACTER, from, comm, ierr)
#endif
      end Subroutine bcast_c

      Subroutine bcast_r8_1(x, comm)
        Real (Kind=Kind(0.d0)), intent(inout) :: x(:)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, size(x), MPI_REAL8, 0, comm, ierr)
#endif
      end Subroutine bcast_r8_1

      Subroutine bcast_i4_1(x, comm)
        Integer, intent(inout) :: x(:)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, size(x), MPI_INTEGER, 0, comm, ierr)
#endif
      end Subroutine bcast_i4_1

      Subroutine bcast_l_1(x, comm)
        Logical, intent(inout) :: x(:)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, size(x), MPI_LOGICAL, 0, comm, ierr)
#endif
      end Subroutine bcast_l_1

      Subroutine bcast_c_1(x, comm)
        Character (len=*), intent(inout) :: x(:)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Bcast(x, size(x)*len(x), MPI_CHARACTER, 0, comm, ierr)
#endif
      end Subroutine bcast_c_1

      Subroutine sr_c16_3d(buf, dest, sendtag, source, recvtag)
        Complex (Kind=Kind(0.d0)), intent(inout), contiguous :: buf(:,:,:)
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, size(buf), MPI_COMPLEX16, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_c16_3d

      Subroutine sr_i4(buf, dest, sendtag, source, recvtag)
        Integer, intent(inout) :: buf
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, 1, MPI_INTEGER, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_i4

      Subroutine sr_c16_2d(buf, dest, sendtag, source, recvtag)
        Complex (Kind=Kind(0.d0)), intent(inout), contiguous :: buf(:,:)
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, size(buf), MPI_COMPLEX16, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_c16_2d

      Subroutine sr_c16_1d(buf, dest, sendtag, source, recvtag)
        Complex (Kind=Kind(0.d0)), intent(inout), contiguous :: buf(:)
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, size(buf), MPI_COMPLEX16, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_c16_1d

      Subroutine sr_r8_1d(buf, dest, sendtag, source, recvtag)
        Real (Kind=Kind(0.d0)), intent(inout), contiguous :: buf(:)
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, size(buf), MPI_REAL8, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_r8_1d

      Subroutine sr_c16(buf, dest, sendtag, source, recvtag)
        Complex (Kind=Kind(0.d0)), intent(inout) :: buf
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, 1, MPI_COMPLEX16, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_c16

      Subroutine sr_l(buf, dest, sendtag, source, recvtag)
        Logical, intent(inout) :: buf
        Integer, intent(in) :: dest, sendtag, source, recvtag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Sendrecv_replace(buf, 1, MPI_LOGICAL, dest, sendtag, source, recvtag, MPI_COMM_WORLD, status, ierr)
#endif
      end Subroutine sr_l

      !> Send one value to rank dest of MPI_COMM_WORLD.
      Subroutine send_r8(x, dest, tag)
        Real (Kind=Kind(0.d0)), intent(in) :: x
        Integer, intent(in) :: dest, tag
#ifdef MPI
        Integer :: ierr
        call MPI_Send(x, 1, MPI_REAL8, dest, tag, MPI_COMM_WORLD, ierr)
#endif
      end Subroutine send_r8

      Subroutine send_i4(x, dest, tag)
        Integer, intent(in) :: x
        Integer, intent(in) :: dest, tag
#ifdef MPI
        Integer :: ierr
        call MPI_Send(x, 1, MPI_INTEGER, dest, tag, MPI_COMM_WORLD, ierr)
#endif
      end Subroutine send_i4

      !> Receive one value from rank source of MPI_COMM_WORLD.
      Subroutine recv_r8(x, source, tag)
        Real (Kind=Kind(0.d0)), intent(out) :: x
        Integer, intent(in) :: source, tag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Recv(x, 1, MPI_REAL8, source, tag, MPI_COMM_WORLD, status, ierr)
#else
        x = 0.d0
#endif
      end Subroutine recv_r8

      Subroutine recv_i4(x, source, tag)
        Integer, intent(out) :: x
        Integer, intent(in) :: source, tag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Recv(x, 1, MPI_INTEGER, source, tag, MPI_COMM_WORLD, status, ierr)
#else
        x = 0
#endif
      end Subroutine recv_i4

      Subroutine send_c16_1d(x, dest, tag)
        Complex (Kind=Kind(0.d0)), intent(in) :: x(:)
        Integer, intent(in) :: dest, tag
#ifdef MPI
        Integer :: ierr
        call MPI_Send(x, size(x), MPI_COMPLEX16, dest, tag, MPI_COMM_WORLD, ierr)
#endif
      end Subroutine send_c16_1d

      Subroutine send_l(x, dest, tag)
        Logical, intent(in) :: x
        Integer, intent(in) :: dest, tag
#ifdef MPI
        Integer :: ierr
        call MPI_Send(x, 1, MPI_LOGICAL, dest, tag, MPI_COMM_WORLD, ierr)
#endif
      end Subroutine send_l

      Subroutine recv_c16_1d(x, source, tag)
        Complex (Kind=Kind(0.d0)), intent(out) :: x(:)
        Integer, intent(in) :: source, tag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Recv(x, size(x), MPI_COMPLEX16, source, tag, MPI_COMM_WORLD, status, ierr)
#else
        x = (0.d0, 0.d0)
#endif
      end Subroutine recv_c16_1d

      Subroutine recv_l(x, source, tag)
        Logical, intent(out) :: x
        Integer, intent(in) :: source, tag
#ifdef MPI
        Integer :: ierr, status(MPI_STATUS_SIZE)
        call MPI_Recv(x, 1, MPI_LOGICAL, source, tag, MPI_COMM_WORLD, status, ierr)
#else
        x = .false.
#endif
      end Subroutine recv_l

      !> MPI_INIT (no-op without MPI).
      Subroutine comm_init()
#ifdef MPI
        Integer :: ierr
        call MPI_Init(ierr)
#endif
      end Subroutine comm_init

      !> MPI_FINALIZE (no-op without MPI).
      Subroutine comm_finalize()
#ifdef MPI
        Integer :: ierr
        call MPI_Finalize(ierr)
#endif
      end Subroutine comm_finalize

      !> @brief Wait until every process in comm has arrived.
      !> @details All members must call this routine. A serial call does nothing.
      Subroutine comm_barrier(comm)
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Barrier(comm, ierr)
#endif
      end Subroutine comm_barrier

      !> MPI_ABORT on comm (no-op without MPI).
      Subroutine comm_abort(comm, code)
        Integer, intent(in) :: comm, code
#ifdef MPI
        Integer :: ierr
        call MPI_Abort(comm, code, ierr)
        call alf_exit(code)   ! MPI_Abort may return (MPICH 5.0.1, #112): never go on
#endif
      end Subroutine comm_abort

      !> Communicator of the processes of comm with the same color, ranked by key (0 without MPI).
      Integer function comm_split(comm, color, key)
        Integer, intent(in) :: comm, color, key
#ifdef MPI
        Integer :: ierr
        call MPI_Comm_split(comm, color, key, comm_split, ierr)
#else
        comm_split = 0
#endif
      end function comm_split

      !> MPI_Alltoall of complex(8) data in comm: block j (count elements) of sendbuf goes to rank j; recvbuf block j comes
      !> from rank j. Without MPI (one rank) recvbuf(1:count) = sendbuf(1:count).
      Subroutine comm_alltoall(sendbuf, recvbuf, count, comm)
        Complex (Kind=Kind(0.d0)), intent(in)  :: sendbuf(*)
        Complex (Kind=Kind(0.d0)), intent(out) :: recvbuf(*)
        Integer, intent(in) :: count, comm
#ifdef MPI
        Integer :: ierr
        call MPI_Alltoall(sendbuf, count, MPI_COMPLEX16, recvbuf, count, MPI_COMPLEX16, comm, ierr)
#else
        recvbuf(1:count) = sendbuf(1:count)
#endif
      end Subroutine comm_alltoall

      !> MPI_Allreduce with MPI_PROD of one complex(8) value in comm: xout = product of xin over all ranks of comm.
      !> Without MPI xout = xin.
      Subroutine comm_allreduce_prod(xin, xout, comm)
        Complex (Kind=Kind(0.d0)), intent(in)  :: xin
        Complex (Kind=Kind(0.d0)), intent(out) :: xout
        Integer, intent(in) :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Allreduce(xin, xout, 1, MPI_COMPLEX16, MPI_PROD, comm, ierr)
#else
        xout = xin
#endif
      end Subroutine comm_allreduce_prod

      !> MPI_SUM of an integer over comm, result on every process (xout = xin without MPI).
      Subroutine comm_allreduce_sum_i4(xin, xout, comm)
        Integer, intent(in)  :: xin
        Integer, intent(out) :: xout
        Integer, intent(in)  :: comm
#ifdef MPI
        Integer :: ierr
        call MPI_Allreduce(xin, xout, 1, MPI_INTEGER, MPI_SUM, comm, ierr)
#else
        xout = xin
#endif
      end Subroutine comm_allreduce_sum_i4

    end Module comm_mod
