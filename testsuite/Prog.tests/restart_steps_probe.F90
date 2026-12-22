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

!> @brief Test-only MPI profiling wrapper for the parameter-set restart cases (#373, PP1).
!> @details MPI orders messages from the same source that match the same receive. Send a marker
!> to each peer and probe with ANY_TAG. An earlier unreceived step must appear before the marker,
!> even if it is still in transit. A single Iprobe at finalization could miss it.
Subroutine MPI_Finalize(ierr)
  ! Constants only: the mpi module of Intel MPI has no MPI_Isend and MPI_Recv, and its MPI_Finalize is this name.
  Use mpi, only: MPI_COMM_WORLD, MPI_INTEGER, MPI_STATUS_SIZE, MPI_ANY_TAG, MPI_TAG
  Use iso_fortran_env, only: error_unit, output_unit
  Implicit none
  Integer :: ierr
  Integer :: me, peers, offset, src, dest, request, status(MPI_STATUS_SIZE), marker, received
  External :: MPI_Comm_rank, MPI_Comm_size, MPI_Isend, MPI_Probe, MPI_Recv, MPI_Wait, MPI_Abort, PMPI_Finalize

  Call MPI_Comm_rank(MPI_COMM_WORLD, me, ierr)
  Call MPI_Comm_size(MPI_COMM_WORLD, peers, ierr)
  marker = 0
  Do offset = 1, peers-1
     dest = mod(me+offset, peers)
     src = modulo(me-offset, peers)
     Call MPI_Isend(marker, 0, MPI_INTEGER, dest, 0, MPI_COMM_WORLD, request, ierr)
     Call MPI_Probe(src, MPI_ANY_TAG, MPI_COMM_WORLD, status, ierr)
     If (status(MPI_TAG)/=0) then
        Write(error_unit,'(3(a,i0))') 'ERROR: pending message at rank ',me,' from ',src,' tag ',status(MPI_TAG)
        Flush(error_unit)
        Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
     Endif
     Call MPI_Recv(received, 0, MPI_INTEGER, src, 0, MPI_COMM_WORLD, status, ierr)
     Call MPI_Wait(request, status, ierr)
  Enddo
  If (me==0) Write(output_unit,'(a)') 'PP1 probe clean'
  Call PMPI_Finalize(ierr)
End Subroutine MPI_Finalize
