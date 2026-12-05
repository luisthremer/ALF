!  Copyright (C) 2016 - 2018 The ALF project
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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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


module set_random
   use runtime_error_mod, only: Terminate_on_error, ERROR_FILE_NOT_FOUND
   use Fields_mod, only: Chain_seed
   implicit none
   contains


!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> This  routine reads the seeds from the file File_seeds,  distributes them to mpi  processes and
!> sets the random number generator.
!
!--------------------------------------------------------------------

     Subroutine Set_Random_number_Generator(File_seeds,Seed_in,chain,n_chains)

       
        Use Random_Wrap, only: RANSET
        Use comm_mod, only: comm_world_rank, comm_world_size, comm_send, comm_recv

        Use iso_fortran_env, only: output_unit, error_unit

        Implicit none

        Character (LEN=64), Intent(IN) :: File_seeds
        Integer,  Intent(out) :: SEED_IN
        Integer,  Intent(in), Optional :: chain, n_chains   ! several walkers per process: see Chain_seed
        Integer :: IERR, I, ISIZE, IRANK
        Integer, allocatable :: SEED_VEC(:)

        ISIZE = comm_world_size()
        IRANK = comm_world_rank()

       If (present(chain)) then
          SEED_IN = Chain_seed(File_seeds, chain, n_chains)
          CALL RANSET([SEED_IN])
          return
       endif
       ! Rank 0 reads one seed per rank and sends it (without MPI: one rank, no sends)
       IF (IRANK == 0) THEN
          OPEN(UNIT=5,FILE=File_seeds,STATUS='OLD',ACTION='READ',IOSTAT=IERR)
          IF (IERR /= 0) THEN
             WRITE(error_unit,*) 'Fields_in: unable to open <seeds>',IERR
             CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
          END IF
          DO I = ISIZE-1,1,-1
             READ (5,*) SEED_IN
             CALL comm_send(SEED_IN, I, I+1024)
          ENDDO
          READ(5,*) SEED_IN
          CLOSE(5)
       ELSE
          CALL comm_recv(SEED_IN, 0, IRANK + 1024)
       ENDIF
       ALLOCATE (SEED_VEC(1))
       SEED_VEC(1) = SEED_IN
       CALL RANSET(SEED_VEC)
       DEALLOCATE (SEED_VEC)

     end Subroutine Set_Random_number_Generator

end module
