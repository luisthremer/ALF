!  Copyright (C) 2023 The ALF project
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
 
Module runtime_error_mod
    
  !--------------------------------------------------------------------
  !> @author 
  !> ALF-project
  !
  !> @brief 
  !> This module handles runtime error codes and terminates MPI-save.
  !
  !--------------------------------------------------------------------

#if defined(MPI)
          Use mpi
#endif
          use iso_fortran_env, only: output_unit, error_unit, int64

    !========================================================================

          !--------------------------------------------------------------------
          !> @brief
          !> This type defines the error codes.
          !> The error codes are defined as an enum type.
          !> The error codes can be extended by adding new enumerators.
          !--------------------------------------------------------------------
          ENUM, BIND(C)
            ENUMERATOR :: ERROR_NONE = 0
            ENUMERATOR :: ERROR_GENERIC
            ENUMERATOR :: ERROR_FILE_NOT_FOUND
            ENUMERATOR :: ERROR_UNSTABLE_MATRIX
            ENUMERATOR :: ERROR_MISSING_OBS
            ENUMERATOR :: ERROR_FIELDS
            ENUMERATOR :: ERROR_HAMILTONIAN
            ENUMERATOR :: ERROR_GLOBAL_UPDATES
            ENUMERATOR :: ERROR_MAXENT
            ENUMERATOR :: ERROR_RUNNING_FILE_FOUND
            ! TO BE EXTENDED: I'm using the generic error code for now
          END ENUM
    
          contains

            !--------------------------------------------------------------------
            !> @brief
            !> This subroutine terminates the program with an error message.
            !> This termination is MPI-save. 
            !> This is useful for debugging.
            !>
            !> @param error_code
            !> The error code
            !--------------------------------------------------------------------
            Subroutine Terminate_on_error(error_code, filename, linenum)
              Implicit none
              Integer, INTENT(IN) :: error_code
              character(len=*), intent(in) :: filename
              integer,          intent(in) :: linenum
              
#if defined(MPI)
              Integer             :: ierr
              Logical             :: mpi_is_init
#endif
              Character(len=100)  :: error_message
              
              Select Case(error_code)
                Case(ERROR_NONE)
                  error_message = "No error"
                Case(ERROR_GENERIC)
                  error_message = "Generic error"
                Case(ERROR_FILE_NOT_FOUND)
                  error_message = "File not found"
                Case(ERROR_UNSTABLE_MATRIX)
                  error_message = "Unstable matrix"
                Case(ERROR_MISSING_OBS)
                  error_message = "Missing observables"
                Case(ERROR_FIELDS)
                  error_message = "Error in field setup"
                Case(ERROR_GLOBAL_UPDATES)
                  error_message = "Error in global updates"
                Case(ERROR_HAMILTONIAN)
                  error_message = "Error in Hamiltonian setup"
                Case(ERROR_MAXENT)
                  error_message = "Error in maximum entropy method"
                Case(ERROR_RUNNING_FILE_FOUND)
                  error_message = "" ! The error message is printed in the calling routine
                Case DEFAULT
                  error_message = "Unknown error"
              End Select
              

              if (error_code /= ERROR_NONE) then
                write(error_unit,'(" ",A," (",I0,"):")') trim(filename), linenum
                Write(error_unit,*) error_message
                Write(error_unit,*) "Terminating program"
#if !defined(MPI)
                error stop error_code
#else
                ! MPI_ABORT kills the process without the Fortran I/O cleanup: flush the messages (and anything
                ! the caller wrote to stdout) first, or a pipe/file reader may never see them.
                flush(error_unit)
                flush(output_unit)
                ! Before MPI_Init (unit tests, early input errors) MPI_ABORT is disallowed: plain stop then.
                call MPI_INITIALIZED(mpi_is_init,ierr)
                if (mpi_is_init) call MPI_ABORT(MPI_COMM_WORLD,error_code,ierr)
                ! MPI_ABORT may return (MPICH 5.0.1 on macOS does, until the launcher kills the process): never go on
                error stop error_code
#endif
              end if
              
            end Subroutine Terminate_on_error
            
            !--------------------------------------------------------------------
            !> @brief
            !> Ends the program with the process exit status \p code, without an error message.
            !> @details
            !> Standard-conforming replacement for the non-standard `call exit(code)`, for exits whose
            !> status a job script reads (e.g. 2 = invalid environment setting). code = 0 and 2 are
            !> returned as given, any other value as 1. Under MPI every rank that calls it stops.
            !--------------------------------------------------------------------
            Subroutine alf_exit(code)
              Implicit none
              Integer, intent(in) :: code
              select case (code)
              case (0)
                stop 0
              case (2)
                stop 2
              case default
                error stop 1
              end select
            end Subroutine alf_exit

            !--------------------------------------------------------------------
            !> @brief
            !> True if x is neither NaN nor Inf.
            !> @details
            !> Bit-pattern test: under -ffast-math `x /= x` and ieee_is_nan are folded to false.
            !--------------------------------------------------------------------
            Elemental Logical Function Is_finite(x)
              Implicit none
              Real (Kind=Kind(0.d0)), Intent(IN) :: x
              Integer (Kind=int64), parameter :: expmask = int(z'7FF0000000000000', int64)
              Is_finite = iand(transfer(x, 0_int64), expmask) /= expmask
            end Function Is_finite

            !--------------------------------------------------------------------
            !> @brief
            !> Stops the program if an input parameter (all elements of values) is NaN or Inf.
            !> @param values  the parameter, as an array ([x] for a scalar)
            !> @param nml_name, par_name  namelist and parameter name for the message
            !--------------------------------------------------------------------
            Subroutine Check_finite_parameter(values, nml_name, par_name)
              Implicit none
              Real (Kind=Kind(0.d0)), Intent(IN) :: values(:)
              Character (len=*),      Intent(IN) :: nml_name, par_name
              if (.not. all(Is_finite(values))) then
                write(error_unit,*) "Error: parameter ", trim(par_name), " in &", trim(nml_name), " is NaN or Inf."
                Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
              endif
            end Subroutine Check_finite_parameter

            !--------------------------------------------------------------------
            !> @brief
            !> Stops the program with a clear message if reading a namelist failed (KNOWN_ISSUES.md, Z10).
            !> @details
            !> Use it after `READ(unit, NML=name, IOSTAT=ierr, IOMSG=iomsg)`. Without IOSTAT the Fortran
            !> runtime stops with its bare message ("End of file") that names neither file nor namelist.
            !> @param ierr      iostat of the READ (0 = fine, nothing happens)
            !> @param iomsg     iomsg of the READ
            !> @param file_name file that was read
            !> @param nml_name  name of the namelist (without &)
            !> @param src_file, src_line  caller, as `__FILE__, __LINE__`
            !--------------------------------------------------------------------
            Subroutine Check_namelist_read(ierr, iomsg, file_name, nml_name, src_file, src_line)
              Implicit none
              Integer,          Intent(IN) :: ierr, src_line
              Character (len=*), Intent(IN) :: iomsg, file_name, nml_name, src_file
              if (ierr /= 0) then
                write(error_unit,*) "Error: cannot read namelist &", trim(nml_name), " from file ", trim(file_name), ": ", &
                     & trim(iomsg), " (iostat = ", ierr, ")"
                if (ierr < 0) write(error_unit,*) "       (end of file: is the namelist &", trim(nml_name), " missing?)"
                Call Terminate_on_error(ERROR_GENERIC, src_file, src_line)
              endif
            end Subroutine Check_namelist_read

end Module runtime_error_mod
          
    