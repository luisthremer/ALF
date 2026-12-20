!  Copyright (C) 2026 The ALF project
!
!  This file is part of the ALF project.
!
!  The ALF project is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  The ALF project is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with ALF.  If not, see http://www.gnu.org/licenses/.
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
!

!> @brief Ordered local Metropolis trace with per-walker pending records.
!> @details ALF_TRACE_UPDATES controls production calls. A single rank writer
!> appends rows in execution order. Each walker checks its own submission count.
Module Trace_updates_mod
  Use iso_fortran_env, only: int64, error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use walker_report_mod, only: walker_report_t, trace_event_t, Writes_complete
  Implicit none
  Private
  Public :: Trace_init, Trace_update_write, Trace_flush, Trace_finish

  Integer :: trace_unit = -1
  Integer(int64) :: rows = 0
  Character(len=64) :: filename = 'trace_updates.txt'

Contains

  !> @brief Select one writer per rank while retaining the serial filename.
  Subroutine Trace_init(rank,nranks)
    Integer, intent(in) :: rank,nranks
    If (trace_unit/=-1) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    filename='trace_updates.txt'
    If (nranks>1) Write(filename,'(A,I0,A)') 'trace_updates_',rank,'.txt'
    rows=0
  End Subroutine Trace_init

  !> @brief Stage the actual local decision, then drain that owner's pending row.
  Subroutine Trace_update_write(report,nt,n_op,Ratiotot,Weight,ranf_val,toggle)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: nt,n_op
    Complex(Kind=Kind(0.d0)), intent(in) :: Ratiotot
    Real(Kind=Kind(0.d0)), intent(in) :: Weight,ranf_val
    Logical, intent(in) :: toggle

    If (report%traced/=report%trace_written) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    report%trace = trace_event_t(nt,n_op,Ratiotot,Weight,ranf_val,toggle)
    report%traced = report%traced+1
    !$omp critical(alf_rank_trace)
    Call Write_row(report%trace)
    !$omp end critical(alf_rank_trace)
    report%trace_written = report%trace_written+1
  End Subroutine Trace_update_write

  Subroutine Write_row(event)
    Type(trace_event_t), intent(in) :: event
    Integer :: st
    If (trace_unit==-1) then
       Open(newunit=trace_unit,file=filename,status="unknown",position="append",action="write",iostat=st)
       If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    Write(trace_unit,'(2(I8,1X),4(ES24.16,1X),I2)',iostat=st) event%nt,event%vertex,real(event%ratio,kind(0.d0)), &
         & aimag(event%ratio),event%weight,event%draw,merge(1,0,event%accepted)
    If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    rows = rows+1
  End Subroutine Write_row

  !> @brief Flush the rank writer at a completed bin.
  Subroutine Trace_flush()
    Integer :: st
    If (trace_unit==-1) return
    Flush(trace_unit,iostat=st)
    If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine Trace_flush

  !> @brief Reconcile per-ID trace counts with the rank writer and close its unit.
  Subroutine Trace_finish(reports)
    Type(walker_report_t), intent(in) :: reports(:)
    Integer :: i,st
    Do i=1,size(reports)
       If (.not.Writes_complete(reports(i))) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Enddo
    If (sum(reports%trace_written)/=rows) then
       Write(error_unit,*) 'Trace row count differs from the walker totals'
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    If (trace_unit==-1) return
    Call Trace_flush()
    Close(trace_unit,iostat=st)
    If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    trace_unit = -1
  End Subroutine Trace_finish
End Module Trace_updates_mod
