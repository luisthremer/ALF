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

!> @brief Ordered trace of every Metropolis decision with per-walker pending records.
!> @details Compile-time debug facility: only a build with -DALF_TRACE_UPDATES calls it. A single rank writer
!> appends rows in execution order. Each walker checks its own submission count.
!>
!> One row per decision, blank-separated, without blanks inside a field:
!>   walker group index move nt vertex Re(ratio) Im(ratio) weight draw decision Re(phase) Im(phase)
!> walker, group: logical ID and parameter group. index: 1, 2, ... per walker. move: a name of MOVE_NAMES.
!> nt, vertex: 0 where the move has none (a move of the whole space-time lattice has neither, a global-tau MALA move
!> no vertex). A global-tau move carries the last vertex of its ordered flip list. ratio: the complex ratio that enters
!> the weight. draw: the uniform before a replay forces the comparison. phase: after the decision.
!> NaN marks a number the caller does not have: the vertex-block kernel returns only its decisions and the phase at
!> the end of the pass, tempering without determinants has no phase.
!> Proposals dropped before an acceptance comparison (the T0 draw of Propose_S0, a global move with a vanishing T0) and
!> Langevin steps are not decisions and write no row.
Module Trace_updates_mod
  Use iso_fortran_env, only: int64, error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use walker_report_mod, only: walker_report_t, trace_event_t, Writes_complete
  Implicit none
  Private
  Public :: Trace_init, Trace_update_write, Trace_block_write, Trace_flush, Trace_finish

  Integer, parameter, public :: MOVE_LOCAL = 1, MOVE_VERTEX_BLOCK = 2, MOVE_MALA_SEQ = 3, MOVE_GLOBAL_TAU = 4, &
       & MOVE_MALA_GTAU = 5, MOVE_GLOBAL = 6, MOVE_HMC = 7, MOVE_MALA_GLOBAL = 8, MOVE_TEMPERING = 9
  Character(len=12), parameter :: MOVE_NAMES(9) = [Character(len=12) :: 'local', 'vertex_block', 'mala_seq', &
       & 'global_tau', 'mala_gtau', 'global', 'hmc', 'mala_global', 'tempering']
  Integer, parameter :: NUMBER_LEN = 24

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

  !> @brief Trace one decision whose ratio and weight the host has. Without Phase its columns are NaN.
  Subroutine Trace_update_write(report,move,nt,n_op,Ratiotot,Weight,ranf_val,toggle,Phase)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: move,nt,n_op
    Complex(Kind=Kind(0.d0)), intent(in) :: Ratiotot
    Real(Kind=Kind(0.d0)), intent(in) :: Weight,ranf_val
    Logical, intent(in) :: toggle
    Complex(Kind=Kind(0.d0)), optional, intent(in) :: Phase
    Real(Kind=Kind(0.d0)) :: draw
    ! A replay forces most comparisons by writing +-huge over the uniform. Its event keeps the uniform itself.
    draw = ranf_val
    If (abs(ranf_val)>1.d0) draw = report%last%draw
    Call Submit(report,move,trace_event_t(nt,n_op,Ratiotot,Weight,draw,toggle),.true.,Phase)
  End Subroutine Trace_update_write

  !> @brief Trace one decision of a vertex-block kernel: no ratio and weight, the phase only after the last vertex.
  Subroutine Trace_block_write(report,nt,n_op,ranf_val,toggle,Phase)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: nt,n_op
    Real(Kind=Kind(0.d0)), intent(in) :: ranf_val
    Logical, intent(in) :: toggle
    Complex(Kind=Kind(0.d0)), optional, intent(in) :: Phase
    Call Submit(report,MOVE_VERTEX_BLOCK,trace_event_t(nt=nt,vertex=n_op,draw=ranf_val,accepted=toggle),.false.,Phase)
  End Subroutine Trace_block_write

  !> @brief Stage the event, then drain that owner's pending row.
  Subroutine Submit(report,move,event,has_ratio,Phase)
    Type(walker_report_t), intent(inout) :: report
    Integer, intent(in) :: move
    Type(trace_event_t), intent(in) :: event
    Logical, intent(in) :: has_ratio
    Complex(Kind=Kind(0.d0)), optional, intent(in) :: Phase

    If (report%traced/=report%trace_written) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    If (move<1 .or. move>size(MOVE_NAMES)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    report%trace = event
    report%traced = report%traced+1
    !$omp critical(alf_rank_trace)
    Call Write_row(report,move,has_ratio,Phase)
    !$omp end critical(alf_rank_trace)
    report%trace_written = report%trace_written+1
  End Subroutine Submit

  Subroutine Write_row(report,move,has_ratio,Phase)
    Type(walker_report_t), intent(in) :: report
    Integer, intent(in) :: move
    Logical, intent(in) :: has_ratio
    Complex(Kind=Kind(0.d0)), optional, intent(in) :: Phase
    Character(len=NUMBER_LEN) :: ratio(2),weight,after(2)
    Integer :: st
    If (trace_unit==-1) then
       Open(newunit=trace_unit,file=filename,status="unknown",position="append",action="write",iostat=st)
       If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    ratio = 'NaN'
    weight = 'NaN'
    after = 'NaN'
    Associate (event => report%trace)
       If (has_ratio) then
          ratio(1) = Number(real(event%ratio,kind(0.d0)))
          ratio(2) = Number(aimag(event%ratio))
          weight = Number(event%weight)
       Endif
       If (present(Phase)) then
          after(1) = Number(real(Phase,kind(0.d0)))
          after(2) = Number(aimag(Phase))
       Endif
       Write(trace_unit,'(3(I0,1X),A,2(1X,I0),4(1X,A),1X,I1,2(1X,A))',iostat=st) report%logical_id, &
            & report%parameter_group,report%traced,trim(MOVE_NAMES(move)),event%nt,event%vertex,trim(ratio(1)), &
            & trim(ratio(2)),trim(weight),trim(Number(event%draw)),merge(1,0,event%accepted),trim(after(1)),trim(after(2))
    End Associate
    If (st/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    rows = rows+1
  End Subroutine Write_row

  !> @brief 17 significant digits return the same double. E3 always writes the letter E (ES24.16 drops it for +100).
  Function Number(x) result(text)
    Real(Kind=Kind(0.d0)), intent(in) :: x
    Character(len=NUMBER_LEN) :: text
    Write(text,'(ES24.16E3)') x
    text = adjustl(text)
  End Function Number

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
