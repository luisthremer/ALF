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

!> @brief Test-only evidence from production stabilisation calls and measurement destinations.
!> @details Record each logical ID independently. No I/O, waiting or shared
!> counters inside a step. Only the delegated host numerical call is timed.
Module overlap_probe
  Use iso_fortran_env, only: int64
  Use qmc_walker_mod, only: qmc_walker_t
  Use qmc_group_mod, only: walker_group_t
  Use weight_phase_mod, only: g_check_t
  Use stabilisation_mod, only: stab_op_t, STAB_ADVANCE, STAB_GREEN, Stab_pick, Stab_variant_add, Stab_apply_add, Stab_each_walker
  Use householder_qr_mod, only: Householder_qr_begin_host, Householder_qr_step_host, Householder_qr_walker
  Use Hamiltonian_main, only: Calc_Fl_map, N_FL_eff, Obs_scal, Obs_local, Obs_eq, Obs_tau
  Use Observables, only: Obser_Vec, Obser_Latt_local, Obser_Latt
  Implicit none
  Private
  Public :: Observe_start, Observe_bin, Observe_finish
  Integer(int64), allocatable :: trace(:,:,:)
  Integer, allocatable :: calls(:)

Contains

  !> @brief Wrap the operations of the host variant in a test-only variant on request.
  Subroutine Observe_start(nwalkers, nstm, nbins)
    Integer, intent(in) :: nwalkers, nstm, nbins
    Logical :: enabled

    Inquire(file="observe_overlap", exist=enabled)
    If (.not.enabled) return
    Allocate(trace(8,2*nstm*nbins,0:nwalkers-1), calls(0:nwalkers-1))
    calls = 0
    Call Stab_variant_add('householder_qr', 'observed', Householder_qr_begin_host, Householder_qr_step_host, .false.)
    Call Stab_apply_add('householder_qr', 'observed', Observed_apply)
    Call Stab_pick('householder_qr', 'observed')
  End Subroutine Observe_start

  !> @brief The slot of the host variant with an observed kernel: the walker loop and its threads are the production ones.
  Subroutine Observed_apply(group, ops, chk)
    Type(walker_group_t), intent(inout) :: group
    Type(stab_op_t), intent(in) :: ops(:)
    Type(g_check_t), intent(inout) :: chk(:,:)
    Call Stab_each_walker(group, Observed_step, ops, chk)
  End Subroutine Observed_apply

  !> @brief All operations of one step for one walker, timed as a whole. The reset at the start of a sweep is no step.
  Subroutine Observed_step(walker, ops, chk)
    !$ Use omp_lib, only: omp_get_thread_num
    Type(qmc_walker_t), intent(inout) :: walker
    Type(stab_op_t), intent(in) :: ops(:)
    Type(g_check_t), intent(inout) :: chk(:)
    Integer :: wid, thread, dir, nst, n
    Integer(int64) :: first, last

    wid = walker%logical_id
    thread = 0
    !$ thread = omp_get_thread_num()
    Call system_clock(first)
    Call Householder_qr_walker(walker, ops, chk)
    Call system_clock(last)
    n = size(ops)
    If (ops(n)%what /= STAB_GREEN .or. ops(1)%what /= STAB_ADVANCE) return
    dir = merge(1, -1, ops(1)%side == 'r')
    nst = ops(1)%to
    calls(wid) = calls(wid) + 1
    trace(:,calls(wid),wid) = [integer(int64) :: wid, dir, nst, thread, first, last, &
         & transfer(walker%GR(1,1,Calc_Fl_map(1)), [0_int64,0_int64])]
  End Subroutine Observed_step

  !> @brief Write all raw values before pooling, together with the field, phase and effective Green function.
  Subroutine Observe_bin(walker)
    Type(qmc_walker_t), intent(in) :: walker
    Character(len=32) :: filename
    Integer :: out, nf_eff, nf

    If (.not.allocated(trace)) return
    Write(filename,'(A,I0)') 'raw_', walker%logical_id
    Open(newunit=out, file=filename, form='unformatted', access='stream', position='append')
    Write(out) walker%sigma%f, walker%Phase
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       Write(out) walker%Phase_array(nf), walker%GR(:,:,nf)
    Enddo
    If (associated(walker%obs%data)) then
       Associate (v => walker%obs%data)
          Call Save_channels(v%scal, v%local, v%eq, v%tau)
       End associate
    Else
       Call Save_channels(Obs_scal, Obs_local, Obs_eq, Obs_tau)
    Endif
    Close(out)
  Contains
    Subroutine Save_channels(scal, local, eq, tau)
      Type(Obser_Vec), allocatable, intent(in) :: scal(:)
      Type(Obser_Latt_local), allocatable, intent(in) :: local(:)
      Type(Obser_Latt), allocatable, intent(in) :: eq(:), tau(:)
      Integer :: i

      Do i = 1, size(scal)
         Write(out) scal(i)%N, scal(i)%Ave_sign, scal(i)%Obs_vec
      Enddo
      If (allocated(local)) then
         Do i = 1, size(local)
            Write(out) local(i)%N, local(i)%Ave_sign, local(i)%Obs_Latt
         Enddo
      Endif
      Do i = 1, size(eq)
         Write(out) eq(i)%N, eq(i)%Ave_sign, eq(i)%Obs_Latt, eq(i)%Obs_Latt0
      Enddo
      If (allocated(tau)) then
         Do i = 1, size(tau)
            Write(out) tau(i)%N, tau(i)%Ave_sign, tau(i)%Obs_Latt, tau(i)%Obs_Latt0
         Enddo
      Endif
    End Subroutine Save_channels
  End Subroutine Observe_bin

  !> @brief Write the completed intervals in ID order after all workers join.
  Subroutine Observe_finish()
    Integer :: i, wid, out

    If (.not.allocated(trace)) return
    Open(newunit=out, file='overlap', status='new')
    Do wid = 0, ubound(calls,1)
       Do i = 1, calls(wid)
          Write(out,'(*(I0,1X))') trace(:,i,wid)
       Enddo
    Enddo
    Close(out)
    Deallocate(trace, calls)
  End Subroutine Observe_finish
End Module overlap_probe
