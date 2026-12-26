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

!> @brief A1 host probe of natural decisions, phases and unnormalised Hubbard observables.
!> @details Run the standard production sequential sweep, one sweep per bin.
!> Reverse a section of the initialised array to permute the actual scheduling
!> without changing a seed, persistent ID or checkpoint name. Inspect raw
!> contributions through each walker before pooling the same group as in A1.
Program a1_probe
  Use overlap_probe, only: Observe_start, Observe_bin, Observe_finish
  Use Fields_mod, only: Fields_out
  Use QMC_runtime_var, only: get_Ltau
  Use Hamiltonian_main, only: Pool_observables, ham, Group_Comm, Obs_scal, Obs_eq, Obs_tau, N_FL_eff
  Use Control, only: Control_init
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_assert_ready, &
       & Walker_init_GR, Walker_group_size
  Use qmc_group_mod, only: walker_group_t, Group_make
  Use qmc_hooks_mod, only: Engine_begin, Engine_end
  Use device_path_mod, only: Device_bin
  Implicit none
  Type(qmc_walker_t), allocatable, target :: walkers(:)
  Type(walker_group_t), allocatable :: groups(:)
  Integer :: iw, nbins, ib, width, out, first, last
  Logical :: reverse
  Character(*), parameter :: fmt = '(I0,3(1X,ES26.17E3))'

  Call QMC_init(walkers, nbins)
  Inquire(file="reverse", exist=reverse)
  width = Walker_group_size()
  Allocate(groups(size(walkers)/width))
  Do ib = 1, size(groups)
     first = 1 + (ib-1)*width
     If (reverse) then
        last = size(walkers) - first + 1
        Call Group_make(groups(ib), last, walkers(last:last-width+1:-1))
     Else
        Call Group_make(groups(ib), first, walkers(first:first+width-1))
     Endif
  Enddo
  Do iw = 1, size(walkers)
     Call Walker_alloc(walkers(iw))
  Enddo
  Call Engine_begin(groups)          ! as Prog/main.F90: a GPU build needs its engine before the first stack
  Do iw = 1, size(walkers)
     Call Walker_init_GR(walkers(iw))
     Call Walker_assert_ready(walkers(iw))
  Enddo
  Call Control_init(Group_Comm,walkers%report)
  Call Observe_start(size(walkers), walkers(1)%NSTM, nbins)
  Open(newunit=out, file="probe", status="new")
  Write(out,'(*(I0,1X))') size(walkers), width, N_FL_eff, get_Ltau(), nbins, walkers(1)%Stab_nt
  Call analytic_samples()
  Do ib = 1, nbins
     Do first = 1, size(groups)
        Call advance(groups(first))
     Enddo
  Enddo
  Close(out)
  Call Observe_finish()
  Open(newunit=out, file="work_counts", status="new")
  Do iw = 1, size(walkers)
     Associate (c => walkers(iw)%updates%pending%counts)
        Write(out,'(*(I0,1X))') walkers(iw)%logical_id,c%proposals,c%accepted,c%flushes
     End associate
  Enddo
  Close(out)
  Do iw = 1, size(walkers)
     Call Walker_assert_ready(walkers(iw))
     Call Fields_out(walkers(iw)%sigma, Group_Comm, walkers(iw)%rng, walkers(iw)%logical_id, walkers(iw)%parameter_group)
  Enddo
  Call Engine_end(groups)
  Call QMC_finalize(walkers, nbins)

Contains

  !> @brief Exercise the actual raw accumulator with exactly representable inputs.
  !> @details Three positive samples, a negative sign with complex phase and
  !> an idle walker, followed by a fresh contribution after a bin reset.
  Subroutine analytic_samples()
    Use Observables, only: Obser_Vec, Obser_Vec_make
    Type(Obser_Vec) :: sample
    Integer :: i
    Character(len=64) :: name

    name = "test"
    Call Obser_Vec_make(sample, 1, name)
    Do i = 1, 3
       Call sample%measure([(3.d0, 2.d0)], (1.d0, 0.d0))
    Enddo
    Write(out,fmt) sample%N, sample%Ave_sign, sample%Obs_vec(1)
    Call sample%init()
    Call sample%measure([(1.5d0, -0.5d0)], (-1.d0, 1.d0))
    Write(out,fmt) sample%N, sample%Ave_sign, sample%Obs_vec(1)
    Call sample%init()
    Write(out,fmt) sample%N, sample%Ave_sign, sample%Obs_vec(1)
    Call sample%measure([(2.d0, -1.d0)])
    Write(out,fmt) sample%N, sample%Ave_sign, sample%Obs_vec(1)
    Deallocate(sample%Obs_vec)
  End Subroutine analytic_samples

  !> @brief One group, with the phase captured at both sweep boundaries.
  Subroutine advance(lanes)
    Type(walker_group_t), intent(inout) :: lanes
    Type(qmc_walker_t), pointer :: group(:)
    Integer :: i

    group => lanes%walkers
    Call ham%Init_obs(get_Ltau())
    Write(out,'(*(I0,1X))') ib, group%logical_id
    Call Sweep_up(lanes)
    Write(out,'(2(ES26.17E3,1X))') group%Phase
    Call Sweep_down(lanes)
    Write(out,'(2(ES26.17E3,1X))') group%Phase
    Call Device_bin()                 ! a GPU build sums on the device until the end of a bin
    Do i = 1, size(group)
       Call Observe_bin(group(i))
    Enddo
    If (size(walkers) > 1) then
       Do i = 1, size(group)
          Write(out,'(A,I0)') 'owner ',group(i)%logical_id
          Associate (owner => group(i)%obs%data)
             Call emit(owner%scal, owner%eq, owner%tau)
          End associate
       Enddo
    Endif
    Call Pool_observables()
    Call emit(Obs_scal, Obs_eq, Obs_tau)
  End Subroutine advance

  Subroutine emit(scal, eq, tau)
    Use Observables, only: Obser_Vec, Obser_Latt
    Type(Obser_Vec), allocatable, intent(in) :: scal(:)
    Type(Obser_Latt), allocatable, intent(in) :: eq(:), tau(:)
    Integer :: i
    Do i = 1, size(scal)
       Write(out,fmt) scal(i)%N, scal(i)%Ave_sign, scal(i)%Obs_vec(1)
    Enddo
    ! Also sample a raw real-space element before normalisation and Fourier transform.
    Write(out,fmt) eq(1)%N, eq(1)%Ave_sign, eq(1)%Obs_Latt(2,1,1,1)
    If (get_Ltau() == 1) Write(out,fmt) tau(1)%N, tau(1)%Ave_sign, tau(1)%Obs_Latt(2,2,1,1)
  End Subroutine emit
End Program a1_probe
