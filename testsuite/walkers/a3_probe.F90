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

!> @brief Read the unnormalised destinations handed to a model by the host slot.
!> @details Installed only for a read-only visit after all real measurements.
!> No addresses are retained across calls. No test-owned bins stand in for the
!> model destinations. Even the idle walker's view is inspected before output.
Module a3_inspector
  Use Fields_mod, only: Fields
  Use Hamiltonian_main, only: ham_base, Ndim, N_FL
  Use Observables, only: Obser_Vec, Obser_Latt_Local, Obser_Latt
  Implicit none
  Private
  Integer, parameter, public :: dp = kind(0.d0)
  Integer, public :: out
  Type, extends(ham_base), public :: inspector
   contains
     procedure, nopass :: Obser => read_eq
     procedure, nopass :: ObserT => read_tau
  End type inspector
  Character(*), parameter :: fmt = '(A,1X,I0,1X,ES26.17E3,*(1X,ES26.17E3))'

contains
  !> @brief Record all scalar, local and equal-time entries.
  !> @details The first field marks the logical ID independently of the lane.
  Subroutine read_eq(nsigma, dest_scal, dest_local, dest_eq, GR, Phase, Ntau, Mc_step_weight)
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
    Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
    Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
    Complex(dp), intent(in) :: GR(Ndim,Ndim,N_FL), Phase
    Integer, intent(in) :: Ntau
    Real(dp), intent(in) :: Mc_step_weight
    Integer :: i

    Write(out,'(A,I0)') 'eq_field ', nint(real(nsigma%f(1,1),dp))
    Do i = 1, size(dest_scal)
       Associate (v => dest_scal(i))
         Write(out,fmt) trim(v%File_Vec)//'_scal', v%N, v%Ave_sign, v%Obs_vec
       End associate
    Enddo
    If (allocated(dest_local)) then
       Do i = 1, size(dest_local)
          Associate (v => dest_local(i))
            Write(out,fmt) trim(v%File_Latt)//'_local', v%N, v%Ave_sign, v%Obs_Latt
          End associate
       Enddo
    Endif
    Call lattice_rows(dest_eq,'_eq')
  End Subroutine read_eq

  !> @brief Record each time-displaced channel.
  !> @details All displacements share one count and sign per channel.
  Subroutine read_tau(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, Phase, Mc_step_weight)
    Type(Fields), intent(in) :: nsigma
    Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
    Integer, intent(in) :: NT
    Complex(dp), intent(in) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL), G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL), Phase
    Real(dp), intent(in) :: Mc_step_weight

    Write(out,'(A,I0)') 'tau_field ', nint(real(nsigma%f(1,1),dp))
    Call lattice_rows(dest_tau,'_tau')
  End Subroutine read_tau

  Subroutine lattice_rows(channels,suffix)
    Type(Obser_Latt), intent(in) :: channels(:)
    Character(*), intent(in) :: suffix
    Integer :: i
    Do i = 1, size(channels)
       Associate (v => channels(i))
         Write(out,fmt) trim(v%File_Latt)//suffix, v%N, v%Ave_sign, v%Obs_Latt, v%Obs_Latt0
       End associate
    Enddo
  End Subroutine lattice_rows
End Module a3_inspector

!> @brief Exercise weighted Hubbard and Spin_Peierls hooks through the production measurement slot.
!> @details Bin 1 interleaves unequal singleton contributions. Bin 2 moves
!> the idle ID into a pair, with cancelling signs and a second tau-only pass.
Program a3_probe
  Use iso_fortran_env, only: error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use a3_inspector, only: inspector, out, dp
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_gather, Walker_scatter, &
       & Walker_group_enter, Walker_group_leave
  Use Hamiltonian_main, only: ham, ham_base, Group_Comm, Ltrot, Ndim, N_FL, N_SUN
  Use accelerate_mod, only: Measure_eq, Measure_tau
  Use comm_mod, only: comm_rank, comm_size
  Implicit none
  Type(qmc_walker_t), allocatable, target :: walkers(:)
  Class(ham_base), allocatable :: model
  Integer, parameter :: separate=1, with_eq=2, tau_only=3, inspect=4
  Integer :: nbins, ib, i, rank, first, last, step, only_id
  Character(len=32) :: filename
  Logical :: reverse, perturb, empty_rank, cancellation

  Call QMC_init(walkers, nbins)
  rank = comm_rank(Group_Comm)
  Write(filename,'(A,I0)') 'raw-', rank
  Open(newunit=out, file=filename, status='new')
  Inquire(file='order', exist=cancellation)
  Inquire(file='empty-rank', exist=empty_rank)
  empty_rank = empty_rank .and. rank == comm_size(Group_Comm)-1
  Inquire(file='reverse', exist=reverse)
  Inquire(file='perturb', exist=perturb)
  Open(newunit=i, file='selection', status='old')
  Read(i,*) only_id      ! -1 for all walkers, otherwise an isolated reference
  Close(i)
  Do i = 1, size(walkers)
     Call Walker_alloc(walkers(i))
     Call prepare_sample(walkers(i),i)
  Enddo
  Do ib = 1, nbins
     Call ham%Init_obs(1)
     If (cancellation) then
        ! Same three contributions in both bins. Only traversal changes.
        step = merge(1,-1,ib == 1)
        Do i = 2-step, 2+step, step
           Call sample(i,1.d0)
        Enddo
     Else if (ib == 1) then
        If (reverse) Call sample(2,0.25d0)
        Call sample(1,0.5d0)
        If (.not.reverse) Call sample(2,0.25d0)
        Call prepare_sample(walkers(1),4)
        Call sample(1,1.d0)
     Else
        first = merge(3,2,reverse)
        last = 5-first
        If (only_id < 0) then
           ! Resize both singleton workspaces before either walker lends
           ! views to a pair. The inspection below returns both to width one.
           Call prepare(first,2)
           Call prepare(last,2)
           Call visit(first,last,1.d0,with_eq)
           Call visit(last,first,0.5d0,tau_only)
        Else if (only_id == 1 .or. only_id == 2) then
           Call visit(only_id+1,only_id+1,1.d0,with_eq)
           Call visit(only_id+1,only_id+1,0.5d0,tau_only)
        Endif
     Endif
     ! Read all live destinations through the same slot. The hook writes
     ! only to the diagnostics file, visiting the permanently idle ID first.
     Call move_alloc(ham,model)
     Allocate(inspector :: ham)
     Do i = size(walkers), 1, -1
        Write(out,'(A,I0,1X,I0)') 'owner ', ib, walkers(i)%logical_id
        Call visit(i,i,1.d0,inspect)
     Enddo
     Call move_alloc(model,ham)
     Flush(out)  ! retain the inputs to a collective refusal
     If (only_id < 0) Call ham%Pr_obs(1)
  Enddo
  Close(out)
  Write(error_unit,*) "A3 finalize rank", rank
  Call QMC_finalize(walkers,nbins)

contains
  Subroutine prepare_sample(walker,k)
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: k
    Complex(dp), parameter :: z(4) = [(2.d0,1.d0),(3.d0,1.d0),(5.d0,-3.d0),(1.d0,-1.d0)]
    Complex(dp), parameter :: p(4) = [(1.d0,1.d0),(-1.d0,1.d0),(1.d0,0.d0),(1.d0,0.d0)]
    Real(dp), parameter :: charge(4) = [2.d0**54,-2.d0**54,1.d0,0.d0]
    Complex(dp) :: density
    Integer :: site, marker

    marker = k
    density = z(k)
    If (k == 2 .and. perturb) then
       marker = 7
       density = density + (0.d0,2.d0)
    Endif
    ! Total particle number = N_SUN * trace(1-G) summed over flavours.
    density = density * (rank+1) / (Ndim*N_SUN)
    walker%Phase = p(k)/abs(p(k))
    If (cancellation) then
       density = cmplx(charge(k)/Ndim,0.d0,dp)
       walker%Phase = (1.d0,0.d0)
    Endif
    walker%GR = (0.d0,0.d0)
    Do site = 1,Ndim
       walker%GR(site,site,:) = (1.d0,0.d0)
       walker%GR(site,site,1) = 1.d0-density
    Enddo
    walker%sigma%f(1,1) = cmplx(walker%logical_id,0,dp)
    ! Spin_Peierls lays out sites, x bonds and y bonds in consecutive blocks.
    If (size(walker%sigma%f,1) == 3*Ndim) then
       walker%sigma%f(Ndim+1:2*Ndim,:) = cmplx(0,marker,dp)
       walker%sigma%f(2*Ndim+1:,:) = cmplx(0,-marker-1,dp)
    Endif
  End Subroutine prepare_sample

  Subroutine sample(index,weight)
    Integer, intent(in) :: index
    Real(dp), intent(in) :: weight
    If (only_id < 0 .or. only_id == index-1) Call visit(index,index,weight,separate)
  End Subroutine sample

  Subroutine prepare(leader,nw)
    Integer, intent(in) :: leader, nw
    Write(error_unit,*) "A3 prepare rank/bin/leader/width", rank, ib, leader, nw
    Call walkers(leader)%batch%prepare(Ndim,N_FL,nw)
    Call check_workspace(leader,nw)
  End Subroutine prepare

  Subroutine check_workspace(leader,nw)
    Integer, intent(in) :: leader, nw
    Associate (b => walkers(leader)%batch)
      If (allocated(b%green) .and. allocated(b%phase) .and. allocated(b%views)) then
         If (all(shape(b%green) == [Ndim,Ndim,N_FL,nw]) .and. size(b%phase) == nw .and. size(b%views) == nw) return
      Endif
    End associate
    Write(error_unit,*) "A3 wrong workspace extent rank/bin/leader/width", rank, ib, leader, nw
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine check_workspace

  ! Compare with the original owners independently of the section passed to
  ! gather and scatter. A read-only measurement must preserve each binding.
  Subroutine check_views(leader,tail,stage)
    Integer, intent(in) :: leader, tail
    Character(*), intent(in) :: stage
    Integer :: lane, owner
    Logical :: field_ok, rng_ok

    Do lane = 1, abs(tail-leader)+1
       owner = leader + (lane-1)*sign(1,tail-leader)
       Associate (v => walkers(leader)%batch%views(lane))
         field_ok = associated(v%sigma,walkers(owner)%sigma)
         rng_ok = associated(v%rng,walkers(owner)%rng)
         If (v%logical_id == walkers(owner)%logical_id .and. field_ok .and. rng_ok) cycle
         Write(error_unit,'(3A,6(1X,I0),2(1X,L1))') 'A3 mismatch ',stage, &
              & ' rank/bin/lane/owner/expected_id/actual_id/field_ok/rng_ok', &
              & rank,ib,lane,owner,walkers(owner)%logical_id,v%logical_id,field_ok,rng_ok
         Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       End associate
    Enddo
  End Subroutine check_views

  ! Keep the allocated TARGET live from gather through scatter. Pass each
  ! section directly, as in 345-walker-work, including the reversed pair.
  Subroutine visit(leader,tail,weight,mode)
    Integer, intent(in) :: leader, tail
    Real(dp), intent(in) :: weight
    Integer, intent(in) :: mode
    Complex(dp), allocatable :: gt0(:,:,:,:), g0t(:,:,:,:), g00(:,:,:,:)
    Integer :: nw, nt, i_site

    nw = abs(tail-leader)+1
    ! Enter and leave only activate singletons. Give them a contiguous
    ! range and keep the requested lane order at gather and scatter.
    Call Walker_group_enter(walkers(min(leader,tail):max(leader,tail)))
    If (nw == 1) then
       Call prepare(leader,nw)
    Else
       Call check_workspace(leader,nw)
    Endif
    Write(error_unit,*) "A3 gather rank/bin/leader/tail/mode", rank, ib, leader, tail, mode
    If (tail < leader) then
       Call Walker_gather(walkers(leader:tail:-1))
    Else
       Call Walker_gather(walkers(leader:tail))
    Endif
    Call check_views(leader,tail,'after gather')
    Associate (b => walkers(leader)%batch, scratch => walkers(leader)%measure)
      If (nw == 2) Write(out,'(A,2(1X,I0))') 'pair', b%views(1)%logical_id, b%views(2)%logical_id
      ! At nt=0 G0T = GTT - I. Later displacements deliberately differ.
      Allocate(gt0(Ndim,Ndim,N_FL,nw), g0t(Ndim,Ndim,N_FL,nw), g00(Ndim,Ndim,N_FL,nw))
      g00 = b%green
      If (mode == separate) &
           & Call Measure_eq(scratch,b%views,b%green,Ndim,N_FL,nw,b%phase,1,weight)
      Do nt = 0, Ltrot
         ! Leave the enabled tau channels empty on just the last rank.
         If (mode == separate .and. empty_rank) exit
         gt0 = (nt+1)*b%green
         g0t = b%green
         Do i_site = 1,Ndim
            g0t(i_site,i_site,:,:) = g0t(i_site,i_site,:,:)-1.d0
         Enddo
         Call Measure_tau(scratch,b%views,gt0,g0t,g00,b%green,Ndim,N_FL,nw,b%phase,nt,1+mod(nt,Ltrot),1,weight, &
              & nt == 0 .and. (mode == with_eq .or. mode == inspect))
         If (mode == inspect) exit
      Enddo
    End associate
    Call check_views(leader,tail,'before scatter')
    If (tail < leader) then
       Call Walker_scatter(walkers(leader:tail:-1),.false.)
    Else
       Call Walker_scatter(walkers(leader:tail),.false.)
    Endif
    Call Walker_group_leave(walkers(min(leader,tail):max(leader,tail)))
  End Subroutine visit
End Program a3_probe
