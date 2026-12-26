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

! Adapted from #335. Keep the public one-walker restriction. After normal
! model setup, build four independent test walkers and print each bin before
! the next walker contributes. Alternate their traversal order every bin.
Program continuous_bins
  Use QMC_runtime_var, only: get_Ltau, get_Sequential, get_Global_moves, get_Global_MALA_moves, &
       &                     get_Global_tau_moves, get_HMC, get_Langevin, get_Nwrap
  Use Hamiltonian_main, only: ham, Group_Comm, OP_V, Ltrot, Setup_observable_owners, Clear_observable_owners
  Use Control, only: Control_init
  Use Fields_mod, only: Fields_out
  Use Langevin_HMC_mod, only: Langevin_HMC_cache_pack
  Use qmc_driver_mod, only: Restore_continuous_cache, Global_step, Langevin_update, HMC_update, MALA_update
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_layout, Walker_init_GR
  Use qmc_group_mod, only: walker_group_t, Group_make
  Use qmc_hooks_mod, only: Engine_begin, Engine_end
  Use device_path_mod, only: Device_bin
  Use qmc_setup_mod, only: Setup_fields, Setup_continuous
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
  Implicit none
  Interface
     Function c_rename(old,new) Bind(C,name='rename') Result(rc)
       Import :: c_int, c_char
       Character(kind=c_char), Intent(in) :: old(*), new(*)
       Integer(c_int) :: rc
     End Function c_rename
  End Interface
  Integer, parameter :: nw = 4
  Type(qmc_walker_t), allocatable, target :: walkers(:)
  Type(walker_group_t) :: groups(nw)
  Integer :: iw, nbins, ib, i, unit, nt
  Logical :: keep, resumed
  Real(Kind=Kind(0.d0)) :: step(nw)
  Character(32) :: held, record

  Call QMC_init(walkers, nbins)
  Call Clear_observable_owners(walkers%obs)
  Deallocate(walkers)
  Allocate(walkers(nw))
  ! The one-walker preflight of QMC_init refuses records of the other walkers, so the
  ! gate hands them over as held_<id>.
  Do iw = 0, nw-1
     Write(held,'(a,i0)') 'held_', iw
     Write(record,'(a,i0)') 'confin_', iw
     Inquire(file=held, exist=resumed)
     If (resumed) then
        If (c_rename(trim(held)//c_null_char, trim(record)//c_null_char) /= 0) Error stop 'rename failed'
     Endif
  Enddo
  Inquire(file='steps.in', exist=resumed)
  If (resumed) then
     Open(newunit=unit, file='steps.in', status='old')
     Read(unit,*) step
     Close(unit)
  Endif
  Do iw = 1, nw
     Associate(w => walkers(iw))
       w%logical_id = iw-1
       w%report%logical_id = iw-1
       w%report%parameter_group = 0
       w%parameter_group = 0
       Call Setup_fields(w%sigma, size(OP_V,1), w%rng, w%logical_id, nw, logical_id=w%logical_id)
       Call Walker_layout(w, Ltrot, get_Nwrap())
       ! Feed each sampler its own original single-rank step record.
       If (resumed) then
          Open(newunit=unit, file='Langevin_time_steps', status='replace')
          Write(unit,*) step(iw)
          Close(unit)
       Endif
       Call Setup_continuous(w)
       Call Group_make(groups(iw), iw, walkers(iw:iw))
       Call Walker_alloc(w)
     End associate
  Enddo
  Call Engine_begin(groups)          ! as Prog/main.F90: a GPU build needs its engine before the first stack
  Do iw = 1, nw
     Call Walker_init_GR(walkers(iw))
     Call Restore_continuous_cache(walkers(iw))
  Enddo
  Call ham%Alloc_obs(get_Ltau())
  Call Setup_observable_owners(walkers%obs, walkers%logical_id)
  Call Control_init(Group_Comm,walkers%report)
  keep = .not. (get_Sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. get_Global_MALA_moves())
  Open(newunit=unit, file='counts', status='replace')
  Do ib = 1, nbins
     Do i = 1, nw
        iw = merge(i, nw-i+1, mod(ib,2)==1)
        Call ham%Init_obs(get_Ltau())
        Associate (group => walkers(iw:iw))
          If (get_Global_moves()) Call Global_step(group)
          If (get_Langevin()) Call Langevin_update(group, 1)
          If (get_HMC()) Call HMC_update(group, 1)
          If (get_Global_MALA_moves()) Call MALA_update(group, 1)
          If (get_Sequential()) then
             Call Sweep_up(groups(iw))
             Call Sweep_down(groups(iw))
          Endif
        End associate
        Call Device_bin()           ! a GPU build sums on the device until the end of a bin
        ! Observe counts before pooling and normalisation. A doubled
        ! measurement can leave all normalised averages unchanged.
        Associate (obs => walkers(iw)%obs%data)
          nt = 0
          If (get_Ltau() == 1) nt = obs%tau(1)%N
          Write(unit,*) ib, walkers(iw)%logical_id, obs%scal(1)%N, nt
        End associate
        Call ham%Pr_obs(get_Ltau())
        Call Langevin_HMC_cache_pack(walkers(iw)%Langevin_HMC, walkers(iw)%Metropolis_Langevin, &
             & walkers(iw)%sigma%f, walkers(iw)%sigma%restart_cache, keep, get_Ltau())
        Call Fields_out(walkers(iw)%sigma, Group_Comm, walkers(iw)%rng, walkers(iw)%logical_id, walkers(iw)%parameter_group)
     Enddo
  Enddo
  Close(unit)
  Call Engine_end(groups)
  If (get_Langevin()) then
     Open(newunit=unit, file='steps.out', status='replace')
     Do iw = 1, nw
        Write(unit,*) walkers(iw)%Langevin_HMC%get_Delta_t_running()
     Enddo
     Close(unit)
  Endif
  Call QMC_finalize(walkers, nbins)
End Program continuous_bins
