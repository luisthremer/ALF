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

! Run one sweep per bin with the production walker steps. Flush measurements
! after each walker so the gate sees the individual bins before pooling.
Program continuous_bins
  Use QMC_runtime_var, only: get_Ltau, get_Sequential, get_Global_moves, get_Global_MALA_moves, &
       &                     get_Global_tau_moves, get_HMC, get_Langevin
  Use Hamiltonian_main, only: ham, nsigma, Group_Comm
  Use Control, only: Control_init
  Use Langevin_HMC_mod, only: Langevin_HMC_cache_pack
  Use qmc_driver_mod, only: Global_step, Langevin_update, HMC_update, MALA_update
  Use qmc_sweep_mod, only: Sweep_up, Sweep_down
  Use qmc_walker_mod, only: qmc_walker_t, Walker_alloc, Walker_activate, Walker_deactivate, &
       &                    Walker_init_stack, Walker_init_GR
  Use qmc_init_mod, only: QMC_init, QMC_finalize
  Implicit none
  Type(qmc_walker_t), allocatable :: walkers(:)
  Integer :: iw, nbins, ib

  Call QMC_init(walkers, nbins)
  Do iw = 1, size(walkers)
     Call Walker_activate(walkers(iw))
     Call Walker_alloc(walkers(iw))
     Call Walker_init_stack(walkers(iw))
     Call Walker_init_GR(walkers(iw))
     Call Walker_deactivate(walkers(iw))
  Enddo
  Call Control_init(Group_Comm)
  Do ib = 1, nbins
     Do iw = 1, size(walkers)
        Call ham%Init_obs(get_Ltau())
        Call Walker_activate(walkers(iw))
        Associate (group => walkers(iw:iw))
          If (get_Global_moves()) Call Global_step(group)
          If (get_Langevin()) Call Langevin_update(group, 1)
          If (get_HMC()) Call HMC_update(group, 1)
          If (get_Global_MALA_moves()) Call MALA_update(group, 1)
          If (get_Sequential()) then
             Call Sweep_up(group)
             Call Sweep_down(group)
          Endif
        End associate
        Call ham%Pr_obs(get_Ltau())
        Call Langevin_HMC_cache_pack(nsigma%restart_cache, &
             & .not. (get_Sequential() .or. get_Global_moves() .or. get_Global_tau_moves() .or. get_Global_MALA_moves()), get_Ltau())
        Call nsigma%out(Group_Comm, walkers(iw)%chain)
        Call Walker_deactivate(walkers(iw))
     Enddo
  Enddo
  Call QMC_finalize(walkers, nbins)
End Program continuous_bins
