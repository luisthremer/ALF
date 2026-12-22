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

! Driver of model_identity.py (#373): normal model setup, then write the model identity to 'model_id'
! in the parameter set's folder.
Program model_identity_probe
  Use qmc_init_mod, only: QMC_init
  Use qmc_walker_mod, only: qmc_walker_t
  Use model_identity_mod, only: Build_model_id
  Use Hamiltonian_main, only: ham_base
  Use program_variant_mod, only: Tempering_folder
  Use comm_mod, only: comm_barrier, comm_world, comm_finalize
  Implicit none
  Type(qmc_walker_t), allocatable :: walkers(:)
  Type(ham_base) :: unbound
  Character(:), allocatable :: text
  Integer :: nbins, unit
  Logical :: ok

  Call unbound%model_identity(text,ok)
  If (ok) Error stop 'a Hamiltonian without binding must not describe itself'
  Call QMC_init(walkers,nbins)
  Call Build_model_id(text,ok)
  If (.not.ok) Error stop 'no model identity'
  Open(newunit=unit, file=Tempering_folder(walkers(1)%parameter_group)//'model_id', status='replace')
  Write(unit,'(a)',advance='no') text
  Close(unit)
  Call comm_barrier(comm_world())
  Call comm_finalize()
End Program model_identity_probe
