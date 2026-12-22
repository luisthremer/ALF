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

! A Hamiltonian whose Hamiltonian_set_nsigma draws from the stream it is given (#373).
Module hook_stream_ham
  Use, intrinsic :: iso_fortran_env, only: int64, output_unit
  Use Hamiltonian_main, only: ham_base
  Use Fields_mod, only: Fields
  Use Random_Wrap, only: legacy_rng_t
  Implicit none
  Type, extends(ham_base) :: drawing_ham
   Contains
     Procedure, nopass :: Hamiltonian_set_nsigma => Draw_in_hook
  End type drawing_ham
  Integer :: draws = 0
Contains
  Subroutine Draw_in_hook(nsigma, rng, Initial_field)
    Type(Fields), intent(inout) :: nsigma
    Type(legacy_rng_t), intent(inout) :: rng
    Complex(Kind=Kind(0.d0)), allocatable, dimension(:,:), intent(inout) :: Initial_field
    Integer :: i

    Do i = 1, draws
       Write(output_unit,'(a,z16.16)') 'HOOK ', transfer(rng%uniform(),0_int64)
    Enddo
  End Subroutine Draw_in_hook
End Module hook_stream_ham

! Driver of hook_stream.py: normal setup, then the walkers are set up again with the drawing Hamiltonian.
! usage: hook_stream <number of draws in the hook>
Program hook_stream_probe
  Use, intrinsic :: iso_fortran_env, only: int64, output_unit
  Use qmc_init_mod, only: QMC_init
  Use qmc_setup_mod, only: Setup_walker_fields
  Use qmc_walker_mod, only: qmc_walker_t
  Use Hamiltonian_main, only: ham, OP_V
  Use comm_mod, only: comm_finalize
  Use hook_stream_ham, only: drawing_ham, draws
  Implicit none
  Type(qmc_walker_t), allocatable :: walkers(:), again(:)
  Character(16) :: text
  Integer :: nbins, iw

  Call get_command_argument(1,text)
  Call QMC_init(walkers,nbins)
  Read(text,*) draws
  Deallocate(ham)
  Allocate(drawing_ham :: ham)
  Allocate(again(size(walkers)))
  Call Setup_walker_fields(again,size(OP_V,1))
  Do iw = 1, size(again)
     Write(output_unit,'(a,z16.16)') 'AFTER ', transfer(again(iw)%rng%uniform(),0_int64)
  Enddo
  Call comm_finalize()
End Program hook_stream_probe
