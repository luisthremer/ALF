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

! Independent field reference: with positive phase and unit weight Spin_Peierls
! measures the mean imaginary part of the horizontal bonds. G is identical.
Program Test_walker_fields
  Use field_state_mod, only: field_view_t, Fields_define_layout
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Use Hamiltonian_main, only: Set_Group_Comm, Alloc_Ham, ham, Validate_Ham_Variables, Setup_flavor_map, &
       &                      Op_V, Ndim, N_FL, Ltrot, Obs_scal, Symm
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init
  Use qmc_walker_mod, only: qmc_walker_t
  Use measure_mod, only: Measure_declare_settings
  Use accelerate_mod, only: Measure_eq, Measure_pick
  Implicit none
  Integer, parameter :: dp = kind(0.d0)
  Real(dp), parameter :: mean_x(2) = [0.25d0, -0.5d0]
  Type(qmc_walker_t), target :: pair(2)
  Character(64), parameter :: model = 'Spin_Peierls'
  Character(16) :: mode
  Complex(dp), allocatable :: G(:,:,:,:)
  Integer :: io, i, j, k
  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, mode)
  Open(newunit=io, file='parameters', status='replace', action='write')
  Write(io,'(A)') '&VAR_lattice /', '&VAR_Model_Generic /', '&VAR_Spin_Peierls', &
      & ' Ham_Jx=1.0, Ham_Jy=1.0, Ham_Lambda=1.0, Ham_Omega0=1.0 /'
  Close(io)
  Call Fields_init(1.d0)
  Call Alloc_Ham(model)
  Call ham%Ham_set()
  Call Validate_Ham_Variables()
  Call Setup_flavor_map()
  Call Hop_mod_init()
  Call Measure_declare_settings()
  Call Measure_pick('host')
  Call ham%Alloc_obs(0)
  Allocate(G(Ndim,Ndim,N_FL,1))
  Call Fields_define_layout(Op_V(:,1)%type, Op_V(:,1)%flip_protocol)
  Do i = 1, 2
     Call pair(i)%measure%alloc(Ndim,N_FL,Symm,.false.)
     Call pair(i)%sigma%make(size(Op_V,1), Ltrot, shared=.true.)
     pair(i)%sigma%f = cmplx(1.d0,mean_x(i),dp)
  Enddo
  Do k = 1, 4
     i = merge(k,5-k,k <= 2)
     j = i
     If (mode == 'crossed' .and. k == 3) j = 3-i
     G = (0.d0,0.d0)
     Call ham%Init_obs(0)
     Call Measure_eq(pair(j)%measure, [field_view_t(pair(j)%sigma)], G, Ndim, N_FL, 1, [(1.d0,0.d0)], 1, [1.d0])
     If (Obs_scal(3)%N /= 1) then
        Write(error_unit,*) 'wrong count'
        Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
     Endif
     If (Obs_scal(3)%Obs_vec(1) /= cmplx(mean_x(i),0.d0,dp)) then
        Write(error_unit,'(A,I0)') 'wrong field at measurement ', k
        Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
     Endif
  Enddo
  Do i=1,2
     Call pair(i)%measure%dealloc()
  Enddo
  Call comm_finalize()
  Write(*,*) 'PASS: reversed walker fields'
End Program Test_walker_fields
