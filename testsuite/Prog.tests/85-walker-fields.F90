! Independent field reference: with positive phase and unit weight Spin_Peierls
! measures the mean imaginary part of the horizontal bonds. G is identical.
Program Test_walker_fields
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Set_Group_Comm, Alloc_Ham, ham, Validate_Ham_Variables, Setup_flavor_map, &
       &                      Op_V, Ndim, N_FL, Ltrot, Obs_scal
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init
  Use qmc_walker_mod, only: qmc_walker_t
  Use measure_mod, only: Measure_declare_settings
  Use accelerate_mod, only: Measure_eq, Measure_pick
  Implicit none
  Integer, parameter :: dp = kind(0.d0)
  Real(dp), parameter :: mean_x(2) = [0.25d0, -0.5d0]
  Type(qmc_walker_t) :: pair(2)
  Character(64), parameter :: model = 'Spin_Peierls'
  Character(16) :: mode
  Complex(dp), allocatable :: G(:,:,:,:)
  Integer :: io, i, j, k, n
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#else
  Call Set_Group_Comm(0)
#endif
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
  Do i = 1, 2
     Call pair(i)%sigma%make(size(Op_V,1), Ltrot)
     Do n = 1, size(Op_V,1)
        pair(i)%sigma%t(n) = Op_V(n,1)%type
        pair(i)%sigma%flip_protocol(n) = Op_V(n,1)%flip_protocol
     Enddo
     pair(i)%sigma%f = cmplx(1.d0,mean_x(i),dp)
  Enddo
  Do k = 1, 4
     i = merge(k,5-k,k <= 2)
     j = i
     If (mode == 'crossed' .and. k == 3) j = 3-i
     G = (0.d0,0.d0)
     Call ham%Init_obs(0)
     Call Measure_eq(G, Ndim, N_FL, 1, [(1.d0,0.d0)], 1, 1.d0, pair(j:j)%sigma)
     If (Obs_scal(3)%N /= 1) error stop 'wrong count'
     If (Obs_scal(3)%Obs_vec(1) /= cmplx(mean_x(i),0.d0,dp)) then
        Write(*,'(A,I0)') 'wrong field at measurement ', k
        error stop 1
     Endif
  Enddo
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'PASS: reversed walker fields'
End Program Test_walker_fields
