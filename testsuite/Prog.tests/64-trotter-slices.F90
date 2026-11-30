! Unit test for Ham_Trotter_slices / Ham_Trotter_warn (KNOWN_ISSUES.md, Z12 and Z13). Usage: 64-trotter-slices <case>
!   ok       Beta = 5, Dtau = 0.1: 50 slices, no warning
!   warn     Beta = 1, Dtau = 2: 1 slice and a warning (simulated beta = 2)
!   zero     Dtau = 0: stops with the Dtau message, also in -ffpe-trap builds
!   tiny     Dtau = 1e-300: stops (number of slices too large), also in -ffpe-trap builds
!   theta    Theta = 1e9, Dtau = 0.1: stops (number of slices too large)
!   big      Beta = 1e12, Dtau = 1: stops (number of slices too large)
Program Test_trotter_slices

  Use Hamiltonian_main, only: Ham_Trotter_slices, Set_Group_Comm
#ifdef MPI
  Use mpi
#endif
  Implicit none
  Character (len=32) :: name
  Integer :: n
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
  Call Set_Group_Comm(MPI_COMM_WORLD)
#else
  Call Set_Group_Comm(0)
#endif
  Call get_command_argument(1, name)

  Select Case (trim(name))
  Case ("ok")
     n = Ham_Trotter_slices(5.d0, 0.1d0, "Beta")
     write(*,*) "slices = ", n
  Case ("warn")
     n = Ham_Trotter_slices(1.d0, 2.d0, "Beta")
     write(*,*) "slices = ", n
  Case ("zero")
     n = Ham_Trotter_slices(5.d0, 0.d0, "Beta")
  Case ("tiny")
     n = Ham_Trotter_slices(5.d0, 1.d-300, "Beta")
  Case ("theta")
     n = Ham_Trotter_slices(1.d9, 0.1d0, "Theta")
  Case ("big")
     n = Ham_Trotter_slices(1.d12, 1.d0, "Beta")
  Case Default
     write(*,*) "ERROR: unknown case ", trim(name)
  end Select

  write(*,*) "END-OF-CASE"
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
end Program Test_trotter_slices
