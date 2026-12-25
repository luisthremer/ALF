! Ticket #14 of spec ALF#2: the entanglement replica code (Init_Entanglement_replicas, Calc_Renyi_Ent_*,
! Calc_Mutual_Inf_*) has no user in the tree, so this test calls it. Fixed Green's functions that depend on the
! MPI rank; golden values taken from the code before it moved next to the observables and used comm_mod.
! With MPI the golden values hold for exactly 2 ranks (one replica pair). Without MPI every result is 0.
! "68-entanglement gold" prints the values instead of checking them.
Program entanglement_test
  Use entanglement_mod, only: Init_Entanglement_replicas, Calc_Renyi_Ent, Calc_Mutual_Inf
  Use comm_mod, only: comm_world, comm_rank, comm_size, mpi_enabled
  Use iso_fortran_env, only: output_unit, error_unit
#ifdef MPI
  Use mpi
#endif
  Implicit none
  Integer, parameter :: ns = 6, ncase = 8
  Real (Kind=Kind(0.d0)), parameter :: ref(2, ncase) = reshape( [ &
       & 1.92081522058404428D-003, 1.45556176762310762D-004, &
       & 6.85112365382557244D-003, 5.32231048833213104D-003, &
       & 5.89167693963824676D-003, 1.77643284589893147D-002, &
       & -2.75869621931684576D-004, 1.16983442714783037D-003, &
       & 1.92081522058404428D-003, 1.45556176762310762D-004, &
       & -2.23596951091314337D-003, -4.74031352715513130D-004, &
       & 7.03031112470051678D-002, -3.81731859342565039D-002, &
       & 1.99662608815148857D-001, 8.93100851151584774D-003 ], [2, ncase] )
  Complex (Kind=Kind(0.d0)) :: GRC2(ns,ns,2), GRC3(ns,ns,3), val(ncase), RA, RB, RAB
  Integer :: Lst(ns), Lst2(ns,2), Lst3(ns,2,2), Lsb(ns), Lsb3(ns,2,2)
  Integer :: rank, nfail, icase, i, j, nf, nc, ierr
  Logical :: print_gold

  Call MPI_init_if()
  rank = comm_rank(comm_world())
  print_gold = (command_argument_count() > 0)
  Call Init_Entanglement_replicas(comm_world())

  Do nf = 1, 3
     Do j = 1, ns
        Do i = 1, ns
           GRC3(i,j,nf) = cmplx( 0.3d0*sin(1.1d0*i + 0.7d0*j + nf + 1.9d0*rank) + merge(0.5d0, 0.d0, i == j), &
                &                0.2d0*cos(0.9d0*i - 1.3d0*j + 2.d0*nf + 0.6d0*rank), kind(0.d0) )
        enddo
     enddo
  enddo
  GRC2 = GRC3(:,:,1:2)
  Lst  = [ 1, 2, 3, 4, 5, 6 ]
  Lsb  = [ 4, 5, 6, 1, 2, 3 ]
  Lst2(:,1) = Lst;  Lst2(:,2) = [ 6, 5, 4, 3, 2, 1 ]
  Do nc = 1, 2
     Do nf = 1, 2
        Lst3(:,nf,nc)  = cshift(Lst, nf + nc)
        Lsb3(:,nf,nc)  = cshift(Lst, nf + 2*nc)
     enddo
  enddo

  val = 0.d0
  val(1) = Calc_Renyi_Ent(GRC2, Lst(1:3), 3, 2)                          ! indep, N_FL = 2
  val(2) = Calc_Renyi_Ent(GRC3, Lst(1:4), 4, 1)                          ! indep, N_FL = 3 (unpaired flavour)
  val(3) = Calc_Renyi_Ent(GRC2, Lst2, [3, 2], [2, 1])               ! flavour dependent patches
  val(4) = Calc_Renyi_Ent(GRC2, Lst3, reshape([3, 2, 1, 4], [2, 2]))  ! flavour and colour dependent patches
  Call Calc_Mutual_Inf(GRC2, Lst(1:3), 3, Lsb(1:3), 3, 2, RA, RB, RAB)
  val(5) = RA;  val(6) = RAB - RA - RB
  Call Calc_Mutual_Inf(GRC2, Lst3(:,:,1:1), reshape([2, 3], [2, 1]), Lsb3(:,:,1:1), reshape([2, 1], [2, 1]), RA, RB, RAB)
  val(7) = RB;  val(8) = RAB
  nfail = 0
  Do icase = 1, ncase
     If (print_gold) then
        If (rank == 0) write(output_unit,'(2(ES24.17,A),I0)') real(val(icase)), ', ', aimag(val(icase)), ' ! ', icase
     else If (mpi_enabled .and. comm_size(comm_world()) == 2) then
        Call check(icase, val(icase), cmplx(ref(1,icase), ref(2,icase), kind(0.d0)))
     else If (.not. mpi_enabled) then
        Call check(icase, val(icase), (0.d0, 0.d0))
     endif
  enddo
  If (mpi_enabled .and. comm_size(comm_world()) == 2 .and. .not. print_gold) Call check_patch_sizes()
  If (mpi_enabled .and. comm_size(comm_world()) /= 2 .and. rank == 0) &
       &  write(output_unit,*) "golden values need exactly 2 ranks, checked nothing"
  If (.not. print_gold) then
     If (nfail == 0) then
        If (rank == 0) write(output_unit,*) "PASS: entanglement replicas"
     else
        write(error_unit,*) "FAIL: entanglement replicas, rank", rank
     endif
  endif
#ifdef MPI
  If (nfail /= 0) Call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  Call MPI_Finalize(ierr)
#endif
  If (nfail /= 0) error stop 1

Contains
  Subroutine MPI_init_if()
#ifdef MPI
    Call MPI_Init(ierr)
#endif
  End Subroutine MPI_init_if

  !> Patches of different size per flavour (and colour), in every order (#297). The determinant of the replica pair
  !> factorises, so the result is the product of the one-flavour results.
  Subroutine check_patch_sizes()
    Integer, parameter :: sizes(4) = [0, 1, 2, 4]
    Integer :: L3(ns,3), L32(ns,3,2), n3(3), n32(3,2), a, b, c, f, k
    Complex (Kind=Kind(0.d0)) :: want
    Do f = 1, 3
       L3(:,f) = cshift(Lst, 2*f)
       L32(:,f,1) = cshift(Lst, f)
       L32(:,f,2) = cshift(Lst, f + 3)
    enddo
    k = 100
    Do a = 1, 4
       Do b = 1, 4
          Do c = 1, 4
             n3 = [sizes(a), sizes(b), sizes(c)]
             If (all(n3 == 0)) cycle   ! defined as 0
             k = k + 1
             want = 1.d0
             Do f = 1, 3
                If (n3(f) > 0) want = want*Calc_Renyi_Ent(GRC3(:,:,f:f), L3(1:n3(f),f), n3(f), f)
             enddo
             Call check(k, Calc_Renyi_Ent(GRC3, L3, n3, [1, 2, 3]), want)
             n32(:,1) = n3
             n32(:,2) = [sizes(b), 3, sizes(a)]
             want = 1.d0
             Do nc = 1, 2
                Do f = 1, 3
                   If (n32(f,nc) > 0) want = want*Calc_Renyi_Ent(GRC3(:,:,f:f), L32(1:n32(f,nc),f,nc), n32(f,nc), 1)
                enddo
             enddo
             Call check(100+k, Calc_Renyi_Ent(GRC3, L32, n32), want)
          enddo
       enddo
    enddo
  End Subroutine check_patch_sizes

  Subroutine check(k, got, want)
    Integer, intent(in) :: k
    Complex (Kind=Kind(0.d0)), intent(in) :: got, want
    If (.not. abs(got - want) <= 1.d-11*max(1.d0, abs(want))) then
       nfail = nfail + 1
       write(error_unit,*) "case", k, "got", got, "want", want
    endif
  End Subroutine check
End Program entanglement_test
