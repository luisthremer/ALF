! Test of the GPU Fourier transform of the tau-resolved lattice observables (gpu_ft_latt of gpu_measure_mod, the Obs_FT_hook of
! Print_bin_Latt), registered only when the build has -DALF_GPU.
!
! Random complex X(Ns, m) without any symmetry, on three lattices in turn (so the phase table is rebuilt and the X / Y buffers
! are reallocated): A = triangular 4 x 3 (a2 at 60 degrees, Ns = 12, m = 28 = Ntau 7 x Norb^2 4), B = square 5 x 5 (Ns = 25,
! m = 9), A again with m = 5, then A twice more (cached table, m = 5 and 28, the path of every bin of a run) and C = square
! 4 x 3 (same Ns = 12 as A, other vectors: the cache key must see the change).  gpu_ft_latt must agree with the host transform Fourier_R_to_K (FT_R_to_K_C, column by column)
! to 1e-13 relative to the largest |Y|.  Positive control: the transform with the opposite sign of the phase (exp(+i k.r)) and
! the one with the k points in reverse order must both differ from gpu_ft_latt by more than 1e-3 (else the comparison could
! not see a sign or ordering error).
! This program should exit successfully (return code 0).
Program Test_gpu_ft
#ifdef MPI
  Use mpi
#endif
  Use Lattices_v3, only: Lattice, Make_lattice, Fourier_R_to_K, Iscalar
  Use gpu_measure_mod, only: gpu_ft_latt
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accelerate_mod, only: Accel_init
  Use iso_fortran_env, only: error_unit, output_unit
  Implicit none

  Type (Lattice) :: LA, LB, LC
  Integer :: n_fail, i
  Real (Kind=Kind(0.d0)) :: a1(2), a2(2), L1(2), L2(2)
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  Call Accel_init()                ! device variants of the la_* (ticket #19)
  n_fail = 0
  Call random_seed(put = [(12345 + 7*i, i = 1, 64)])
  a1 = [1.d0, 0.d0]; a2 = [0.5d0, sqrt(3.d0)/2.d0]
  L1 = 4.d0*a1; L2 = 3.d0*a2
  Call Make_lattice(L1, L2, a1, a2, LA)
  a1 = [1.d0, 0.d0]; a2 = [0.d0, 1.d0]
  L1 = 5.d0*a1; L2 = 5.d0*a2
  Call Make_lattice(L1, L2, a1, a2, LB)
  a1 = [1.d0, 0.d0]; a2 = [0.d0, 1.d0]
  L1 = 4.d0*a1; L2 = 3.d0*a2
  Call Make_lattice(L1, L2, a1, a2, LC)
  Call check(LA, 28, 'triangular 4x3, m = 28')
  Call check(LB, 9,  'square 5x5, m = 9')
  Call check(LA, 5,  'triangular 4x3 again, m = 5')
  Call check(LA, 5,  'triangular 4x3, cached table and buffers, m = 5')
  Call check(LA, 28, 'triangular 4x3, cached table, m = 28')
  Call check(LC, 28, 'square 4x3 (same Ns = 12, other vectors), m = 28')
  If (n_fail > 0) then
     Write(error_unit,*) 'gpu-ft test FAILED: ', n_fail, ' failure(s)'
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
  Write(output_unit,'(A)') 'gpu-ft test passed'
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Subroutine check(Latt, m, label)
    Implicit none
    Type (Lattice), intent(in) :: Latt
    Integer, intent(in) :: m
    Character (len=*), intent(in) :: label
    Complex (Kind=Kind(0.d0)), Allocatable :: X(:,:), Y(:,:), R(:,:), Pm(:,:), In_C(:), Out_C(:)
    Real (Kind=Kind(0.d0)), Allocatable :: re(:,:), im(:,:)
    Real (Kind=Kind(0.d0)) :: scale, d, dpm, drev, XK_p(2), IR_p(2), ang
    Integer :: ns, j, nk, nr

    ns = Latt%N
    allocate(X(ns,m), Y(ns,m), R(ns,m), Pm(ns,m), In_C(ns), Out_C(ns), re(ns,m), im(ns,m))
    Call random_number(re); Call random_number(im)
    X = cmplx(re - 0.5d0, im - 0.5d0, kind(0.d0))
    Y = (0.d0, 0.d0)
    Call gpu_ft_latt(X, Y, Latt, ns, m)
    do j = 1, m                                   ! host reference, as the loop of Print_bin_Latt
       In_C = X(:,j)
       Call Fourier_R_to_K(In_C, Out_C, Latt)
       R(:,j) = Out_C
    enddo
    do nk = 1, ns                                 ! positive control: exp(+i k.r)
       XK_p = dble(Latt%listk(nk,1))*Latt%b1_p + dble(Latt%listk(nk,2))*Latt%b2_p
       do j = 1, m
          Pm(nk,j) = (0.d0, 0.d0)
       enddo
       do nr = 1, ns
          IR_p = dble(Latt%list(nr,1))*Latt%a1_p + dble(Latt%list(nr,2))*Latt%a2_p
          ang = Iscalar(XK_p, IR_p)
          Pm(nk,:) = Pm(nk,:) + cmplx(cos(ang), sin(ang), kind(0.d0))*X(nr,:)
       enddo
    enddo
    Pm = Pm/dble(ns)
    scale = maxval(abs(R))
    d    = maxval(abs(Y - R))/scale
    dpm  = maxval(abs(Y - Pm))/scale
    drev = maxval(abs(Y - R(ns:1:-1,:)))/scale
    Write(output_unit,'(A,A,A,ES10.3,A,ES10.3,A,ES10.3)') 'gpu_ft_latt ', label, ': max rel diff to host ', d, &
         & ', to exp(+ikr) ', dpm, ', to reversed k ', drev
    if (.not. (d <= 1.d-13)) then
       n_fail = n_fail + 1
       Write(error_unit,*) 'FAIL: device transform differs from the host transform: ', label
    endif
    if (.not. (dpm > 1.d-3 .and. drev > 1.d-3)) then
       n_fail = n_fail + 1
       Write(error_unit,*) 'FAIL: positive control not seen (sign or order error would pass): ', label
    endif
    deallocate(X, Y, R, Pm, In_C, Out_C, re, im)
  End Subroutine check

End Program Test_gpu_ft
