! #175: Obs_Latt0_norm = N*Ns*Ntau in double precision (the 32-bit product wraps above 2^31).
! #186: Control_mean_per_move is finite (0) for 0 accepted moves, else num/den.
Program numerics_guards_test
  Use Observables, only: Obs_Latt0_norm
  Use Control,     only: Control_mean_per_move
  Implicit none
  Integer :: nfail
  Real (Kind=Kind(0.d0)) :: x, ref
  Integer (Kind=Kind(0.d0)) :: zero_i, three_i
  nfail = 0
  ! 1D chain L=64, Ltrot=1280, NSweep=20000 -> N = 2*Ltrot*NSweep (here N, Ns, Ntau chosen so that N*Ns*Ntau > 2^31)
  x   = Obs_Latt0_norm(51200000, 64, 1)
  ref = 51200000.d0*64.d0
  if (abs(x-ref) > 1.d-12*ref) nfail = nfail + 1
  x   = Obs_Latt0_norm(50000, 256, 201)
  ref = 50000.d0*256.d0*201.d0
  if (abs(x-ref) > 1.d-12*ref .or. x < 2.d0**31) nfail = nfail + 1
  x = Obs_Latt0_norm(100, 16, 3)       ! normal input unchanged
  if (x /= 4800.d0) nfail = nfail + 1
  zero_i = 0; three_i = 3
  x = Control_mean_per_move(0.d0, zero_i)
  if (.not. (x == 0.d0)) nfail = nfail + 1      ! NaN would fail this
  x = Control_mean_per_move(7.5d0, three_i)
  if (x /= 2.5d0) nfail = nfail + 1
  if (nfail /= 0) then
     write(*,*) 'FAIL: 78-numerics-guards', nfail
     stop 1
  endif
  write(*,*) 'PASS: 78-numerics-guards'
End Program numerics_guards_test
