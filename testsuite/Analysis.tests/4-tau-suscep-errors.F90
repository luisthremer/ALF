! #315 (KNOWN_ISSUES AN2): error bars of the susceptibilities in <obs>_tauJK, written by ana_tau (ana_mod).
! Synthetic bins on a 2x2 lattice (one orbital, no background, sign 1) whose real and imaginary parts have
! different spreads. The expected values are computed here, without COV: the trapezoid integral over tau of
! each bin, then a plain jackknife of the real part and of the imaginary part separately. The error is
! sqrt((N-1)/N sum_b (J_b - Jbar)^2)*dtau, the normalisation of COVJS_C (the same as the error column of every g_dat file).
Program tau_suscep_errors_test
  Use ana_mod,     only: ana_tau
  Use Lattices_v3, only: Unit_cell, Lattice, Make_lattice
  Implicit none
  Integer, parameter :: i8 = selected_int_kind(18)
  Integer, parameter :: Nbins = 12, Lt = 3
  Real (Kind=Kind(0.d0)), parameter :: dtau = 0.25d0, tol = 1.d-10
  Character (len=64) :: name_obs
  Real    (Kind=Kind(0.d0)), allocatable :: sgn(:)
  Complex (Kind=Kind(0.d0)), pointer     :: Bins_raw(:,:,:,:,:), Bins0_raw(:,:)
  Type (Lattice)   :: Latt
  Type (Unit_cell) :: Latt_unit
  Real    (Kind=Kind(0.d0)) :: L1_p(2), L2_p(2), a1_p(2), a2_p(2), cols(6), sre, sim, jre, jim, &
       &                       mre, mim, ere, eim, ref(4)
  Real    (Kind=Kind(0.d0)), allocatable :: Ire(:), Iim(:)
  Complex (Kind=Kind(0.d0)) :: c
  Integer :: n, nt, nb, nfail, ierr

  name_obs = 'tsus'
  a1_p = [1.d0, 0.d0]; a2_p = [0.d0, 1.d0]; L1_p = 2.d0*a1_p; L2_p = 2.d0*a2_p
  Call Make_lattice(L1_p, L2_p, a1_p, a2_p, Latt)
  Latt_unit%Norb = 1
  Latt_unit%N_coord = 2
  allocate(Latt_unit%Orb_pos_p(1,2)); Latt_unit%Orb_pos_p = 0.d0

  allocate(sgn(Nbins), Bins_raw(Latt%N,Lt,1,1,Nbins), Bins0_raw(1,Nbins), Ire(Nbins), Iim(Nbins))
  sgn = 1.d0
  Bins0_raw = cmplx(0.d0, 0.d0, kind(0.d0))
  do nb = 1, Nbins
     do n = 1, Latt%N
        do nt = 1, Lt
           ! Re spread ~0.1, Im spread ~2: very different variances
           Bins_raw(n,nt,1,1,nb) = cmplx( 1.d0 + 0.1d0*sin(1.3d0*nb + 0.7d0*n + 0.2d0*nt), &
                &                         0.5d0 + 2.0d0*cos(2.1d0*nb + 0.3d0*n - 0.4d0*nt), kind(0.d0))
        enddo
     enddo
  enddo

  open(unit=20, file='parameters', status='replace')
  write(20,'(A)') '&VAR_errors'
  write(20,'(A)') 'N_skip = 0, N_rebin = 1, N_Cov = 0, N_Back = 0, N_auto = 0, Extended_Zone = .false.'
  write(20,'(A)') '/'
  close(20)

  Call ana_tau(name_obs, sgn, Bins_raw, Bins0_raw, Latt, Latt_unit, dtau, 'T0')

  nfail = 0
  ! control of the check itself: a NaN and an Inf made from their bit patterns must be seen, 1 must not
  if (.not. all(nonfinite([transfer(ior(ishft(int(z'7FF', i8), 52), ishft(1_i8, 51)), 1.d0), &
       &                    transfer(ishft(int(z'7FF', i8), 52), 1.d0)])) &
       & .or. any(nonfinite([1.d0, -1.d300, 0.d0]))) then
     write(*,*) 'FAIL: 4-tau-suscep-errors (the NaN check does not work with these compiler flags)'
     stop 1
  endif
  open(unit=21, file='tsus_tauJK', status='old', action='read')
  do n = 1, Latt%N
     read(21,*,iostat=ierr) cols
     if (ierr /= 0) then
        write(*,*) 'cannot read line', n
        nfail = nfail + 1
        exit
     endif
     ! trapezoid integral over [0, (Lt-1)*dtau] in units of dtau, per bin
     do nb = 1, Nbins
        Ire(nb) = 0.d0; Iim(nb) = 0.d0
        do nt = 1, Lt-1
           c = 0.5d0*(Bins_raw(n,nt,1,1,nb) + Bins_raw(n,nt+1,1,1,nb))
           Ire(nb) = Ire(nb) + dble(c); Iim(nb) = Iim(nb) + aimag(c)
        enddo
     enddo
     sre = sum(Ire); sim = sum(Iim)
     mre = sre/dble(Nbins); mim = sim/dble(Nbins)
     ere = 0.d0; eim = 0.d0
     do nb = 1, Nbins
        jre = (sre - Ire(nb))/dble(Nbins-1)
        jim = (sim - Iim(nb))/dble(Nbins-1)
        ere = ere + (jre - mre)**2
        eim = eim + (jim - mim)**2
     enddo
     ref = [mre*dtau, sqrt(ere*dble(Nbins-1)/dble(Nbins))*dtau, mim*dtau, sqrt(eim*dble(Nbins-1)/dble(Nbins))*dtau]
     ! a NaN or Inf never passes: x > y is false for a NaN, so the values are checked by their bits first
     if (any(nonfinite(cols(3:6))) .or. any(abs(cols(3:6) - ref) > tol*max(abs(ref), 1.d-12))) then
        nfail = nfail + 1
        write(*,'(A,I2)') 'mismatch at k index ', n
        write(*,'(A,4ES24.15)') '  got      (Re, dRe, Im, dIm): ', cols(3:6)
        write(*,'(A,4ES24.15)') '  expected (Re, dRe, Im, dIm): ', ref
     endif
  enddo
  close(21)

  if (nfail /= 0) then
     write(*,*) 'FAIL: 4-tau-suscep-errors', nfail
     stop 1
  endif
  write(*,*) 'PASS: 4-tau-suscep-errors'
contains
  !> .true. for NaN and Inf: all exponent bits set. Integer arithmetic on the bit pattern, which -ffast-math cannot fold
  !> away (unlike x /= x).
  elemental logical function nonfinite(x)
    real (Kind=Kind(0.d0)), intent(in) :: x
    nonfinite = iand(ishft(transfer(x, 0_i8), -52), int(z'7FF', i8)) == int(z'7FF', i8)
  end function nonfinite
End Program tau_suscep_errors_test
