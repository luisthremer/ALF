! #315 (KNOWN_ISSUES AN2): error bars in <obs>_eJK, written by ana_eq (ana_mod) with Extended_Zone = .true.
! Synthetic equal-time bins on a 2x2 lattice (one orbital at the origin, so all weights are 1; no background,
! sign 1) whose real and imaginary parts have different spreads. The expected values are computed here, without
! COV: a plain jackknife of the real part and of the imaginary part separately. The error is
! sqrt(sum_b (J_b - Jbar)^2), the normalisation of COVJS_C and ERRCALC_J (KNOWN_ISSUES AN3).
Program eq_ezone_errors_test
  Use ana_mod,     only: ana_eq
  Use Lattices_v3, only: Unit_cell, Lattice, Make_lattice
  Implicit none
  Integer, parameter :: Nbins = 12
  Real (Kind=Kind(0.d0)), parameter :: tol = 1.d-10
  Real    (Kind=Kind(0.d0)), allocatable :: sgn(:)
  Complex (Kind=Kind(0.d0)), pointer     :: Bins_raw(:,:,:,:,:), Bins0_raw(:,:)
  Type (Lattice)   :: Latt
  Type (Unit_cell) :: Latt_unit
  Real    (Kind=Kind(0.d0)) :: L1_p(2), L2_p(2), a1_p(2), a2_p(2), cols(6), sre, sim, jre, jim, &
       &                       mre, mim, ere, eim, ref(4)
  Character (len=64) :: line
  Integer :: n, nb, nfail, ierr

  a1_p = [1.d0, 0.d0]; a2_p = [0.d0, 1.d0]; L1_p = 2.d0*a1_p; L2_p = 2.d0*a2_p
  Call Make_lattice(L1_p, L2_p, a1_p, a2_p, Latt)
  Latt_unit%Norb = 1
  Latt_unit%N_coord = 2
  allocate(Latt_unit%Orb_pos_p(1,2)); Latt_unit%Orb_pos_p = 0.d0

  allocate(sgn(Nbins), Bins_raw(Latt%N,1,1,1,Nbins), Bins0_raw(1,Nbins))
  sgn = 1.d0
  Bins0_raw = cmplx(0.d0, 0.d0, kind(0.d0))
  do nb = 1, Nbins
     do n = 1, Latt%N
        ! Re spread ~0.1, Im spread ~2: very different variances
        Bins_raw(n,1,1,1,nb) = cmplx( 1.d0 + 0.1d0*sin(1.3d0*nb + 0.7d0*n), &
             &                        0.5d0 + 2.0d0*cos(2.1d0*nb + 0.3d0*n), kind(0.d0))
     enddo
  enddo

  open(unit=20, file='parameters', status='replace')
  write(20,'(A)') '&VAR_errors'
  write(20,'(A)') 'N_skip = 0, N_rebin = 1, N_Cov = 0, N_Back = 0, N_auto = 0, Extended_Zone = .true., N_BZ_Zones = 1'
  write(20,'(A)') '/'
  close(20)

  Call ana_eq('tez_eq', sgn, Bins_raw, Bins0_raw, Latt, Latt_unit)

  nfail = 0
  open(unit=21, file='tez_eq_eJK', status='old', action='read')
  read(21,'(A)') line          ! "# Brillouin zone 0 0"
  do n = 1, Latt%N
     read(21,*,iostat=ierr) cols
     if (ierr /= 0) then
        write(*,*) 'cannot read line', n
        nfail = nfail + 1
        exit
     endif
     sre = sum(dble(Bins_raw(n,1,1,1,:))); sim = sum(aimag(Bins_raw(n,1,1,1,:)))
     mre = sre/dble(Nbins); mim = sim/dble(Nbins)
     ere = 0.d0; eim = 0.d0
     do nb = 1, Nbins
        jre = (sre - dble (Bins_raw(n,1,1,1,nb)))/dble(Nbins-1)
        jim = (sim - aimag(Bins_raw(n,1,1,1,nb)))/dble(Nbins-1)
        ere = ere + (jre - mre)**2
        eim = eim + (jim - mim)**2
     enddo
     ref = [mre, sqrt(ere), mim, sqrt(eim)]
     if (any(abs(cols(3:6) - ref) > tol*max(abs(ref), 1.d-12))) then
        nfail = nfail + 1
        write(*,'(A,I2)') 'mismatch at k index ', n
        write(*,'(A,4ES24.15)') '  got      (Re, dRe, Im, dIm): ', cols(3:6)
        write(*,'(A,4ES24.15)') '  expected (Re, dRe, Im, dIm): ', ref
     endif
  enddo
  close(21)

  if (nfail /= 0) then
     write(*,*) 'FAIL: 5-eq-ezone-errors', nfail
     stop 1
  endif
  write(*,*) 'PASS: 5-eq-ezone-errors'
End Program eq_ezone_errors_test
