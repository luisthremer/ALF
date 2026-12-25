! Predicted_phase (Prog/montecarlo/update/global/Global_mod.F90), luisthremer/ALF#526: the phase that HMC, global MALA and
! global moves predict from the ratio Ratio(1)*exp(Ratio(2)). Expected value: Ratio(1) = a exp(i theta) and Ratio(2) = (b, phi)
! are planted, so the phase is that of theta + phi whatever a and b are. b covers a representable ratio, the measured
! underflows (-1062, -262970), a subnormal ratio (-740) and an overflow (+800). No phase: Ratio(1) = 0.
Program predicted_phase_test
  Use weight_phase_mod, only: Predicted_phase
  Use iso_fortran_env, only: int64
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Real (dp), parameter :: theta(5) = [0.d0, 0.7d0, -2.1d0, 3.1d0, 1.5d0], phi(3) = [0.d0, 0.4d0, -1.3d0]
  Real (dp), parameter :: size1(3) = [1.d0, 3.d-5, 2.d4], b(6) = [0.d0, -3.d0, -1062.d0, -262970.d0, -740.d0, 800.d0]
  Real (dp), parameter :: old = 0.3d0
  Complex (dp) :: ratio(2), total, z, expected
  Integer :: i, j, k, l, n
  Integer (int64) :: subnormal_bits, infinity_bits     ! variables: a compiler refuses the constants
  Real (dp) :: worst

  subnormal_bits = 5
  infinity_bits = ishft(2047_int64, 52)
  worst = 0.d0
  n = 0
  Do i = 1, size(theta)
     Do j = 1, size(phi)
        Do k = 1, size(size1)
           Do l = 1, size(b)
              ratio(1) = size1(k)*cmplx(cos(theta(i)), sin(theta(i)), dp)
              ratio(2) = cmplx(b(l), phi(j), dp)
              ! The product that Compute_Ratio_Global returns. The magnitudes outside the range are planted as the
              ! limits it gives them, so that this test does not itself trap in a debug build.
              Select case (l)
              Case (1,2)
                 total = ratio(1)*exp(ratio(2))
              Case (3,4)
                 total = (0.d0,0.d0)
              Case (5)
                 total = cmplx(transfer(subnormal_bits, 1.d0), 0.d0, dp)
              Case default
                 total = cmplx(transfer(infinity_bits, 1.d0), 0.d0, dp)
              End select
              expected = cmplx(cos(old+theta(i)+phi(j)), sin(old+theta(i)+phi(j)), dp)
              If (.not. Predicted_phase(cmplx(cos(old), sin(old), dp), total, ratio, z)) Call fail('no phase', l)
              If (.not. abs(z-expected) <= 1.d-14) Call fail('wrong phase', l)
              worst = max(worst, abs(z-expected))
              n = n+1
           Enddo
        Enddo
     Enddo
  Enddo
  If (Predicted_phase((1.d0,0.d0), (0.d0,0.d0), [(0.d0,0.d0), (-3.d0,0.d0)], z)) Call fail('phase of a zero ratio', 0)
  If (z /= (1.d0,0.d0)) Call fail('undefined result for a zero ratio', 0)
  Write(*,*) 'PASS: predicted phase', n, worst
Contains
  Subroutine fail(what, l)
    Character(*), intent(in) :: what
    Integer, intent(in) :: l
    Write(*,*) 'FAIL: ', what, l, z, expected
    Error stop 1
  End Subroutine fail
End Program predicted_phase_test
