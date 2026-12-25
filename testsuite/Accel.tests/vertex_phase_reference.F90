!> The reference of vertex_phase.F90 (#550), always compiled with strict floating-point flags (CMakeLists.txt), whatever the build.
!> Double precision with a proven error: classic Intel (ifort 2021.13) does not compile a square root in quadruple precision.
!>
!> The bound. u = 2**-53. R is scaled by a power of two, which is exact, so that its larger part is in [0.5, 1). Then
!>   m = sqrt(x*x + y*y)      relative error at most 2 u: the products and the sum u each, halved by the root, and u for the root
!>   a*x - b*y                absolute error at most 2 u (|a x| + |b y|), and |a x| + |b y| <= |given| |R|
!>   the quotient             u
!> Together at most 5 u per part for a given phase of modulus 1, 5 sqrt(2) u = 7.9e-16 for the pair. REF_ERROR is that, rounded up
!> for the terms of order u**2. A test that demands LIMIT = 1e-14 - REF_ERROR against this reference demands 1e-14 of the exact
!> phase. With gfortran Reference_error measures the error against quadruple precision, and the test checks it against REF_ERROR.
Module vertex_phase_reference
  Implicit none
  Private
  Public :: Phase_reference, Reference_error, REF_ERROR
  Integer, parameter :: dp = Kind(0.d0)
  Real(dp), parameter :: REF_ERROR = 8.d-16
Contains

  !> given * R/|R|; R finite and not zero
  Pure Function Phase_reference(given, r) result(ref)
    Real(dp), intent(in) :: given(2), r(2)
    Real(dp) :: ref(2), x, y, m
    Integer :: e
    e = exponent(max(abs(r(1)), abs(r(2))))
    x = scale(r(1), -e)
    y = scale(r(2), -e)
    m = sqrt(x*x + y*y)
    ref = [(given(1)*x - given(2)*y)/m, (given(1)*y + given(2)*x)/m]
  End Function Phase_reference

  !> The error of Phase_reference, by quadruple precision; negative if this compiler does not measure it
  Real(dp) Function Reference_error(given, r)
    Real(dp), intent(in) :: given(2), r(2)
#ifdef __GFORTRAN__
    Integer, parameter :: qp = selected_real_kind(30)
    Real(qp) :: x, y, m
    Real(dp) :: ref(2)
    ref = Phase_reference(given, r)
    x = r(1)
    y = r(2)
    m = sqrt(x*x + y*y)
    Reference_error = real(sqrt((ref(1) - (given(1)*x - given(2)*y)/m)**2 + (ref(2) - (given(1)*y + given(2)*x)/m)**2), dp)
#else
    Reference_error = -1.d0
#endif
  End Function Reference_error

End Module vertex_phase_reference
