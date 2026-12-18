! 84-field-phi (issue #331): Field_Phi(t, f) and Field_Gama(t, f) give Phi and Gama of one field value f of type t
! without a Fields object (the local update and the wrap need them per call).
! Checks: (1) the analytic values: type 1 (Ising field s = +-1): Phi = s, Gama = 1; type 2 (four-valued field l = +-1,
! +-2 of the Gauss-Hermite decomposition): Phi = sign(l) sqrt(2 (3 -+ sqrt 6)), Gama = 1 +- sqrt(6)/3; type 3
! (continuous real field): Phi = Re f, Gama = 1; type 4: Phi = Phi_2(l) sqrt(1 + Im f), Gama = Gama_2(l);
! (2) the functions and the methods Phi, Gama of a Fields object give the same bits.
! usage: 84-field-phi [control]; control: one expected value is changed, the comparison must detect it (exit code 1).
Program Field_phi_test
  Use Fields_mod, only: Fields, Fields_init, Field_Phi, Field_Gama
  Use iso_fortran_env, only: error_unit
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Real (Kind=dp), parameter :: tol = 4.d0*epsilon(1.d0)
  Type (Fields) :: a
  Character (len=64) :: arg
  Logical :: control
  Integer :: l, t, nbad, k
  Complex (Kind=dp) :: f, phi_ref, vals(6)
  Real (Kind=dp) :: gama_ref, s6

  Call get_command_argument(1, arg)
  control = trim(arg) == 'control'
  Call Fields_init()
  s6 = sqrt(6.d0)
  nbad = 0

  ! (1) analytic values
  Do l = -1, 1, 2
     Call check('type 1', 1, cmplx(l, 0, dp), cmplx(l, 0, dp), 1.d0)
     Call check('type 2, |l| = 1', 2, cmplx(l, 0, dp), cmplx(l*sqrt(2.d0*(3.d0 - s6)), 0.d0, dp), 1.d0 + s6/3.d0)
     Call check('type 2, |l| = 2', 2, cmplx(2*l, 0, dp), cmplx(l*sqrt(2.d0*(3.d0 + s6)), 0.d0, dp), 1.d0 - s6/3.d0)
     Call check('type 4, |l| = 1', 4, cmplx(l, 0.21d0, dp), &
          &     cmplx(l*sqrt(2.d0*(3.d0 - s6)), 0.d0, dp)*sqrt(cmplx(1.21d0, 0.d0, dp)), 1.d0 + s6/3.d0)
     Call check('type 4, |l| = 2', 4, cmplx(2*l, 0.44d0, dp), &
          &     cmplx(l*sqrt(2.d0*(3.d0 + s6)), 0.d0, dp)*sqrt(cmplx(1.44d0, 0.d0, dp)), 1.d0 - s6/3.d0)
  Enddo
  gama_ref = 1.d0
  If (control) gama_ref = 1.d0 + 1.d-9
  Call check('type 3', 3, cmplx(-0.731d0, 0.d0, dp), cmplx(-0.731d0, 0.d0, dp), gama_ref)

  ! (2) the same bits as the methods of a Fields object
  vals = [cmplx(1.d0, 0.d0, dp), cmplx(-1.d0, 0.d0, dp), cmplx(2.d0, 0.d0, dp), cmplx(-2.d0, 0.d0, dp), &
       &  cmplx(1.d0, 0.3d0, dp), cmplx(-2.d0, 0.7d0, dp)]
  Call a%make(1, 1)
  Do t = 1, 4
     Do k = 1, size(vals)
        f = vals(k)
        If (t == 1 .and. abs(real(f)) > 1.5d0) cycle
        a%local_type(1) = t
        a%f(1,1) = f
        phi_ref = a%Phi(1,1)
        If (real(Field_Phi(t, f)) /= real(phi_ref) .or. aimag(Field_Phi(t, f)) /= aimag(phi_ref) .or. &
             & Field_Gama(t, f) /= a%Gama(1,1)) then
           Write(error_unit,*) 'Field_Phi / Field_Gama differ from the methods of Fields: type ', t, ' field ', f
           nbad = nbad + 1
        Endif
     Enddo
  Enddo
  Call a%clear()

  If (nbad > 0) then
     Write(error_unit,*) '84-field-phi: ', nbad, ' wrong values'
     error stop 1
  Endif
  Write(*,*) 'success'

contains

  Subroutine check(what, t, f, phi_expected, gama_expected)
    Character (len=*), intent(in) :: what
    Integer, intent(in) :: t
    Complex (Kind=dp), intent(in) :: f, phi_expected
    Real (Kind=dp), intent(in) :: gama_expected
    If (abs(Field_Phi(t, f) - phi_expected) > tol*max(1.d0, abs(phi_expected)) .or. &
         & abs(Field_Gama(t, f) - gama_expected) > tol) then
       Write(error_unit,*) what, ': field ', f, ' Phi ', Field_Phi(t, f), ' expected ', phi_expected, &
            &              ' Gama ', Field_Gama(t, f), ' expected ', gama_expected
       nbad = nbad + 1
    Endif
  end Subroutine check

end Program Field_phi_test
