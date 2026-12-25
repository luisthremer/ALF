! Obs_weights and Obs_count_sign (luisthremer/ALF#458). The weights are compared bit for bit with the expression every
! model had in Obser and ObserT, on random phases. CMake compiles observables_mod.F90 a second time for this test, with
! the strict flags of strict_s1.py like this file, so that both sides are the same sequence of IEEE operations.
Program obs_weights_test
  Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_Local, Obs_weights, Obs_count_sign
  Use iso_fortran_env, only: int64
  Implicit none
  Integer, parameter :: dp = kind(0.d0)
  Real (Kind=dp), parameter :: step(3) = [1.d0, 0.1d0, 3.7d-3]
  Type (Obser_Vec)        :: vec(2)
  Type (Obser_Latt_Local) :: loc(2)
  Type (Obser_Latt)       :: eq(3), tau(3)
  Complex (Kind=dp) :: Phase, ZP, ZS, ZP_old, ZS_old
  Real    (Kind=dp) :: r(3), weight
  Integer, allocatable :: seed(:)
  Integer :: i, n, nt, nfail

  nfail = 0
  Call random_seed(size=n)
  Allocate (seed(n))
  seed = [(4711 + 37*i, i=1,n)]
  Call random_seed(put=seed)
  Do i = 1, 100000
     Call random_number(r)
     Phase = exp(cmplx(0.d0, 8.d0*atan(1.d0)*r(1), dp))
     ! every other phase nearly real, as in a run without a sign problem
     If (mod(i,2) == 0) Phase = cmplx(sign(1.d0,r(2)-0.5d0)*(1.d0 - 1.d-14*r(1)), 1.d-13*(r(3)-0.5d0), dp)
     weight = step(mod(i,3)+1)

     ZP_old = PHASE/Real(Phase, kind(0.D0))
     ZS_old = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
     ZS_old = ZS_old*weight

     Call Obs_weights(Phase, weight, ZP, ZS)
     If (any(bits(ZP) /= bits(ZP_old)) .or. any(bits(ZS) /= bits(ZS_old))) nfail = nfail + 1
  Enddo
  If (nfail /= 0) Write(*,*) 'FAIL: phases with other bits', nfail

  ! By hand: Phase = -3+4i, weight 1/2: ZP = 1-(4/3)i, ZS = -1/2
  Call Obs_weights((-3.d0, 4.d0), 0.5d0, ZP, ZS)
  If (abs(ZP - cmplx(1.d0, -4.d0/3.d0, dp)) > 1.d-15 .or. ZS /= (-0.5d0, 0.d0)) Call fail('hand value')

  Do i = 1, 2
     vec(i)%N = 0;  vec(i)%Ave_sign = 0.d0
     loc(i)%N = 0;  loc(i)%Ave_sign = 0.d0
  Enddo
  Do i = 1, 3
     eq(i)%N  = 0;  eq(i)%Ave_sign  = 0.d0
     tau(i)%N = 0;  tau(i)%Ave_sign = 0.d0
  Enddo
  ! Two samples with ZS = -1/2; the time-displaced pass has five displacements and counts once
  Do i = 1, 2
     Call Obs_count_sign(vec, ZS)
     Call Obs_count_sign(loc, ZS)
     Call Obs_count_sign(eq(2:3), ZS)
     Do nt = 0, 4
        Call Obs_count_sign(tau(1), ZS, nt)
        Call Obs_count_sign(tau(2:3), ZS, nt)
     Enddo
  Enddo
  If (any(vec%N /= 2) .or. any(vec%Ave_sign /= -1.d0)) Call fail('scalar list')
  If (any(loc%N /= 2) .or. any(loc%Ave_sign /= -1.d0)) Call fail('local list')
  If (any(eq%N /= [0,2,2]) .or. any(eq%Ave_sign /= [0.d0,-1.d0,-1.d0])) Call fail('part of the equal-time list')
  If (any(tau%N /= 2) .or. any(tau%Ave_sign /= -1.d0)) Call fail('time-displaced list')

  If (nfail == 0) Write(*,*) 'PASS: Obs_weights and Obs_count_sign'

Contains

  Pure Function bits(z)
    Complex (Kind=dp), intent(in) :: z
    Integer (int64) :: bits(2)
    bits = [transfer(real(z,dp), 0_int64), transfer(aimag(z), 0_int64)]
  End Function bits

  Subroutine fail(what)
    Character (len=*), intent(in) :: what
    Write(*,*) 'FAIL: ', what
    nfail = nfail + 1
  End Subroutine fail
End Program obs_weights_test
