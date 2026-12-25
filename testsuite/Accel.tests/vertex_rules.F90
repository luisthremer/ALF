!> Test of Libraries/common/vertex_rules.inc (#407, ADR 0018): the one rule file as compiled by Fortran
!> (vertex_rules_mod) and by C++ (backends/shared/vertex_rules.h, through vertex_rules_cxx.cpp), on one table of inputs.
!>  1. Fortran and C++ agree bit for bit in ratio, weight, decision and new phase.
!>  2. Both equal the expressions ALF uses today, which are copied below as the reference. The copies disappear when
!>     Final_decide and Std_ratio (Prog/montecarlo/update/local/upgrade_mod.F90) use the rule file themselves.
!>     GNU: bit for bit on every row. Other compilers divide complex numbers in another way: identical decisions and 1e-14
!>     (ADR 0009, amendment), on the rows whose |ratio|**2 is a normal number.
!>  3. The sequences Rule_ratio_total and Rule_visit (#550), in both languages, give the bits of the single rules called one
!>     after the other, and a rejected move leaves the phase untouched.
!>  4. Every new phase of every row, with every compiler, equals the given phase times R/|R|, with R scaled first, to 1e-14, and
!>     phase_ok is true: also where |R|**2 overflows or underflows. Only R = 0 has no phase: there phase_ok must be false. The old
!>     expression is not compared where |R|**2 is no normal number (it has lost the phase or digits there): these rows are
!>     counted and printed, and point 4 holds for them.
!> Built with strict floating-point flags (CMakeLists.txt). Built with ALF_MUTATE_ACCEPT it must fail in point 2.
Program vertex_rules
  Use, intrinsic :: iso_c_binding, only: c_double, c_int
  Use, intrinsic :: iso_fortran_env, only: int64, compiler_version
  Use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  Use vertex_rules_mod, only: Rule_ratio_flavour, Rule_ratio_power, Rule_ratio_field, Rule_weight, Rule_decide, Rule_phase, &
       & Rule_ratio_total, Rule_visit
  Implicit none

  Interface
     Subroutine cxx_ratio(n_fl, n_sun, det, ex, gama_new, gama_old, prev, rt) bind(C)
       Import :: c_int, c_double
       Integer(c_int), value :: n_fl, n_sun
       Real(c_double), intent(in) :: det(2,*), ex(2,*), prev(2)
       Real(c_double), value :: gama_new, gama_old
       Real(c_double), intent(out) :: rt(2)
     End Subroutine cxx_ratio
     Subroutine cxx_decide(s0, t0, draw, rt, ph, weight, accept) bind(C)
       Import :: c_int, c_double
       Real(c_double), value :: s0, t0, draw
       Real(c_double), intent(in) :: rt(2)
       Real(c_double), intent(inout) :: ph(2)
       Real(c_double), intent(out) :: weight
       Integer(c_int), intent(out) :: accept
     End Subroutine cxx_decide
     Subroutine cxx_ratio_total(n_sun, gama_new, gama_old, prev, rt) bind(C)
       Import :: c_int, c_double
       Integer(c_int), value :: n_sun
       Real(c_double), value :: gama_new, gama_old
       Real(c_double), intent(in) :: prev(2)
       Real(c_double), intent(inout) :: rt(2)
     End Subroutine cxx_ratio_total
     Subroutine cxx_visit(s0, t0, draw, rt, ph, weight, accept, phase_ok) bind(C)
       Import :: c_int, c_double
       Real(c_double), value :: s0, t0, draw
       Real(c_double), intent(in) :: rt(2)
       Real(c_double), intent(inout) :: ph(2)
       Real(c_double), intent(out) :: weight
       Integer(c_int), intent(out) :: accept, phase_ok
     End Subroutine cxx_visit
     Subroutine cxx_phase(rt, ph) bind(C)
       Import :: c_double
       Real(c_double), intent(in) :: rt(2)
       Real(c_double), intent(inout) :: ph(2)
     End Subroutine cxx_phase
  End Interface

  Integer, parameter :: dp = Kind(0.d0), N_ROWS = 24000, N_FL = 2
  Real(dp), parameter :: TOL = 1.d-14, FACTOR = 1.25d0
#ifdef REFERENCE_BITWISE
  Logical, parameter :: bitwise = .true.
#else
  Logical, parameter :: bitwise = .false.
#endif
  Integer(int64) :: seed
  Integer :: i, k, m, n_sun, n_accept, n_lang, n_ref_ratio, n_ref_weight, n_ref_decide, n_ref_phase, n_power, n_factor, n_same
  Integer(c_int) :: acc_c, ok_c
  Integer :: n_sequence, n_left_out, found(3), found_left_out(3)
  Logical :: acc_v, ok_v
  Real(dp) :: r_v(2), ph_v(2), w_v, d_v
  Logical :: acc_f, acc_r, moved, regular
  Real(dp) :: s0, t0, draw, w_f, w_c, w_r, gama_new, gama_old, x, dev, dev_power
  Real(dp) :: det(2,N_FL), ex(2,N_FL), prev(2), r_f(2), r_c(2), ph(2), ph_f(2), ph_c(2), rt(2)
  Complex(dp) :: ratio_fl(N_FL), z, z_r, phase, phase_r

  seed = 20261225_int64
  n_accept = 0; n_lang = 0; n_ref_ratio = 0; n_ref_weight = 0; n_ref_decide = 0; n_ref_phase = 0; n_power = 0
  n_factor = 0; n_same = 0; n_sequence = 0; n_left_out = 0; found = 0; found_left_out = 0
  dev = 0.d0; dev_power = 0.d0

  do i = 1, N_ROWS
     ! ---- the ratio: flavours, N_SUN, field factor, prev
     n_sun = 1 + mod(i, 4)
     det(:,1) = polar(1.d0); det(:,2) = polar(1.d0)
     ex(:,1) = polar(0.5d0); ex(:,2) = polar(0.5d0)
     prev = [1.d0, 0.d0]
     if (mod(i, 3) == 0) prev = polar(0.5d0)
     if (mod(i, 5) == 0) then          ! a real problem: all imaginary parts zero, of either sign
        det(2,:) = [0.d0, -0.d0]; ex(2,:) = [-0.d0, 0.d0]; prev(2) = 0.d0
     endif
     gama_new = 1.d0 + merge(1.d0, -1.d0, uniform() > 0.5d0)*sqrt(6.d0)/3.d0
     gama_old = 1.d0 + merge(1.d0, -1.d0, uniform() > 0.5d0)*sqrt(6.d0)/3.d0
     if (mod(i, 2) == 0) then
        gama_new = 1.d0; gama_old = 1.d0
     endif

     r_f = [1.d0, 0.d0]
     call Rule_ratio_flavour(det(1,1), det(2,1), ex(1,1), ex(2,1), r_f(1), r_f(2))
     call Rule_ratio_flavour(det(1,2), det(2,2), ex(1,2), ex(2,2), r_f(1), r_f(2))
     call Rule_ratio_power(n_sun, r_f(1), r_f(2))
     call Rule_ratio_field(gama_new, gama_old, prev(1), prev(2), r_f(1), r_f(2))
     call cxx_ratio(int(N_FL, c_int), int(n_sun, c_int), det, ex, gama_new, gama_old, prev, r_c)
     if (.not. (same(r_f(1), r_c(1)) .and. same(r_f(2), r_c(2)))) n_lang = n_lang + 1
     r_v = [1.d0, 0.d0]
     call Rule_ratio_flavour(det(1,1), det(2,1), ex(1,1), ex(2,1), r_v(1), r_v(2))
     call Rule_ratio_flavour(det(1,2), det(2,2), ex(1,2), ex(2,2), r_v(1), r_v(2))
     r_c = r_v
     call Rule_ratio_total(n_sun, gama_new, gama_old, prev(1), prev(2), r_v(1), r_v(2))
     if (.not. (same(r_f(1), r_v(1)) .and. same(r_f(2), r_v(2)))) n_sequence = n_sequence + 1
     call cxx_ratio_total(int(n_sun, c_int), gama_new, gama_old, prev, r_c)
     if (.not. (same(r_f(1), r_c(1)) .and. same(r_f(2), r_c(2)))) n_sequence = n_sequence + 1

     ! Reference: Std_ratio. Its N_SUN power is Ratiotot**dble(N_SUN), exp(N log R), which no multiplication reproduces to
     ! the last bit: the assembly is compared bit for bit with the power as a product, and the intrinsic within TOL.
     ratio_fl(1) = cmplx(det(1,1), det(2,1), dp)*cmplx(ex(1,1), ex(2,1), dp)
     ratio_fl(2) = cmplx(det(1,2), det(2,2), dp)*cmplx(ex(1,2), ex(2,2), dp)
     z = Product(ratio_fl)
     z_r = (power(z, n_sun)) * gama_new/gama_old
     z_r = z_r * cmplx(prev(1), prev(2), dp)
     call compare(r_f, z_r, .true., n_ref_ratio, dev)
     z_r = (z**dble(n_sun)) * gama_new/gama_old
     z_r = z_r * cmplx(prev(1), prev(2), dp)
     x = abs(cmplx(r_f(1), r_f(2), dp) - z_r)/abs(z_r)
     dev_power = max(dev_power, x)
     if (.not. x <= TOL) n_power = n_power + 1

     ! ---- weight, decision, phase
     s0 = exp(2.d0*uniform() - 1.d0); t0 = exp(2.d0*uniform() - 1.d0)
     rt = r_f
     ph = polar(0.d0)
     select case (mod(i, 12))
     case (1)                          ! no imaginary parts, either sign of the zero and of the phase
        ph = [merge(1.d0, -1.d0, uniform() > 0.5d0), merge(0.d0, -0.d0, uniform() > 0.5d0)]
        rt = [merge(1.d0, -1.d0, uniform() > 0.5d0)*exp(2.d0*uniform() - 1.d0), merge(0.d0, -0.d0, uniform() > 0.5d0)]
     case (2)                          ! negative real part of the phase
        ph(1) = -abs(ph(1))
     case (3)                          ! tiny ratio, down to where |ratio|**2 underflows
        rt = polar(0.d0)*10.d0**(-300.d0*uniform())
     case (4)                          ! huge ratio, up to where |ratio|**2 overflows
        rt = polar(0.d0)*10.d0**(300.d0*uniform())
     case (5)                          ! purely imaginary ratio
        rt(1) = 0.d0
     case (6)
        if (i <= 24) rt = [0.d0, 0.d0]
     case default
        continue
     end select
     phase = cmplx(ph(1), ph(2), dp)
     z = cmplx(rt(1), rt(2), dp)

     w_r = s0 * t0 * abs(  real(phase * z, kind=Kind(0.d0))/real(phase,kind=Kind(0.d0)) )
     draw = uniform()
     if (mod(i, 12) == 7) then         ! a draw equal to the weight is a rejection, the next smaller one an acceptance
        draw = w_r
        if (mod(i, 24) == 7) draw = nearest(w_r, -1.d0)
        n_same = n_same + 1
     endif

     ! Reference: Final_decide, without the replay
     acc_r = .false.
     phase_r = phase
     if ( w_r > draw )  Then
        acc_r = .true.
        phase_r = phase_r * z/sqrt(z*conjg(z))
     endif
     if (acc_r) n_accept = n_accept + 1
     if ((FACTOR*w_r > draw) .neqv. acc_r) n_factor = n_factor + 1

     call Rule_weight(s0, t0, ph(1), ph(2), rt(1), rt(2), w_f)
     call Rule_decide(w_f, draw, acc_f)
     ph_f = ph
     if (acc_f) call Rule_phase(rt(1), rt(2), ph_f(1), ph_f(2))
     ph_c = ph
     call cxx_decide(s0, t0, draw, rt, ph_c, w_c, acc_c)
     if (.not. (same(w_f, w_c) .and. (acc_f .eqv. acc_c == 1_c_int) .and. same(ph_f(1), ph_c(1)) .and. same(ph_f(2), ph_c(2)))) &
          & n_lang = n_lang + 1

     ! the same as one sequence, with this draw and with one that forces the acceptance
     do m = 1, 2
        d_v = draw
        if (m == 2) then
           d_v = -1.d0
           acc_f = .true.
           ph_f = ph
           call Rule_phase(rt(1), rt(2), ph_f(1), ph_f(2))
        endif
#ifdef PLANT_SEQUENCE
        ! control: another weight in the single rules only
        call Rule_decide(1.25d0*w_f, d_v, acc_f)
#endif
        ph_v = ph
        call Rule_visit(s0, t0, d_v, rt(1), rt(2), ph_v(1), ph_v(2), w_v, acc_v, ok_v)
        ph_c = ph
        call cxx_visit(s0, t0, d_v, rt, ph_c, w_c, acc_c, ok_c)
        if (.not. (same(w_v, w_f) .and. (acc_v .eqv. acc_f) .and. same(ph_v(1), ph_f(1)) .and. same(ph_v(2), ph_f(2)))) &
             & n_sequence = n_sequence + 1
        if (.not. (same(w_c, w_f) .and. (acc_c == 1_c_int .eqv. acc_f) .and. same(ph_c(1), ph_f(1)) .and. &
             & same(ph_c(2), ph_f(2)) .and. (ok_c == 1_c_int .eqv. ok_v))) n_sequence = n_sequence + 1
        if (acc_v) then
           k = kind_of_phase(ph, rt, ph_v, ok_v)
           found(k) = found(k) + 1
        else if (.not. (ok_v .and. same(ph_v(1), ph(1)) .and. same(ph_v(2), ph(2)))) then
           found(3) = found(3) + 1
        endif
     enddo
     call Rule_decide(w_f, draw, acc_f)
     ph_f = ph
     if (acc_f) call Rule_phase(rt(1), rt(2), ph_f(1), ph_f(2))

     if (.not. same(w_f, w_r)) then
        if (bitwise .or. .not. abs(w_f - w_r) <= TOL*abs(w_r)) n_ref_weight = n_ref_weight + 1
     endif
     moved = acc_f .neqv. acc_r
     if (moved) n_ref_decide = n_ref_decide + 1
     x = abs(rt(1))**2 + abs(rt(2))**2
     regular = x > tiny(x) .and. x <= huge(x)
     if (.not. moved) call compare(ph_f, phase_r, regular, n_ref_phase, dev)

     ! the phase rule on every row, accepted or not
     ph_f = ph; ph_c = ph
     call Rule_phase(rt(1), rt(2), ph_f(1), ph_f(2))
     call cxx_phase(rt, ph_c)
     if (.not. (same(ph_f(1), ph_c(1)) .and. same(ph_f(2), ph_c(2)))) n_lang = n_lang + 1
     phase_r = phase
     phase_r = phase_r * z/sqrt(z*conjg(z))
     call compare(ph_f, phase_r, regular, n_ref_phase, dev)
     if (.not. regular) then
        n_left_out = n_left_out + 1
        ph_v = ph
        call Rule_visit(s0, t0, -1.d0, rt(1), rt(2), ph_v(1), ph_v(2), w_v, acc_v, ok_v)
        k = kind_of_phase(ph, rt, ph_f, ok_v)
        found_left_out(k) = found_left_out(k) + 1
     endif
  enddo

  Write(*,'(A,I0,A,I0,A,I0)') 'vertex-rules: rows ', N_ROWS, ', accepted by the reference ', n_accept, &
       & ', draw at the weight ', n_same
  Write(*,'(A,I0)') 'vertex-rules: Fortran and C++ differ: ', n_lang
  Write(*,'(A,L1,4(A,I0))') 'vertex-rules: against the present expressions (bitwise ', bitwise, '): ratio ', n_ref_ratio, &
       & ' weight ', n_ref_weight, ' phase ', n_ref_phase, ' decision ', n_ref_decide
  Write(*,'(A,ES9.2,A,ES9.2,A,I0,A)') 'vertex-rules: largest deviation ', dev, '; product against ** N_SUN ', dev_power, &
       & ' (', n_power, ' above the limit)'
  Write(*,'(A,I0)') 'vertex-rules: sequences against the single rules differ: ', n_sequence
  Write(*,'(3(A,I0))') 'vertex-rules: accepted phases against the scaled reference: right ', found(1), ', R = 0 and reported ', &
       & found(2), ', WRONG ', found(3)
  Write(*,'(2A)') 'vertex-rules: compiler ', trim(compiler_version())
  Write(*,'(4(A,I0))') 'vertex-rules: rows whose |R|**2 is no normal number, not compared with the old expression ', n_left_out, &
       & ', of these right ', found_left_out(1), ', R = 0 and reported ', found_left_out(2), ', WRONG ', found_left_out(3)
  if (n_ref_decide > 0 .and. n_ref_decide == n_factor) &
       & Write(*,'(A)') 'vertex-rules: decisions differ as for a weight times 1.25'
  if (n_accept < N_ROWS/10 .or. n_accept > 9*(N_ROWS/10) .or. n_factor < 100) then
     Write(*,'(A)') 'vertex-rules: FAILED, the table does not test the decision'
     stop 1
  endif
  if (n_lang + n_ref_ratio + n_ref_weight + n_ref_phase + n_ref_decide + n_power + n_sequence + found(3) &
       & + found_left_out(3) > 0) then
     Write(*,'(A)') 'vertex-rules: FAILED'
     stop 1
  endif
  Write(*,'(A)') 'vertex-rules: OK'

Contains

  !> Uniform number in (0,1), minimal standard generator of Park and Miller: the same table with every compiler
  Real(dp) Function uniform()
    seed = mod(seed*16807_int64, 2147483647_int64)
    uniform = dble(seed)/2147483647.d0
  End Function uniform

  !> Random direction, modulus exp(u) with |u| <= spread
  Function polar(spread) result(v)
    Real(dp), intent(in) :: spread
    Real(dp) :: v(2), angle, r
    angle = 2.d0*acos(-1.d0)*uniform()
    r = exp(spread*(2.d0*uniform() - 1.d0))
    v = [r*cos(angle), r*sin(angle)]
  End Function polar

  !> z**n as a product, from the left
  Complex(dp) Function power(z, n)
    Complex(dp), intent(in) :: z
    Integer, intent(in) :: n
    Integer :: q
    power = z
    do q = 2, n
       power = power*z
    enddo
  End Function power

  !> Same bits, the sign of a zero included; two NaN are the same
  Logical Function same(a, b)
    Real(dp), intent(in) :: a, b
    same = transfer(a, 1_int64) == transfer(b, 1_int64) .or. (ieee_is_nan(a) .and. ieee_is_nan(b))
  End Function same

  !> 1 right, 2 the ratio is zero and this is reported, 3 wrong (point 4 of the header). given: a phase of modulus 1
  Integer Function kind_of_phase(given, ratio, new, reported_ok)
    Real(dp), intent(in) :: given(2), ratio(2), new(2)
    Logical, intent(in) :: reported_ok
    Real(dp) :: s, x, y, m, ref(2)
    kind_of_phase = 3
    s = max(abs(ratio(1)), abs(ratio(2)))
    if (.not. s > 0.d0) then
       if (.not. reported_ok) kind_of_phase = 2
       return
    endif
    x = ratio(1)/s; y = ratio(2)/s
    m = sqrt(x*x + y*y)
    ref = [(given(1)*x - given(2)*y)/m, (given(1)*y + given(2)*x)/m]
    if (reported_ok .and. hypot(new(1) - ref(1), new(2) - ref(2)) <= TOL) kind_of_phase = 1
  End Function kind_of_phase

  Subroutine compare(v, ref, regular_row, n_bad, largest)
    Real(dp), intent(in) :: v(2)
    Complex(dp), intent(in) :: ref
    Logical, intent(in) :: regular_row
    Integer, intent(inout) :: n_bad
    Real(dp), intent(inout) :: largest
    Real(dp) :: d
    if (regular_row) then
       d = abs(cmplx(v(1), v(2), dp) - ref)/abs(ref)
       largest = max(largest, d)
       if (.not. bitwise .and. .not. d <= TOL) n_bad = n_bad + 1
    endif
    if (regular_row .and. bitwise .and. .not. (same(v(1), real(ref, dp)) .and. same(v(2), aimag(ref)))) n_bad = n_bad + 1
  End Subroutine compare

End Program vertex_rules
