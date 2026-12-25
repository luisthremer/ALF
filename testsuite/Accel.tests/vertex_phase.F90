!> The decision of one visit (Rule_visit, #550) as this build compiles it: flags of the build, fused multiply-add if it has it, and
!> in GPU builds inside a target region too.
!>  1. For |R| from 1e-300 to 1e300 the phase after an accepted move agrees with phase R/|R| to 1e-14 and phase_ok is true. The
!>     reference is that of vertex_phase_reference.F90; its error, at most 8e-16, is taken off the limit. Every tenth ratio is
!>     lopsided, one part smaller than the other by up to ten decades: the square of the smaller part may be flushed to zero
!>     where that of the larger one is not. If the build flushes subnormal numbers to zero, a part of R below the smallest normal
!>     number is lost before any rule sees it: only then 2.2e-308/|R| is added to the limit, which matters below 1e-293.
!>  2. Rule_ratio_total gives a finite ratio for the same table, as far as the power N_SUN does not overflow.
!>  3. Special values: decision, phase_ok and an untouched phase after a rejection, against a table written by hand. Some of them
!>     raise floating-point exceptions on purpose (Inf, NaN, 0/0), so CMakeLists.txt switches traps off for this program.
!> With the argument "decades" the largest error is printed for every decade, otherwise for ten decades together.
!> With the argument "finite" the rows of point 3 that raise one are left out: a ratio or weight that is Inf or NaN, Re(phase) = 0,
!> a forced zero ratio. Nothing may raise an exception then (test vertex-phase-traps).
Program vertex_phase
  Use, intrinsic :: iso_fortran_env, only: int64
  Use vertex_rules_mod, only: Rule_visit, Rule_ratio_total
  Use vertex_phase_reference, only: Phase_reference, Reference_error, REF_ERROR
#ifdef ALF_GPU
  Use omp_lib, only: omp_get_num_devices, omp_is_initial_device
#endif
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Integer, parameter :: PER_DECADE = 1000, FIRST = -300, LAST = 300, N = PER_DECADE*(LAST - FIRST)
  Real(dp), parameter :: TOL = 1.d-14 - REF_ERROR
  Real(dp), allocatable :: rt(:,:), given(:,:), ph(:,:,:), draw(:), s0(:), weight(:,:)
  Logical, allocatable :: accept(:,:), phase_ok(:,:)
  Real(dp) :: worst(2), error(2), angle, r, small, flushed, of_reference, total(2)
  Real(dp), volatile :: below_normal
  Integer :: i, j, d, step, last_place, bad, lost, n_sun, n_total
  Character(len=16) :: arg

  Allocate(rt(2,N), given(2,N), ph(2,N,2), draw(N), s0(N), weight(N,2), accept(N,2), phase_ok(N,2))
  Do i = 1, N
     angle = 2.d0*acos(-1.d0)*uniform()
     r = 10.d0**(FIRST + (i - 1)/PER_DECADE + uniform())
     rt(:,i) = [r*cos(angle), r*sin(angle)]
     If (mod(i, 10) == 0) then
        small = r*10.d0**(-10.d0*uniform())
        rt(:,i) = [sign(r, rt(1,i)), sign(small, rt(2,i))]
        If (mod(i, 20) == 0) rt(:,i) = [sign(small, rt(1,i)), sign(r, rt(2,i))]
     Endif
     angle = 2.d0*acos(-1.d0)*uniform()
     given(:,i) = [cos(angle), sin(angle)]
  Enddo
  below_normal = tiny(1.d0)
  below_normal = 0.5d0*below_normal
  flushed = 0.d0
  If (.not. below_normal > 0.d0) flushed = tiny(1.d0)
  draw = -1.d0       ! accept all
  s0 = 1.d0
  Call run(N)
  lost = count(.not. accept(:,1:last_place)) + count(.not. phase_ok(:,1:last_place))
  bad = lost
  of_reference = -1.d0
  n_total = 0
  Do i = 1, N
     If (minval(abs(rt(:,i))) >= tiny(1.d0)) of_reference = max(of_reference, Reference_error(given(:,i), rt(:,i)))
     n_sun = 1 + mod(i, 4)
     If (n_sun*log10(maxval(abs(rt(:,i)))) > 290.d0) n_sun = 1
     total = rt(:,i)
     Call Rule_ratio_total(n_sun, 1.8d0, 0.2d0, given(1,i), given(2,i), total(1), total(2))
     n_total = n_total + 1
     If (.not. maxval(abs(total)) <= huge(1.d0)) bad = bad + 1
  Enddo
  If (of_reference > REF_ERROR) bad = bad + 1

  Call get_command_argument(1, arg)
  step = 10
  If (arg == "decades") step = 1
  worst = 0.d0
  Write(*,'(A)') "vertex-phase: largest error of the phase; host, then the target region"
  Do d = FIRST, LAST - 1, step
     error = 0.d0
     Do j = 1, last_place
        Do i = (d - FIRST)*PER_DECADE + 1, (d - FIRST + step)*PER_DECADE
           r = deviation(i, j)
           error(j) = max(error(j), r)
           If (.not. r <= TOL + flushed/maxval(abs(rt(:,i)))) bad = bad + 1
        Enddo
     Enddo
     worst = max(worst, error)
     Write(*,'(A,I5,A,I5,2ES10.1)') "  1e", d, " to 1e", d + step, error(1:last_place)
  Enddo
  Write(*,'(A,2ES10.1)') "vertex-phase: largest of all ", worst(1:last_place)
  Write(*,'(A,I0)') "vertex-phase: rejected, or phase_ok false: ", lost
  Write(*,'(A,L1)') "vertex-phase: subnormal numbers flushed to zero: ", flushed > 0.d0
  Write(*,'(2(A,ES10.1),A)') "vertex-phase: error of the reference ", of_reference, " (negative: not measured), bound ", &
       & REF_ERROR, ", taken off the limit 1e-14"
  Write(*,'(A,I0)') "vertex-phase: total ratios checked: ", n_total
  Call special_values(arg == "finite")
  If (bad > 0) then
     Write(*,'(A)') "vertex-phase: FAILED"
     Stop 1
  Endif
  Write(*,'(A)') "vertex-phase: OK"

Contains

  !> Minimal standard generator of Park and Miller
  Real(dp) Function uniform()
    Integer, parameter :: long = selected_int_kind(18)
    Integer(long), save :: seed = 20261225_long
    seed = mod(seed*16807_long, 2147483647_long)
    uniform = dble(seed)/2147483647.d0
  End Function uniform

  !> The first m rows on the host (place 1) and, in GPU builds, in a target region (place 2)
  Subroutine run(m)
    Integer, intent(in) :: m
    Integer :: q
    Real(dp) :: re, im, w
    Logical :: a, ok
#ifdef ALF_GPU
    Integer :: where_run
#endif
    Do q = 1, m
       re = given(1,q); im = given(2,q)
       Call Rule_visit(s0(q), 1.d0, draw(q), rt(1,q), rt(2,q), re, im, w, a, ok)
       ph(1,q,1) = re; ph(2,q,1) = im; weight(q,1) = w; accept(q,1) = a; phase_ok(q,1) = ok
    Enddo
    last_place = 1
#ifdef ALF_GPU
    last_place = 2
    where_run = 0
    !$omp target map(tofrom: where_run)
    If (.not. omp_is_initial_device()) where_run = 1
    !$omp end target
    Write(*,'(A,I0,A,I0)') "vertex-phase: devices ", omp_get_num_devices(), ", target region ran on a device: ", where_run
    !$omp target teams distribute parallel do private(re, im, w, a, ok) map(to: rt, given, s0, draw) &
    !$omp& map(tofrom: ph, weight, accept, phase_ok)
    Do q = 1, m
       re = given(1,q); im = given(2,q)
       Call Rule_visit(s0(q), 1.d0, draw(q), rt(1,q), rt(2,q), re, im, w, a, ok)
       ph(1,q,2) = re; ph(2,q,2) = im; weight(q,2) = w; accept(q,2) = a; phase_ok(q,2) = ok
    Enddo
#endif
  End Subroutine run

  !> |new phase - reference|
  Real(dp) Function deviation(row, place)
    Integer, intent(in) :: row, place
    Real(dp) :: ref(2)
    ref = Phase_reference(given(:,row), rt(:,row))
    deviation = sqrt((ph(1,row,place) - ref(1))**2 + (ph(2,row,place) - ref(2))**2)
  End Function deviation

  Subroutine special_values(finite_only)
    Logical, intent(in) :: finite_only
    Integer, parameter :: M = 18, RAISING(7) = [2, 3, 4, 6, 8, 17, 18]
    Logical :: want_accept(M), want_ok(M), wrong
    Real(dp) :: nan, inf
    Integer :: k, place
    inf = transfer(int(z'7FF0000000000000', int64), inf)
    nan = transfer(int(z'7FF8000000000000', int64), nan)
    draw(1:M) = 0.3d0
    s0(1:M) = 1.d0
    Do k = 1, M
       given(:,k) = [0.6d0, -0.8d0]
       want_accept(k) = .true.
       want_ok(k) = .true.
    Enddo
    ! rejections: the phase stays, phase_ok is true
    rt(:,1) = [0.d0, 0.d0]                                   ! zero ratio
    rt(:,2) = [nan, 0.d0]
    rt(:,3) = [nan, nan]
    rt(:,4) = [1.d0, 0.d0]; given(:,4) = [0.d0, 1.d0]        ! Re(phase) = 0 and Re(phase R) = 0: 0/0
    rt(:,5) = [1.d0, 0.d0]; s0(5) = 0.d0
    rt(:,6) = [1.d0, 0.d0]; s0(6) = nan
    rt(:,7) = [1.d0, 0.d0]; draw(7) = 1.d0                   ! a draw equal to the weight
    want_accept(1:7) = .false.
    ! acceptances with a phase
    rt(:,8) = [0.d0, 1.d0]; given(:,8) = [0.d0, 1.d0]        ! Re(phase) = 0: infinite weight
    rt(:,9) = [1.d150, 0.d0]
    rt(:,10) = [0.d0, -1.d150]
    rt(:,11) = [1.d-140, 1.d-140]; draw(11) = -1.d0          ! forced, as a replay does
    rt(:,12) = [-300.d0, 1.d0]
    rt(:,13) = [1.d160, 0.d0]                                ! |R|**2 overflows or underflows, the phase does not
    rt(:,14) = [1.d160, 1.d160]
    rt(:,15) = [-1.d300, 1.d160]
    rt(:,16) = [1.d-170, 1.d-170]; draw(16) = -1.d0          ! forced
    ! acceptances of a ratio that has no phase
    rt(:,17) = [inf, 0.d0]
    rt(:,18) = [0.d0, 0.d0]; draw(18) = -1.d0                ! forced
    want_ok(17:18) = .false.
    If (finite_only) then
       Do k = 1, size(RAISING)                               ! an ordinary row in place of each
          rt(:,RAISING(k)) = rt(:,12)
          given(:,RAISING(k)) = given(:,12)
          s0(RAISING(k)) = 1.d0
          draw(RAISING(k)) = 0.3d0
          want_accept(RAISING(k)) = .true.
          want_ok(RAISING(k)) = .true.
       Enddo
    Endif
    Call run(M)
    Do place = 1, last_place
       Do k = 1, M
          wrong = (accept(k,place) .neqv. want_accept(k)) .or. (phase_ok(k,place) .neqv. want_ok(k))
          If (.not. want_accept(k)) wrong = wrong .or. ph(1,k,place) /= given(1,k) .or. ph(2,k,place) /= given(2,k)
          If (want_accept(k) .and. want_ok(k)) wrong = wrong .or. .not. deviation(k, place) <= TOL
          If (.not. wrong) cycle
          bad = bad + 1
          Write(*,'(A,2I3,2(A,2ES11.2E3),2(A,L1))') "vertex-phase: special value wrong, place and row ", place, k, ": R ", &
               & rt(:,k), " new phase ", ph(:,k,place), " accept ", accept(k,place), " phase_ok ", phase_ok(k,place)
       Enddo
    Enddo
    Write(*,'(A,I0,A,I0)') "vertex-phase: special values checked ", M - merge(size(RAISING), 0, finite_only), ", places ", last_place
  End Subroutine special_values

End Program vertex_phase
