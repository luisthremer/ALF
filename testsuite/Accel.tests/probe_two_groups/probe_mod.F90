! Probe for luisthremer/ALF#452 (M5.06): can two walker groups progress independently on one device with plain
! OpenMP offload? Not part of ALF, nothing calls it. Build and run: README in the issue comment, run.sh.
!   probe <n> <walkers> <steps> <vertices per step, 0 = n> <repeats> <kwait of D> <trace 0|1> <layout> ...
! Layout = letter + number of groups: A1 one group, S2 two groups one after the other (blocking, one thread),
! B2 one thread with nowait tasks, C2 one thread per group with blocking regions, D2 as C with nowait and a
! taskwait every kwait steps. Small s / c / a: like S / C / A with the decision made on the host.
module probe_mod
  use omp_lib
  use iso_fortran_env, only: int64
  implicit none
  integer, parameter :: dp = kind(0.d0), mxev = 400000
  logical :: trace = .false.
  real(dp) :: t_origin = 0.d0
  type ev_t
     integer :: n = 0
     integer, allocatable :: k(:,:)
     real(dp), allocatable :: t(:)
  end type ev_t
  type(ev_t) :: ev(64)          ! one per group, written only by the thread that drives the group
contains
  subroutine mark(g, kind, s, e)
    integer, intent(in) :: g, kind, s, e
    if (.not. trace) return
    if (ev(g)%n >= mxev) return
    ev(g)%n = ev(g)%n + 1
    ev(g)%k(:, ev(g)%n) = [kind, s, e]
    ev(g)%t(ev(g)%n) = omp_get_wtime() - t_origin
  end subroutine mark

! PROBE_DEVADDR: the big arrays are passed by device address, no lookup in the runtime's map table per region
#ifdef PROBE_DEVADDR
#define MAPPED1(a) has_device_addr(a)
#define MAPPED(a,b) has_device_addr(a,b)
#define MAPPED3(a,b,c) has_device_addr(a,b,c)
#else
#define MAPPED1(a) map(alloc:a)
#define MAPPED(a,b) map(alloc:a,b)
#define MAPPED3(a,b,c) map(alloc:a,b,c)
#endif
#define DEFER
  subroutine advance_blocking(glist, ng, wg, n, nw, nv, nsteps, kwait, host, PT, Gr, X, Y, R, D)
    integer, intent(in) :: ng, glist(ng), wg, n, nw, nv, nsteps, kwait
    logical, intent(in) :: host
    complex(dp) :: PT(n,n), Gr(n,n,nw,2), X(n,nw), Y(n,nw)
    real(dp) :: R(nw), D(nw)
#include "probe_body.inc"
  end subroutine advance_blocking
#undef DEFER

#define PROBE_ASYNC
#define DEFER nowait depend(inout:tag(g))
  subroutine advance_nowait(glist, ng, wg, n, nw, nv, nsteps, kwait, PT, Gr, X, Y, R, D, tag)
    integer, intent(in) :: ng, glist(ng), wg, n, nw, nv, nsteps, kwait
    complex(dp) :: PT(n,n), Gr(n,n,nw,2), X(n,nw), Y(n,nw)
    real(dp) :: R(nw), D(nw)
    integer :: tag(*)
#include "probe_body.inc"
  end subroutine advance_nowait

  subroutine reset(n, nw, G0, Gr)
    integer, intent(in) :: n, nw
    complex(dp) :: G0(n,n,nw), Gr(n,n,nw,2)
    integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(alloc:G0,Gr)
    do w = 1, nw
       do j = 1, n
          do i = 1, n
             Gr(i,j,w,1) = G0(i,j,w); Gr(i,j,w,2) = (0.d0,0.d0)
          enddo
       enddo
    enddo
  end subroutine reset
end module probe_mod
