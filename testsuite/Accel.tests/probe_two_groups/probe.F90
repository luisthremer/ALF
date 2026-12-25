program probe
  use probe_mod
  implicit none
  integer :: n, nw, nsteps, nv, reps, kwait, tr, nl, il, ir, i, j, w, ng, wg, g, b, u, m, nbad
  integer, allocatable :: tag(:), all(:), one(:)
  character(len=32) :: arg
  character(len=8), allocatable :: lay(:)
  character(len=1) :: c
  complex(dp), allocatable :: PT(:,:), Gr(:,:,:,:), G0(:,:,:), X(:,:), Y(:,:), vec(:)
  real(dp), allocatable :: R(:), D(:), tm(:,:), chk(:), ref(:), rnd(:,:), srt(:)
  real(dp) :: t0, t1, nrm, worst, med
  logical :: dev

  call geti(1, n); call geti(2, nw); call geti(3, nsteps); call geti(4, nv); call geti(5, reps)
  call geti(6, kwait); call geti(7, tr)
  if (nv <= 0) nv = n
  nl = command_argument_count() - 7
  allocate(lay(nl), tm(reps, nl), chk(nw), ref(nw), srt(reps), tag(64), vec(n), rnd(n,2))
  do il = 1, nl
     call get_command_argument(7+il, arg); lay(il) = trim(arg)
  enddo
  allocate(PT(n,n), Gr(n,n,nw,2), G0(n,n,nw), X(n,nw), Y(n,nw), R(nw), D(nw))
  ! dense unitary P = 1 - 2 v v^H / |v|^2, stored transposed; start matrices from a fixed integer recurrence
  call fill(17_int64, n, rnd(:,1)); call fill(23_int64, n, rnd(:,2))
  vec = cmplx(rnd(:,1), rnd(:,2), dp); nrm = sum(abs(vec)**2)
  do j = 1, n
     do i = 1, n
        PT(j,i) = -2.d0*vec(i)*conjg(vec(j))/nrm
     enddo
     PT(j,j) = PT(j,j) + 1.d0
  enddo
  do w = 1, nw
     do j = 1, n
        call fill(int(1000*w + 7*j, int64), n, rnd(:,1)); call fill(int(5000*w + 11*j, int64), n, rnd(:,2))
        G0(:,j,w) = cmplx(rnd(:,1), rnd(:,2), dp)/sqrt(dble(n))
     enddo
  enddo
  Gr = (0.d0,0.d0); X = 0; Y = 0; R = 0; D = 0
  dev = .false.
  !$omp target map(from:dev)
  dev = .not. omp_is_initial_device()
  !$omp end target
  if (.not. dev) error stop 'not on a device'
  !$omp target enter data map(to:PT,G0,Gr,X,Y,R,D)
  allocate(all(64)); all = [(i, i=1,64)]
  if (tr == 1) then
     do g = 1, 64
        allocate(ev(g)%k(3,mxev), ev(g)%t(mxev))
     enddo
  endif
  ref = 0; nbad = 0; worst = 0
  open(newunit=u, file='trace.csv', status='replace')
  write(u,'(a)') 'layout,group,kind,step,edge,seconds'
  do ir = 0, reps                           ! 0 = warm-up, not timed
     do m = 1, nl
        il = 1 + mod(m - 1 + ir, nl)        ! interleaved, the order rotates
        c = lay(il)(1:1); read(lay(il)(2:),*) ng; wg = nw/ng
        call reset(n, nw, G0, Gr)
        do g = 1, 64
           ev(g)%n = 0
        enddo
        trace = (tr == 1 .and. ir == reps)
        t0 = omp_get_wtime(); t_origin = t0
#ifdef PROBE_DEVADDR
        !$omp target data use_device_addr(PT,Gr,X,Y)
#endif
        select case (c)
        case ('A','S','a','s')
           call advance_blocking(all, ng, wg, n, nw, nv, nsteps, 1, c=='a'.or.c=='s', PT, Gr, X, Y, R, D)
        case ('B')
           call advance_nowait(all, ng, wg, n, nw, nv, nsteps, 1, PT, Gr, X, Y, R, D, tag)
        case ('C','c','D')
           !$omp parallel num_threads(ng) private(g, one)
           if (omp_get_num_threads() /= ng) error stop 'threads'
           g = omp_get_thread_num() + 1
           one = [g]
           if (c == 'D') then
              call advance_nowait(one, 1, wg, n, nw, nv, nsteps, kwait, PT, Gr, X, Y, R, D, tag)
           else
              call advance_blocking(one, 1, wg, n, nw, nv, nsteps, 1, c=='c', PT, Gr, X, Y, R, D)
           endif
           !$omp end parallel
        case default
           error stop 'layout'
        end select
#ifdef PROBE_DEVADDR
        !$omp end target data
#endif
        t1 = omp_get_wtime()
        if (ir > 0) tm(ir, il) = t1 - t0
        b = 1 + mod(nsteps, 2)
        !$omp target update from(Gr(:,:,:,b))
        do w = 1, nw                        ! weighted sum on the host, fixed order
           chk(w) = 0
           do j = 1, n
              do i = 1, n
                 chk(w) = chk(w) + dble(Gr(i,j,w,b))*(1+mod(i,13)) + aimag(Gr(i,j,w,b))*(1+mod(j,11))
              enddo
           enddo
        enddo
        if (all(1) == 1 .and. ir == 0 .and. m == 1) ref = chk     ! first layout of the list = reference
        if (any(transfer(chk, 0_int64, nw) /= transfer(ref, 0_int64, nw))) nbad = nbad + 1
        worst = max(worst, maxval(abs(chk-ref)/abs(ref)))
        if (trace) then
           do g = 1, ng
              do i = 1, ev(g)%n
                 write(u,'(a,4(",",i0),",",f0.7)') trim(lay(il)), g, ev(g)%k(:,i), ev(g)%t(i)
              enddo
           enddo
        endif
     enddo
  enddo
  close(u)
  !$omp target exit data map(from:Gr) map(delete:PT,G0,X,Y,R,D)
  write(*,'(a,6(1x,i0))') '# n walkers steps vertices repeats kwait', n, nw, nsteps, nv, reps, kwait
  write(*,'(a,z16.16,a,i0,a,i0,a,es9.2)') '# checksum walker 1 ', ref(1), '  runs not bitwise equal: ', nbad, ' of ', &
       & nl*(reps+1), '  worst relative ', worst
  write(*,'(a)') 'layout  median_s   min_s     max_s     walker-steps/s  spread%  vs_first'
  do il = 1, nl
     srt = tm(:,il); call sort(srt)
     med = median(srt)
     if (il == 1) nrm = med
     write(*,'(a6,3f10.4,f14.3,f9.1,f9.3)') lay(il), med, srt(1), srt(reps), nw*nsteps/med, &
          & 100*(srt(reps)-srt(1))/med, nrm/med
  enddo
contains
  subroutine geti(k, v)
    integer, intent(in) :: k
    integer, intent(out) :: v
    call get_command_argument(k, arg); read(arg,*) v
  end subroutine geti
  subroutine fill(seed, n, x)               ! minimal-standard generator, values in (-1,1)
    integer(int64), intent(in) :: seed
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n)
    integer(int64) :: z
    integer :: i
    z = seed
    do i = 1, 5
       z = mod(z*48271_int64, 2147483647_int64)
    enddo
    do i = 1, n
       z = mod(z*48271_int64, 2147483647_int64)
       x(i) = 2.d0*dble(z)/2147483647.d0 - 1.d0
    enddo
  end subroutine fill
  subroutine sort(x)
    real(dp), intent(inout) :: x(:)
    integer :: i, j
    real(dp) :: t
    do i = 2, size(x)
       t = x(i); j = i - 1
       do while (j >= 1)
          if (x(j) <= t) exit
          x(j+1) = x(j); j = j - 1
       enddo
       x(j+1) = t
    enddo
  end subroutine sort
  real(dp) function median(x)
    real(dp), intent(in) :: x(:)
    median = 0.5d0*(x((size(x)+1)/2) + x(size(x)/2+1))
  end function median
end program probe
