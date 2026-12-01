!  Copyright (C) 2026 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.

!--------------------------------------------------------------------
!> @brief
!> RD (ALFRD_HOPFFT=1): the dense hopping element exp(-dtau T) (P = all sites, nd = Ndim, e.g. the exact hopping of the
!> Hubbard model with the space-time pin) applied in a magnetic Bloch basis instead of as a dense N x N GEMM.
!>
!> @details
!> Square L x L lattice, site I-1 = a + L*b (a fast, ALF's Make_lattice order).  F = Fb (x) Fa with Fd(k,i) =
!> delta(s,s') exp(-2 pi i q m / (L/p)) / sqrt(L/p), k = s + p q, i = s' + p m (DFT over the cells of a magnetic unit
!> cell of p sites along direction d; Fd is symmetric).  If A commutes with the translations by (pa, pb), D = F A F^H is
!> block diagonal with blocks of pa*pb entries (same (qa,qb)).  For pi flux in ALF's Landau gauge (x bonds carry
!> (-1)^y, boundary phases 1 for even L) the periods are (pa, pb) = (2, 1): 2 x 2 blocks.
!> D is computed at setup from the STORED dense matrices A_k (k = 1 mat, 2 invmat, 3 mat_1D2, 4 invmat_1D2, i.e. exactly
!> what the dense path applies); the periods are the first of (1,1), (2,1), (1,2), (2,2) whose off-block part of D is
!> < 1e-12 max|D|.  The setup then applies the device chain to the identity from the left and from the right and
!> compares with A_k (info file); a difference > 1e-10 stops the run.
!> Applying A from the left (A M = F^H D F M) or the right (M A = M F^H D F) costs four GEMMs with inner dimension L
!> plus one block kernel: 32 N^2 L flops for an N x N matrix instead of 8 N^3.  Uses scr_c(:,:,1:2) as scratch.
!> Left needs ld = Ndim, right needs ld = nrow; other shapes fall back to the dense GEMM (one stdout line, first time).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_hopfft_mod

  Use iso_fortran_env, only: output_unit, error_unit
  Use runtime_error_mod, only: error_generic, terminate_on_error
  Use Hamiltonian_main, only: ndim
  Use linalg_mod, only: la_zgemm, la_zgemm_cr
  Use omp_lib, only: omp_get_wtime
  Use gpu_state_mod, only: hop_meta, hop_Rval, hop_Cval, hop_aux, hop_gstart, hop_gptr, scr_c, info_line

  Implicit none
  Private
  Public :: hf_setup, hf_on, hf_left, hf_right, hf_is_fft

  Logical, Save :: hf_on = .false.
  Logical, Save :: hf_warned = .false.
  Integer, Save :: hf_L = 0, hf_pa = 1, hf_pb = 1, hf_nb = 1, hf_nblk = 0
  Integer, Allocatable, Save :: hf_el(:)                       ! (nf): FFT element of flavour nf (0 = none)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Fa(:,:), Fb(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Dblk(:,:,:,:,:)   ! (nb, nb, nblk, k=1..4, nf)
  Complex (Kind=Kind(0.d0)), Parameter :: z1 = (1.d0,0.d0), z0 = (0.d0,0.d0)

Contains

!--------------------------------------------------------------------
!> @brief Reads ALFRD_HOPFFT; if 1, builds Fa, Fb, the blocks D and checks them (info file).  Stops the run if the
!> transform is requested but cannot represent the dense element to 1e-10.
  Subroutine hf_setup()
    Implicit none
    Character (len=16) :: env
    Character (len=256) :: line
    Integer :: st, nfl, nf, g, e, L, k, cand, pa, pb
    Integer, parameter :: pcand(2,4) = reshape([1,1, 2,1, 1,2, 2,2], [2,4])
    Real (Kind=Kind(0.d0)) :: off, offmax, errl, errr, errmax
    Complex (Kind=Kind(0.d0)), allocatable :: A(:,:), D(:,:), S(:,:), Tst(:,:)

    call get_environment_variable('ALFRD_HOPFFT', env, status=st)
    if (st /= 0 .or. trim(env) /= '1') return
    nfl = size(hop_gstart) - 1
    allocate(hf_el(nfl)); hf_el = 0
    do nf = 1, nfl
       do g = hop_gstart(nf), hop_gstart(nf+1) - 1
          e = hop_gptr(g)
          if (hop_meta(2,e) == Ndim .and. hop_aux(2,e) == 1) hf_el(nf) = e
       enddo
    enddo
    L = nint(sqrt(real(Ndim,kind(0.d0))))
    if (L*L /= Ndim .or. all(hf_el == 0)) then
       call info_line('GPU hopfft: ALFRD_HOPFFT=1 but no dense hopping element on a square L x L lattice')
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    hf_L = L
    allocate(A(Ndim,Ndim), D(Ndim,Ndim), S(Ndim,Ndim))
    ! periods from the first flavour with an FFT element, k = 1
    nf = maxloc(hf_el, 1)
    call get_A(hf_el(nf), 1, A)
    pa = 0
    do cand = 1, 4
       if (mod(L, pcand(1,cand)) /= 0 .or. mod(L, pcand(2,cand)) /= 0) cycle
       call set_periods(pcand(1,cand), pcand(2,cand))
       call host_D(A, D, S)
       off = offblock(D)
       write(line,'(A,I0,A,I0,A,ES10.3)') 'GPU hopfft: periods (', pcand(1,cand), ',', pcand(2,cand), &
            & ') off-block max|D|/max|D| = ', off
       call info_line(line)
       if (off < 1.d-12) then
          pa = pcand(1,cand); pb = pcand(2,cand); exit
       endif
    enddo
    if (pa == 0) then
       call info_line('GPU hopfft: no magnetic unit cell up to 2 x 2 block-diagonalises the hopping; stop')
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    call set_periods(pa, pb)
    allocate(Dblk(hf_nb, hf_nb, hf_nblk, 4, nfl)); Dblk = z0
    offmax = 0.d0
    do nf = 1, nfl
       if (hf_el(nf) == 0) cycle
       do k = 1, 4
          call get_A(hf_el(nf), k, A)
          call host_D(A, D, S)
          offmax = max(offmax, offblock(D))
          call extract_blocks(D, Dblk(:,:,:,k,nf))
       enddo
    enddo
    deallocate(D, S)
    !$omp target enter data map(to: Fa, Fb, Dblk)
    hf_on = .true.
    ! identity check of the device chain: F^H D F vs the stored A_k, from the left and from the right
    allocate(Tst(Ndim,Ndim))
    !$omp target enter data map(alloc: Tst)
    errmax = 0.d0
    do nf = 1, nfl
       if (hf_el(nf) == 0) cycle
       do k = 1, 4
          call get_A(hf_el(nf), k, A)
          call set_id(Tst)
          !$omp target update to(Tst)
          if (.not. hf_left(Tst, Ndim, Ndim, hf_el(nf), k)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          !$omp target update from(Tst)
          errl = maxval(abs(Tst - A))
          call set_id(Tst)
          !$omp target update to(Tst)
          if (.not. hf_right(Tst, Ndim, Ndim, hf_el(nf), k)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          !$omp target update from(Tst)
          errr = maxval(abs(Tst - A))
          errmax = max(errmax, errl, errr)
          write(line,'(A,I0,A,I0,A,ES10.3,A,ES10.3,A,ES10.3)') 'GPU hopfft: flavour ', nf, ' k ', k, &
               & ': max|F^H D F - A| left ', errl, ' right ', errr, ', max|A| ', maxval(abs(A))
          call info_line(line)
       enddo
    enddo
    call get_environment_variable('ALFRD_HOPFFT_BENCH', env, status=st)
    if (st == 0 .and. trim(env) == '1') call bench(Tst, hf_el(maxloc(hf_el,1)))
    !$omp target exit data map(delete: Tst)
    deallocate(Tst, A)
    write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES10.3,A,ES10.3)') 'GPU hopfft: ON, L ', L, ', periods (', pa, ',', pb, &
         & '), ', hf_nblk, ' blocks of ', hf_nb, ', off-block ', offmax, ', identity check ', errmax
    call info_line(line)
    write(output_unit,'(1X,A)') trim(line)
    if (offmax > 1.d-12 .or. errmax > 1.d-10) then
       call info_line('GPU hopfft: identity check failed; stop')
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  end subroutine hf_setup

!--------------------------------------------------------------------
!> @brief .true. if element e is applied by the transform
  Logical Function hf_is_fft(e)
    Implicit none
    Integer, intent(in) :: e
    hf_is_fft = hf_on
    if (hf_on) hf_is_fft = any(hf_el == e)
  end function hf_is_fft

!--------------------------------------------------------------------
!> @brief M <- A_k M (M is Ndim x ncol on the device).  .false. (nothing done) if e is not the FFT element or ld /= Ndim.
  Logical Function hf_left(M, ld, ncol, e, k)
    Implicit none
    Integer, intent(in) :: ld, ncol, e, k
    Complex (Kind=Kind(0.d0)), intent(inout) :: M(ld,*)
    Integer :: L, nf
    hf_left = .false.
    if (.not. hf_on .or. ncol <= 0) return
    nf = findloc(hf_el, e, 1)
    if (nf == 0) return
    if (ld /= Ndim) then
       call warn_fallback('left', ld, ncol); return
    endif
    L = hf_L
    ! F M: layout (a,b,c) -> ((b,c),ka) -> ((c,ka),kb)
    call la_zgemm('T', 'T', L*ncol, L, L, z1, M, L, Fa, L, z0, scr_c(1,1,1), L*ncol)
    call la_zgemm('T', 'T', ncol*L, L, L, z1, scr_c(1,1,1), L, Fb, L, z0, scr_c(1,1,2), ncol*L)
    call k_blk(ncol, 1, ncol, .false., L, hf_pa, hf_pb, hf_nb, hf_nblk, Dblk(1,1,1,k,nf), scr_c(1,1,2), scr_c(1,1,1))
    ! F^H: ((c,ka),kb) -> (b,(c,ka)) -> (a,(b,c))
    call la_zgemm('C', 'T', L, ncol*L, L, z1, Fb, L, scr_c(1,1,1), ncol*L, z0, scr_c(1,1,2), L)
    call la_zgemm('C', 'T', L, L*ncol, L, z1, Fa, L, scr_c(1,1,2), L*ncol, z0, M, L)
    hf_left = .true.
  end function hf_left

!--------------------------------------------------------------------
!> @brief M <- M A_k (M is nrow x Ndim on the device).  .false. (nothing done) if e is not the FFT element or ld /= nrow.
  Logical Function hf_right(M, ld, nrow, e, k)
    Implicit none
    Integer, intent(in) :: ld, nrow, e, k
    Complex (Kind=Kind(0.d0)), intent(inout) :: M(ld,*)
    Integer :: L, nf
    hf_right = .false.
    if (.not. hf_on .or. nrow <= 0) return
    nf = findloc(hf_el, e, 1)
    if (nf == 0) return
    if (ld /= nrow) then
       call warn_fallback('right', ld, nrow); return
    endif
    L = hf_L
    ! M F^H: layout (r,a,b) -> (kb,(r,a)) -> (ka,(kb,r))
    call la_zgemm('C', 'T', L, nrow*L, L, z1, Fb, L, M, nrow*L, z0, scr_c(1,1,1), L)
    call la_zgemm('C', 'T', L, L*nrow, L, z1, Fa, L, scr_c(1,1,1), L*nrow, z0, scr_c(1,1,2), L)
    call k_blk(nrow, Ndim, 1, .true., L, hf_pa, hf_pb, hf_nb, hf_nblk, Dblk(1,1,1,k,nf), scr_c(1,1,2), scr_c(1,1,1))
    ! (.) F: (ka,(kb,r)) -> ((kb,r),a) -> ((r,a),b)
    call la_zgemm('T', 'N', L*nrow, L, L, z1, scr_c(1,1,1), L, Fa, L, z0, scr_c(1,1,2), L*nrow)
    call la_zgemm('T', 'N', nrow*L, L, L, z1, scr_c(1,1,2), L, Fb, L, z0, M, nrow*L)
    hf_right = .true.
  end function hf_right

!--------------------------------------------------------------------
  ! Y(site k(u), c) = sum_v Dm(u,v) X(site k(v), c), Dm = D (tr false) or D^T (tr true); element (site, c) at 1 + c*cs + site*ss
  Subroutine k_blk(nc, cs, ss, tr, L, pa, pb, nb, nblk, D, X, Y)
    Implicit none
    Integer, intent(in) :: nc, cs, ss, L, pa, pb, nb, nblk
    Logical, intent(in) :: tr
    Complex (Kind=Kind(0.d0)), intent(in) :: D(nb,nb,nblk), X(nc*L*L)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Y(nc*L*L)
    Integer :: blk, c, u, v, qa, qb, ku, kv, lqa
    Complex (Kind=Kind(0.d0)) :: z, dv
    lqa = L/pa
    !$omp target teams distribute parallel do collapse(2) private(qa, qb, u, v, ku, kv, z, dv)
    do blk = 0, nblk - 1
       do c = 0, nc - 1
          qa = mod(blk, lqa); qb = blk/lqa
          do u = 1, nb
             ku = (mod(u-1, pa) + pa*qa) + L*((u-1)/pa + pb*qb)
             z = (0.d0, 0.d0)
             do v = 1, nb
                kv = (mod(v-1, pa) + pa*qa) + L*((v-1)/pa + pb*qb)
                if (tr) then
                   dv = D(v,u,blk+1)
                else
                   dv = D(u,v,blk+1)
                endif
                z = z + dv*X(1 + c*cs + kv*ss)
             enddo
             Y(1 + c*cs + ku*ss) = z
          enddo
       enddo
    enddo
  end subroutine k_blk

!--------------------------------------------------------------------
  Subroutine set_periods(pa, pb)
    Implicit none
    Integer, intent(in) :: pa, pb
    hf_pa = pa; hf_pb = pb; hf_nb = pa*pb; hf_nblk = (hf_L/pa)*(hf_L/pb)
    if (allocated(Fa)) deallocate(Fa, Fb)
    allocate(Fa(hf_L,hf_L), Fb(hf_L,hf_L))
    call make_F(hf_L, pa, Fa)
    call make_F(hf_L, pb, Fb)
  end subroutine set_periods

  Subroutine make_F(L, p, F)
    Implicit none
    Integer, intent(in) :: L, p
    Complex (Kind=Kind(0.d0)), intent(out) :: F(L,L)
    Integer :: k, i, q, m, n
    Real (Kind=Kind(0.d0)) :: ph
    Real (Kind=Kind(0.d0)), parameter :: twopi = 6.283185307179586476925286766559d0
    n = L/p
    F = z0
    do i = 0, L - 1
       do k = 0, L - 1
          if (mod(k,p) /= mod(i,p)) cycle
          q = k/p; m = i/p
          ph = -twopi*real(mod(q*m, n),kind(0.d0))/real(n,kind(0.d0))
          F(k+1,i+1) = cmplx(cos(ph), sin(ph), kind(0.d0))/sqrt(real(n,kind(0.d0)))
       enddo
    enddo
  end subroutine make_F

  ! A_k of element e as stored (what the dense path applies)
  Subroutine get_A(e, k, A)
    Implicit none
    Integer, intent(in) :: e, k
    Complex (Kind=Kind(0.d0)), intent(out) :: A(Ndim,Ndim)
    Integer :: mo, i, j
    mo = hop_meta(4,e) + (k-1)*Ndim*Ndim
    do j = 1, Ndim
       do i = 1, Ndim
          if (hop_meta(1,e) == 1) then
             A(i,j) = cmplx(hop_Rval(mo + i + (j-1)*Ndim), 0.d0, kind(0.d0))
          else
             A(i,j) = hop_Cval(mo + i + (j-1)*Ndim)
          endif
       enddo
    enddo
  end subroutine get_A

  ! D = F A F^H on the host: fwd(X) = (F X)^T, D = conj(fwd(conj(fwd(A)))).  Host arrays: la_zgemm runs on the host.
  Subroutine host_D(A, D, S)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: A(Ndim,Ndim)
    Complex (Kind=Kind(0.d0)), intent(inout) :: D(Ndim,Ndim), S(Ndim,Ndim)
    Integer :: L
    L = hf_L
    call la_zgemm('T', 'T', L*Ndim, L, L, z1, A, L, Fa, L, z0, S, L*Ndim)
    call la_zgemm('T', 'T', Ndim*L, L, L, z1, S, L, Fb, L, z0, D, Ndim*L)
    D = conjg(D)
    call la_zgemm('T', 'T', L*Ndim, L, L, z1, D, L, Fa, L, z0, S, L*Ndim)
    call la_zgemm('T', 'T', Ndim*L, L, L, z1, S, L, Fb, L, z0, D, Ndim*L)
    D = conjg(D)
  end subroutine host_D

  ! block (0-based) of matrix index k (0-based)
  Integer Function blk_of(k)
    Implicit none
    Integer, intent(in) :: k
    blk_of = (mod(k, hf_L)/hf_pa) + (hf_L/hf_pa)*((k/hf_L)/hf_pb)
  end function blk_of

  Real (Kind=Kind(0.d0)) Function offblock(D)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: D(Ndim,Ndim)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: om, dm
    om = 0.d0; dm = 0.d0
    do j = 0, Ndim - 1
       do i = 0, Ndim - 1
          dm = max(dm, abs(D(i+1,j+1)))
          if (blk_of(i) /= blk_of(j)) om = max(om, abs(D(i+1,j+1)))
       enddo
    enddo
    offblock = om/max(dm, tiny(1.d0))
  end function offblock

  Subroutine extract_blocks(D, B)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: D(Ndim,Ndim)
    Complex (Kind=Kind(0.d0)), intent(out) :: B(hf_nb,hf_nb,hf_nblk)
    Integer :: blk, u, v, qa, qb, ku, kv
    do blk = 0, hf_nblk - 1
       qa = mod(blk, hf_L/hf_pa); qb = blk/(hf_L/hf_pa)
       do v = 1, hf_nb
          kv = (mod(v-1, hf_pa) + hf_pa*qa) + hf_L*((v-1)/hf_pa + hf_pb*qb)
          do u = 1, hf_nb
             ku = (mod(u-1, hf_pa) + hf_pa*qa) + hf_L*((u-1)/hf_pa + hf_pb*qb)
             B(u,v,blk+1) = D(ku+1,kv+1)
          enddo
       enddo
    enddo
  end subroutine extract_blocks

  Subroutine set_id(T)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(out) :: T(Ndim,Ndim)
    Integer :: i
    T = z0
    do i = 1, Ndim
       T(i,i) = z1
    enddo
  end subroutine set_id

  ! ALFRD_HOPFFT_BENCH=1: time one N x N application from the right, dense (la_zgemm_cr with the stored real matrix, what
  ! dense_right does) vs the Bloch chain; 3 warm-up + 20 timed calls each (the oneMKL calls are synchronous).
  Subroutine bench(T, e)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(Ndim,Ndim)
    Integer, intent(in) :: e
    Integer :: i, mo
    Logical :: ok
    Real (Kind=Kind(0.d0)) :: t0, td, tf
    Character (len=256) :: line
    mo = hop_meta(4,e)
    do i = 1, 23
       if (i == 4) t0 = omp_get_wtime()
       if (hop_meta(1,e) == 1) then
          call la_zgemm_cr(Ndim, Ndim, Ndim, T, Ndim, hop_Rval(mo+1), Ndim, scr_c(1,1,2), Ndim)
       else
          call la_zgemm('N', 'N', Ndim, Ndim, Ndim, z1, T, Ndim, hop_Cval(mo+1), Ndim, z0, scr_c(1,1,2), Ndim)
       endif
    enddo
    td = (omp_get_wtime() - t0)/20.d0
    do i = 1, 23
       if (i == 4) t0 = omp_get_wtime()
       ok = hf_right(T, Ndim, Ndim, e, 1)
    enddo
    tf = (omp_get_wtime() - t0)/20.d0
    write(line,'(A,I0,A,I0,A,F10.3,A,F10.3,A,F7.2)') 'GPU hopfft bench: N ', Ndim, ' element kind ', hop_meta(1,e), ', dense GEMM ', 1.d3*td, ' ms, Bloch chain ', &
         & 1.d3*tf, ' ms, ratio ', td/tf
    call info_line(line)
    write(output_unit,'(1X,A)') trim(line)
  end subroutine bench

  Subroutine warn_fallback(side, ld, n)
    Implicit none
    Character (len=*), intent(in) :: side
    Integer, intent(in) :: ld, n
    if (hf_warned) return
    hf_warned = .true.
    write(output_unit,'(1X,A,A,A,I0,A,I0,A)') 'GPU hopfft: ', side, ' call with ld ', ld, ', n ', n, &
         & ' uses the dense GEMM (first such call; reported once)'
  end subroutine warn_fallback

end Module gpu_hopfft_mod
#endif
