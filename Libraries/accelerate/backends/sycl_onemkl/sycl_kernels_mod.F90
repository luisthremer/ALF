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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Own kernels of the SYCL/oneMKL backend for the kernel table (accel_kernels_mod): the correlation sums of the device
!> observables (corr, setting sycl_obscorr), the start of the native vertex-block kernel on the interop queue
!> (vxb_init) and the asynchronous block path of the submatrix update (blk_*; settings sycl_asyncblk, sycl_blkfuse,
!> sycl_blkpf).
!>
!> @details
!> Moved unchanged from Prog/observables/gpu_measure_mod.F90 (sb_corr), Prog/montecarlo/update/local/gpu_vxblock_mod.F90
!> (alf_vxb_init) and Prog/montecarlo/update/local/gpu_lowrank_mod.F90 (the former ALF_LA_ONEMKL blocks: ab_*, the
!> oneMKL branches of blk_begin / blk_end, blk_end_fuse, ab_flush_dev*) by ticket #35. The block path is PROVISIONAL,
!> moved as is: the speed phase redesigns the submissions. The host data of a block (wrap factors, pending sites, M,
!> block index, sites of the vertices) come as arguments from gpu_lowrank_mod, which keeps its bookkeeping; the device
!> arrays are those of device_memory_mod. Sycl_declare_settings is called by Backend_install, Sycl_start by
!> Backend_start (accel_backend_sycl_onemkl_mod).
!--------------------------------------------------------------------
module sycl_kernels_mod
  Use iso_fortran_env, only: error_unit, int64
  Use iso_c_binding, only: c_ptr, c_int, c_int64_t, c_intptr_t, c_double, c_loc, c_f_pointer, c_associated, c_null_ptr
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accel_config_mod, only: Accel_declare_flag, Accel_declare_number, Accel_get_int, Accel_get_log, ACCEL_STABLE
  Use debug_config_mod, only: Debug_is
  Use accel_kernels_mod, only: accel_kernels_t
  Use linalg_onemkl_mod, only: om_get_queue
  Use alfsb_mod, only: alfsb_set_count, alfsb_init, alfsb_alloc_host, alfsb_wait, alfsb_copy, alfsb_gather, alfsb_scale, alfsb_fgather, &
       & alfsb_gemm, alfsb_scale_ns, alfsb_flush12, alfsb_rank2, alfsb_gather2, alfsb_scale_ns2, alfsb_flush12r, alfsb_wait_mark, &
       & alfsb_gemm_w, alfsb_corr
  Use alf_vxb_mod, only: alf_vxb_init
  Use device_memory_mod, only: Sync_count, SYNC_H2D, SYNC_D2H, Dev_map_lowrank_fuse, G_d, X_d, scr_c, slot_d, nsigma_d, &
       & bsd, bS_d, cbuf, gbd, pk_d, bsd2

  Implicit none

  Private
  Public :: Sycl_declare_settings, Sycl_start, sb_vxb_init

  Complex (Kind=Kind(0.d0)), parameter :: czero_c = (0.d0,0.d0)
  Logical, Parameter :: OBSCORR_DEFAULT = .true.    ! default of sycl_obscorr; on since gpu-intel-speed (Q4b)
  Integer, Save :: nd = 0, Ndim = 0                  ! N_delay and Ndim of the block path (blk_setup)

  ! Asynchronous block path (setting sycl_asyncblk, read once in sb_blk_setup): the device sequence of a block as SYCL kernels +
  ! oneMKL GEMM on the interop queue (libalfsb, Libraries/Modules/alf_la_sycl_blk.cpp), no wait except the D2H of the block gather
  Logical, Save :: ab_on = .false., ab_pending = .false.
  ! defaults of the settings sycl_asyncblk (0|1), sycl_blkfuse (0..5), sycl_blkpf (0|1)
  ! on by default since feature gpu-intel-speed (decision Q4b, after the Max 1550 check; development notes phase2/intel/RESULTS.md)
  Logical, Parameter :: AB_ASYNC_DEFAULT = .true., AB_PF_DEFAULT = .true.
  Integer, Parameter :: AB_FUSE_DEFAULT = 5
  Type (c_ptr), Save :: ab_pG, ab_pX, ab_pS, ab_pBs, ab_pBS2, ab_pCb, ab_pSl, ab_pNs, ab_pGb, ab_ph
  Complex (Kind=Kind(0.d0)), Pointer, Save :: gbh(:,:,:) => null()      ! host-USM landing buffer of the block gather
  ! Fused block steps (setting sycl_blkfuse = 1..5, needs sycl_asyncblk; 0 = the path above, unchanged): fewer host submissions
  ! per block (docs/gpu/platforms/INTEL_BATCHED.md section 6).  1: the three uploads of the block end packed into one copy from pinned
  ! memory + scale and nsigma copy in one kernel + the block gather written straight into host memory; 2: + flush gathers and first
  ! flush GEMM of both flavours in one own kernel; 3: + the two second flush GEMMs as one oneMKL gemm_batch; 4: + the second flush
  ! GEMMs as one own rank-k kernel; 5: level 2 with the flush gathers before the scale kernel (scale factors applied on the fly, scale kernel off the critical path).  Level 1 is bitwise equal to the unfused path, levels 2-4 equal up to rounding (own products).
  ! sycl_blkpf (with sycl_blkfuse >= 2): the principal block of the NEXT block is computed by a small kernel right after the flush gathers (from the
  ! factors of the flush that is still queued) and written to host memory, so that the host waits only for that kernel and does the Metropolis
  ! steps of the next block while the two flush GEMMs run.  Rounding-level differences (own sums), consistent G for the Monte Carlo up to 1e-16.
  Logical, Save :: ab_pf = .false., pf_valid = .false.
  Integer, Save :: pf_v1 = 0, pf_dv = 0, pf_b = 0
  Integer(int64), Save :: n_pfhit = 0, n_pfmiss = 0
  Integer, Pointer, Save :: bsnp(:,:) => null(), invp(:,:) => null()
  Integer, Save :: ab_fuse = 0, ab_npk = 0
  Type (c_ptr), Save :: ab_pPk, ab_hpk, ab_hbs, ab_pBsB, ab_pBsCur, pf_pbs   ! two device buffers of the block sites: the prefetch writes the other one
  Complex (Kind=Kind(0.d0)), Pointer, Save :: cbp(:,:) => null(), nsp(:) => null()   ! host-USM views of the packed upload
  Integer, Pointer, Save :: bsp(:,:) => null(), hbsp(:,:) => null()

Contains

!> @brief Declares the settings of this backend's kernels: sycl_obscorr (correlation sums as a SYCL kernel), sycl_asyncblk
!> (asynchronous block path of the submatrix update), sycl_blkfuse (fusion level 0..5), sycl_blkpf (prefetch of the next block).
  Subroutine Sycl_declare_settings()
    Call Accel_declare_flag('sycl_obscorr', OBSCORR_DEFAULT, ACCEL_STABLE)
    Call Accel_declare_flag('sycl_asyncblk', AB_ASYNC_DEFAULT, ACCEL_STABLE)
    Call Accel_declare_number('sycl_blkfuse', AB_FUSE_DEFAULT, 0, 5, ACCEL_STABLE)
    Call Accel_declare_flag('sycl_blkpf', AB_PF_DEFAULT, ACCEL_STABLE)
  End Subroutine Sycl_declare_settings

!> @brief Adds this backend's kernels to the table \p t (after the settings are read): corr if sycl_obscorr, the block path.
  Subroutine Sycl_start(t)
    Type (accel_kernels_t), intent(inout) :: t
    if (Accel_get_log('sycl_obscorr')) then
       t%corr => sb_corr
       t%corr_note = ', sycl_obscorr (SYCL correlation kernel)'
    else
       t%corr_note = ', sycl_obscorr = .false.'
    endif
    t%blk_setup => sb_blk_setup
    t%blk_begin => sb_blk_begin
    t%blk_end => sb_blk_end
    t%blk_drain => ab_drain
    t%blk_report => sb_blk_report
  End Subroutine Sycl_start

  !> corr on the SYCL queue of the OpenMP offload runtime (libalfsb alfsb_corr; ported from fork/intel-batched ee682f09):
  !> device addresses by use_device_addr, the same arguments as hk_corr of alf_hipk_mod
  Subroutine sb_corr(kind_k, k, n, norb, nfl, ns, sq3, wr, wi, ld, g, jc, inv, acc_, acc0_)
    Implicit none
    Integer, intent(in) :: kind_k, k, n, norb, nfl, ld
    Real (Kind=Kind(0.d0)), intent(in) :: ns, sq3, wr, wi
    Complex (Kind=Kind(0.d0)), Target :: g(*), acc_(*), acc0_(*)
    Integer, Target :: jc(*), inv(*)
    Integer (c_int) :: rc
    Type (c_ptr) :: qh
    qh = om_get_queue()
    !$omp target data use_device_addr(g, jc, inv, acc_, acc0_)
    rc = alfsb_corr(qh, int(kind_k,c_int), int(k,c_int), int(n,c_int), int(norb,c_int), int(nfl,c_int), ns, sq3, wr, wi, &
         int(ld,c_int), c_loc(g(1)), c_loc(jc(1)), c_loc(inv(1)), c_loc(acc_(1)), c_loc(acc0_(1)))
    !$omp end target data
    if (rc /= 0) then
       write(error_unit,*) 'gpu_obs: alfsb_corr (sycl_obscorr) failed, rc = ', rc
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  End Subroutine sb_corr

  Subroutine ab_check(rc, what)
    Integer (c_int), intent(in) :: rc
    Character(len=*), intent(in) :: what
    if (rc /= 0) then
       write(error_unit,*) 'gpu_lowrank: asynchronous block path (sycl_asyncblk) failed: ', what
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  end subroutine ab_check

  Function devz(A) result(p)
    Complex (Kind=Kind(0.d0)), Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devz

  Function devi(A) result(p)
    Integer, Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devi

  Function offp(p, nbytes) result(q)
    Type (c_ptr), intent(in) :: p
    Integer (int64), intent(in) :: nbytes
    Type (c_ptr) :: q
    q = transfer(transfer(p, 0_c_intptr_t) + int(nbytes, c_intptr_t), q)
  end function offp

  ! copies on the SYCL queue count through Sync_count (point 'backend, block path'); the gather kernels that write G0(B,B)
  ! straight into pinned host memory are kernels, not copies, and are not counted
  Subroutine ab_up_z(dev, h, n)       ! host -> device copy, queued
    Type (c_ptr), intent(in) :: dev
    Complex (Kind=Kind(0.d0)), Target :: h(*)
    Integer, intent(in) :: n
    call ab_check(alfsb_copy(dev, c_loc(h(1)), 16_c_int64_t*n), 'copy z')
    call Sync_count('backend, block path', SYNC_H2D, 16_int64*n)
  end subroutine ab_up_z

  Subroutine ab_up_i(dev, h, n)
    Type (c_ptr), intent(in) :: dev
    Integer, Target :: h(*)
    Integer, intent(in) :: n
    call ab_check(alfsb_copy(dev, c_loc(h(1)), 4_c_int64_t*n), 'copy i')
    call Sync_count('backend, block path', SYNC_H2D, 4_int64*n)
  end subroutine ab_up_i

  Subroutine ab_drain()               ! every queued block operation done (before any other device work / host read of G_d)
    if (.not. ab_pending) return
    call ab_check(alfsb_wait(), 'wait')
    ab_pending = .false.
  end subroutine ab_drain

!> blk_setup: once, at the first block (after the block buffers are mapped); line = the info line (also when off)
  Logical Function sb_blk_setup(nd_, ndim_, line)
    Integer, intent(in) :: nd_, ndim_
    Character(len=*), intent(out) :: line
    Character(len=64) :: fuse_note
    Integer :: st
    Type (c_ptr) :: qh
    nd = nd_; Ndim = ndim_
    ab_on = Accel_get_log('sycl_asyncblk')
    sb_blk_setup = ab_on
    if (.not. ab_on) then
       line = 'GPU Intel block path (submatrix): sycl_asyncblk = .false. (synchronous OpenMP block path)'
       return
    endif
    qh = om_get_queue()
    if (.not. c_associated(qh)) call ab_check(-1_c_int, 'no SYCL queue from the oneMKL backend')
    if (Debug_is('queue_count', '.true.')) call alfsb_set_count(1_c_int)     ! debug namelist: SYCL submission counters at exit
    st = alfsb_init(qh)
    if (st /= 0) call ab_check(-1_c_int, 'the interop queue is not in-order')
    ab_pG = devz(G_d); ab_pX = devz(X_d); ab_pS = devz(scr_c); ab_pSl = devi(slot_d); ab_pNs = devz(nsigma_d)
    ab_pBs = devi(bsd); ab_pBS2 = devi(bS_d); ab_pCb = devz(cbuf); ab_pGb = devz(gbd)
    ab_ph = alfsb_alloc_host(16_c_int64_t*nd*nd*2)
    if (.not. c_associated(ab_ph)) call ab_check(-1_c_int, 'host USM allocation')
    call c_f_pointer(ab_ph, gbh, [nd, nd, 2])
    ab_fuse = Accel_get_int('sycl_blkfuse')
    fuse_note = ''
    if (ab_fuse >= 2 .and. nd > 64) then
       write(fuse_note,'(A,I0,A)') ' (level ', ab_fuse, ' needs N_delay <= 64: level 1 used)'
       ab_fuse = 1
    endif
    if (ab_fuse > 0) then
       ab_npk = 2*size(cbuf,1) + 3*nd + Ndim/2 + 1
       allocate(pk_d(ab_npk))
       allocate(bsd2(nd,2)); bsd2 = 0
       call Dev_map_lowrank_fuse()
       ab_pPk = devz(pk_d)
       ab_pBsB = devi(bsd2); ab_pBsCur = ab_pBs; pf_pbs = ab_pBs
       ab_hpk = alfsb_alloc_host(16_c_int64_t*ab_npk)
       ab_hbs = alfsb_alloc_host(16_c_int64_t*nd)
       if (.not. c_associated(ab_hpk) .or. .not. c_associated(ab_hbs)) call ab_check(-1_c_int, 'host USM allocation (fuse)')
       call c_f_pointer(ab_hpk, cbp, [size(cbuf,1), 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*2*size(cbuf,1)), nsp, [nd])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + nd)), bsp, [nd, 2])
       call c_f_pointer(ab_hbs, hbsp, [nd, 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + 2*nd)), bsnp, [nd, 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + 3*nd)), invp, [Ndim, 2])
       invp = 0
       cbp = czero_c; nsp = czero_c; bsp = 0; hbsp = 0; bsnp = 0
       ab_pf = Accel_get_log('sycl_blkpf')
       if (ab_fuse < 2) ab_pf = .false.
    endif
    ! active values of the Intel switches (decision Q4b: written to the info file)
    write(line,'(A,I0,A,A,I0,A)') 'GPU Intel block path (submatrix): sycl_asyncblk = .true., sycl_blkfuse = ', ab_fuse, trim(fuse_note), &
         & ', sycl_blkpf = ', merge(1, 0, ab_pf), ' (asynchronous SYCL block path)'
  end Function sb_blk_setup

!> blk_begin (block path on): G0(B,B) of the sites bsd into gb, with the prefetch of the previous block if it hit
  Subroutine sb_blk_begin(nfl, nfm, b, nd_, v1, dv, gb)
    Integer, intent(in) :: nfl, nfm(2), b, nd_, v1, dv
    Complex (Kind=Kind(0.d0)), intent(inout) :: gb(nd_,nd_,2)
    Integer :: fl
    Logical :: pfhit
    if (ab_on .and. ab_fuse > 0) then
       pfhit = .false.
       if (pf_valid) then
          ! prefetched by blk_end_fuse of the previous block: same vertices and sites?
          pfhit = (pf_v1 == v1 .and. pf_dv == dv .and. pf_b == b)
          if (pfhit) pfhit = all(bsnp == bsd)
          pf_valid = .false.
          if (pfhit) then
             call ab_check(alfsb_wait_mark(), 'wait mark')
             n_pfhit = n_pfhit + 1
             ab_pBsCur = pf_pbs
          else
             n_pfmiss = n_pfmiss + 1
          endif
       endif
       if (.not. pfhit) then
          ! fused: pinned staging of the block sites, the gather kernel writes G0(B,B) straight into host memory (no D2H copy)
          hbsp = bsd
          ab_pBsCur = ab_pBs
          call ab_check(alfsb_copy(ab_pBs, ab_hbs, 4_c_int64_t*nd*2), 'copy bs')
          call Sync_count('backend, block path', SYNC_H2D, 4_int64*nd*2)
          call ab_check(alfsb_gather(nfl, nfm(1), nfm(2), Ndim, b, nd, ab_ph, ab_pBs, ab_pG), 'gather')
          ab_pending = .true.
          call ab_drain()
       endif
    elseif (ab_on) then
       call ab_up_i(ab_pBs, bsd, size(bsd))
       call ab_check(alfsb_gather(nfl, nfm(1), nfm(2), Ndim, b, nd, ab_pGb, ab_pBs, ab_pG), 'gather')
       call ab_check(alfsb_copy(ab_ph, ab_pGb, 16_c_int64_t*nd*nd*2), 'copy gbd')
       call Sync_count('backend, block path', SYNC_D2H, 16_int64*nd*nd*2)
       ab_pending = .true.
       call ab_drain()          ! the D2H copy is async: wait before the host reads gbh
    endif
    do fl = 1, nfl
       gb(1:b,1:b,fl) = gbh(1:b,1:b,fl)
    enddo
  end subroutine sb_blk_begin

!> blk_end (block path on): scale G0 with the wrap factors of the block, flush the pending sites of every flavour, upload
!> the fields of the block; fused (sycl_blkfuse >= 1) or not.  The host bookkeeping stays with the caller.
  Subroutine sb_blk_end(t, nfl, nfm, b, nd_, ndim_, v1, dv, vlast, zab_h, jc, S_h, M_h, bidx, vsite, nv, nflg)
    Integer, intent(in) :: t, nfl, nfm(2), b, nd_, ndim_, v1, dv, vlast, nv, nflg
    Complex (Kind=Kind(0.d0)), intent(in) :: zab_h(nd_,2,2), M_h(nd_,nd_,nflg)
    Integer, intent(in) :: jc(nflg), S_h(nd_,nflg), bidx(ndim_,nflg), vsite(nv,nflg)
    Integer :: fl, nf, k, m, kk, vmin, vmax
    if (ab_fuse > 0) then
       call blk_end_fuse(t, nfl, nfm, b, v1, dv, vlast, zab_h, jc, S_h, M_h, bidx, vsite, nv, nflg)
       return
    endif
    ! cbuf: za, zb of every block site (1 if not wrapped), M packed after them; bS_d: pending sites
    do fl = 1, nfl
       nf = nfm(fl)
       k = jc(nf)
       cbuf(1:b,fl) = zab_h(1:b,1,fl)
       cbuf(nd+1:nd+b,fl) = zab_h(1:b,2,fl)
       bS_d(1:nd,fl) = 0
       if (k > 0) then
          bS_d(1:k,fl) = S_h(1:k,nf)
          do m = 1, k
             cbuf(2*nd+(m-1)*k+1:2*nd+m*k,fl) = M_h(1:k,m,nf)
          enddo
          if (k == 1 .and. nd >= 2) then          ! k = 1: flush as k = 2 with a zero row / column (see blk_flush)
             bS_d(2,fl) = S_h(1,nf)
             cbuf(2*nd+1:2*nd+4,fl) = czero_c
             cbuf(2*nd+1,fl) = M_h(1,1,nf)
          endif
       endif
    enddo
    call ab_up_z(ab_pCb, cbuf, size(cbuf)); call ab_up_i(ab_pBS2, bS_d, size(bS_d))
    call ab_check(alfsb_scale(nfl, nfm(1), nfm(2), Ndim, b, nd, size(cbuf,1), ab_pG, ab_pBs, ab_pCb), 'scale')
    do fl = 1, nfl
       nf = nfm(fl)
       k = jc(nf)
       if (k > 0) then
          kk = k
          if (k == 1 .and. nd >= 2) kk = 2
          call ab_flush_dev(nf, fl, kk)
       endif
    enddo
    vmin = min(v1, v1 + dv*(b-1)); vmax = max(v1, v1 + dv*(b-1))
    call ab_up_z(offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1))), nsigma_d(vmin,t), vmax-vmin+1)
    ab_pending = .true.          ! drained by the next blk_begin, or by the flush / sync entry points at the end of the slice
  end subroutine sb_blk_end

!> blk_report: end of run, every queued operation done; the prefetch counts (sycl_blkpf)
  Subroutine sb_blk_report(line)
    Character(len=*), intent(out) :: line
    call ab_drain()
    line = ''
    if (ab_pf) then
       write(line,'(A,I0,A,I0)') 'GPU block prefetch (sycl_blkpf): hits ', n_pfhit, ', misses ', n_pfmiss
    endif
  end subroutine sb_blk_report

!> block end of the fused path (sycl_blkfuse >= 1): same operations as blk_end + ab_flush_dev, packed into 5-6 submissions
  Subroutine blk_end_fuse(t, nfl, nfm, b, blk_v1, blk_dv, blk_nlast, zab_h, jc, S_h, M_h, bidx, vsite, nv, nflg)
    Implicit none
    Integer, intent(in) :: t, nfl, nfm(2), b, blk_v1, blk_dv, blk_nlast, nv, nflg
    Complex (Kind=Kind(0.d0)), intent(in) :: zab_h(nd,2,2), M_h(nd,nd,nflg)
    Integer, intent(in) :: jc(nflg), S_h(nd,nflg), bidx(Ndim,nflg), vsite(nv,nflg)
    Integer :: fl, nf, k, m, vmin, vmax, kk(2), kmax, nsn, ldc, vn, b2, a, v, nfx
    Logical :: pfnow
    Integer (int64) :: sG, sX, sS2
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), cmone = (-1.d0,0.d0)
    Type (c_ptr) :: pbS, pcb, pinv, pf_other
    Logical :: both
    ldc = size(cbuf,1)
    kk = 0
    do fl = 1, nfl
       nf = nfm(fl)
       k = jc(nf)
       cbp(1:b,fl) = zab_h(1:b,1,fl)
       cbp(nd+1:nd+b,fl) = zab_h(1:b,2,fl)
       bsp(1:nd,fl) = 0
       if (k > 0) then
          bsp(1:k,fl) = S_h(1:k,nf)
          do m = 1, k
             cbp(2*nd+(m-1)*k+1:2*nd+m*k,fl) = M_h(1:k,m,nf)
          enddo
          kk(fl) = k
          if (k == 1 .and. nd >= 2) then          ! k = 1: flush as k = 2 with a zero row / column (see blk_flush)
             bsp(2,fl) = S_h(1,nf)
             cbp(2*nd+1:2*nd+4,fl) = czero_c
             cbp(2*nd+1,fl) = M_h(1,1,nf)
             kk(fl) = 2
          endif
       endif
    enddo
    vmin = min(blk_v1, blk_v1 + blk_dv*(b-1)); vmax = max(blk_v1, blk_v1 + blk_dv*(b-1))
    nsn = vmax - vmin + 1
    nsp(1:nsn) = nsigma_d(vmin:vmax,t)
    pbS = offp(ab_pPk, 16_int64*(2*ldc + nd))
    ! prefetch of the next block: vertices vn, vn + dv, ... (same slice) with sites disjoint from this block's
    pfnow = .false.
    pf_other = ab_pBsB
    if (c_associated(ab_pBsCur, ab_pBsB)) pf_other = ab_pBs
    if (ab_pf) then
       vn = blk_v1 + blk_dv*b
       if ((blk_dv > 0 .and. vn <= blk_nlast) .or. (blk_dv < 0 .and. vn >= blk_nlast)) then
          b2 = min(nd, abs(blk_nlast - vn) + 1)
          bsnp = 0
          pfnow = .true.
          do fl = 1, nfl
             nfx = nfm(fl)
             do a = 1, b2
                v = vn + blk_dv*(a-1)
                bsnp(a,fl) = vsite(v,nfx)
                if (bidx(bsnp(a,fl),nfx) /= 0) pfnow = .false.   ! site of the current block: no prefetch
             enddo
          enddo
       endif
    endif
    if (ab_fuse == 5) then
       do fl = 1, nfl
          invp(1:Ndim,fl) = bidx(1:Ndim,nfm(fl))
       enddo
       if (nfl == 1) invp(1:Ndim,2) = 0
    endif
    call ab_check(alfsb_copy(ab_pPk, ab_hpk, 16_c_int64_t*ab_npk), 'copy pack')
    call Sync_count('backend, block path', SYNC_H2D, 16_int64*ab_npk)
    kmax = maxval(kk)
    sG = int(Ndim,int64)*Ndim; sX = int(size(X_d,1),int64)*size(X_d,2); sS2 = int(Ndim,int64)*Ndim
    if (ab_fuse == 5) then
       pinv = offp(ab_pPk, 16_int64*(2*ldc + 3*nd))
       if (kmax > 0) then
          call ab_check(alfsb_flush12r(nfl, nfm(1), nfm(2), kk(1), kk(2), kmax, Ndim, Ndim, nd, ldc, ab_pG, sG, ab_pX, sX, pbS, &
               ab_pPk, ab_pS, sS2, ab_pSl, pinv), 'flush12r')
       endif
       if (pfnow) then
          call ab_check(alfsb_gather2(nfl, nfm(1), nfm(2), kk(1), kk(2), Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
               ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
          pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
          pfnow = .false.
       endif
       call ab_check(alfsb_scale_ns2(nfl, nfm(1), nfm(2), Ndim, b, nd, ldc, ab_pG, ab_pBsCur, ab_pPk, nsn, offp(ab_pPk, 16_int64*2*ldc), &
            offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1))), pinv), 'scale_ns2')
       do fl = 1, nfl
          if (kk(fl) == 0) cycle
          call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk(fl), -1.d0, 0.d0, offp(ab_pX, 16_int64*sX*(nfm(fl)-1)), Ndim, &
               offp(ab_pS, 16_int64*sS2*(fl-1)), Ndim, 1.d0, 0.d0, offp(ab_pG, 16_int64*sG*(nfm(fl)-1)), Ndim), 'gemm2')
       enddo
    else
    call ab_check(alfsb_scale_ns(nfl, nfm(1), nfm(2), Ndim, b, nd, ldc, ab_pG, ab_pBsCur, ab_pPk, nsn, offp(ab_pPk, 16_int64*2*ldc), &
         offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1)))), 'scale_ns')
    if (kmax == 0 .and. pfnow) then
       call ab_check(alfsb_gather2(nfl, nfm(1), nfm(2), 0, 0, Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
            ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
       pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
    endif
    if (kmax > 0) then
       if (ab_fuse >= 2) then
          ! flush gathers + first GEMM (own kernel) of both flavours; S2 of flavour fl in scr_c(:,:,fl), X in X_d(:,:,nf)
          call ab_check(alfsb_flush12(nfl, nfm(1), nfm(2), kk(1), kk(2), kmax, Ndim, Ndim, nd, ldc, ab_pG, sG, ab_pX, sX, pbS, &
               ab_pPk, ab_pS, sS2, ab_pSl), 'flush12')
          if (pfnow) then
             call ab_check(alfsb_gather2(nfl, nfm(1), nfm(2), kk(1), kk(2), Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
                  ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
             pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
             pfnow = .false.
          endif
          both = (nfl == 2 .and. kk(1) > 0 .and. kk(2) > 0 .and. nfm(1) == 1 .and. nfm(2) == 2)
          if (ab_fuse == 4) then
             call ab_check(alfsb_rank2(nfl, nfm(1), nfm(2), kk(1), kk(2), Ndim, ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'rank2')
          elseif (ab_fuse == 3 .and. both) then
             call ab_check(alfsb_gemm_w(1, 2, 0, 1, Ndim, Ndim, kmax, -1.d0, 0.d0, ab_pX, Ndim, sX, ab_pS, Ndim, sS2, 1.d0, 0.d0, &
                  ab_pG, Ndim, sG), 'gemm2 batch')
          else
             do fl = 1, nfl
                if (kk(fl) == 0) cycle
                call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk(fl), -1.d0, 0.d0, offp(ab_pX, 16_int64*sX*(nfm(fl)-1)), Ndim, &
                     offp(ab_pS, 16_int64*sS2*(fl-1)), Ndim, 1.d0, 0.d0, offp(ab_pG, 16_int64*sG*(nfm(fl)-1)), Ndim), 'gemm2')
             enddo
          endif
       else
          do fl = 1, nfl
             if (kk(fl) == 0) cycle
             call ab_flush_dev_pk(nfm(fl), fl, kk(fl), ldc)
          enddo
       endif
    endif
    endif
    ! the host bookkeeping of the flush (pending sites, M, counters) stays with the caller (gpu_lowrank_mod)
    ab_pending = .true.
  end subroutine blk_end_fuse

!> level 1: the unfused flush sequence of one flavour (fgather, GEMM 1, GEMM 2 of oneMKL) on the packed block-end data
  Subroutine ab_flush_dev_pk(nf, fl, kk, ldc)
    Integer, intent(in) :: nf, fl, kk, ldc
    Integer (int64) :: oG, oX, oS2, oC, oB
    oG  = 16_int64*size(G_d,1)*size(G_d,2)*(nf-1)
    oX  = 16_int64*size(X_d,1)*size(X_d,2)*(nf-1)
    oS2 = 16_int64*size(scr_c,1)*size(scr_c,2)
    oC  = 16_int64*(2*nd + int(ldc,int64)*(fl-1))
    oB  = 16_int64*(2*ldc + nd) + 4_int64*nd*(fl-1)
    call ab_check(alfsb_fgather(offp(ab_pG,oG), Ndim, Ndim, offp(ab_pPk,oB), kk, nf, offp(ab_pX,oX), ab_pS, ab_pSl), 'fgather')
    call ab_check(alfsb_gemm(0, 1, Ndim, kk, kk, 1.d0, 0.d0, ab_pS, Ndim, offp(ab_pPk,oC), kk, 0.d0, 0.d0, offp(ab_pS,oS2), Ndim), 'gemm1')
    call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk, -1.d0, 0.d0, offp(ab_pX,oX), Ndim, offp(ab_pS,oS2), Ndim, 1.d0, 0.d0, &
         offp(ab_pG,oG), Ndim), 'gemm2')
  end subroutine ab_flush_dev_pk

!> the device sequence of blk_flush on the SYCL queue: same kernel, same two GEMMs (shapes, ops, scalars, leading dimensions)
  Subroutine ab_flush_dev(nf, fl, kk)
    Integer, intent(in) :: nf, fl, kk
    Integer (int64) :: oG, oX, oS2, oC, oB
    oG  = 16_int64*size(G_d,1)*size(G_d,2)*(nf-1)
    oX  = 16_int64*size(X_d,1)*size(X_d,2)*(nf-1)
    oS2 = 16_int64*size(scr_c,1)*size(scr_c,2)
    oC  = 16_int64*(2*nd + int(size(cbuf,1),int64)*(fl-1))
    oB  = 4_int64*size(bS_d,1)*(fl-1)
    call ab_check(alfsb_fgather(offp(ab_pG,oG), Ndim, Ndim, offp(ab_pBS2,oB), kk, nf, offp(ab_pX,oX), ab_pS, ab_pSl), 'fgather')
    call ab_check(alfsb_gemm(0, 1, Ndim, kk, kk, 1.d0, 0.d0, ab_pS, Ndim, offp(ab_pCb,oC), kk, 0.d0, 0.d0, offp(ab_pS,oS2), Ndim), 'gemm1')
    call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk, -1.d0, 0.d0, offp(ab_pX,oX), Ndim, offp(ab_pS,oS2), Ndim, 1.d0, 0.d0, &
         offp(ab_pG,oG), Ndim), 'gemm2')
  end subroutine ab_flush_dev

!> vxb_init: the native vertex-block kernel on the interop queue of the oneMKL backend
  Integer (c_int) Function sb_vxb_init()
    sb_vxb_init = alf_vxb_init(om_get_queue())
  End Function sb_vxb_init

end module sycl_kernels_mod
