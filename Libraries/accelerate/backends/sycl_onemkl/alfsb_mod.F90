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
!> Fortran interfaces of the SYCL kernels and the oneMKL GEMM of libalfsb.so (linalg_sycl_blk.cpp; GPU=intel).
!>
!> @details
!> Moved unchanged from gpu_lowrank_mod (asynchronous block path) and gpu_obs_mod (alfsb_corr) by ticket #19, so that
!> the vendor interfaces sit in their backend. Interfaces only: no code, no state.
!--------------------------------------------------------------------
Module alfsb_mod
  Use iso_c_binding, only: c_ptr, c_int, c_int64_t, c_double
  Implicit none
  Private
  Public :: alfsb_set_count, alfsb_init, alfsb_alloc_host, alfsb_wait, alfsb_copy, alfsb_gather, alfsb_scale, alfsb_fgather, alfsb_gemm, &
       &    alfsb_scale_ns, alfsb_flush12, alfsb_rank2, alfsb_gather2, alfsb_scale_ns2, alfsb_flush12r, alfsb_wait_mark, &
       &    alfsb_gemm_w, alfsb_corr

  Interface
    Subroutine alfsb_set_count(on) Bind(C, name='alfsb_set_count')
      Import :: c_int
      Integer (c_int), Value :: on
    End Subroutine
    Integer (c_int) Function alfsb_init(q) Bind(C, name='alfsb_init')
      Import :: c_ptr, c_int
      Type (c_ptr), Value :: q
    End Function
    Type (c_ptr) Function alfsb_alloc_host(nbytes) Bind(C, name='alfsb_alloc_host')
      Import :: c_ptr, c_int64_t
      Integer (c_int64_t), Value :: nbytes
    End Function
    Integer (c_int) Function alfsb_wait() Bind(C, name='alfsb_wait')
      Import :: c_int
    End Function
    Integer (c_int) Function alfsb_copy(dst, src, nbytes) Bind(C, name='alfsb_copy')
      Import :: c_ptr, c_int, c_int64_t
      Type (c_ptr), Value :: dst, src
      Integer (c_int64_t), Value :: nbytes
    End Function
    Integer (c_int) Function alfsb_gather(nfl, nfa, nfb, ld, b, nd, gbk, bsk, Gk) Bind(C, name='alfsb_gather')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd
      Type (c_ptr), Value :: gbk, bsk, Gk
    End Function
    Integer (c_int) Function alfsb_scale(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk) Bind(C, name='alfsb_scale')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc
      Type (c_ptr), Value :: Gk, bsk, cbk
    End Function
    Integer (c_int) Function alfsb_fgather(G, ld, nrow, S, k, nf, C, Qt, slot) Bind(C, name='alfsb_fgather')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: ld, nrow, k, nf
      Type (c_ptr), Value :: G, S, C, Qt, slot
    End Function
    Integer (c_int) Function alfsb_gemm(ta, tb, m, n, k, ar, ai, A, lda, B, ldb, br, bi, C, ldc) Bind(C, name='alfsb_gemm')
      Import :: c_ptr, c_int, c_double
      Integer (c_int), Value :: ta, tb, m, n, k, lda, ldb, ldc
      Real (c_double), Value :: ar, ai, br, bi
      Type (c_ptr), Value :: A, B, C
    End Function
    Integer (c_int) Function alfsb_scale_ns(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk, nsn, nsrc, ndst) Bind(C, name='alfsb_scale_ns')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc, nsn
      Type (c_ptr), Value :: Gk, bsk, cbk, nsrc, ndst
    End Function
    Integer (c_int) Function alfsb_flush12(nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc, G, sG, X, sX, bS, cbk, S2, sS2, slot) &
         & Bind(C, name='alfsb_flush12')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, bS, cbk, S2, slot
    End Function
    Integer (c_int) Function alfsb_rank2(nfl, nf1, nf2, kk1, kk2, ld, G, sG, X, sX, S2, sS2) Bind(C, name='alfsb_rank2')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, ld
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, S2
    End Function
    Integer (c_int) Function alfsb_gather2(nfl, nf1, nf2, kk1, kk2, ld, b, nd, gbk, bsd, bsn, G, sG, X, sX, S2, sS2) &
         & Bind(C, name='alfsb_gather2')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, ld, b, nd
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: gbk, bsd, bsn, G, X, S2
    End Function
    Integer (c_int) Function alfsb_scale_ns2(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk, nsn, nsrc, ndst, inv) Bind(C, name='alfsb_scale_ns2')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc, nsn
      Type (c_ptr), Value :: Gk, bsk, cbk, nsrc, ndst, inv
    End Function
    Integer (c_int) Function alfsb_flush12r(nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc, G, sG, X, sX, bS, cbk, S2, sS2, slot, inv) &
         & Bind(C, name='alfsb_flush12r')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, bS, cbk, S2, slot, inv
    End Function
    Integer (c_int) Function alfsb_wait_mark() Bind(C, name='alfsb_wait_mark')
      Import :: c_int
    End Function
    ! batched GEMM of the two second flush GEMMs (sycl_blkfuse = 3): walker/flavour w at base + w*stride
    Integer (c_int) Function alfsb_gemm_w(mode, W, ta, tb, m, n, k, ar, ai, A, lda, sA, B, ldb, sB, br, bi, C, ldc, sC) &
         & Bind(C, name='alfsb_gemm_w')
      Import :: c_ptr, c_int, c_int64_t, c_double
      Integer (c_int), Value :: mode, W, ta, tb, m, n, k, lda, ldb, ldc
      Integer (c_int64_t), Value :: sA, sB, sC
      Real (c_double), Value :: ar, ai, br, bi
      Type (c_ptr), Value :: A, B, C
    End Function
    Integer (c_int) Function alfsb_corr(q, kind, k, n, norb, nfl, ns, sq3, wr, wi, ld, g, jc, inv, acc, acc0) Bind(C, name='alfsb_corr')
      Import :: c_ptr, c_int, c_double
      Type (c_ptr), Value :: q, g, jc, inv, acc, acc0
      Integer (c_int), Value :: kind, k, n, norb, nfl, ld
      Real (c_double), Value :: ns, sq3, wr, wi
    End Function
  End Interface

End Module alfsb_mod
