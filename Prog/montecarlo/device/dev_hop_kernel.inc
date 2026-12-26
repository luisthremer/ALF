! The four kernels of Ker_blocks (dev_hop_mod) for blocks of HOP_Q sites. The innermost loop runs over lines that lie next to each
! other in memory. 16 lanes: with 32 the line does not fit the registers of a Max 1550 (2.3 times slower, 2026-12-26).
    case (HOP_Q)
       If (left .and. is_real) then
          !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
          Do w = 1, nw
             Do j = 1, nc
                Do k = b1+1, b1+nb
                   Call line_left_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, scaled, n, dv, X)
                Enddo
             Enddo
          Enddo
       elseif (left) then
          !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
          Do w = 1, nw
             Do j = 1, nc
                Do k = b1+1, b1+nb
                   Call line_left(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, scaled, n, dv, X)
                Enddo
             Enddo
          Enddo
       elseif (is_real) then
          !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
          Do w = 1, nw
             Do k = b1+1, b1+nb
                Do j = 1, nc
                   Call line_right_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, .false., n, dv, X)
                Enddo
             Enddo
          Enddo
       else
          !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
          Do w = 1, nw
             Do k = b1+1, b1+nb
                Do j = 1, nc
                   Call line_right(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, .false., n, dv, X)
                Enddo
             Enddo
          Enddo
       Endif
#undef HOP_Q
