! The four kernels of Ker_blocks (dev_hop_mod) for blocks of HOP_Q sites. The innermost loop runs over lines that lie next to each
! other in memory. 16 lanes: with 32 the line does not fit the registers of a Max 1550 (2.3 times slower, 2026-12-26). A routine
! for each length: amdflang (23.0) numbers kernels that come from the same line of a file into the same routine differently on the host and
! on the device, and starts the wrong one.
  Subroutine HOP_KERNEL(HOP_ARGS)
    Logical, intent(in) :: left, is_real, scaled
    Integer, intent(in) :: d1, d2, n, nc, nw, sx, b1, nb, nblk, blk(3,nblk), nsite, site(nsite), m0, nrm, ncm
    Real (dp), intent(in) :: rm(nrm)
    Complex (dp), intent(in) :: cm(ncm), dv(n,nw)
    Complex (dp), intent(inout) :: X(d1,d2,1+(nw-1)*sx)
    Integer :: w, j, k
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
  End Subroutine HOP_KERNEL
#undef HOP_Q
#undef HOP_KERNEL
