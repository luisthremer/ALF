! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! The kernels of Ker_blocks (dev_hop_mod) for blocks of HOP_Q sites. The lines that a team works on use the same matrix and lie next to
! each other in memory: if all blocks share a matrix, the products from the left run over the blocks first, else every team has a block of
! its own. 16 lanes: with 32 the line does not fit the registers of a Max 1550. A routine for each length: amdflang (23.0) numbers
! kernels that come from the same line of a file into the same routine differently on the host and on the device, and starts the wrong one.
  Subroutine HOP_KERNEL(HOP_ARGS)
    Logical, intent(in) :: left, is_real, one, scaled
    Integer, intent(in) :: d1, d2, n, nc, nw, sx, b1, nb, nblk, blk(3,nblk), nsite, site(nsite), m0, nrm, ncm
    Real (dp), intent(in) :: rm(nrm)
    Complex (dp), intent(in) :: cm(ncm), dv(n,nw)
    Complex (dp), intent(inout) :: X(d1,d2,1+(nw-1)*sx)
    Integer :: w, j, k, j0
    If (left .and. one .and. is_real) then
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
       Do w = 1, nw
          Do j = 1, nc
             Do k = b1+1, b1+nb
                Call line_left_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, scaled, n, dv, X)
             Enddo
          Enddo
       Enddo
    elseif (left .and. one) then
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
       Do w = 1, nw
          Do j = 1, nc
             Do k = b1+1, b1+nb
                Call line_left(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, scaled, n, dv, X)
             Enddo
          Enddo
       Enddo
    elseif (left .and. is_real) then
#ifdef OMP_TEAM_LINES
       !$omp target teams distribute collapse(3) num_teams(nw*nb*((nc+OMP_TEAM_LINES-1)/OMP_TEAM_LINES)) thread_limit(OMP_TEAM_LINES) &
       !$omp& map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j0 = 0, nc-1, OMP_TEAM_LINES
                !$omp parallel do simd simdlen(16)
                Do j = j0+1, min(j0+OMP_TEAM_LINES,nc)
                   Call line_left_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, scaled, n, dv, X)
                Enddo
             Enddo
          Enddo
       Enddo
#else
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j = 1, nc
                Call line_left_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, scaled, n, dv, X)
             Enddo
          Enddo
       Enddo
#endif
    elseif (left) then
#ifdef OMP_TEAM_LINES
       !$omp target teams distribute collapse(3) num_teams(nw*nb*((nc+OMP_TEAM_LINES-1)/OMP_TEAM_LINES)) thread_limit(OMP_TEAM_LINES) &
       !$omp& map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j0 = 0, nc-1, OMP_TEAM_LINES
                !$omp parallel do simd simdlen(16)
                Do j = j0+1, min(j0+OMP_TEAM_LINES,nc)
                   Call line_left(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, scaled, n, dv, X)
                Enddo
             Enddo
          Enddo
       Enddo
#else
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j = 1, nc
                Call line_left(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, scaled, n, dv, X)
             Enddo
          Enddo
       Enddo
#endif
    elseif (is_real) then
#ifdef OMP_TEAM_LINES
       !$omp target teams distribute collapse(3) num_teams(nw*nb*((nc+OMP_TEAM_LINES-1)/OMP_TEAM_LINES)) thread_limit(OMP_TEAM_LINES) &
       !$omp& map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j0 = 0, nc-1, OMP_TEAM_LINES
                !$omp parallel do simd simdlen(16)
                Do j = j0+1, min(j0+OMP_TEAM_LINES,nc)
                   Call line_right_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, .false., n, dv, X)
                Enddo
             Enddo
          Enddo
       Enddo
#else
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,rm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j = 1, nc
                Call line_right_real(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nrm, rm, .false., n, dv, X)
             Enddo
          Enddo
       Enddo
#endif
    else
#ifdef OMP_TEAM_LINES
       !$omp target teams distribute collapse(3) num_teams(nw*nb*((nc+OMP_TEAM_LINES-1)/OMP_TEAM_LINES)) thread_limit(OMP_TEAM_LINES) &
       !$omp& map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j0 = 0, nc-1, OMP_TEAM_LINES
                !$omp parallel do simd simdlen(16)
                Do j = j0+1, min(j0+OMP_TEAM_LINES,nc)
                   Call line_right(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, .false., n, dv, X)
                Enddo
             Enddo
          Enddo
       Enddo
#else
       !$omp target teams distribute parallel do simd simdlen(16) collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: blk,site,cm,dv,X)
       Do w = 1, nw
          Do k = b1+1, b1+nb
             Do j = 1, nc
                Call line_right(HOP_Q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, ncm, cm, .false., n, dv, X)
             Enddo
          Enddo
       Enddo
#endif
    Endif
  End Subroutine HOP_KERNEL
#undef HOP_Q
#undef HOP_KERNEL
