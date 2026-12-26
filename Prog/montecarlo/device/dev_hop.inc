! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! One tile of Ker_lines (dev_hop_mod): the rows r+1..r+4 of a block times 4 lines, HOP_LEFT for blocks of rows, HOP_REAL for real
! matrices. At the border it repeats the last row or column and does not write it twice. A routine per tile: amdflang gives wrong
! values for private arrays of a target region, local arrays of a routine are right (test 2026-12-26, version 23.0).
  Subroutine HOP_TILE(scaled, d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile, nblk, blk, nsite, site, m0, nm, mat, dv, X, Y)
    !$omp declare target
    Logical, intent(in) :: scaled
    Integer, intent(in) :: d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile(3,ntile), nblk, blk(3,nblk), nsite, site(nsite), m0, nm
#ifdef HOP_REAL
    Real (dp), intent(in) :: mat(nm)
#else
    Complex (dp), intent(in) :: mat(nm)
#endif
    Complex (dp), intent(in) :: X(d1,d2,1+(nw-1)*sx), dv(n,nw)
    Complex (dp), intent(inout) :: Y(d1,d2,1+(nw-1)*sy)
    Integer :: i, j, l, q, o, m, r, e
    Real (dp) :: sr(B,B), si(B,B), xr(B), xi(B), ar, ai
    Complex (dp) :: f
    q = blk(1,tile(1,k))
    o = blk(2,tile(1,k))
    r = tile(2,k)
    m = blk(3,tile(1,k))+m0
    Do j = 1, B
       Do i = 1, B
          sr(i,j) = 0.d0
          si(i,j) = 0.d0
       Enddo
    Enddo
    Do l = 1, q
       e = site(o+l)
       Do j = 1, B
#ifdef HOP_LEFT
          xr(j) = real(X(e,min(j0+j,nc),1+(w-1)*sx),dp)
          xi(j) = aimag(X(e,min(j0+j,nc),1+(w-1)*sx))
#else
          xr(j) = real(X(min(j0+j,nc),e,1+(w-1)*sx),dp)
          xi(j) = aimag(X(min(j0+j,nc),e,1+(w-1)*sx))
#endif
       Enddo
       Do i = 1, B
#ifdef HOP_LEFT
          e = m+min(r+i,q)+(l-1)*q
#else
          e = m+l+(min(r+i,q)-1)*q
#endif
#ifdef HOP_REAL
          ar = mat(e)
          Do j = 1, B
             sr(i,j) = sr(i,j)+ar*xr(j)
             si(i,j) = si(i,j)+ar*xi(j)
          Enddo
#else
          ar = real(mat(e),dp)
          ai = aimag(mat(e))
          Do j = 1, B
             sr(i,j) = sr(i,j)+ar*xr(j)-ai*xi(j)
             si(i,j) = si(i,j)+ar*xi(j)+ai*xr(j)
          Enddo
#endif
       Enddo
    Enddo
    Do i = 1, tile(3,k)
       e = site(o+r+i)
#ifdef HOP_LEFT
       f = 1.d0
       If (scaled) f = dv(e,w)
#endif
       Do j = 1, min(B,nc-j0)
#ifdef HOP_LEFT
          Y(e,j0+j,1+(w-1)*sy) = f*cmplx(sr(i,j),si(i,j),dp)
#else
          Y(j0+j,e,1+(w-1)*sy) = cmplx(sr(i,j),si(i,j),dp)
#endif
       Enddo
    Enddo
  End Subroutine HOP_TILE
#undef HOP_TILE
#undef HOP_LEFT
#undef HOP_REAL
