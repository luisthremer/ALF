! One line of a block of Ker_blocks (dev_hop_mod): X(s,j) <- M X(s,j) for the q sites s of block k (HOP_LEFT) or X(j,s) <- X(j,s) M, in
! place. Every element is read once and the line stays in registers: q is a number at the place of the call, so that the
! compiler unrolls the loops over it. A multiple of 4. HOP_REAL: real matrices.
  Subroutine HOP_LINE(q, w, j, k, d1, d2, sx, nblk, blk, nsite, site, m0, nm, mat, scaled, n, dv, X)
    !$omp declare target
    Integer, intent(in) :: q, w, j, k, d1, d2, sx, nblk, blk(3,nblk), nsite, site(nsite), m0, nm, n
#ifdef HOP_REAL
    Real (dp), intent(in) :: mat(nm)
#else
    Complex (dp), intent(in) :: mat(nm)
#endif
    Logical, intent(in) :: scaled
    Complex (dp), intent(in) :: dv(n,*)
    Complex (dp), intent(inout) :: X(d1,d2,*)
    Real (dp) :: xr(LONGEST), xi(LONGEST), sr(4), si(4), ar, ai
    Integer :: i, l, o, m, e, i0, p
    Complex (dp) :: z
    o = blk(2,k)
    m = blk(3,k)+m0
    p = 1+(w-1)*sx
    Do l = 1, q
#ifdef HOP_LEFT
       z = X(site(o+l),j,p)
#else
       z = X(j,site(o+l),p)
#endif
       xr(l) = real(z,dp)
       xi(l) = aimag(z)
    Enddo
    Do i0 = 0, q-1, 4
       Do i = 1, 4
          sr(i) = 0.d0
          si(i) = 0.d0
       Enddo
       Do l = 1, q
          Do i = 1, 4
#ifdef HOP_LEFT
             e = m+i0+i+(l-1)*q
#else
             e = m+l+(i0+i-1)*q
#endif
#ifdef HOP_REAL
             ar = mat(e)
             sr(i) = sr(i)+ar*xr(l)
             si(i) = si(i)+ar*xi(l)
#else
             ar = real(mat(e),dp)
             ai = aimag(mat(e))
             sr(i) = sr(i)+ar*xr(l)-ai*xi(l)
             si(i) = si(i)+ar*xi(l)+ai*xr(l)
#endif
          Enddo
       Enddo
       Do i = 1, 4
          e = site(o+i0+i)
#ifdef HOP_LEFT
          z = cmplx(sr(i),si(i),dp)
          If (scaled) z = dv(e,w)*z
          X(e,j,p) = z
#else
          X(j,e,p) = cmplx(sr(i),si(i),dp)
#endif
       Enddo
    Enddo
  End Subroutine HOP_LINE
#undef HOP_LINE
#undef HOP_LEFT
#undef HOP_REAL
