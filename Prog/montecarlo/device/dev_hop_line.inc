! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! One line of a block of Ker_blocks (dev_hop_mod): X(s,j) <- M X(s,j) for the q sites s of block k (HOP_LEFT) or X(j,s) <- X(j,s) M, in
! place. Every element is read once and the new line stays in registers: q is a number at the place of the call, so that the compiler
! unrolls the loops over it. A multiple of 4. mat: M (HOP_LEFT) or its transpose, so that the numbers needed together lie in one
! piece. HOP_REAL: real matrices. OMP_LINE_PARTS: the old line stays in registers and the new one is made four by four.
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
    Integer :: i, l, o, m, e, p
    Real (dp) :: ar, ai, yr, yi
    Complex (dp) :: z
#ifdef OMP_LINE_PARTS
    Real (dp) :: xr(LONGEST), xi(LONGEST), sr(4), si(4)
    Integer :: i0
#else
    Real (dp) :: sr(LONGEST), si(LONGEST)
#endif
    o = blk(2,k)
    m = blk(3,k)+m0
    p = 1+(w-1)*sx
#ifdef OMP_LINE_PARTS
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
#define LINE_AT(i) i0+i
#define LINE_END 4
#else
#define LINE_AT(i) i
#define LINE_END q
#endif
       Do i = 1, LINE_END
          sr(i) = 0.d0
          si(i) = 0.d0
       Enddo
       Do l = 1, q
#ifdef OMP_LINE_PARTS
          yr = xr(l)
          yi = xi(l)
#else
#ifdef HOP_LEFT
          z = X(site(o+l),j,p)
#else
          z = X(j,site(o+l),p)
#endif
          yr = real(z,dp)
          yi = aimag(z)
#endif
          Do i = 1, LINE_END
             e = m+LINE_AT(i)+(l-1)*q
#ifdef HOP_REAL
             ar = mat(e)
             sr(i) = sr(i)+ar*yr
             si(i) = si(i)+ar*yi
#else
             ar = real(mat(e),dp)
             ai = aimag(mat(e))
             sr(i) = sr(i)+ar*yr-ai*yi
             si(i) = si(i)+ar*yi+ai*yr
#endif
          Enddo
       Enddo
       Do i = 1, LINE_END
          e = site(o+LINE_AT(i))
#ifdef HOP_LEFT
          z = cmplx(sr(i),si(i),dp)
          If (scaled) z = dv(e,w)*z
          X(e,j,p) = z
#else
          X(j,e,p) = cmplx(sr(i),si(i),dp)
#endif
       Enddo
#ifdef OMP_LINE_PARTS
    Enddo
#endif
  End Subroutine HOP_LINE
#undef HOP_LINE
#undef LINE_AT
#undef LINE_END
#undef HOP_LEFT
#undef HOP_REAL
