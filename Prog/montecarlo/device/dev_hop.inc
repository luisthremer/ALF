! The loop nest of Ker_lines (dev_hop_mod): HOP_LEFT for blocks of rows, HOP_REAL for real matrices. An iteration makes 4 x 4 elements
! of the result; at the border it repeats the last row or column and does not write it twice.
       !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: tile,blk,site,rm,cm,dv,X,Y) &
       !$omp& private(i,j,l,q,o,m,r,e,sr,si,xr,xi,ar,ai,f)
       Do w = 1, nw
          Do j0 = 0, nc-1, B
             Do k = t1+1, t1+nt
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
                      ar = rm(e)
                      Do j = 1, B
                         sr(i,j) = sr(i,j)+ar*xr(j)
                         si(i,j) = si(i,j)+ar*xi(j)
                      Enddo
#else
                      ar = real(cm(e),dp)
                      ai = aimag(cm(e))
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
             Enddo
          Enddo
       Enddo
#undef HOP_LEFT
#undef HOP_REAL
