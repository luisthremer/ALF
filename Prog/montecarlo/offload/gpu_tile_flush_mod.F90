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
!> Block update of the Green functions of a walker group, without its decisions: gather the tile of a block, flush the block
!> into the full matrices. OpenMP offload, no vendor library, for N >= 1 walkers and all computed flavours.
!>
!> @details
!> A block is a run of consecutive vertex visits on one time slice. S is the set of the k sites they touch, R all other
!> sites, G0 the Green function at the start of the block. The decision kernel works on k x k matrices only (the algorithm
!> is that of gpu_vxblock_mod): GS = G(S,S), kept exact, and the factors A, B, K, which start at A = B = 1, K = 0.
!>
!>   gather:  C = G0(:,S),  R = G0(S,:),  GS = G0(S,S)
!>   flush:   G(R,R) = G0(R,R) + G0(R,S) K G0(S,R),   G(R,S) = G0(R,S) A,   G(S,R) = B G0(S,R),   G(S,S) = GS
!>
!> A visit changes GS, A, B, K as follows (old values on the right-hand sides; P = its sites, as positions in S):
!>   - wrap G <- E G F (E on the rows P, F on the columns P):  GS <- E GS F,  A <- A F,  B <- E B
!>   - accepted, G <- G - (G(:,P) X) (T (1 - G)(P,:)):  c = GS(:,P) X,  t = T (1 - GS)(P,:),  a = A(:,P) X,  b = T B(P,:);
!>     GS <- GS - c t,  A <- A - a t,  B <- B + c b,  K <- K + a b
!>
!> A walker is untouched only if it has neither a wrap nor an accepted visit in the block: a wrap changes G without any
!> acceptance. The decision kernel says so in active(w).
!>
!> The arrays of tile_work_t must be mapped on the device before the first call (the owner of the device memory does that,
!> not this module), and so must G. Nothing is copied to the host. No model, rule or visit order is known here.
!--------------------------------------------------------------------
#include "omp_capabilities.inc"
Module gpu_tile_flush_mod
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use linalg_mod, only: la_zgemm_batch, la_batch_available, LA_BATCH_SINGLE, LA_BATCH_GROUP, LA_BATCH_HOST
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Private
  Public :: Tile_gather, Tile_flush, Tile_visit_fits

  Integer, parameter :: dp = Kind(0.d0)
  Complex (Kind=dp), parameter :: one = (1.d0,0.d0)

  !> @brief What a walker group needs for the blocks of one time slice.
  !> @details Index order: matrix, computed flavour f = 1..nfe, walker w = 1..nw. Entries beyond k(w,b) are padding: they are
  !> never read, and only C, R and W are written there (zeros, up to kpad(b)). kpad, flav and k are read on the host as well
  !> as on the device (kpad: host only), so their host copies stay valid.
  Type, public :: tile_work_t
     Integer :: n = 0       !< order of the Green function
     Integer :: mb = 0      !< capacity: largest number of sites of a block, leading dimension of GS, A, B, K_RR, R
     Integer :: nfe = 0     !< number of computed flavours
     Integer :: nw = 0      !< number of walkers
     Integer :: nblk = 0    !< number of blocks that sites and k hold (one upload per slice)
     Integer, allocatable :: kpad(:)       !< (nblk), host only: columns of the products of a block, max_w k(w,b) or more
     Integer, allocatable :: flav(:)       !< (nfe): plane of G of a computed flavour, increasing
     Integer, allocatable :: sites(:,:,:)  !< (mb,nw,nblk): the sites S of a block, distinct, own list per walker
     Integer, allocatable :: k(:,:)        !< (nw,nblk): number of sites
     Integer, allocatable :: active(:)     !< (nw): 1 if the block changed G of the walker, else 0 (decision kernel)
     Complex (Kind=dp), allocatable :: GS(:,:,:,:)   !< (mb,mb,nfe,nw): gather writes G0(S,S), the decision kernel G(S,S)
     Complex (Kind=dp), allocatable :: A(:,:,:,:)    !< (mb,mb,nfe,nw): factor of the columns S (decision kernel)
     Complex (Kind=dp), allocatable :: B(:,:,:,:)    !< (mb,mb,nfe,nw): factor of the rows S (decision kernel)
     Complex (Kind=dp), allocatable :: K_RR(:,:,:,:) !< (mb,mb,nfe,nw): the factor K of the other entries (decision kernel)
     Complex (Kind=dp), allocatable :: C(:,:,:,:)    !< (n,mb,nfe,nw): G0(:,S), from gather to flush
     Complex (Kind=dp), allocatable :: R(:,:,:,:)    !< (mb,n,nfe,nw): G0(S,:), from gather to flush
     Complex (Kind=dp), allocatable :: W(:,:,:,:)    !< (n,mb,nfe,nw): C K, scratch of the flush
   Contains
     Procedure :: alloc => tile_alloc
     Procedure :: dealloc => tile_dealloc
  End Type tile_work_t

Contains

  !> @brief Allocates the host side of the storage. The numerical arrays are not initialised.
  Subroutine tile_alloc(this, n, mb, flav, nw, nblk)
    Class (tile_work_t), intent(inout) :: this
    Integer, intent(in) :: n, mb, nw, nblk
    Integer, intent(in) :: flav(:)     !< planes of G of the computed flavours, increasing
    Integer :: nfe, status
    Character (len=256) :: message
    nfe = size(flav)
    If (allocated(this%C)) Call tile_error('storage already allocated')
    If (min(n, mb, nfe, nw, nblk) < 1) Call tile_error('invalid shape')
    If (flav(1) < 1 .or. any(flav(2:) <= flav(:nfe-1))) Call tile_error('flavours are not increasing')
    Allocate (this%kpad(nblk), this%flav(nfe), this%sites(mb,nw,nblk), this%k(nw,nblk), this%active(nw), &
         & this%GS(mb,mb,nfe,nw), this%A(mb,mb,nfe,nw), this%B(mb,mb,nfe,nw), this%K_RR(mb,mb,nfe,nw), &
         & this%C(n,mb,nfe,nw), this%R(mb,n,nfe,nw), this%W(n,mb,nfe,nw), stat=status, errmsg=message)
    If (status /= 0) Call tile_error(message)
    this%n = n; this%mb = mb; this%nfe = nfe; this%nw = nw; this%nblk = nblk
    this%flav = flav
    this%kpad = 0; this%sites = 0; this%k = 0; this%active = 0
  End Subroutine tile_alloc

  !> @brief Releases the host side of the storage (unmap it first).
  Subroutine tile_dealloc(this)
    Class (tile_work_t), intent(inout) :: this
    If (.not. allocated(this%C)) Return
    Deallocate (this%kpad, this%flav, this%sites, this%k, this%active, this%GS, this%A, this%B, this%K_RR, this%C, this%R, this%W)
    this%n = 0; this%mb = 0; this%nfe = 0; this%nw = 0; this%nblk = 0
  End Subroutine tile_dealloc

  !> @brief .true. if one more visit fits into an open block (the capacity rule of gpu_vxb_pass, for one walker).
  !> @details A block of a group ends for all walkers when the visit of one of them does not fit. A visit that does not fit
  !> into an empty block needs a larger mb or the update of single visits.
  Pure Logical Function Tile_visit_fits(mb, sites, new_sites, pending, rank, visits) Result(fits)
    Integer, intent(in) :: mb         !< capacity
    Integer, intent(in) :: sites      !< sites of the open block
    Integer, intent(in) :: new_sites  !< sites of the visit (all flavours) that the block does not have yet
    Integer, intent(in) :: pending    !< sum of the update ranks of the visits in the block
    Integer, intent(in) :: rank       !< update rank of the visit (largest flavour)
    Integer, intent(in) :: visits     !< visits in the block
    fits = sites + new_sites <= mb .and. pending + rank <= mb .and. visits + 1 <= mb
  End Function Tile_visit_fits

  !> @brief Copies GS, C and R of block b out of the Green functions of the group. One launch.
  Subroutine Tile_gather(t, b, G, ldg, nfl)
    Type (tile_work_t), intent(inout) :: t
    Integer, intent(in) :: b                 !< block
    Integer, intent(in) :: ldg, nfl          !< leading dimension and flavours of G
    Complex (Kind=dp), intent(in) :: G(ldg,ldg,nfl*t%nw)
    Call check_block(t, b, ldg, nfl)
    Call k_gather(t%n, t%mb, t%nfe, t%nw, ldg, nfl, t%kpad(b), t%flav, t%sites(1,1,b), t%k(1,b), G, t%GS, t%C, t%R)
  End Subroutine Tile_gather

  !> @brief Applies block b to the Green functions of the group. Three launches, whatever active holds.
  !> @details all_active = .true. is the caller's promise that the block changed every walker; active is not read and the
  !> rank-k product is la_zgemm_batch. With .false. a walker with active(w) = 0 keeps every bit of G. The product is then a
  !> target region: la_zgemm_batch has no mask, and adding a zero product would still turn -0.0 into +0.0.
  !> The mask is device data: with every walker inactive the launches run and change nothing.
  !> The two products round differently; groups that must agree bit for bit use the same all_active and the same kpad(b).
  !> If only some flavours of G are computed (nfe < nfl), the grouped product takes one launch per computed flavour.
  Subroutine Tile_flush(t, b, G, ldg, nfl, all_active)
    Type (tile_work_t), intent(inout) :: t
    Integer, intent(in) :: b                 !< block
    Integer, intent(in) :: ldg, nfl          !< leading dimension and flavours of G
    Complex (Kind=dp), intent(inout) :: G(ldg,ldg,nfl*t%nw)
    Logical, intent(in) :: all_active        !< every walker of the group is active
    Integer :: every
    Call check_block(t, b, ldg, nfl)
    If (all_active .and. any(t%k(:,b) < 1)) Call tile_error('a walker without sites cannot be active')
    every = merge(1, 0, all_active)
    Call k_columns(t%n, t%mb, t%nfe, t%nw, t%kpad(b), every, t%k(1,b), t%active, t%C, t%K_RR, t%W)
    If (all_active) Then
       Call product_all(t%n, t%mb, t%nfe, t%nw, ldg, nfl, t%kpad(b), t%flav, t%W, t%R, G)
    Else
       Call k_product(t%n, t%mb, t%nfe, t%nw, ldg, nfl, t%flav, t%k(1,b), t%active, t%W, t%R, G)
    Endif
    Call k_cross(t%n, t%mb, t%nfe, t%nw, ldg, nfl, t%kpad(b), every, t%flav, t%sites(1,1,b), t%k(1,b), t%active, &
         & t%GS, t%A, t%B, t%C, t%R, G)
  End Subroutine Tile_flush

  Subroutine tile_error(message)
    Character (len=*), intent(in) :: message
    Write (error_unit,'(2A)') 'Block update of a walker group: ', trim(message)
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Subroutine tile_error

  Subroutine check_block(t, b, ldg, nfl)
    Type (tile_work_t), intent(in) :: t
    Integer, intent(in) :: b, ldg, nfl
    If (.not. allocated(t%C)) Call tile_error('storage not allocated')
    If (b < 1 .or. b > t%nblk) Call tile_error('no such block')
    If (ldg < t%n .or. t%flav(t%nfe) > nfl) Call tile_error('G does not fit the storage')
    If (t%kpad(b) < 1 .or. t%kpad(b) > min(t%mb, t%n) .or. any(t%k(:,b) < 0) .or. any(t%k(:,b) > t%kpad(b))) &
         & Call tile_error('number of sites outside the capacity')
  End Subroutine check_block

  !> G(1:n,1:n) += W R for every computed flavour of every walker. W and R hold zeros between k(w) and kp.
  Subroutine product_all(n, mb, nfe, nw, ldg, nfl, kp, flav, W, R, G)
    Integer, intent(in) :: n, mb, nfe, nw, ldg, nfl, kp
    Integer, intent(in) :: flav(nfe)
    Complex (Kind=dp), intent(in) :: W(n,mb,nfe*nw), R(mb,n,nfe*nw)
    Complex (Kind=dp), intent(inout) :: G(ldg,ldg,nfl*nw)
    Integer (int64) :: tile, plane
    Integer :: f, method
    tile = int(n,int64)*mb
    plane = int(ldg,int64)*ldg
    If (nfe == nfl) Then             ! every plane of G: one product for the group
       Call la_zgemm_batch('N', 'N', n, n, kp, one, W, n, tile, R, mb, tile, one, G, ldg, plane, nfe*nw, method)
       Call check_method(method, nfe*nw)
    Else                             ! the planes in between belong to flavours that are not computed
       Do f = 1, nfe
          Call la_zgemm_batch('N', 'N', n, n, kp, one, W(:,:,f:), n, nfe*tile, R(:,:,f:), mb, nfe*tile, one, &
               & G(:,:,flav(f):), ldg, nfl*plane, nw, method)
          Call check_method(method, nw)
       Enddo
    Endif
  End Subroutine product_all

  Subroutine check_method(method, count)
    Integer, intent(in) :: method, count
    Integer :: expected
    expected = merge(LA_BATCH_GROUP, LA_BATCH_HOST, la_batch_available())
    If (count == 1) expected = LA_BATCH_SINGLE
    If (method /= expected) Call tile_error('the grouped matrix product is not available for these arrays')
  End Subroutine check_method

  ! ---------------------------------------------------------------- kernels
  ! Flat loops on a combined construct (KNOWN_ISSUES QCF3), explicit shapes, complex sums in real numbers: a private complex
  ! scalar costs a transfer per launch with amdflang. The sum over a tile index has a fixed order: same bits for any width.

  Subroutine k_gather(n, mb, nfe, nw, ldg, nfl, kp, flav, S, k, G, GS, C, R)
    Integer, intent(in) :: n, mb, nfe, nw, ldg, nfl, kp
    Integer, intent(in) :: flav(nfe), S(mb,nw), k(nw)
    Complex (Kind=dp), intent(in) :: G(ldg,ldg,nfl*nw)
    Complex (Kind=dp), intent(inout) :: GS(mb,mb,nfe,nw), C(n,mb,nfe,nw), R(mb,n,nfe,nw)
    Integer :: w, f, a, i, p
    !$omp target teams distribute parallel do collapse(4) private(p) map(OMP_DEV_ALLOC: flav, S, k, G, GS, C, R) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do a = 1, kp
             Do i = 1, n
                If (a <= k(w)) Then
                   p = flav(f) + (w-1)*nfl
                   C(i,a,f,w) = G(i,S(a,w),p)
                   R(a,i,f,w) = G(S(a,w),i,p)
                   If (i <= k(w)) GS(i,a,f,w) = G(S(i,w),S(a,w),p)
                Else
                   C(i,a,f,w) = cmplx(0.d0, 0.d0, dp)
                   R(a,i,f,w) = cmplx(0.d0, 0.d0, dp)
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine k_gather

  !> W = C K
  Subroutine k_columns(n, mb, nfe, nw, kp, every, k, active, C, K_RR, W)
    Integer, intent(in) :: n, mb, nfe, nw, kp, every
    Integer, intent(in) :: k(nw), active(nw)
    Complex (Kind=dp), intent(in) :: C(n,mb,nfe,nw), K_RR(mb,mb,nfe,nw)
    Complex (Kind=dp), intent(inout) :: W(n,mb,nfe,nw)
    Integer :: iw, f, a, i, l, on
    Real (Kind=dp) :: sr, si
    !$omp target teams distribute parallel do collapse(4) private(l, on, sr, si) map(OMP_DEV_ALLOC: k, active, C, K_RR, W) OMP_TARGET_TL
    Do iw = 1, nw
       Do f = 1, nfe
          Do a = 1, kp
             Do i = 1, n
                on = every
                If (on == 0) on = active(iw)
                sr = 0.d0
                si = 0.d0
                If (on /= 0 .and. a <= k(iw)) Then
                   Do l = 1, k(iw)
                      sr = sr + dble(C(i,l,f,iw))*dble(K_RR(l,a,f,iw)) - aimag(C(i,l,f,iw))*aimag(K_RR(l,a,f,iw))
                      si = si + dble(C(i,l,f,iw))*aimag(K_RR(l,a,f,iw)) + aimag(C(i,l,f,iw))*dble(K_RR(l,a,f,iw))
                   Enddo
                Endif
                W(i,a,f,iw) = cmplx(sr, si, dp)
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine k_columns

  !> G(1:n,1:n) += W R for the active walkers only
  Subroutine k_product(n, mb, nfe, nw, ldg, nfl, flav, k, active, W, R, G)
    Integer, intent(in) :: n, mb, nfe, nw, ldg, nfl
    Integer, intent(in) :: flav(nfe), k(nw), active(nw)
    Complex (Kind=dp), intent(in) :: W(n,mb,nfe,nw), R(mb,n,nfe,nw)
    Complex (Kind=dp), intent(inout) :: G(ldg,ldg,nfl*nw)
    Integer :: iw, f, j, i, l, p
    Real (Kind=dp) :: sr, si
    !$omp target teams distribute parallel do collapse(4) private(l, p, sr, si) map(OMP_DEV_ALLOC: flav, k, active, W, R, G) OMP_TARGET_TL
    Do iw = 1, nw
       Do f = 1, nfe
          Do j = 1, n
             Do i = 1, n
                If (active(iw) /= 0 .and. k(iw) > 0) Then
                   sr = 0.d0
                   si = 0.d0
                   Do l = 1, k(iw)
                      sr = sr + dble(W(i,l,f,iw))*dble(R(l,j,f,iw)) - aimag(W(i,l,f,iw))*aimag(R(l,j,f,iw))
                      si = si + dble(W(i,l,f,iw))*aimag(R(l,j,f,iw)) + aimag(W(i,l,f,iw))*dble(R(l,j,f,iw))
                   Enddo
                   p = flav(f) + (iw-1)*nfl
                   G(i,j,p) = cmplx(dble(G(i,j,p)) + sr, aimag(G(i,j,p)) + si, dp)
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine k_product

  !> G(:,S) = C A and G(S,:) = B R outside of S x S, G(S,S) = GS. C and R hold G0, so no entry read here is written here.
  Subroutine k_cross(n, mb, nfe, nw, ldg, nfl, kp, every, flav, S, k, active, GS, A, B, C, R, G)
    Integer, intent(in) :: n, mb, nfe, nw, ldg, nfl, kp, every
    Integer, intent(in) :: flav(nfe), S(mb,nw), k(nw), active(nw)
    Complex (Kind=dp), intent(in) :: GS(mb,mb,nfe,nw), A(mb,mb,nfe,nw), B(mb,mb,nfe,nw), C(n,mb,nfe,nw), R(mb,n,nfe,nw)
    Complex (Kind=dp), intent(inout) :: G(ldg,ldg,nfl*nw)
    Integer :: w, f, j, i, l, p, on, pos
    Real (Kind=dp) :: cr, ci, rr, ri
    !$omp target teams distribute parallel do collapse(4) private(l, p, on, pos, cr, ci, rr, ri) &
    !$omp& map(OMP_DEV_ALLOC: flav, S, k, active, GS, A, B, C, R, G) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do j = 1, kp
             Do i = 1, n
                on = every
                If (on == 0) on = active(w)
                If (on /= 0 .and. j <= k(w)) Then
                   p = flav(f) + (w-1)*nfl
                   pos = 0
                   Do l = 1, k(w)
                      If (S(l,w) == i) pos = l
                   Enddo
                   If (pos > 0) Then
                      G(i,S(j,w),p) = GS(pos,j,f,w)
                   Else
                      cr = 0.d0
                      ci = 0.d0
                      rr = 0.d0
                      ri = 0.d0
                      Do l = 1, k(w)
                         cr = cr + dble(C(i,l,f,w))*dble(A(l,j,f,w)) - aimag(C(i,l,f,w))*aimag(A(l,j,f,w))
                         ci = ci + dble(C(i,l,f,w))*aimag(A(l,j,f,w)) + aimag(C(i,l,f,w))*dble(A(l,j,f,w))
                         rr = rr + dble(B(j,l,f,w))*dble(R(l,i,f,w)) - aimag(B(j,l,f,w))*aimag(R(l,i,f,w))
                         ri = ri + dble(B(j,l,f,w))*aimag(R(l,i,f,w)) + aimag(B(j,l,f,w))*dble(R(l,i,f,w))
                      Enddo
                      G(i,S(j,w),p) = cmplx(cr, ci, dp)
                      G(S(j,w),i,p) = cmplx(rr, ri, dp)
                   Endif
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine k_cross

End Module gpu_tile_flush_mod
