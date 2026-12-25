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
!> Decisions of a block of vertex visits on the device: the chain of visits of every walker of a group on its tile, between
!> Tile_gather and Tile_flush of gpu_tile_flush_mod. OpenMP offload, no vendor library, one launch per block.
!>
!> @details
!> A block is a run of consecutive visits on one time slice, S the k sites it touches. The kernel holds GS = G(S,S) exact and
!> builds the factors A, B, K of the flush (algorithm and formulas: header of gpu_tile_flush_mod). For each visit, in the
!> order of the list:
!>   1. wrap before the visit, G <- E G F on the sites P of the operator (slot TILE_BEFORE);
!>   2. if there is a proposal: for every computed flavour M = 1 + (1 - G(P,P)) D, D = exp(Z1 E_m) - 1 on the r non-zero
!>      eigenvalues, its determinant and X = D M**(-1) by elimination with row pivots; then the decision (Rule_visit);
!>   3. if accepted: G <- G - (G(:,P) X) ((1 - G)(P,:)), the same update as Std_accept (upgrade_mod);
!>   4. wrap after the visit, slot TILE_REJECTED or TILE_ACCEPTED.
!> So a visit sees every accepted visit before it.
!>
!> The physics is not written here. The ratio, the weight, the decision and the phase are the procedures of vertex_rules_mod
!> (rule file Libraries/common/vertex_rules.inc). The decision, from the weight to the check of the new phase, is the one
!> sequence Rule_visit (luisthremer/ALF#550). The caller supplies numbers: matrices, exponentials, field factors,
!> bare action ratio, draw. No model, field type or direction of the sweep is known here, only properties: operator size and
!> rank, positions, flavours. A flavour that is not computed takes the ratio of a computed one or its complex conjugate. A
!> model whose bare action or weight reconstruction needs host code between two visits cannot use this kernel
!> (luisthremer/ALF#523).
!>
!> active(w) = 0 only if the block holds neither a wrap nor an accepted visit of the walker: a wrap changes G too.
!> The result of a walker does not depend on the number of walkers of its group, bit for bit.
!>
!> The arrays of tile_visits_t must be mapped on the device by the owner of the device memory (not by this module), as those
!> of tile_work_t. Nothing is copied between host and device here. The kernel cannot stop the run: phase_ok = 0 says that an
!> accepted move left no unit phase, and the caller must stop then (luisthremer/ALF#511, #526).
!>
!> ALF_MUTATE_VISIBLE breaks the chain on purpose (a visit does not see the accepted visits before it), to prove that a
!> test sees it. Only a test build may define it, together with ALF_RULE_TEST_BUILD.
!--------------------------------------------------------------------
#if defined(ALF_MUTATE_VISIBLE) && !defined(ALF_RULE_TEST_BUILD)
#error "ALF_MUTATE_VISIBLE breaks the chain of visits: test builds only"
#endif
#include "omp_capabilities.inc"
Module gpu_tile_mod
  Use, intrinsic :: iso_fortran_env, only: error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use gpu_tile_flush_mod, only: tile_work_t
  Use vertex_rules_mod, only: Rule_flavour_factor, Rule_ratio_product, Rule_ratio_total, Rule_visit
  Implicit none
  Private
  Public :: Tile_decide, Tile_check_visits
  Public :: TILE_NPMAX, TILE_BEFORE, TILE_REJECTED, TILE_ACCEPTED, TILE_NO_WRAP, TILE_DENSE, TILE_DIAGONAL
  Public :: TILE_GAMA_NEW, TILE_GAMA_OLD, TILE_S0, TILE_T0, TILE_DRAW

  Integer, parameter :: dp = Kind(0.d0)
  Integer, parameter :: TILE_NPMAX = 8                                             !< largest operator size and rank
  Integer, parameter :: TILE_BEFORE = 1, TILE_REJECTED = 2, TILE_ACCEPTED = 3      !< third index of E_row, F_col; first of wrap
  Integer, parameter :: TILE_NO_WRAP = 0, TILE_DENSE = 1, TILE_DIAGONAL = 2        !< values of wrap
  Integer, parameter :: TILE_GAMA_NEW = 1, TILE_GAMA_OLD = 2, TILE_S0 = 3, TILE_T0 = 4, TILE_DRAW = 5  !< first index of s

  !> @brief The visits of one time slice for a walker group, and what the device returns for them.
  !> @details Index order: matrix, computed flavour f = 1..nfe, walker w = 1..nw, visit v = 1..nv in the order of the sweep.
  !> A block b is the visits first(b)..last(b), the same for all walkers. The caller fills the input once per slice, before the
  !> first block, on the host and maps it. Padding (beyond the size or the rank) is never read.
  Type, public :: tile_visits_t
     Integer :: np = 0      !< capacity: largest operator size, at most TILE_NPMAX
     Integer :: mb = 0      !< capacity of the tile, that of tile_work_t
     Integer :: nfe = 0     !< number of computed flavours
     Integer :: nfl = 0     !< number of flavours in the product of the ratio
     Integer :: nw = 0      !< number of walkers
     Integer :: nv = 0      !< number of visits
     Integer :: nblk = 0    !< number of blocks
     Integer :: n_sun = 0   !< number of colours, the power of the ratio
     Integer, allocatable :: first(:), last(:)      !< (nblk), host only: visits of a block
     Integer, allocatable :: src(:)                 !< (nfl): computed flavour that gives the ratio of a flavour
     Integer, allocatable :: conj_src(:)            !< (nfl): 1 if it is the complex conjugate, else 0
     Integer, allocatable :: sizes(:,:,:)           !< (nfe,nw,nv): operator size N
     Integer, allocatable :: ranks(:,:,:)           !< (nfe,nw,nv): number of non-zero eigenvalues, the first of P
     Integer, allocatable :: pos(:,:,:,:)           !< (np,nfe,nw,nv): positions of the sites P in the list S of the block
     Integer, allocatable :: wrap(:,:,:,:)          !< (3,nfe,nw,nv): TILE_NO_WRAP, TILE_DENSE or TILE_DIAGONAL
     Integer, allocatable :: proposed(:,:)          !< (nw,nv): 1 if there is a proposal; without one the visit only wraps
     Complex (Kind=dp), allocatable :: E_row(:,:,:,:,:,:)  !< (np,np,3,nfe,nw,nv): factor of the rows P
     Complex (Kind=dp), allocatable :: F_col(:,:,:,:,:,:)  !< (np,np,3,nfe,nw,nv): factor of the columns P
     Complex (Kind=dp), allocatable :: ex(:,:,:,:)  !< (np,nfe,nw,nv): exp(Z1 E_m), m = 1..rank
     Complex (Kind=dp), allocatable :: ea(:,:,:)    !< (nfe,nw,nv): exp(Z1 alpha)
     Real (Kind=dp), allocatable :: s(:,:,:)        !< (5,nw,nv): Gama new, Gama old, S0 ratio, T0 ratio, draw
     Complex (Kind=dp), allocatable :: phase(:)     !< (nw): phase of the walker; in: before the slice, out: now
     Integer, allocatable :: accept(:,:)            !< (nw,nv), out: 1 if the proposal was accepted, else 0
     Complex (Kind=dp), allocatable :: ratio(:,:)   !< (nw,nv), out: ratio of the proposal, field factor included; else 0
     Real (Kind=dp), allocatable :: weight(:,:)     !< (nw,nv), out: acceptance weight; 0 without a proposal
     Integer, allocatable :: phase_ok(:,:)          !< (nw,nv), out: 0 if the accepted move left no unit phase, else 1
     Complex (Kind=dp), allocatable :: phase_after(:,:) !< (nw,nv), out: phase after the visit
     Complex (Kind=dp), allocatable :: X(:,:,:,:)   !< (np,np,nfe,nw), scratch: D M**(-1)
     Complex (Kind=dp), allocatable :: Z(:,:,:,:,:) !< (mb,np,4,nfe,nw), scratch: columns and rows of an accepted update
     Real (Kind=dp), allocatable :: fac(:,:,:)      !< (4,nfe,nw), scratch: determinant and ratio of a flavour
   Contains
     Procedure :: alloc => visits_alloc
     Procedure :: dealloc => visits_dealloc
  End Type tile_visits_t

Contains

  !> @brief Allocates the host side of the visit list. Integer input is zero, the numbers are not initialised.
  Subroutine visits_alloc(this, t, np, nv, src, conj_src, n_sun)
    Class (tile_visits_t), intent(inout) :: this
    Type (tile_work_t), intent(in) :: t       !< the tile storage: capacity, flavours, walkers, blocks
    Integer, intent(in) :: np                 !< largest operator size
    Integer, intent(in) :: nv                 !< visits of a slice
    Integer, intent(in) :: src(:)             !< for each flavour the computed flavour with its ratio
    Integer, intent(in) :: conj_src(:)        !< 1: complex conjugate of that ratio
    Integer, intent(in) :: n_sun
    Integer :: nfl, status
    Character (len=256) :: message
    nfl = size(src)
    If (allocated(this%first)) Call chain_error('storage already allocated')
    If (.not. allocated(t%C)) Call chain_error('the tile storage is not allocated')
    If (np > TILE_NPMAX) Call chain_error('operators on more than 8 sites need another update route (luisthremer/ALF#511)')
    If (min(np, nv, nfl, n_sun) < 1 .or. np > t%mb .or. size(conj_src) /= nfl) Call chain_error('invalid shape')
    If (any(src < 1) .or. any(src > t%nfe) .or. any(conj_src < 0) .or. any(conj_src > 1)) Call chain_error('flavour map')
    Allocate (this%first(t%nblk), this%last(t%nblk), this%src(nfl), this%conj_src(nfl), &
         & this%sizes(t%nfe,t%nw,nv), this%ranks(t%nfe,t%nw,nv), this%pos(np,t%nfe,t%nw,nv), this%wrap(3,t%nfe,t%nw,nv), &
         & this%proposed(t%nw,nv), this%E_row(np,np,3,t%nfe,t%nw,nv), this%F_col(np,np,3,t%nfe,t%nw,nv), &
         & this%ex(np,t%nfe,t%nw,nv), this%ea(t%nfe,t%nw,nv), this%s(5,t%nw,nv), this%phase(t%nw), &
         & this%accept(t%nw,nv), this%phase_ok(t%nw,nv), this%ratio(t%nw,nv), this%weight(t%nw,nv), this%phase_after(t%nw,nv), &
         & this%X(np,np,t%nfe,t%nw), this%Z(t%mb,np,4,t%nfe,t%nw), this%fac(4,t%nfe,t%nw), stat=status, errmsg=message)
    If (status /= 0) Call chain_error(message)
    this%np = np; this%mb = t%mb; this%nfe = t%nfe; this%nfl = nfl; this%nw = t%nw; this%nv = nv; this%nblk = t%nblk
    this%n_sun = n_sun
    this%src = src; this%conj_src = conj_src
    this%first = 0; this%last = 0; this%sizes = 0; this%ranks = 0; this%pos = 0; this%wrap = TILE_NO_WRAP
    this%proposed = 0; this%accept = 0; this%phase_ok = 1
  End Subroutine visits_alloc

  !> @brief Releases the host side of the visit list (unmap it first).
  Subroutine visits_dealloc(this)
    Class (tile_visits_t), intent(inout) :: this
    If (.not. allocated(this%first)) Return
    Deallocate (this%first, this%last, this%src, this%conj_src, this%sizes, this%ranks, this%pos, this%wrap, this%proposed, &
         & this%E_row, this%F_col, this%ex, this%ea, this%s, this%phase, this%accept, this%phase_ok, this%ratio, &
         & this%weight, this%phase_after, this%X, this%Z, this%fac)
    this%np = 0; this%mb = 0; this%nfe = 0; this%nfl = 0; this%nw = 0; this%nv = 0; this%nblk = 0; this%n_sun = 0
  End Subroutine visits_dealloc

  !> @brief Stops if the list of block b does not fit the tile. Host data, before the upload; the kernel does not check.
  Subroutine Tile_check_visits(vs, t, b)
    Type (tile_visits_t), intent(in) :: vs
    Type (tile_work_t), intent(in) :: t
    Integer, intent(in) :: b
    Integer :: v, w, f, m
    Call check_shapes(vs, t, b)
    Do v = vs%first(b), vs%last(b)
       Do w = 1, vs%nw
          Do f = 1, vs%nfe
             m = vs%sizes(f,w,v)
             If (m < 0 .or. m > vs%np .or. vs%ranks(f,w,v) < 0 .or. vs%ranks(f,w,v) > m) Call chain_error('operator size or rank')
             If (any(vs%pos(1:m,f,w,v) < 1) .or. any(vs%pos(1:m,f,w,v) > t%k(w,b))) Call chain_error('site outside the block')
             If (any(vs%wrap(:,f,w,v) < TILE_NO_WRAP) .or. any(vs%wrap(:,f,w,v) > TILE_DIAGONAL)) Call chain_error('kind of wrap')
          Enddo
       Enddo
    Enddo
  End Subroutine Tile_check_visits

  !> @brief Runs the visits of block b on the device, after Tile_gather and before Tile_flush. One launch, no copy.
  !> @details Reads the input of vs and t%GS; writes t%GS, A, B, K_RR, active and the output of vs for the visits of the block.
  !> The blocks of a slice are run in their order: the phase is carried from one to the next on the device.
  Subroutine Tile_decide(t, vs, b)
    Type (tile_work_t), intent(inout) :: t
    Type (tile_visits_t), intent(inout) :: vs
    Integer, intent(in) :: b
    Call check_shapes(vs, t, b)
    Call k_chain(vs%np, vs%mb, vs%nfe, vs%nfl, vs%nw, vs%nv, vs%first(b), vs%last(b), vs%n_sun, t%k(1,b), vs%src, vs%conj_src, &
         & vs%sizes, vs%ranks, vs%pos, vs%wrap, vs%proposed, vs%E_row, vs%F_col, vs%ex, vs%ea, vs%s, vs%phase, vs%accept, &
         & vs%ratio, vs%weight, vs%phase_ok, vs%phase_after, vs%X, vs%Z, vs%fac, t%GS, t%A, t%B, t%K_RR, t%active)
  End Subroutine Tile_decide

  Subroutine chain_error(message)
    Character (len=*), intent(in) :: message
    Write (error_unit,'(2A)') 'Decisions of a block of visits: ', trim(message)
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Subroutine chain_error

  Subroutine check_shapes(vs, t, b)
    Type (tile_visits_t), intent(in) :: vs
    Type (tile_work_t), intent(in) :: t
    Integer, intent(in) :: b
    If (.not. allocated(vs%first) .or. .not. allocated(t%C)) Call chain_error('storage not allocated')
    If (vs%mb /= t%mb .or. vs%nfe /= t%nfe .or. vs%nw /= t%nw .or. vs%nblk /= t%nblk) Call chain_error('list and tile differ')
    If (b < 1 .or. b > vs%nblk) Call chain_error('no such block')
    If (vs%first(b) < 1 .or. vs%last(b) < vs%first(b) .or. vs%last(b) > vs%nv) Call chain_error('visits of the block')
  End Subroutine check_shapes

  ! ---------------------------------------------------------------- kernel
  ! One team per walker. The team runs the visits one after the other; the phases of a visit (rows, columns, columns and rows
  ! of the update, update) are parallel loops over one index, no nested collapse (KNOWN_ISSUES QCF3), no reduction. All arrays
  ! are mapped; only small scalars are private to a team. The wraps after visit v-1 and before visit v share their loops.

  Subroutine k_chain(np, mb, nfe, nfl, nw, nv, v1, v2, n_sun, k, src, conj_src, sizes, ranks, pos, wrap, proposed, E_row, &
       & F_col, ex, ea, s, phase, accept, ratio, weight, phase_ok, phase_after, X, Z, fac, GS, A, B, K_RR, active)
    Integer, intent(in) :: np, mb, nfe, nfl, nw, nv, v1, v2, n_sun
    Integer, intent(in) :: k(nw), src(nfl), conj_src(nfl), sizes(nfe,nw,nv), ranks(nfe,nw,nv), pos(np,nfe,nw,nv)
    Integer, intent(in) :: wrap(3,nfe,nw,nv), proposed(nw,nv)
    Complex (Kind=dp), intent(in) :: E_row(np,np,3,nfe,nw,nv), F_col(np,np,3,nfe,nw,nv), ex(np,nfe,nw,nv), ea(nfe,nw,nv)
    Real (Kind=dp), intent(in) :: s(5,nw,nv)
    Complex (Kind=dp), intent(inout) :: phase(nw), ratio(nw,nv), phase_after(nw,nv), X(np,np,nfe,nw), Z(mb,np,4,nfe,nw)
    Integer, intent(inout) :: accept(nw,nv), phase_ok(nw,nv), active(nw)
    Real (Kind=dp), intent(inout) :: weight(nw,nv), fac(4,nfe,nw)
    Complex (Kind=dp), intent(inout) :: GS(mb,mb,nfe,nw), A(mb,mb,nfe,nw), B(mb,mb,nfe,nw), K_RR(mb,mb,nfe,nw)
    Integer :: w, v, q, f, i, j, m, after, wraps, acc, changed
    Logical :: yes, unit_phase
    Real (Kind=dp) :: ph_re, ph_im, rt_re, rt_im, wt
    !$omp target teams distribute private(v, f, m, after, wraps, acc, changed, yes, unit_phase, ph_re, ph_im, rt_re, rt_im, wt) &
    !$omp& map(OMP_DEV_ALLOC: k, src, conj_src, sizes, ranks, pos, wrap, proposed, E_row, F_col, ex, ea, s, phase, accept, ratio) &
    !$omp& map(OMP_DEV_ALLOC: weight, phase_ok, phase_after, X, Z, fac, GS, A, B, K_RR, active) OMP_TARGET_TL
    Do w = 1, nw
       m = k(w)
       changed = 0
       after = TILE_REJECTED                     ! slot of the wrap after the previous visit
       ph_re = dble(phase(w))
       ph_im = aimag(phase(w))
       !$omp parallel do private(f, i, j)
       Do q = 0, nfe*m*m - 1
          i = 1 + mod(q, m)
          j = 1 + mod(q/m, m)
          f = 1 + q/(m*m)
          A(i,j,f,w) = cmplx(merge(1.d0, 0.d0, i == j), 0.d0, dp)
          B(i,j,f,w) = cmplx(merge(1.d0, 0.d0, i == j), 0.d0, dp)
          K_RR(i,j,f,w) = cmplx(0.d0, 0.d0, dp)
       Enddo
       !$omp end parallel do
       Do v = v1, v2 + 1
          wraps = 0
          Do f = 1, nfe
             If (v > v1) wraps = max(wraps, wrap(after,f,w,v-1))
             If (v <= v2) wraps = max(wraps, wrap(TILE_BEFORE,f,w,v))
          Enddo
          If (wraps /= TILE_NO_WRAP .and. m > 0) Then
             changed = 1
             !$omp parallel do private(f, j)
             Do q = 0, nfe*m - 1                 ! G <- E G: column j of GS and B
                j = 1 + mod(q, m)
                f = 1 + q/m
                If (v > v1) Then
                   Call wrap_column(np, mb, sizes(f,w,v-1), wrap(after,f,w,v-1), pos(1,f,w,v-1), E_row(1,1,after,f,w,v-1), &
                        & GS(1,j,f,w))
                   Call wrap_column(np, mb, sizes(f,w,v-1), wrap(after,f,w,v-1), pos(1,f,w,v-1), E_row(1,1,after,f,w,v-1), &
                        & B(1,j,f,w))
                Endif
                If (v <= v2) Then
                   Call wrap_column(np, mb, sizes(f,w,v), wrap(TILE_BEFORE,f,w,v), pos(1,f,w,v), E_row(1,1,TILE_BEFORE,f,w,v), &
                        & GS(1,j,f,w))
                   Call wrap_column(np, mb, sizes(f,w,v), wrap(TILE_BEFORE,f,w,v), pos(1,f,w,v), E_row(1,1,TILE_BEFORE,f,w,v), &
                        & B(1,j,f,w))
                Endif
             Enddo
             !$omp end parallel do
             !$omp parallel do private(f, i)
             Do q = 0, nfe*m - 1                 ! G <- G F: row i of GS and A
                i = 1 + mod(q, m)
                f = 1 + q/m
                If (v > v1) Then
                   Call wrap_row(np, mb, i, sizes(f,w,v-1), wrap(after,f,w,v-1), pos(1,f,w,v-1), F_col(1,1,after,f,w,v-1), &
                        & GS(1,1,f,w))
                   Call wrap_row(np, mb, i, sizes(f,w,v-1), wrap(after,f,w,v-1), pos(1,f,w,v-1), F_col(1,1,after,f,w,v-1), &
                        & A(1,1,f,w))
                Endif
                If (v <= v2) Then
                   Call wrap_row(np, mb, i, sizes(f,w,v), wrap(TILE_BEFORE,f,w,v), pos(1,f,w,v), F_col(1,1,TILE_BEFORE,f,w,v), &
                        & GS(1,1,f,w))
                   Call wrap_row(np, mb, i, sizes(f,w,v), wrap(TILE_BEFORE,f,w,v), pos(1,f,w,v), F_col(1,1,TILE_BEFORE,f,w,v), &
                        & A(1,1,f,w))
                Endif
             Enddo
             !$omp end parallel do
          Endif
          If (v <= v2) Then
             acc = 0
             rt_re = 0.d0
             rt_im = 0.d0
             wt = 0.d0
             unit_phase = .true.
             If (proposed(w,v) == 1) Then
                Do f = 1, nfe
                   Call visit_determinant(np, mb, ranks(f,w,v), pos(1,f,w,v), ex(1,f,w,v), GS(1,1,f,w), X(1,1,f,w), &
                        & fac(1,f,w), fac(2,f,w))
                Enddo
                Call visit_ratio(nfe, nfl, src, conj_src, n_sun, ea(1,w,v), s(1,w,v), fac(1,1,w), rt_re, rt_im)
                Call Rule_visit(s(TILE_S0,w,v), s(TILE_T0,w,v), s(TILE_DRAW,w,v), rt_re, rt_im, ph_re, ph_im, wt, yes, unit_phase)
                acc = merge(1, 0, yes)
             Endif
             accept(w,v) = acc
             phase_ok(w,v) = merge(1, 0, unit_phase)
             ratio(w,v) = cmplx(rt_re, rt_im, dp)
             weight(w,v) = wt
             phase_after(w,v) = cmplx(ph_re, ph_im, dp)
             after = merge(TILE_ACCEPTED, TILE_REJECTED, acc == 1)
             If (acc == 1 .and. m > 0) Then
                changed = 1
                !$omp parallel do private(f, i)
                Do q = 0, nfe*m - 1
                   i = 1 + mod(q, m)
                   f = 1 + q/m
                   Call update_vectors(np, mb, i, ranks(f,w,v), pos(1,f,w,v), X(1,1,f,w), GS(1,1,f,w), A(1,1,f,w), B(1,1,f,w), &
                        & Z(1,1,1,f,w))
                Enddo
                !$omp end parallel do
                !$omp parallel do private(f, i, j)
                Do q = 0, nfe*m*m - 1
                   i = 1 + mod(q, m)
                   j = 1 + mod(q/m, m)
                   f = 1 + q/(m*m)
                   Call update_entry(np, mb, i, j, ranks(f,w,v), Z(1,1,1,f,w), GS(i,j,f,w), A(i,j,f,w), B(i,j,f,w), K_RR(i,j,f,w))
                Enddo
                !$omp end parallel do
             Endif
          Endif
       Enddo
       phase(w) = cmplx(ph_re, ph_im, dp)
       active(w) = changed
    Enddo
  End Subroutine k_chain

  !> The ratio of a proposal from the determinants of the computed flavours, by the shared rules. Only the choice of the
  !> flavour (or its conjugate) that supplies the ratio of each flavour is made here.
  Pure Subroutine visit_ratio(nfe, nfl, src, conj_src, n_sun, ea, s, fac, rt_re, rt_im)
    !$omp declare target
    Integer, intent(in) :: nfe, nfl, n_sun
    Integer, intent(in) :: src(nfl), conj_src(nfl)
    Complex (Kind=dp), intent(in) :: ea(nfe)
    Real (Kind=dp), intent(in) :: s(5)
    Real (Kind=dp), intent(inout) :: fac(4,nfe)       ! in: determinant (1:2), out: ratio (3:4) of a computed flavour
    Real (Kind=dp), intent(out) :: rt_re, rt_im
    Integer :: f, g
    Real (Kind=dp) :: fl_im
    Do f = 1, nfe
       Call Rule_flavour_factor(fac(1,f), fac(2,f), dble(ea(f)), aimag(ea(f)), fac(3,f), fac(4,f))
    Enddo
    rt_re = 1.d0
    rt_im = 0.d0
    Do g = 1, nfl
       fl_im = fac(4,src(g))
       If (conj_src(g) == 1) fl_im = -fl_im
       Call Rule_ratio_product(fac(3,src(g)), fl_im, rt_re, rt_im)
    Enddo
    Call Rule_ratio_total(n_sun, s(TILE_GAMA_NEW), s(TILE_GAMA_OLD), 1.d0, 0.d0, rt_re, rt_im)
  End Subroutine visit_ratio

  !> x(P) <- E x(P)
  Pure Subroutine wrap_column(np, mb, n, kind_of, P, E, x)
    !$omp declare target
    Integer, intent(in) :: np, mb, n, kind_of
    Integer, intent(in) :: P(np)
    Complex (Kind=dp), intent(in) :: E(np,np)
    Complex (Kind=dp), intent(inout) :: x(mb)
    Integer :: i, l
    Real (Kind=dp) :: yr(TILE_NPMAX), yi(TILE_NPMAX), sr, si
    If (kind_of == TILE_NO_WRAP) Return
    Do i = 1, n
       yr(i) = dble(x(P(i)))
       yi(i) = aimag(x(P(i)))
    Enddo
    Do i = 1, n
       If (kind_of == TILE_DIAGONAL) Then
          sr = dble(E(i,i))*yr(i) - aimag(E(i,i))*yi(i)
          si = dble(E(i,i))*yi(i) + aimag(E(i,i))*yr(i)
       Else
          sr = 0.d0
          si = 0.d0
          Do l = 1, n
             sr = sr + dble(E(i,l))*yr(l) - aimag(E(i,l))*yi(l)
             si = si + dble(E(i,l))*yi(l) + aimag(E(i,l))*yr(l)
          Enddo
       Endif
       x(P(i)) = cmplx(sr, si, dp)
    Enddo
  End Subroutine wrap_column

  !> x(i,P) <- x(i,P) F
  Pure Subroutine wrap_row(np, mb, i, n, kind_of, P, F, x)
    !$omp declare target
    Integer, intent(in) :: np, mb, i, n, kind_of
    Integer, intent(in) :: P(np)
    Complex (Kind=dp), intent(in) :: F(np,np)
    Complex (Kind=dp), intent(inout) :: x(mb,mb)
    Integer :: j, l
    Real (Kind=dp) :: yr(TILE_NPMAX), yi(TILE_NPMAX), sr, si
    If (kind_of == TILE_NO_WRAP) Return
    Do j = 1, n
       yr(j) = dble(x(i,P(j)))
       yi(j) = aimag(x(i,P(j)))
    Enddo
    Do j = 1, n
       If (kind_of == TILE_DIAGONAL) Then
          sr = yr(j)*dble(F(j,j)) - yi(j)*aimag(F(j,j))
          si = yr(j)*aimag(F(j,j)) + yi(j)*dble(F(j,j))
       Else
          sr = 0.d0
          si = 0.d0
          Do l = 1, n
             sr = sr + yr(l)*dble(F(l,j)) - yi(l)*aimag(F(l,j))
             si = si + yr(l)*aimag(F(l,j)) + yi(l)*dble(F(l,j))
          Enddo
       Endif
       x(i,P(j)) = cmplx(sr, si, dp)
    Enddo
  End Subroutine wrap_row

  !> Determinant of M = 1 + (1 - G(P,P)) D and X = D M**(-1), D = diag(ex - 1), by Gauss-Jordan elimination with row pivots.
  !> A singular M gives determinant 0 and X = 0: the visit is rejected. Only a replay can accept it, and then phase_ok is 0.
  Pure Subroutine visit_determinant(np, mb, r, P, ex, G, X, det_re, det_im)
    !$omp declare target
    Integer, intent(in) :: np, mb, r
    Integer, intent(in) :: P(np)
    Complex (Kind=dp), intent(in) :: ex(np), G(mb,mb)
    Complex (Kind=dp), intent(inout) :: X(np,np)
    Real (Kind=dp), intent(out) :: det_re, det_im
    Integer :: c, i, j, p0, row(TILE_NPMAX)
    Real (Kind=dp) :: mr(TILE_NPMAX,TILE_NPMAX), mi(TILE_NPMAX,TILE_NPMAX), d_re, d_im, t_re, t_im, h, u
    det_re = 1.d0
    det_im = 0.d0
    Do j = 1, r
       d_re = dble(ex(j)) - 1.d0
       d_im = aimag(ex(j))
       Do i = 1, r
          mr(i,j) = -(d_re*dble(G(P(i),P(j))) - d_im*aimag(G(P(i),P(j))))
          mi(i,j) = -(d_re*aimag(G(P(i),P(j))) + d_im*dble(G(P(i),P(j))))
       Enddo
       mr(j,j) = dble(ex(j)) + mr(j,j)
       mi(j,j) = aimag(ex(j)) + mi(j,j)
    Enddo
    Do c = 1, r
       p0 = c
       Do i = c + 1, r
          If (abs(mr(i,c)) + abs(mi(i,c)) > abs(mr(p0,c)) + abs(mi(p0,c))) p0 = i
       Enddo
       row(c) = p0
       If (p0 /= c) Then
          Do j = 1, r
             t_re = mr(c,j); mr(c,j) = mr(p0,j); mr(p0,j) = t_re
             t_im = mi(c,j); mi(c,j) = mi(p0,j); mi(p0,j) = t_im
          Enddo
          det_re = -det_re
          det_im = -det_im
       Endif
       d_re = mr(c,c)
       d_im = mi(c,c)
       t_re = det_re*d_re - det_im*d_im
       det_im = det_re*d_im + det_im*d_re
       det_re = t_re
       If (abs(d_re) + abs(d_im) == 0.d0) Then
          Do j = 1, r
             Do i = 1, r
                X(i,j) = cmplx(0.d0, 0.d0, dp)
             Enddo
          Enddo
          Return
       Endif
       If (abs(d_re) >= abs(d_im)) Then          ! 1/pivot by the method of Smith
          h = d_im/d_re
          u = d_re + d_im*h
          d_re = 1.d0/u
          d_im = -h/u
       Else
          h = d_re/d_im
          u = d_re*h + d_im
          d_re = h/u
          d_im = -1.d0/u
       Endif
       mr(c,c) = 1.d0
       mi(c,c) = 0.d0
       Do j = 1, r
          t_re = mr(c,j)*d_re - mi(c,j)*d_im
          mi(c,j) = mr(c,j)*d_im + mi(c,j)*d_re
          mr(c,j) = t_re
       Enddo
       Do i = 1, r
          If (i /= c) Then
             t_re = mr(i,c)
             t_im = mi(i,c)
             mr(i,c) = 0.d0
             mi(i,c) = 0.d0
             Do j = 1, r
                mr(i,j) = mr(i,j) - (t_re*mr(c,j) - t_im*mi(c,j))
                mi(i,j) = mi(i,j) - (t_re*mi(c,j) + t_im*mr(c,j))
             Enddo
          Endif
       Enddo
    Enddo
    Do c = r, 1, -1                              ! the row exchanges, as column exchanges of the inverse
       p0 = row(c)
       If (p0 /= c) Then
          Do i = 1, r
             t_re = mr(i,c); mr(i,c) = mr(i,p0); mr(i,p0) = t_re
             t_im = mi(i,c); mi(i,c) = mi(i,p0); mi(i,p0) = t_im
          Enddo
       Endif
    Enddo
    Do j = 1, r
       Do i = 1, r
          d_re = dble(ex(i)) - 1.d0
          d_im = aimag(ex(i))
          X(i,j) = cmplx(d_re*mr(i,j) - d_im*mi(i,j), d_re*mi(i,j) + d_im*mr(i,j), dp)
       Enddo
    Enddo
  End Subroutine visit_determinant

  !> Entry i of the vectors of an accepted update: Z1 = G(:,P) X, Z2 = (1 - G)(P,:), Z3 = A(:,P) X, Z4 = B(P,:)
  Pure Subroutine update_vectors(np, mb, i, r, P, X, G, A, B, Z)
    !$omp declare target
    Integer, intent(in) :: np, mb, i, r
    Integer, intent(in) :: P(np)
    Complex (Kind=dp), intent(in) :: X(np,np), G(mb,mb), A(mb,mb), B(mb,mb)
    Complex (Kind=dp), intent(inout) :: Z(mb,np,4)
    Integer :: j, l
    Real (Kind=dp) :: gr, gi, ar, ai
    Do j = 1, r
       gr = 0.d0
       gi = 0.d0
       ar = 0.d0
       ai = 0.d0
       Do l = 1, r
          gr = gr + dble(G(i,P(l)))*dble(X(l,j)) - aimag(G(i,P(l)))*aimag(X(l,j))
          gi = gi + dble(G(i,P(l)))*aimag(X(l,j)) + aimag(G(i,P(l)))*dble(X(l,j))
          ar = ar + dble(A(i,P(l)))*dble(X(l,j)) - aimag(A(i,P(l)))*aimag(X(l,j))
          ai = ai + dble(A(i,P(l)))*aimag(X(l,j)) + aimag(A(i,P(l)))*dble(X(l,j))
       Enddo
       Z(i,j,1) = cmplx(gr, gi, dp)
       Z(i,j,2) = cmplx(merge(1.d0, 0.d0, P(j) == i) - dble(G(P(j),i)), -aimag(G(P(j),i)), dp)
       Z(i,j,3) = cmplx(ar, ai, dp)
       Z(i,j,4) = B(P(j),i)
    Enddo
  End Subroutine update_vectors

  !> Entry (i,j) of an accepted update: G -= Z1 Z2, A -= Z3 Z2, B += Z1 Z4, K += Z3 Z4
  Pure Subroutine update_entry(np, mb, i, j, r, Z, g, a, b, k)
    !$omp declare target
    Integer, intent(in) :: np, mb, i, j, r
    Complex (Kind=dp), intent(in) :: Z(mb,np,4)
    Complex (Kind=dp), intent(inout) :: g, a, b, k
    Integer :: l
    Real (Kind=dp) :: g_re, g_im, a_re, a_im, b_re, b_im, k_re, k_im
    g_re = 0.d0; g_im = 0.d0; a_re = 0.d0; a_im = 0.d0
    b_re = 0.d0; b_im = 0.d0; k_re = 0.d0; k_im = 0.d0
    Do l = 1, r
       g_re = g_re + dble(Z(i,l,1))*dble(Z(j,l,2)) - aimag(Z(i,l,1))*aimag(Z(j,l,2))
       g_im = g_im + dble(Z(i,l,1))*aimag(Z(j,l,2)) + aimag(Z(i,l,1))*dble(Z(j,l,2))
       a_re = a_re + dble(Z(i,l,3))*dble(Z(j,l,2)) - aimag(Z(i,l,3))*aimag(Z(j,l,2))
       a_im = a_im + dble(Z(i,l,3))*aimag(Z(j,l,2)) + aimag(Z(i,l,3))*dble(Z(j,l,2))
       b_re = b_re + dble(Z(i,l,1))*dble(Z(j,l,4)) - aimag(Z(i,l,1))*aimag(Z(j,l,4))
       b_im = b_im + dble(Z(i,l,1))*aimag(Z(j,l,4)) + aimag(Z(i,l,1))*dble(Z(j,l,4))
       k_re = k_re + dble(Z(i,l,3))*dble(Z(j,l,4)) - aimag(Z(i,l,3))*aimag(Z(j,l,4))
       k_im = k_im + dble(Z(i,l,3))*aimag(Z(j,l,4)) + aimag(Z(i,l,3))*dble(Z(j,l,4))
    Enddo
#ifndef ALF_MUTATE_VISIBLE
    g = cmplx(dble(g) - g_re, aimag(g) - g_im, dp)
#endif
    a = cmplx(dble(a) - a_re, aimag(a) - a_im, dp)
    b = cmplx(dble(b) + b_re, aimag(b) + b_im, dp)
    k = cmplx(dble(k) + k_re, aimag(k) + k_im, dp)
  End Subroutine update_entry

End Module gpu_tile_mod
