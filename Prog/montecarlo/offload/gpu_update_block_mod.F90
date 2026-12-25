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
!> The block variant of the slot local_update on a device: all vertex visits of one time slice for a resident walker group.
!>
!> @details
!> The shell proposes the whole slice on the host (visit_mod: Propose_slice). Block_slice sends the proposals in one
!> upload, runs for every block one gather, one chain of decisions (gpu_tile_mod) and one flush (gpu_tile_flush_mod),
!> writes the accepted fields and the phase on the device and returns the decisions in one download. The shell then books
!> them (Commit_slice). Nothing here knows a rule, a model or a lattice.
!>
!> Block_plan decides from properties whether a run can use it (a decision needs no host code between two visits):
!> - the bare action of a vertex depends on no other field of the slice (S0_slice_local, ADR 0010);
!> - operators on at most 8 sites;
!> - the ratio of a flavour that is not computed is that of a computed flavour or its complex conjugate. The model
!>   does not declare this; Block_plan calls its weight_reconstruction with test numbers and compares.
!> The blocks depend on the vertices only, so they are cut once per direction of the sweep. The tables of a direction are
!> sent when the direction changes.
!>
!> The arrays belong to this module: one set for the group that holds the scratch (Dev_resident_begin locks it).
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_update_block_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use gpu_tile_flush_mod, only: tile_work_t, Tile_gather, Tile_flush, Tile_visit_fits
  Use gpu_tile_mod, only: tile_visits_t, Tile_decide, Tile_check_visits, TILE_NPMAX, TILE_BEFORE, TILE_REJECTED, &
       & TILE_ACCEPTED, TILE_NO_WRAP, TILE_DENSE, TILE_DIAGONAL, TILE_GAMA_NEW, TILE_GAMA_OLD, TILE_S0, TILE_T0, TILE_DRAW
  Use device_memory_mod, only: residence, nsigma_d, phase_d, Sync_to_device, Sync_to_device_r, Sync_to_device_i, &
       & Sync_to_host, Sync_to_host_r, Sync_to_host_i, Sync_skipped
  Use resident_layout_mod, only: resident_shape_t, Resident_error, Resident_add, Resident_product
  Use Hamiltonian_main, only: ham, Op_V, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, reconstruction_needed, S0_slice_local
  Use Operator_mod, only: Operator
  Use Fields_mod, only: Fields, Field_Phi, Field_Gama
  Use field_state_mod, only: field_view_t
  Implicit none
  Private
  Public :: Block_plan, Block_setup, Block_finalize, Block_slice, block_on
  Public :: block_slices, block_visits, block_launches

  Integer, parameter :: dp = Kind(0.d0)
  Integer, parameter :: BLOCK_SITES = 32        !< capacity of a block: sites, visits and update columns

  !> The blocks of one direction of the sweep, the same for every slice and walker.
  Type :: cut_t
     Integer :: nblk = 0
     Integer, allocatable :: first(:), last(:), k(:)    ! (nblk)
     Integer, allocatable :: sites(:,:)                 ! (mb,nblk)
     Integer, allocatable :: pos(:,:,:)                 ! (np,nfe,nv)
  End Type cut_t

  Logical, protected :: block_on = .false.    !< the resident groups of this run are updated in blocks
  Integer(int64), protected :: block_slices = 0, block_visits = 0, block_launches = 0

  Type (cut_t) :: cuts(2)                     ! 1: up, 2: down
  Type (tile_work_t) :: tile
  Type (tile_visits_t) :: vis
  Complex (dp), allocatable :: new_field(:,:) ! (nw,nv)
  Integer, allocatable :: vertex(:)           ! (nv)
  Integer, allocatable :: src(:), conj_src(:)
  Integer :: np = 0, mb = 0, nv = 0, loaded = 0

Contains

  !> @brief Decides whether the run is updated in blocks, cuts the blocks and adds their memory to the plan of the group.
  !> @param [out] reason  why not, else empty
  Subroutine Block_plan(s, sigma, reason)
    Type (resident_shape_t), intent(inout) :: s
    Type (Fields), intent(in) :: sigma
    Character (len=*), intent(out) :: reason
    Integer :: n, f, nblk
    Integer(int64) :: z, r, i
    reason = ''
    block_on = .false.
    nv = s%nop
    np = 0
    mb = 0
    Do n = 1, nv
       Do f = 1, N_FL_eff
          np = max(np, Op_V(n,Calc_Fl_map(f))%N)
       Enddo
       mb = max(mb, sites_of(n))
    Enddo
    mb = max(mb, min(BLOCK_SITES, s%n))
    If (nv < 1) reason = 'no vertices'
    If (.not. S0_slice_local) reason = 'the bare action is not declared slice-local (issue #523)'
    If (np > TILE_NPMAX) reason = 'operators on more than 8 sites (issue #511)'
    If (any(Calc_Fl_map(2:N_FL_eff) <= Calc_Fl_map(1:N_FL_eff-1))) reason = 'order of the computed flavours'
    If (reason == '') Call find_partners(sigma, reason)
    If (reason /= '') Return
    Call cut_slice(cuts(1), +1, s%n)
    Call cut_slice(cuts(2), -1, s%n)
    nblk = max(cuts(1)%nblk, cuts(2)%nblk)
    ! bytes of tile_work_t, tile_visits_t and new_field for one walker, in complex, real and integer numbers
    z = Resident_product([4*mb*mb + 3*s%n*mb + np*np + 4*mb*np, s%nfe], 1_int64) &
         & + Resident_product([6*np*np*s%nfe + np*s%nfe + s%nfe + 3, nv], 1_int64) + 1
    r = Resident_product([6, nv], 1_int64) + 4*s%nfe
    i = Resident_product([5*s%nfe + np*s%nfe + 2, nv], 1_int64) + Resident_product([mb + 1, nblk], 1_int64) + 1
    Call Resident_add(s%scratch_bytes, 16*z + 8*r + 4*i)
    Call Resident_add(s%shared_bytes, 4*int(nv + 2*N_FL + s%nfe, int64))
    block_on = .true.
  End Subroutine Block_plan

  !> Number of different sites of vertex n in all computed flavours.
  Integer Function sites_of(n)
    Integer, intent(in) :: n
    Integer :: f, g, j, l
    Logical :: seen
    sites_of = 0
    Do f = 1, N_FL_eff
       Associate (Op => Op_V(n,Calc_Fl_map(f)))
         Do j = 1, Op%N
            seen = .false.
            Do g = 1, f-1
               Do l = 1, Op_V(n,Calc_Fl_map(g))%N
                  If (Op_V(n,Calc_Fl_map(g))%P(l) == Op%P(j)) seen = .true.
               Enddo
            Enddo
            If (.not. seen) sites_of = sites_of + 1
         Enddo
       End Associate
    Enddo
  End Function sites_of

  !> The computed flavour that gives the ratio of each flavour, found by calling the model with test numbers.
  Subroutine find_partners(sigma, reason)
    Type (Fields), intent(in) :: sigma
    Character (len=*), intent(inout) :: reason
    Complex (dp) :: w(N_FL), given(N_FL)
    Integer :: probe, f, g, nf
    Logical :: same, conjugate, first
    If (allocated(src)) Deallocate (src, conj_src)
    Allocate (src(N_FL), conj_src(N_FL))
    src = 0
    conj_src = 0
    Do f = 1, N_FL_eff
       src(Calc_Fl_map(f)) = f
    Enddo
    If (.not. reconstruction_needed) Return
    Do probe = 1, 3
       first = probe == 1
       given = cmplx(0.d0, 0.d0, dp)
       Do f = 1, N_FL_eff
          given(Calc_Fl_map(f)) = cmplx(0.7d0 + 0.31d0*f - 0.17d0*probe, 0.23d0*f + 0.41d0*probe - 0.9d0, dp)
       Enddo
       w = given
       Call ham%weight_reconstruction(sigma, w)
       Do nf = 1, N_FL
          If (any(Calc_Fl_map(1:N_FL_eff) == nf)) Cycle
          Do f = 1, N_FL_eff
             g = Calc_Fl_map(f)
             same = w(nf) == given(g)
             conjugate = w(nf) == conjg(given(g))
             If (first .and. (same .or. conjugate)) Then
                src(nf) = f
                conj_src(nf) = merge(0, 1, same)
             Else If (src(nf) == f .and. .not. merge(same, conjugate, conj_src(nf) == 0)) Then
                src(nf) = 0
             Endif
          Enddo
          If (src(nf) == 0) reason = 'a flavour is not the copy or conjugate of a computed one (issue #523)'
       Enddo
    Enddo
  End Subroutine find_partners

  !> Vertex of visit v.
  Pure Integer Function vertex_of(v, dir)
    Integer, intent(in) :: v, dir
    vertex_of = merge(v, nv + 1 - v, dir == 1)
  End Function vertex_of

  Subroutine cut_slice(c, dir, n_sites)
    Type (cut_t), intent(out) :: c
    Integer, intent(in) :: dir, n_sites
    Integer :: place(n_sites), v, f, j, p, b, k, fresh, rank, pending
    Logical :: fits
    Allocate (c%first(nv), c%last(nv), c%k(nv), c%sites(mb,nv), c%pos(max(np,1),N_FL_eff,nv))
    c%k = 0
    c%sites = 1
    c%pos = 1
    b = 0
    k = 0
    pending = 0
    place = 0
    Do v = 1, nv
       fresh = 0
       rank = 0
       Do f = 1, N_FL_eff
          rank = max(rank, Op_V(vertex_of(v,dir),Calc_Fl_map(f))%N_non_zero)
       Enddo
       Call visit_sites(v, .false.)
       fits = b > 0
       If (fits) fits = Tile_visit_fits(mb, k, fresh, pending, rank, v - c%first(b))
       If (.not. fits) Then
          b = b + 1
          c%first(b) = v
          k = 0
          pending = 0
          place = 0
       Endif
       Call visit_sites(v, .true.)
       pending = pending + rank
       c%last(b) = v
       c%k(b) = k
    Enddo
    c%nblk = b
  Contains
    !> Counts the sites of a visit that the open block lacks, or adds them. A site counted twice (two flavours) only makes
    !> the count too large.
    Subroutine visit_sites(v, add)
      Integer, intent(in) :: v
      Logical, intent(in) :: add
      Do f = 1, N_FL_eff
         Associate (Op => Op_V(vertex_of(v,dir),Calc_Fl_map(f)))
           Do j = 1, Op%N
              p = Op%P(j)
              If (place(p) == 0) Then
                 If (add) Then
                    k = k + 1
                    place(p) = k
                    c%sites(k,b) = p
                 Else
                    fresh = fresh + 1
                 Endif
              Endif
              If (add) c%pos(j,f,v) = place(p)
           Enddo
         End Associate
      Enddo
    End Subroutine visit_sites
  End Subroutine cut_slice

  !> @brief Allocates and maps the work arrays, after the resident arrays (gpu_resident_start).
  Subroutine Block_setup()
    Integer :: nw, nfe
    If (.not. block_on) Return
    nw = residence%shape%width
    nfe = residence%shape%nfe
    Call tile%alloc(residence%shape%n, mb, Calc_Fl_map(1:nfe), nw, max(cuts(1)%nblk, cuts(2)%nblk))
    Call vis%alloc(tile, np, nv, src, conj_src, N_SUN)
    Allocate (new_field(nw,nv), vertex(nv))
    Call zero(tile, vis)
    new_field = cmplx(0.d0, 0.d0, dp)
    vertex = 0
    Call map_all(.true.)
    loaded = 0
    block_slices = 0
    block_visits = 0
    block_launches = 0
  End Subroutine Block_setup

  !> @brief Unmaps and releases the work arrays.
  Subroutine Block_finalize()
    If (.not. block_on) Return
    Call map_all(.false.)
    Call vis%dealloc()
    Call tile%dealloc()
    Deallocate (new_field, vertex)
    block_on = .false.
  End Subroutine Block_finalize

  Subroutine zero(t, v)
    Type (tile_work_t), intent(inout) :: t
    Type (tile_visits_t), intent(inout) :: v
    Complex (dp), parameter :: z0 = (0.d0,0.d0)
    t%GS = z0; t%A = z0; t%B = z0; t%K_RR = z0; t%C = z0; t%R = z0; t%W = z0
    v%E_row = z0; v%F_col = z0; v%ex = z0; v%ea = z0; v%phase = z0; v%ratio = z0; v%phase_after = z0; v%X = z0; v%Z = z0
    v%s = 0.d0; v%weight = 0.d0; v%fac = 0.d0
  End Subroutine zero

  Subroutine map_all(enter)
    Logical, intent(in) :: enter
    Call map_i(enter, size(tile%flav), tile%flav)
    Call map_i(enter, size(tile%sites), tile%sites)
    Call map_i(enter, size(tile%k), tile%k)
    Call map_i(enter, size(tile%active), tile%active)
    Call map_z(enter, size(tile%GS), tile%GS)
    Call map_z(enter, size(tile%A), tile%A)
    Call map_z(enter, size(tile%B), tile%B)
    Call map_z(enter, size(tile%K_RR), tile%K_RR)
    Call map_z(enter, size(tile%C), tile%C)
    Call map_z(enter, size(tile%R), tile%R)
    Call map_z(enter, size(tile%W), tile%W)
    Call map_i(enter, size(vis%src), vis%src)
    Call map_i(enter, size(vis%conj_src), vis%conj_src)
    Call map_i(enter, size(vis%sizes), vis%sizes)
    Call map_i(enter, size(vis%ranks), vis%ranks)
    Call map_i(enter, size(vis%pos), vis%pos)
    Call map_i(enter, size(vis%wrap), vis%wrap)
    Call map_i(enter, size(vis%proposed), vis%proposed)
    Call map_i(enter, size(vis%accept), vis%accept)
    Call map_z(enter, size(vis%E_row), vis%E_row)
    Call map_z(enter, size(vis%F_col), vis%F_col)
    Call map_z(enter, size(vis%ex), vis%ex)
    Call map_z(enter, size(vis%ea), vis%ea)
    Call map_z(enter, size(vis%phase), vis%phase)
    Call map_z(enter, size(vis%ratio), vis%ratio)
    Call map_z(enter, size(vis%phase_after), vis%phase_after)
    Call map_z(enter, size(vis%X), vis%X)
    Call map_z(enter, size(vis%Z), vis%Z)
    Call map_d(enter, size(vis%s), vis%s)
    Call map_d(enter, size(vis%weight), vis%weight)
    Call map_d(enter, size(vis%fac), vis%fac)
    Call map_z(enter, size(new_field), new_field)
    Call map_i(enter, size(vertex), vertex)
  End Subroutine map_all

  ! Explicit shapes: a component of a derived type is never mapped itself.
  Subroutine map_z(enter, m, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    If (enter) Then
       !$omp target enter data map(to: x)
    Else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine map_z

  Subroutine map_d(enter, m, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: m
    Real (dp), intent(inout) :: x(m)
    If (enter) Then
       !$omp target enter data map(to: x)
    Else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine map_d

  Subroutine map_i(enter, m, x)
    Logical, intent(in) :: enter
    Integer, intent(in) :: m
    Integer, intent(inout) :: x(m)
    If (enter) Then
       !$omp target enter data map(to: x)
    Else
       !$omp target exit data map(delete: x)
    Endif
  End Subroutine map_i

  !> Tables of a direction: blocks, positions, sizes, kinds of wrap.
  Subroutine load_direction(dir)
    Integer, intent(in) :: dir
    Integer :: d, b, v, w, f, n
    Logical :: field_first
    d = merge(1, 2, dir == 1)
    If (loaded == d) Return
    tile%k = 0
    tile%kpad = 0
    Do b = 1, cuts(d)%nblk
       vis%first(b) = cuts(d)%first(b)
       vis%last(b) = cuts(d)%last(b)
       tile%k(:,b) = cuts(d)%k(b)
       tile%kpad(b) = max(1, cuts(d)%k(b))
       Do w = 1, tile%nw
          tile%sites(:,w,b) = cuts(d)%sites(:,b)
       Enddo
    Enddo
    field_first = dir == 1
    Do v = 1, nv
       n = vertex_of(v, dir)
       vertex(v) = n
       Do w = 1, tile%nw
          Do f = 1, tile%nfe
             Associate (Op => Op_V(n,Calc_Fl_map(f)))
               vis%sizes(f,w,v) = Op%N
               vis%ranks(f,w,v) = Op%N_non_zero
               vis%pos(:,f,w,v) = cuts(d)%pos(:,f,v)
               If (Op%diag) Then
                  vis%wrap(TILE_BEFORE,f,w,v) = merge(TILE_DIAGONAL, TILE_NO_WRAP, field_first)
                  vis%wrap(TILE_REJECTED:TILE_ACCEPTED,f,w,v) = merge(TILE_NO_WRAP, TILE_DIAGONAL, field_first)
               Else
                  vis%wrap(:,f,w,v) = TILE_DENSE
               Endif
             End Associate
          Enddo
       Enddo
    Enddo
    Do b = 1, cuts(d)%nblk
       Call Tile_check_visits(vis, tile, b)
    Enddo
    Call Sync_to_device_i('resident block tables', size(tile%sites), tile%sites)
    Call Sync_to_device_i('resident block tables', size(tile%k), tile%k)
    Call Sync_to_device_i('resident block tables', size(vis%sizes), vis%sizes)
    Call Sync_to_device_i('resident block tables', size(vis%ranks), vis%ranks)
    Call Sync_to_device_i('resident block tables', size(vis%pos), vis%pos)
    Call Sync_to_device_i('resident block tables', size(vis%wrap), vis%wrap)
    Call Sync_to_device_i('resident block tables', size(vertex), vertex)
    loaded = d
  End Subroutine load_direction

  !> @brief The visits 1..nvisit of slice nt for the group whose first walker has the device place \p first.
  !> @details In: the proposals (the fields of lanes are still the old ones) and the phases. Out: G, fields and phases on the
  !> device, the decisions with their numbers on the host. The host fields and \p phase are left to the caller.
  Subroutine Block_slice(lanes, G, n, nfl, nw, first, nt, dir, nvisit, vert, hs_new, s0, t0, draw, active, phase, &
       & ratio, weight, phase_after, accept)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, first, nt, dir, nvisit
    Integer, intent(in) :: vert(nvisit)
    Complex (dp), intent(inout) :: G(n,n,nfl*nw)
    Complex (dp), intent(in) :: hs_new(nw,nvisit), phase(nw)
    Real (dp), intent(in) :: s0(nw,nvisit), t0(nw,nvisit), draw(nw,nvisit)
    Logical, intent(in) :: active(nw,nvisit)
    Complex (dp), intent(out) :: ratio(nw,nvisit), phase_after(nw,nvisit)
    Real (dp), intent(out) :: weight(nw,nvisit)
    Logical, intent(out) :: accept(nw,nvisit)
    Integer :: b, v, w, f, m, r
    Complex (dp) :: z1, g_loc, old
    If (.not. block_on) Call Resident_error('no block update planned')
    If (nw /= tile%nw .or. nvisit /= nv .or. n /= tile%n) Call Resident_error('shape of the block update')
    Call load_direction(dir)
    If (any(vert /= vertex)) Call Resident_error('order of the block update')
    Do v = 1, nv
       Do w = 1, nw
          vis%proposed(w,v) = merge(1, 0, active(w,v))
          old = lanes(w)%sigma%f(vert(v),nt)
          new_field(w,v) = hs_new(w,v)
          vis%s(TILE_GAMA_NEW,w,v) = Field_Gama(Op_V(vert(v),1)%type, hs_new(w,v))
          vis%s(TILE_GAMA_OLD,w,v) = lanes(w)%sigma%Gama(vert(v),nt)
          vis%s(TILE_S0,w,v) = s0(w,v)
          vis%s(TILE_T0,w,v) = t0(w,v)
          vis%s(TILE_DRAW,w,v) = draw(w,v)
          Do f = 1, vis%nfe
             Associate (Op => Op_V(vert(v),Calc_Fl_map(f)))
               m = Op%N
               r = Op%N_non_zero
               g_loc = Op%g
               If (Op%get_g_t_alloc()) g_loc = Op%g_t(nt)
               z1 = g_loc*(Field_Phi(Op_V(vert(v),1)%type, hs_new(w,v)) - lanes(w)%sigma%Phi(vert(v),nt))
               vis%ex(1:r,f,w,v) = exp(z1*Op%E(1:r))
               vis%ea(f,w,v) = exp(z1*Op%alpha)
               Call wrap_matrices(Op, g_loc, dir, TILE_BEFORE, old, m, vis%E_row(1,1,TILE_BEFORE,f,w,v), &
                    & vis%F_col(1,1,TILE_BEFORE,f,w,v))
               Call wrap_matrices(Op, g_loc, dir, TILE_REJECTED, old, m, vis%E_row(1,1,TILE_REJECTED,f,w,v), &
                    & vis%F_col(1,1,TILE_REJECTED,f,w,v))
               Call wrap_matrices(Op, g_loc, dir, TILE_ACCEPTED, hs_new(w,v), m, vis%E_row(1,1,TILE_ACCEPTED,f,w,v), &
                    & vis%F_col(1,1,TILE_ACCEPTED,f,w,v))
             End Associate
          Enddo
       Enddo
    Enddo
    vis%phase = phase
    Call Sync_to_device_i('resident block proposals', size(vis%proposed), vis%proposed)
    Call Sync_to_device_r('resident block proposals', size(vis%s), vis%s)
    Call Sync_to_device('resident block proposals', size(vis%ex), vis%ex)
    Call Sync_to_device('resident block proposals', size(vis%ea), vis%ea)
    Call Sync_to_device('resident block proposals', size(vis%E_row), vis%E_row)
    Call Sync_to_device('resident block proposals', size(vis%F_col), vis%F_col)
    Call Sync_to_device('resident block proposals', size(new_field), new_field)
    Call Sync_to_device('resident block proposals', size(vis%phase), vis%phase)
    Do b = 1, cuts(loaded)%nblk
       Call Tile_gather(tile, b, G, n, nfl)
       Call Tile_decide(tile, vis, b)
       Call Tile_flush(tile, b, G, n, nfl, .true.)       ! every visit wraps, so a block changes G of every walker
       block_launches = block_launches + 5
    Enddo
    Call k_commit(nw, nv, nfl, first, nt, residence%shape%nop, residence%shape%ltrot, residence%shape%owners, vertex, &
         & vis%accept, new_field, vis%phase, nsigma_d, phase_d)
    Call Sync_to_host_i('resident block decisions', size(vis%accept), vis%accept)
    Call Sync_to_host('resident block decisions', size(vis%ratio), vis%ratio)
    Call Sync_to_host_r('resident block decisions', size(vis%weight), vis%weight)
    Call Sync_to_host('resident block decisions', size(vis%phase_after), vis%phase_after)
    If (Sync_skipped() /= 0) Call Resident_error('missing transfer')
    accept = vis%accept == 1
    ratio = vis%ratio
    weight = vis%weight
    phase_after = vis%phase_after
    phase_d(nfl+1,first:first+nw-1) = phase_after(:,nv)
    block_slices = block_slices + 1
    block_visits = block_visits + nv
    block_launches = block_launches + 1
  End Subroutine Block_slice

  !> G <- E G F of Op_Wrapup (dir > 0) or Op_Wrapdo. The field enters before the visit on the way up, after it on the way
  !> down; the other wrap is the change of basis alone (nothing for a diagonal operator).
  Subroutine wrap_matrices(Op, g_loc, dir, slot, field, m, E, F)
    Type (Operator), intent(in) :: Op
    Integer, intent(in) :: dir, slot, m
    Complex (dp), intent(in) :: g_loc, field
    Complex (dp), intent(inout) :: E(np,np), F(np,np)
    Complex (dp) :: up(m), down(m)
    Integer :: j, l
    Logical :: with_field
    with_field = (dir > 0) .eqv. (slot == TILE_BEFORE)
    If (Op%diag .and. .not. with_field) Return
    If (with_field) Then
       up = exp(Field_Phi(Op%type,field)*g_loc*Op%E(1:m))
       down = exp(-Field_Phi(Op%type,field)*g_loc*Op%E(1:m))
    Endif
    If (Op%diag) Then
       Do j = 1, m
          E(j,j) = merge(up(j), down(j), dir > 0)
          F(j,j) = merge(down(j), up(j), dir > 0)
       Enddo
       Return
    Endif
    Do l = 1, m
       Do j = 1, m
          If (dir > 0 .and. with_field) Then
             E(j,l) = up(j)*conjg(Op%U(l,j))
             F(j,l) = Op%U(j,l)*down(l)
          Else If (dir > 0) Then
             E(j,l) = Op%U(j,l)
             F(j,l) = conjg(Op%U(l,j))
          Else If (with_field) Then
             E(j,l) = Op%U(j,l)*down(l)
             F(j,l) = up(j)*conjg(Op%U(l,j))
          Else
             E(j,l) = conjg(Op%U(l,j))
             F(j,l) = Op%U(j,l)
          Endif
       Enddo
    Enddo
  End Subroutine wrap_matrices

  !> The accepted fields and the phases of the group on the device, for the stabilisation and the next slice.
  Subroutine k_commit(nw, nv, nfl, first, nt, nop, lt, owners, vert, accept, new, phase, sigma, phases)
    Integer, intent(in) :: nw, nv, nfl, first, nt, nop, lt, owners
    Integer, intent(in) :: vert(nv), accept(nw,nv)
    Complex (dp), intent(in) :: new(nw,nv), phase(nw)
    Complex (dp), intent(inout) :: sigma(nop,lt*owners), phases(nfl+1,owners)
    Integer :: v, w
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: vert, accept, new, phase, sigma, phases) OMP_TARGET_TL
    Do v = 1, nv
       Do w = 1, nw
          If (accept(w,v) == 1) sigma(vert(v),nt+(first+w-2)*lt) = new(w,v)
          If (v == 1) phases(nfl+1,first+w-1) = phase(w)
       Enddo
    Enddo
  End Subroutine k_commit

End Module gpu_update_block_mod
#endif
