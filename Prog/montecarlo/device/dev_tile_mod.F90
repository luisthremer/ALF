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
!> @brief
!> The block update of a time slice on the device, for every kind of vertex.
!> @details
!> The visits of a slice are cut twice, once for each direction (Dev_tile_setup):
!> - a run is a row of visits whose vertex matrices commute, because they are diagonal or share no site. All wraps of a run are
!>   made at once: before its first decision on the way up (old fields), behind the last one on the way down (new fields);
!> - a panel is a part of a run that touches at most SITES sites. Its decisions need only the tile T = G(S,S) of these sites.
!> The accepted changes of a panel become one pending low-rank update, G = G0 - U W; G0 itself is touched only when the pending
!> columns reach the limit and at the end of a run.
!> The decisions of a panel are made on the device (Dev_block) if the bare action of a vertex does not see the other fields of the
!> slice, which the model declares (S0_slice_local), and the ratios of the flavours that are not computed follow from a computed one
!> (equal or conjugate, found by a test at the start). Otherwise the tile comes to the host once per panel and the shell runs its
!> usual visits on it, with any procedure of the model (Dev_tile_visit, _ratio, _accept).
#ifdef ALF_GPU
#if defined(ALF_MUTATE_ORDER) && !defined(ALF_RULE_TEST_BUILD)
#error "ALF_MUTATE_ORDER breaks the order of the visits: test builds only"
#endif
#ifdef ALF_MUTATE_ORDER
#define FROM_TO c%last(ip), c%first(ip), -dir
#else
#define FROM_TO c%first(ip), c%last(ip), dir
#endif
Module dev_tile_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use Hamiltonian_main, only: Op_V, S0_slice_local, N_SUN, ham
  Use QMC_runtime_var, only: get_Nt_sequential_start, get_Nt_sequential_end, get_Sequential_MALA
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Fields, Field_Phi, Field_Gama
  Use model_turn_mod, only: Model_enter, Model_leave
  Use vertex_rules_mod, only: Rule_flavour_factor
  Use dev_group_mod, only: dev_group_t, dev_tile_t, model, Dev_begin, Dev_end, Dev_error, Dev_find, Dev_map_z, Dev_map_d, Dev_map_i, &
       &                   Dev_put_z, Dev_get_z, Dev_put_d, Dev_get_d, Dev_put_i, Dev_get_i, Dev_slice_fields, Dev_vertices, &
       &                   Dev_vertex_left, Dev_vertex_right, Dev_site_factors, Dev_stage, AT_NONE, AT_PROPOSE, AT_WRAP, AT_TILE, AT_CHAIN, AT_APPEND, AT_FLUSH
  Use dev_stack_mod, only: Dev_gemm
  Use dev_tile_kernels_mod, only: IN_ACTIVE, IN_DPHI, IN_DRAW, IN_GAMA, IN_PHI, IN_S0, IN_T0, Ker_tile_chain, Ker_tile_clear, Ker_tile_cols, &
       &                   Ker_tile_delta, Ker_tile_fields, Ker_tile_gather, Ker_tile_pending, Ker_tile_pivot, Ker_tile_put, &
       &                   Ker_wrap_diagonal, N_IN, N_MV, N_OUT, OUT_ACCEPT, OUT_PHASE, OUT_RATIO, OUT_WEIGHT, Q_SMALL, SMALL_PIVOT, &
       &                   Tile_accept_host, Tile_begin_host, Tile_pivot_host, Tile_ratio_host
  Implicit none
  Private
  Public :: Dev_tile_setup, Dev_tile_free, Dev_tile_group_free, Dev_block, Dev_block_ready, Dev_tile_host_why
  Public :: Dev_wrap_row, Dev_tile_visit, Dev_tile_ratio, Dev_tile_accept, Dev_tile_close

  Integer, parameter :: dp = kind(0.d0)
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)
  Integer, parameter :: SITES = 64                 !< sites of a tile
  Integer, parameter :: COLS = 192                 !< largest number of pending columns before G0 is touched

  !> the cut of the visits for one direction; first and last are in the order of the visits
  Type :: cut_t
     Integer :: np = 0, nr = 0
     Integer, allocatable :: pan(:)                          !< (n) panel of vertex n, 0: not visited in blocks
     Integer, allocatable :: first(:), last(:), run(:)       !< (panel)
     Integer, allocatable :: rfirst(:), rlast(:)             !< (run)
     Logical, allocatable :: onsite(:)                       !< (run) all vertices diagonal, no site twice
     Integer, allocatable :: ns(:,:), st(:,:,:), tp(:)       !< (fe,panel), (s,fe,panel), place in the tile of every site of model%sites
  End Type cut_t
  Type (cut_t), target :: cuts(2)                  !< 1 up, 2 down
  Logical :: ready = .false., chain_ok = .false.
  Integer :: smax = SITES, limit = COLS
  Integer, allocatable :: src(:)                   !< Ker_tile_chain

Contains

  ! ---- set-up -------------------------------------------------------------------------------------------------------------------
  Subroutine Dev_tile_setup(sigma)
    Type (Fields), intent(in) :: sigma
    Integer :: k
    If (ready) Return
    smax = max(SITES, model%qmax)
    limit = min(COLS, max(SITES, model%n/8))
    Do k = 1, 2
       Call cut(cuts(k), merge(+1, -1, k == 1))
       Call Dev_map_i(.true., size(cuts(k)%ns,kind=int64), cuts(k)%ns)
       Call Dev_map_i(.true., size(cuts(k)%st,kind=int64), cuts(k)%st)
       Call Dev_map_i(.true., size(cuts(k)%tp,kind=int64), cuts(k)%tp)
    Enddo
    Allocate (src(model%nfl))
    chain_ok = S0_slice_local .and. model%qmax <= Q_SMALL .and. model%nfe <= 8 .and. model%nop > 0
    If (chain_ok) chain_ok = flavours_known(sigma)
    If (.not. chain_ok) src = 0
    Call Dev_map_i(.true., size(src,kind=int64), src)
    ready = .true.
  End Subroutine Dev_tile_setup

  !> @brief Why the host takes the decisions of the sequential updates, vertex by vertex with the tile there; empty if the device does.
  Function Dev_tile_host_why() result(why)
    Character (len=80) :: why
    why = ''
    If (chain_ok .or. model%nop == 0) Return
    why = 'weight ratios of the flavours not known to the device'
    If (model%nfe > 8) why = 'more than 8 computed flavours'
    If (model%qmax > Q_SMALL) why = 'a vertex on too many sites'
    If (.not. S0_slice_local) why = 'bare action of the model not local to a slice'
  End Function Dev_tile_host_why

  Subroutine Dev_tile_free()
    Integer :: k
    If (.not. ready) Return
    Do k = 1, 2
       Call Dev_map_i(.false., size(cuts(k)%ns,kind=int64), cuts(k)%ns)
       Call Dev_map_i(.false., size(cuts(k)%st,kind=int64), cuts(k)%st)
       Call Dev_map_i(.false., size(cuts(k)%tp,kind=int64), cuts(k)%tp)
       cuts(k) = cut_t()
    Enddo
    Call Dev_map_i(.false., size(src,kind=int64), src)
    Deallocate (src)
    ready = .false.
  End Subroutine Dev_tile_free

  !> The runs and panels of the sequential range in the order of the direction.
  Subroutine cut(c, dir)
    Type (cut_t), intent(inout) :: c
    Integer, intent(in) :: dir
    Integer :: v, n, lo, hi, fe, l, i, m, used(model%nfe), state(model%n,model%nfe), place(model%n,model%nfe)
    Logical :: joins, fits_panel, open_run
    lo = get_Nt_sequential_start()
    hi = get_Nt_sequential_end()
    m = max(model%nop, 1)
    Allocate (c%pan(m), c%first(m), c%last(m), c%run(m), c%rfirst(m), c%rlast(m), c%onsite(m), c%ns(model%nfe,m), &
         & c%st(smax,model%nfe,m), c%tp(size(model%sites)))
    c%pan = 0
    c%first = 0
    c%last = 0
    c%run = 0
    c%ns = 0
    c%st = 1
    c%tp = 1
    c%onsite = .true.
    open_run = .false.
    Do v = 1, hi-lo+1
       n = merge(lo+v-1, hi-v+1, dir > 0)
       If (get_Sequential_MALA() .and. Op_V(n,1)%type == 3) then
          open_run = .false.
          cycle
       Endif
       joins = open_run
       If (joins) then
          Do fe = 1, model%nfe
             Do l = 1, model%vnp(n,fe)
                i = state(model%sites(model%vps(n,fe)+l),fe)       ! 0 free, 1 diagonal vertices only, 2 taken
                If (i == 2 .or. (i == 1 .and. .not. model%vdiag(n,fe))) joins = .false.
             Enddo
          Enddo
       Endif
       If (.not. joins) then
          c%nr = c%nr+1
          c%rfirst(c%nr) = n
          state = 0
       Endif
       c%rlast(c%nr) = n
       fits_panel = joins
       If (joins) then
          Do fe = 1, model%nfe
             m = 0
             Do l = 1, model%vnp(n,fe)
                If (place(model%sites(model%vps(n,fe)+l),fe) == 0) m = m+1
             Enddo
             If (c%ns(fe,c%np)+m > smax .or. used(fe)+model%vnp(n,fe) > smax) fits_panel = .false.
          Enddo
       Endif
       If (.not. fits_panel) then
          c%np = c%np+1
          c%first(c%np) = n
          c%run(c%np) = c%nr
          used = 0
          place = 0
       Endif
       c%last(c%np) = n
       c%pan(n) = c%np
       Do fe = 1, model%nfe
          used(fe) = used(fe)+model%vnp(n,fe)
          Do l = 1, model%vnp(n,fe)
             i = model%sites(model%vps(n,fe)+l)
             If (state(i,fe) /= 0 .or. .not. model%vdiag(n,fe)) c%onsite(c%nr) = .false.
             state(i,fe) = max(state(i,fe), merge(1, 2, model%vdiag(n,fe)))
             If (place(i,fe) == 0) then
                c%ns(fe,c%np) = c%ns(fe,c%np)+1
                place(i,fe) = c%ns(fe,c%np)
                c%st(place(i,fe),fe,c%np) = i
             Endif
             c%tp(model%vps(n,fe)+l) = place(i,fe)
          Enddo
       Enddo
       open_run = .true.
    Enddo
  End Subroutine cut

  !> Is the ratio of every flavour that is not computed equal or conjugate to that of a computed one? Asked with random ratios and
  !> several configurations: a rule that looks at the fields, or any other rule, gives .false.
  Logical Function flavours_known(sigma)
    Type (Fields), intent(in) :: sigma
    Type (Fields) :: other
    Complex (dp) :: x(model%nfl), y(model%nfl)
    Real (dp) :: re(model%nfl), im(model%nfl)
    Integer :: fe, nf, k, i
    Logical :: ok
    flavours_known = .true.
    src = 0
    Do fe = 1, model%nfe
       src(model%fl(fe)) = fe
    Enddo
    If (model%nfe == model%nfl) Return
    other = sigma
    Do nf = 1, model%nfl
       If (src(nf) /= 0) cycle
       ok = .false.
       Do fe = 1, 2*model%nfe
          ok = .true.
          Do k = 0, 3
             other%f = cshift(sigma%f, k, 2)
             Do i = 1, model%nfl
                re(i) = 0.3d0+modulo(0.6180339887d0*(i+7*k+1), 1.d0)
                im(i) = -0.4d0+modulo(0.4142135624d0*(i+5*k+2), 1.d0)
             Enddo
             x = cmplx(re, im, dp)
             y = x
             Call Model_enter()
             Call ham%weight_reconstruction(other, y)
             Call Model_leave()
             If (fe <= model%nfe) then
                If (y(nf) /= x(model%fl(fe))) ok = .false.
             else
                If (y(nf) /= conjg(x(model%fl(fe-model%nfe)))) ok = .false.
             Endif
          Enddo
          If (ok) exit
       Enddo
       If (.not. ok) flavours_known = .false.
       If (ok) src(nf) = merge(fe, -(fe-model%nfe), fe <= model%nfe)
    Enddo
  End Function flavours_known

  Logical Function Dev_block_ready()
    Dev_block_ready = chain_ok
  End Function Dev_block_ready

  !> The arrays of a group, at its first block.
  Subroutine need(d)
    Type (dev_group_t), intent(inout) :: d
    Integer :: n, nw, nfe, nop, q, cap
    If (d%tile%smax > 0) Return
    n = d%n
    nw = d%nw
    nfe = d%nfe
    nop = model%nop
    q = model%qmax
    cap = limit+smax
    d%tile%smax = smax
    d%tile%cap = cap
    Associate (t => d%tile)
    Allocate (t%inp(N_IN,nw,nop), t%out(N_OUT,nw,nop), t%ph(2,nw), t%dm(max(model%vsize,1)*nw*nfe), t%ex(nfe,nw,nop), &
         & t%mv(N_MV,nfe,nw,nop), t%first(nop+1,nw))
    Allocate (t%T(smax,smax,nfe,nw), t%DG(smax,2,nfe,nw), t%DT(smax,smax,nfe,nw), t%X(2*smax,smax,nfe,nw), t%Y(2*smax,smax,nfe,nw), t%RX(smax,smax,nfe,nw), &
         & t%RY(smax,smax,nfe,nw), t%TA(smax,smax,nfe,nw), &
         & t%TB(smax,smax,nfe,nw), t%M(smax,smax,nfe,nw), t%kb(smax,nfe,nw), t%km(smax,nfe,nw), t%px(smax,nfe,nw), t%r(nfe,nw), t%off(nfe,nw))
    Allocate (t%U(n,cap,nw,nfe), t%W(cap,n,nw,nfe), t%XC(n,smax,nw), t%XM(n,smax,nw), t%YR(smax,n,nw), t%YM(smax,n,nw), t%Us(smax,cap,nw), t%Ws(cap,smax,nw), &
         & t%Ch(q*q,nfe,nw), t%Dh(q*q,nfe,nw), t%pivot(nfe,nw), t%pivot_min(nfe,nw))
    t%inp = 0.d0; t%out = 0.d0; t%mv = 0.d0; t%first = 0; t%ph = 0.d0; t%dm = zero; t%ex = zero; t%T = zero; t%X = zero; t%Y = zero; t%DG = zero; t%RX = zero; t%RY = zero; t%DT = zero; t%Dh = zero; t%TA = zero
    t%TB = zero; t%M = zero; t%kb = 0; t%km = 0; t%px = 1; t%r = 0; t%off = 0; t%U = zero; t%W = zero; t%XC = zero; t%XM = zero
    t%YR = zero; t%YM = zero; t%Us = zero; t%Ws = zero; t%Ch = zero; t%pivot = 1.d0; t%pivot_min = 1.d0
    End Associate
    Call map(d%tile, .true.)
  End Subroutine need

  Subroutine map(t, enter)
    Type (dev_tile_t), intent(inout) :: t
    Logical, intent(in) :: enter
    Call Dev_map_d(enter, size(t%inp,kind=int64), t%inp)
    Call Dev_map_d(enter, size(t%out,kind=int64), t%out)
    Call Dev_map_d(enter, size(t%mv,kind=int64), t%mv)
    Call Dev_map_i(enter, size(t%first,kind=int64), t%first)
    Call Dev_map_d(enter, size(t%ph,kind=int64), t%ph)
    Call Dev_map_z(enter, size(t%dm,kind=int64), t%dm)
    Call Dev_map_z(enter, size(t%ex,kind=int64), t%ex)
    Call Dev_map_z(enter, size(t%T,kind=int64), t%T)
    Call Dev_map_z(enter, size(t%X,kind=int64), t%X)
    Call Dev_map_z(enter, size(t%Y,kind=int64), t%Y)
    Call Dev_map_z(enter, size(t%DG,kind=int64), t%DG)
    Call Dev_map_z(enter, size(t%RX,kind=int64), t%RX)
    Call Dev_map_z(enter, size(t%RY,kind=int64), t%RY)
    Call Dev_map_z(enter, size(t%DT,kind=int64), t%DT)
    Call Dev_map_z(enter, size(t%TA,kind=int64), t%TA)
    Call Dev_map_z(enter, size(t%TB,kind=int64), t%TB)
    Call Dev_map_z(enter, size(t%M,kind=int64), t%M)
    Call Dev_map_i(enter, size(t%kb,kind=int64), t%kb)
    Call Dev_map_i(enter, size(t%km,kind=int64), t%km)
    Call Dev_map_i(enter, size(t%px,kind=int64), t%px)
    Call Dev_map_i(enter, size(t%r,kind=int64), t%r)
    Call Dev_map_i(enter, size(t%off,kind=int64), t%off)
    Call Dev_map_z(enter, size(t%U,kind=int64), t%U)
    Call Dev_map_z(enter, size(t%W,kind=int64), t%W)
    Call Dev_map_z(enter, size(t%XC,kind=int64), t%XC)
    Call Dev_map_z(enter, size(t%XM,kind=int64), t%XM)
    Call Dev_map_z(enter, size(t%YR,kind=int64), t%YR)
    Call Dev_map_z(enter, size(t%YM,kind=int64), t%YM)
    Call Dev_map_z(enter, size(t%Us,kind=int64), t%Us)
    Call Dev_map_z(enter, size(t%Ws,kind=int64), t%Ws)
  End Subroutine map

  Subroutine Dev_tile_group_free(d)
    Type (dev_group_t), intent(inout) :: d
    If (d%tile%smax == 0) Return
    Call map(d%tile, .false.)
    d%tile = dev_tile_t()
  End Subroutine Dev_tile_group_free

  ! ---- runs and panels ------------------------------------------------------------------------------------------------------------
  !> The wraps of all vertices of a run with the fields in d%phi: up G <- B G B^-1, down G <- B^-1 G B.
  Subroutine wrap_run(d, G, c, ir, nt, up)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Type (cut_t), intent(in) :: c
    Integer, intent(in) :: ir, nt
    Logical, intent(in) :: up
    Call Dev_stage(d, AT_WRAP)
    Call Dev_wrap_row(d, 1, d%nw, G, min(c%rfirst(ir), c%rlast(ir)), max(c%rfirst(ir), c%rlast(ir)), c%onsite(ir), nt, up)
  End Subroutine wrap_run

  !> @brief The wraps of the vertices n1..n2 for the lanes w0.. of the group, with the fields in d%phi. onsite: they are diagonal and
  !> no site occurs twice.
  Subroutine Dev_wrap_row(d, w0, nw, G, n1, n2, onsite, nt, up)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, n1, n2, nt
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,nw)
    Logical, intent(in) :: onsite, up
    Integer :: fe, first, last
    first = merge(n1, n2, up)
    last = merge(n2, n1, up)
    Do fe = 1, d%nfe
       If (onsite) then
          Call Dev_site_factors(d, w0, nw, fe, nt, .false., n1, n2)
          Call Ker_wrap_diagonal(d%n, d%nfl, nw, up, d%dv, G(1,1,model%fl(fe),1))
          d%launches = d%launches+1
       else
          Call Dev_vertices(d, w0, nw, fe, nt, merge(1, 3, up))
          Call Dev_vertex_left(d, nw, fe, first, last, d%n, d%nfl, G(1,1,model%fl(fe),1), d%b)
          Call Dev_vertices(d, w0, nw, fe, nt, merge(3, 1, up))
          Call Dev_vertex_right(d, nw, fe, first, last, d%n, d%nfl, G(1,1,model%fl(fe),1), d%b)
       Endif
    Enddo
  End Subroutine Dev_wrap_row

  !> The tile of panel ip from G0 and the pending update.
  Subroutine load(d, G, c, ip)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Type (cut_t), intent(in) :: c
    Integer, intent(in) :: ip
    Integer :: fe, s, o
    Integer (int64) :: sm
    Call Dev_stage(d, AT_TILE)
    sm = int(smax,int64)
    o = d%tile%omax
    Associate (t => d%tile)
    Do fe = 1, d%nfe
       s = c%ns(fe,ip)
       If (s == 0) cycle
       Call Ker_tile_gather(d%n, d%nfl, d%nw, G(1,1,model%fl(fe),1), smax, d%nfe, fe, s, c%st(1,fe,ip), t%T)
       d%launches = d%launches+1
       If (o == 0) cycle
       Call Ker_tile_pending(d%n, t%cap, d%nw, o, t%U(1,1,1,fe), t%W(1,1,1,fe), smax, d%nfe, fe, s, c%st(1,fe,ip), .false., t%px, t%r, &
            & t%Us, t%Ws)
       Call Dev_gemm(d, 'N', 'N', s, s, o, -one, t%Us, smax, sm*t%cap, t%Ws, t%cap, sm*t%cap, one, t%T(1,1,fe,1), smax, sm*sm*d%nfe, d%nw)
       d%launches = d%launches+1
    Enddo
    d%blocks = d%blocks+1
    End Associate
  End Subroutine load

  !> The accepted visits of panel ip join the pending update.
  Subroutine append(d, G, c, ip)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Type (cut_t), intent(in) :: c
    Integer, intent(in) :: ip
    Integer :: fe, r, o, o2, n, cap, nw
    Integer (int64) :: sm, nl
    Call Dev_stage(d, AT_APPEND)
    n = d%n
    nw = d%nw
    sm = int(smax,int64)
    nl = int(n,int64)
    o = d%tile%omax
    o2 = o
    cap = d%tile%cap
    Associate (t => d%tile)
    Do fe = 1, d%nfe
       r = maxval(t%r(fe,:))
       If (r == 0) cycle
       Call Ker_tile_cols(n, d%nfl, nw, G(1,1,model%fl(fe),1), smax, d%nfe, fe, r, c%st(1,fe,ip), t%px, t%r, t%XC, t%YR)
       If (o > 0) then
          Call Ker_tile_pending(n, cap, nw, o, t%U(1,1,1,fe), t%W(1,1,1,fe), smax, d%nfe, fe, r, c%st(1,fe,ip), .true., t%px, t%r, t%Us, t%Ws)
          Call Dev_gemm(d, 'N', 'N', n, r, o, -one, t%U(1,1,1,fe), n, nl*cap, t%Ws, cap, sm*cap, one, t%XC, n, nl*sm, nw)
          Call Dev_gemm(d, 'N', 'N', r, n, o, one, t%Us, smax, sm*cap, t%W(1,1,1,fe), cap, nl*cap, one, t%YR, smax, sm*nl, nw)
          d%launches = d%launches+1
       Endif
       Call Dev_gemm(d, 'N', 'N', n, r, r, one, t%XC, n, nl*sm, t%X(smax+1,1,fe,1), 2*smax, 2*sm*sm*d%nfe, zero, t%XM, n, nl*sm, nw)
       Call Dev_gemm(d, 'T', 'N', r, n, r, one, t%Y(smax+1,1,fe,1), 2*smax, 2*sm*sm*d%nfe, t%YR, smax, sm*nl, zero, t%YM, smax, sm*nl, nw)
       Call Ker_tile_put(n, cap, nw, smax, d%nfe, fe, minval(t%off(fe,:))+1, maxval(t%off(fe,:)+t%r(fe,:)), t%r, t%off, t%XM, t%YM, &
            & t%U(1,1,1,fe), t%W(1,1,1,fe))
       d%launches = d%launches+5
       t%off(fe,:) = t%off(fe,:)+t%r(fe,:)
       o2 = max(o2, maxval(t%off(fe,:)))
    Enddo
    Call Dev_put_i(size(t%off), t%off)
    ! flavours with fewer columns: zeros up to the common number
    Do fe = 1, d%nfe
       If (maxval(t%off(fe,:)) < o2) Call Ker_tile_clear(n, cap, nw, d%nfe, fe, o2, t%off, t%U(1,1,1,fe), t%W(1,1,1,fe))
    Enddo
    t%omax = o2
    If (o2 > limit) Call flush(d, G)
    End Associate
  End Subroutine append

  !> G0 <- G0 - U W.
  Subroutine flush(d, G)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Integer :: fe
    Integer (int64) :: nl
    If (d%tile%omax == 0) Return
    Call Dev_stage(d, AT_FLUSH)
    nl = int(d%n,int64)
    Do fe = 1, d%nfe
       Call Dev_gemm(d, 'N', 'N', d%n, d%n, d%tile%omax, -one, d%tile%U(1,1,1,fe), d%n, nl*d%tile%cap, d%tile%W(1,1,1,fe), d%tile%cap, &
            & nl*d%tile%cap, one, G(1,1,model%fl(fe),1), d%n, nl*nl*d%nfl, d%nw)
    Enddo
    d%tile%omax = 0
    d%tile%off = 0
    Call Dev_put_i(size(d%tile%off), d%tile%off)
  End Subroutine flush

  ! ---- all visits of a slice, decided on the device -----------------------------------------------------------------------------
  Subroutine Dev_block(lanes, G, n, nfl, nw, nt, dir, nv, vert, hs_new, s0, t0, draw, active, phase, ratio, weight, phase_after, accept)
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, dir, nv, vert(nv)
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: hs_new(nw,nv), phase(nw)
    Real (dp), intent(in) :: s0(nw,nv), t0(nw,nv), draw(nw,nv)
    Logical, intent(in) :: active(nw,nv)
    Complex (dp), intent(out) :: ratio(nw,nv), phase_after(nw,nv)
    Real (dp), intent(out) :: weight(nw,nv)
    Logical, intent(out) :: accept(nw,nv)
    Type (dev_group_t), pointer :: d
    Type (cut_t), pointer :: c
    Complex (dp) :: z
    Integer :: w0, w, v, k, fe, ip, ir, n1, n2
    If (nv == 0) Return
    Call Dev_find(lanes, d, w0)
    If (w0 /= 1 .or. nw /= d%nw) Call Dev_error('a block update takes the whole group')
    Call Dev_begin(d)
    Call Dev_stage(d, AT_PROPOSE)
    Call need(d)
    c => cuts(merge(1, 2, dir > 0))
    n1 = min(vert(1), vert(nv))
    n2 = max(vert(1), vert(nv))
    Associate (t => d%tile)
    !$omp parallel do private(k,w,z) schedule(static)
    Do v = 1, nv
       k = vert(v)
       Do w = 1, nw
          z = Field_Phi(Op_V(k,1)%type, hs_new(w,v))
          t%inp(IN_PHI,w,k) = real(z,dp)
          t%inp(IN_PHI+1,w,k) = aimag(z)
          z = z-lanes(w)%sigma%Phi(k,nt)
          t%inp(IN_DPHI,w,k) = real(z,dp)
          t%inp(IN_DPHI+1,w,k) = aimag(z)
          t%inp(IN_GAMA,w,k) = Field_Gama(Op_V(k,1)%type, hs_new(w,v))
          t%inp(IN_GAMA+1,w,k) = lanes(w)%sigma%Gama(k,nt)
          t%inp(IN_S0,w,k) = s0(w,v)
          t%inp(IN_T0,w,k) = t0(w,v)
          t%inp(IN_DRAW,w,k) = draw(w,v)
          t%inp(IN_ACTIVE,w,k) = merge(1.d0, 0.d0, active(w,v))
       Enddo
    Enddo
    !$omp end parallel do
    Do w = 1, nw
       t%ph(1,w) = real(phase(w),dp)
       t%ph(2,w) = aimag(phase(w))
    Enddo
    Call Dev_put_d(size(t%inp), t%inp)
    Call Dev_put_d(size(t%ph), t%ph)
    Call Dev_slice_fields(d, 1, lanes, nt)
    Do fe = 1, d%nfe
       Call Ker_tile_delta(model%nop, nw, d%nfe, fe, n1, n2, model%vnp(1,fe), model%vus(1,fe), model%ves(1,fe), model%vms(1,fe), &
            & model%vg(1,fe,nt), model%val(1,fe), t%inp, size(model%umat), model%umat, size(model%eval), model%eval, &
            & max(model%vsize,1)*nw, t%dm(1+(fe-1)*max(model%vsize,1)*nw), t%ex)
    Enddo
    ip = 1
    Do ir = 1, c%nr
       If (dir > 0) Call wrap_run(d, G, c, ir, nt, .true.)
       Do while (ip <= c%np)
          If (c%run(ip) /= ir) exit
          Call load(d, G, c, ip)
          Call Dev_stage(d, AT_CHAIN)
          Call Ker_tile_chain(model%qmax, smax, d%nfe, d%nfl, nw, model%nop, FROM_TO, N_SUN, src, c%ns(1,ip), &
               & model%vnp, model%vps, model%vms, size(c%tp), c%tp, t%inp, max(model%vsize,1)*nw, t%dm, t%ex, t%ph, t%T, t%DG, t%X, t%Y, &
               & t%RX, t%RY, t%px, t%r, t%out, t%mv, t%first)
          Call Dev_get_i(size(t%r), t%r)
          If (any(t%r < 0)) then
             Call Ker_tile_pivot(smax, d%nfe, nw, model%nop, FROM_TO, model%vnp, model%vps, model%vms, size(c%tp), c%tp, &
                  & max(model%vsize,1)*nw, t%dm, t%out, t%T, t%DT, t%kb, t%km, t%px, t%r, t%TA, t%TB, t%M, t%X, t%Y)
             Call Dev_get_i(size(t%r), t%r)
             d%launches = d%launches+2
             d%pivots = d%pivots+1
          Endif
          Call append(d, G, c, ip)
          d%launches = d%launches+1
          ip = ip+1
       Enddo
       Call flush(d, G)
       If (dir < 0) then
          Call Ker_tile_fields(model%nop, nw, min(c%rfirst(ir),c%rlast(ir)), max(c%rfirst(ir),c%rlast(ir)), t%inp, t%out, d%phi)
          Call wrap_run(d, G, c, ir, nt, .false.)
       Endif
    Enddo
    Call Dev_stage(d, AT_PROPOSE)
    Call Dev_get_d(size(t%out), t%out)
    !$omp parallel do private(k,w) schedule(static)
    Do v = 1, nv
       k = vert(v)
       Do w = 1, nw
          ratio(w,v) = cmplx(t%out(OUT_RATIO,w,k), t%out(OUT_RATIO+1,w,k), dp)
          weight(w,v) = t%out(OUT_WEIGHT,w,k)
          phase_after(w,v) = cmplx(t%out(OUT_PHASE,w,k), t%out(OUT_PHASE+1,w,k), dp)
          accept(w,v) = t%out(OUT_ACCEPT,w,k) > 0.d0
       Enddo
    Enddo
    !$omp end parallel do
    End Associate
    d%visits = d%visits+nv
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_block

  ! ---- the visits one by one, decided on the host with the tile there ---------------------------------------------------------
  !> The tile of the panel of vertex n becomes the current one. lanes: the whole group.
  Subroutine Dev_tile_visit(d, lanes, G, n_op, nt, dir)
    Type (dev_group_t), intent(inout) :: d
    Type (field_view_t), intent(in) :: lanes(:)
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Integer, intent(in) :: n_op, nt, dir
    Integer :: k, ip, w, fe
    Call need(d)
    k = merge(1, 2, dir > 0)
    ip = cuts(k)%pan(n_op)
    If (ip == 0) Call Dev_error('a visit outside the sequential range')
    If (d%tile%pan == ip .and. d%tile%dir == dir .and. d%tile%nt == nt) Return
    Call Dev_begin(d)
    Call leave_panel(d, G)
    If (d%tile%run /= cuts(k)%run(ip) .or. d%tile%dir /= dir .or. d%tile%nt /= nt) then
       Call close_run(d, G)
       If (size(lanes) /= d%nw) Call Dev_error('a run of visits needs the whole group')
       d%tile%lanes = lanes
       d%tile%run = cuts(k)%run(ip)
       d%tile%dir = dir
       d%tile%nt = nt
       If (dir > 0) then
          Call Dev_slice_fields(d, 1, lanes, nt)
          Call wrap_run(d, G, cuts(k), d%tile%run, nt, .true.)
       Endif
    Endif
    Call load(d, G, cuts(k), ip)
    Call Dev_get_z(size(d%tile%T), d%tile%T)
    d%tile%r = 0
    Do w = 1, d%nw
       Do fe = 1, d%nfe
          Call Tile_begin_host(smax, d%nfe, w, fe, d%tile%T, d%tile%DT, d%tile%DG, d%tile%X, d%tile%Y, d%tile%km, d%tile%r(fe,w), d%tile%pivot_min(fe,w))
       Enddo
    Enddo
    d%tile%pan = ip
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_tile_visit

  Subroutine leave_panel(d, G)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    Integer :: fe, w
    If (d%tile%pan == 0) Return
    Associate (t => d%tile)
    If (any(t%r > 0)) then
       Do w = 1, d%nw
          Do fe = 1, d%nfe
             If (t%pivot_min(fe,w) < SMALL_PIVOT) &
                  & Call Tile_pivot_host(smax, d%nfe, w, fe, t%T, t%DT, t%kb, t%km, t%px, t%r, t%TA, t%TB, t%M, t%X, t%Y)
          Enddo
       Enddo
       Call Dev_put_i(size(t%px), t%px)
       Call Dev_put_i(size(t%r), t%r)
       Call Dev_put_z(size(t%X), t%X)
       Call Dev_put_z(size(t%Y), t%Y)
       Call append(d, G, cuts(merge(1, 2, t%dir > 0)), t%pan)
    Endif
    t%pan = 0
    End Associate
  End Subroutine leave_panel

  Subroutine close_run(d, G)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    If (d%tile%run == 0) Return
    Call flush(d, G)
    If (d%tile%dir < 0) then
       Call Dev_slice_fields(d, 1, d%tile%lanes, d%tile%nt)
       Call wrap_run(d, G, cuts(2), d%tile%run, d%tile%nt, .false.)
    Endif
    d%tile%run = 0
  End Subroutine close_run

  !> G becomes the explicit Green function: nothing is pending, no wrap is open.
  Subroutine Dev_tile_close(d, G)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,d%nw)
    If (d%tile%run == 0) Return
    Call Dev_begin(d)
    Call leave_panel(d, G)
    Call close_run(d, G)
    Call Dev_stage(d, AT_NONE)
    Call Dev_end()
  End Subroutine Dev_tile_close

  !> The factors of the computed flavours in the ratio of walker w for the change dphi of vertex n.
  Subroutine Dev_tile_ratio(d, w, n_op, nt, dphi, fl)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w, n_op, nt
    Complex (dp), intent(in) :: dphi
    Complex (dp), intent(inout) :: fl(:)
    Complex (dp) :: x, det
    Real (dp) :: fl_re, fl_im
    Integer :: fe, m, a, b, l, o, k
    k = merge(1, 2, d%tile%dir > 0)
    Do fe = 1, d%nfe
       m = model%vnp(n_op,fe)
       x = dphi*model%vg(n_op,fe,nt)
       det = one
       If (m > 0) then
          Do b = 1, m
             Do a = 1, m
                o = a+(b-1)*m
                d%tile%Dh(o,fe,w) = zero
                Do l = 1, m
                   d%tile%Dh(o,fe,w) = d%tile%Dh(o,fe,w)+model%umat(model%vus(n_op,fe)+a+(l-1)*m)*(exp(x*model%eval(model%ves(n_op,fe)+l))-one) &
                        & *conjg(model%umat(model%vus(n_op,fe)+b+(l-1)*m))
                Enddo
             Enddo
          Enddo
          Call Tile_ratio_host(smax, d%nfe, w, fe, m, cuts(k)%tp(model%vps(n_op,fe)+1), d%tile%Dh(1,fe,w), d%tile%T, &
               & d%tile%DG, d%tile%RX, d%tile%RY, d%tile%r(fe,w), det, d%tile%Ch(1,fe,w), d%tile%pivot(fe,w))
       Endif
       x = exp(x*model%val(n_op,fe))
       Call Rule_flavour_factor(real(det,dp), aimag(det), real(x,dp), aimag(x), fl_re, fl_im)
       fl(model%fl(fe)) = cmplx(fl_re, fl_im, dp)
    Enddo
  End Subroutine Dev_tile_ratio

  Subroutine Dev_tile_accept(d, w, n_op)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w, n_op
    Integer :: fe, m, k
    k = merge(1, 2, d%tile%dir > 0)
    Associate (t => d%tile)
    Do fe = 1, d%nfe
       m = model%vnp(n_op,fe)
       If (m == 0) cycle
       t%pivot_min(fe,w) = min(t%pivot_min(fe,w), t%pivot(fe,w))
       Call Tile_accept_host(smax, d%nfe, w, fe, cuts(k)%ns(fe,t%pan), m, cuts(k)%tp(model%vps(n_op,fe)+1), &
            & t%Dh(1,fe,w), t%Ch(1,fe,w), t%T, t%DT, t%DG, t%X, t%Y, t%RX, t%RY, t%km, t%px, t%r(fe,w))
    Enddo
    End Associate
  End Subroutine Dev_tile_accept

End Module dev_tile_mod
#endif
