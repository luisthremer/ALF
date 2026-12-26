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
!> The state of one walker group on the device (dev_group_t) and the tables of the model that all groups share.
!> @details
!> dev_model holds the factors of one time slice: every hopping element and every vertex is a small matrix on a list of
!> sites. It is written once (Dev_model_setup) and only read afterwards. dev_group_t holds everything that a group changes,
!> so two groups may run on the device at the same time. A slot call finds its group by the logical ID of its first lane
!> (Dev_find); lanes of a slot call are neighbours. Sides of the stack: SL left, SR right, ST right part of a tau walk.
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module dev_group_mod
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Op_V, Projector, WF_L, WF_R, Symm
  Use Hop_mod, only: Hop_mod_gpu_ncheck, Hop_mod_gpu_element, Hop_mod_gpu_td_element
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Fields
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use device_memory_mod, only: Dev_new_z, Dev_map_z, Dev_map_d, Dev_map_i, Dev_put_z, Dev_get_z, Dev_put_d, Dev_get_d, Dev_put_i, Dev_get_i
  Use dev_kernels_mod, only: NP_SMALL, Ker_chain_left, Ker_chain_right, Ker_big_left, Ker_big_right, Ker_vertex_matrices, &
       &                     Ker_site_factors, Ker_copy_out     ! no kernel in this module: nvfortran loses the device symbols of a module with internal procedures
  Use dev_hop_mod, only: hop_plan_t, Hop_plan_begin, Hop_plan_flavour, Hop_plan_end, Ker_lines, Ker_blocks, Hop_by_products, HOP, HOP_INV, HOP_HALF, HOP_HALF_INV, HOP_ADJ
  Implicit none
  Private
  Public :: dev_group_t, dev_model_t, dev_obs_t, dev_tile_t, model, Dev_model_setup, Dev_model_free, Dev_group_setup, Dev_group_free, Dev_find, Dev_find_id
  Public :: Dev_site_factors, Dev_error, Dev_vertices, Dev_hop, HOP, HOP_INV, HOP_HALF, HOP_HALF_INV, HOP_ADJ, Dev_vertex_left, Dev_vertex_right, Dev_slice_fields, Dev_one_vertex
  Public :: Dev_need, Dev_begin, Dev_end, Dev_stage, most_in_flight
  Public :: Dev_put_z, Dev_get_z, Dev_put_d, Dev_get_d, Dev_put_i, Dev_get_i, Dev_map_z, Dev_map_d, Dev_map_i, groups, n_groups

  Integer, parameter :: dp = kind(0.d0)
  !> stages of a sweep for the time table in the info file (Dev_stage)
  Integer, parameter, public :: AT_NONE = 0, AT_PROPOSE = 1, AT_WRAP = 2, AT_TILE = 3, AT_CHAIN = 4, AT_APPEND = 5, AT_FLUSH = 6, AT_HOP = 7, &
       & AT_STACK = 8, AT_QR = 9, AT_RV = 10, AT_CORE = 11, AT_SOLVE = 12, AT_GREEN = 13, AT_TAU = 14, AT_MEASURE = 15, AT_OTHER = 16, N_STAGE = 16
  Character (len=8), parameter, public :: STAGE_NAME(N_STAGE) = [character(len=8) :: 'propose', 'wrap', 'tile', 'chain', 'append', 'flush', &
       & 'hop', 'stack', 'qr', 'scale_v', 'core', 'solve', 'make_g', 'tau', 'measure', 'other']
  Integer, parameter, public :: SL = 1, SR = 2, ST = 3

  Type :: dev_model_t
     Logical :: ready = .false., projector = .false., symm = .false.
     Integer :: n = 0, nfl = 0, nfe = 0, lt = 0, nop = 0, nhop = 0, qmax = 1, vsize = 0
     Integer, allocatable :: fl(:), npart(:)                       !< flavour of the computed flavour fe; particles (n at finite T)
     Integer, allocatable :: vnz(:,:)                !< (n,fe): eigenvalues that are not zero, the first ones
     Integer, allocatable :: vnp(:,:), vps(:,:), vus(:,:), ves(:,:), vms(:,:)   !< (n,fe): order, sites, U and O, E, matrix of walker 1
     Integer, allocatable :: apart(:)                              !< (n) first vertex of the longest row up to n in which no site occurs twice
     Logical, allocatable :: vdiag(:,:), onsite(:)                 !< diagonal; (fe) all diagonal and no site twice
     Complex (dp), allocatable :: vg(:,:,:), val(:,:)              !< (n,fe,t); alpha (n,fe)
     Integer, allocatable :: sites(:)
     Complex (dp), allocatable :: umat(:), omat(:)
     Type (hop_plan_t) :: hops
     Real (dp), allocatable :: eval(:)
     Complex (dp), allocatable :: trial(:,:,:,:)                   !< (n,npart,fe,side)
  End Type dev_model_t
  Type (dev_model_t), target :: model

  !> observables of a group: sums of a bin (correlations, backgrounds; equal time and displaced; local targets) and, by
  !> (step, walker), scalars, weights ZP ZS, weights of the bosonic fields
  Type :: dev_obs_t
     Complex (dp), allocatable :: A(:,:,:,:,:), B(:,:,:), TA(:,:,:,:,:,:), TB(:,:,:), V(:,:), S(:,:), Z(:,:)
     Complex (dp), allocatable :: R(:,:,:)                            !< partial sums of the scalars and of the backgrounds
     Complex (dp), allocatable :: P(:,:,:,:,:,:), D(:,:,:,:)          !< partial sums and diagonals of the fused correlations
     Real (dp), allocatable :: x(:,:)
     Logical :: filled = .false.
  End Type dev_obs_t

  !> block update of a group (dev_tile_mod): the tile of the panel in work, the pending update G = G0 - U W, and what is open
  Type :: dev_tile_t
     Integer :: smax = 0, cap = 0, pan = 0, run = 0, dir = 0, nt = 0, omax = 0
     Real (dp), allocatable :: inp(:,:,:), out(:,:,:), ph(:,:)                 !< proposals and decisions of the slice, phases
     Complex (dp), allocatable :: dm(:), ex(:,:,:)
     Complex (dp), allocatable :: T(:,:,:,:), DG(:,:,:,:), DT(:,:,:,:), X(:,:,:,:), Y(:,:,:,:), RX(:,:,:,:), RY(:,:,:,:), TA(:,:,:,:), TB(:,:,:,:), M(:,:,:,:)
     Integer, allocatable :: kb(:,:,:), km(:,:,:), px(:,:,:), r(:,:), off(:,:)
     Real (dp), allocatable :: mv(:,:,:,:)                                     !< work of Ker_tile_chain
     Integer, allocatable :: first(:,:)                                        !< work of Ker_tile_chain
     Complex (dp), allocatable :: U(:,:,:,:), W(:,:,:,:), XC(:,:,:), XM(:,:,:), YR(:,:,:), YM(:,:,:), Us(:,:,:), Ws(:,:,:)
     Complex (dp), allocatable :: Ch(:,:,:), Dh(:,:,:)                         !< host route: C and D of the last ratio (q*q,fe,w)
     Real (dp), allocatable :: pivot(:,:), pivot_min(:,:)                          !< host route: smallest pivot of the last ratio, of the tile
     Type (field_view_t), allocatable :: lanes(:)                              !< host route: the walkers of the open run
  End Type dev_tile_t

  Type :: dev_group_t
     Type (dev_obs_t) :: obs
     Type (dev_tile_t) :: tile
     Integer :: n = 0, m = 0, nfl = 0, nfe = 0, nw = 0, nstm = 0, first_id = 0
     Integer, allocatable :: ids(:), stab_nt(:)
     Logical, allocatable :: filled(:)                                         !< the left stack of a lane is that of its first fields (Dev_stack_fill)
     Complex (dp), allocatable :: U(:,:,:,:,:), V(:,:,:,:,:), det(:,:,:)       !< (n,m,nw,fe,side), (nw,fe,side)
     Real (dp), allocatable :: L(:,:,:,:)                                      !< (m,nw,fe,side)
     Complex (dp), allocatable :: SU(:,:,:,:,:), SV(:,:,:,:,:), Sdet(:,:,:)    !< the same at every stabilisation slice
     Real (dp), allocatable :: SL(:,:,:,:)
     Complex (dp), allocatable :: phi(:,:), vm(:), dv(:,:)                     !< fields, vertex matrices, factors of the sites of the slice in work
     Complex (dp), allocatable :: a(:,:,:), b(:,:,:), c(:,:,:), d(:,:,:)       !< (n,n,nw)
     Complex (dp), allocatable :: tau(:,:), phase(:)
     Real (dp), allocatable :: norm(:,:), logdet(:), bad(:), col(:,:,:), check(:,:)
     Integer, allocatable :: perm(:,:), ipiv(:,:)
     ! one vertex visit, order q = largest vertex
     Complex (dp), allocatable :: K(:,:,:,:), W(:,:,:,:), C2(:,:,:,:), D2(:,:,:), X(:,:,:,:), Y(:,:,:,:), vdet(:,:), force(:,:,:)
        ! a second copy of G (global tau moves, MALA), G with the symmetric hopping for the measurement: allocated at first use
     Complex (dp), allocatable :: Gst(:,:,:,:), Gsym(:,:,:,:,:)
     ! time-displaced walk
     Complex (dp), allocatable :: GT0(:,:,:,:), G0T(:,:,:,:), G00(:,:,:,:), GTT(:,:,:,:)
     Integer(int64) :: slices = 0, stabs = 0, launches = 0, taus = 0, measures = 0, rebuilds = 0, visits = 0, blocks = 0, shared = 0, pivots = 0
     Real (dp) :: sec(N_STAGE) = 0.d0, t0 = 0.d0    !< wall time by stage (every launch is waited for); start of the open stage
     Integer :: stage = 0
  End Type dev_group_t
  Integer, parameter :: MAXG = 1024
  Type (dev_group_t), target :: groups(MAXG)
  Integer, protected :: n_groups = 0
  Integer :: in_flight = 0                       !< groups that are inside a slot call of the engine now
  Integer, protected :: most_in_flight = 0

Contains

  !> @brief Bracket of a slot call with kernels: counts the calls during which another group works on the device too.
  Subroutine Dev_begin(d)
    Type (dev_group_t), intent(inout) :: d
    Integer :: now
    !$omp atomic capture
    in_flight = in_flight+1
    now = in_flight
    !$omp end atomic
    If (now > 1) d%shared = d%shared+1
    If (now <= most_in_flight) Return
    !$omp critical (dev_in_flight)
    most_in_flight = max(most_in_flight, now)
    !$omp end critical (dev_in_flight)
  End Subroutine Dev_begin

  Subroutine Dev_end()
    !$omp atomic
    in_flight = in_flight-1
  End Subroutine Dev_end

  !> @brief The group goes on to stage s (AT_NONE: leaves the engine); the time since the last call belongs to the stage before.
  Subroutine Dev_stage(d, s, before)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: s
    Integer, intent(out), optional :: before            !< the stage left, to return to it
    Integer (int64) :: ticks, rate
    Real (dp) :: t
    Call system_clock(ticks, rate)
    t = real(ticks,dp)/real(rate,dp)
    If (d%stage > 0) d%sec(d%stage) = d%sec(d%stage)+t-d%t0
    If (present(before)) before = d%stage
    d%t0 = t
    d%stage = s
  End Subroutine Dev_stage

  Subroutine Dev_error(why)
    Character (len=*), intent(in) :: why
    Write (error_unit,'(A)') ' Device engine: '//trim(why)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine Dev_error

  ! ---- the model ----------------------------------------------------------------------------------------------------------
  Subroutine Dev_model_setup()
    Integer :: fe, nf, nc, i, j, t, nh, ekind, ns, nm, nu, ne, q, np, pass, side
    Logical :: active, td, symm_el
    Integer, allocatable :: P(:)
    Real (dp), allocatable :: rmat(:,:,:), E(:)
    Complex (dp), allocatable :: cmat(:,:,:), U(:,:), gt(:)
    Real (dp) :: zero
    Complex (dp) :: g
    Integer, allocatable :: hnp(:), hps(:), hms(:), hstep(:)      ! hopping factors: order, sites, matrices, distance of two slices
    Integer :: taken(Ndim)
    Complex (dp), allocatable :: hmat(:)

    If (model%ready) Return
    model%n = Ndim
    model%nfl = N_FL
    model%nfe = N_FL_eff
    model%lt = Ltrot
    model%nop = size(Op_V,1)
    model%nhop = Hop_mod_gpu_ncheck()
    model%projector = Projector
    model%symm = Symm
    Allocate (model%fl(N_FL_eff), model%npart(N_FL_eff))
    Do fe = 1, N_FL_eff
       model%fl(fe) = Calc_Fl_map(fe)
       model%npart(fe) = Ndim
       If (Projector) model%npart(fe) = size(WF_R(Calc_Fl_map(fe))%P,2)
    Enddo
    Associate (k => model)
    Allocate (hnp(k%nhop), hps(k%nhop), hms(k%nhop), hstep(k%nhop), k%onsite(k%nfe))
    Allocate (k%vnz(k%nop,k%nfe), k%vnp(k%nop,k%nfe), k%vps(k%nop,k%nfe), k%vus(k%nop,k%nfe), k%ves(k%nop,k%nfe), k%vms(k%nop,k%nfe), &
         & k%vdiag(k%nop,k%nfe), k%vg(k%nop,k%nfe,k%lt), k%val(k%nop,k%nfe))
    Do pass = 1, 2                                         ! 1: count, 2: fill
       ns = 0
       nm = 0
       nu = 0
       ne = 0
       Do fe = 1, k%nfe
          nf = k%fl(fe)
          Do nc = 1, k%nhop
             Call Hop_mod_gpu_td_element(nf, nc, td, nh, symm_el, zero, P, U, E, gt)
             active = .true.
             If (.not. td) Call Hop_mod_gpu_element(nf, nc, ekind, nh, active, P, rmat, cmat)
             If (.not. td .and. ekind == 3) Call Dev_error('unknown type of a hopping element')
             If (.not. active) nh = 0
             hnp(nc) = nh
             hps(nc) = ns
             hms(nc) = nm
             hstep(nc) = merge(4*nh*nh, 0, td)
             If (pass == 2 .and. nh > 0) then
                k%sites(ns+1:ns+nh) = P(1:nh)
                If (td) then
                   Do t = 1, k%lt
                      Call td_matrices(nh, U, E, gt, t, symm_el, zero, hmat(nm+(t-1)*4*nh*nh+1))
                   Enddo
                else
                   Do i = 1, 4
                      If (ekind == 1) then
                         Call fill_square(nh, cmplx(rmat(:,:,i),0.d0,dp), hmat(nm+(i-1)*nh*nh+1))
                      else
                         Call fill_square(nh, cmat(:,:,i), hmat(nm+(i-1)*nh*nh+1))
                      Endif
                   Enddo
                Endif
             Endif
             ns = ns+nh
             nm = nm+4*nh*nh*merge(k%lt,1,td)
          Enddo
          If (pass == 2) Call Hop_plan_flavour(k%hops, fe, k%nhop, hnp, hps, k%sites, hms, hstep, hmat)
          q = 0
          Do i = 1, k%nop
             np = Op_V(i,nf)%N
             k%vnp(i,fe) = np
             k%vnz(i,fe) = Op_V(i,nf)%N_non_zero
             k%vps(i,fe) = ns
             k%vus(i,fe) = nu
             k%ves(i,fe) = ne
             k%vms(i,fe) = q                               ! times the number of walkers of the group
             k%vdiag(i,fe) = Op_V(i,nf)%diag
             k%val(i,fe) = Op_V(i,nf)%alpha
             k%qmax = max(k%qmax,np)
             If (pass == 2) then
                k%sites(ns+1:ns+np) = Op_V(i,nf)%P(1:np)
                k%eval(ne+1:ne+np) = Op_V(i,nf)%E(1:np)
                Do j = 1, np
                   k%omat(nu+(j-1)*np+1:nu+j*np) = Op_V(i,nf)%O(1:np,j)
                   k%umat(nu+(j-1)*np+1:nu+j*np) = 0.d0
                   If (Op_V(i,nf)%diag) then
                      k%umat(nu+(j-1)*np+j) = 1.d0
                   else
                      k%umat(nu+(j-1)*np+1:nu+j*np) = Op_V(i,nf)%U(1:np,j)
                   Endif
                Enddo
                Do t = 1, k%lt
                   g = Op_V(i,nf)%g
                   If (Op_V(i,nf)%get_g_t_alloc()) g = Op_V(i,nf)%g_t(t)
                   k%vg(i,fe,t) = g
                Enddo
             Endif
             ns = ns+np
             nu = nu+np*np
             ne = ne+np
             q = q+np*np
          Enddo
          k%vsize = max(k%vsize,q)
       Enddo
       If (pass == 1) then
          Allocate (k%sites(max(ns,1)), hmat(max(nm,1)), k%umat(max(nu,1)), k%omat(max(nu,1)), k%eval(max(ne,1)))
          hmat = 0.d0
          Call Hop_plan_begin(k%hops, k%n, k%nfe, k%nhop, k%lt)
       Endif
    Enddo
    Call Hop_plan_end(k%hops)
    Do fe = 1, k%nfe
       taken = 0
       Do i = 1, k%nop
          Do j = 1, k%vnp(i,fe)
             q = k%sites(k%vps(i,fe)+j)
             taken(q) = taken(q)+1
          Enddo
       Enddo
       k%onsite(fe) = all(k%vdiag(:,fe)) .and. all(taken < 2)
    Enddo
    Call rows_apart(k)
    If (Projector) then
       Allocate (k%trial(k%n,maxval(k%npart),k%nfe,2))
       k%trial = 0.d0
       Do fe = 1, k%nfe
          k%trial(:,1:k%npart(fe),fe,SL) = WF_L(k%fl(fe))%P
          k%trial(:,1:k%npart(fe),fe,SR) = WF_R(k%fl(fe))%P
       Enddo
       Do side = SL, SR
          Do fe = 1, k%nfe
             Call Dev_map_z(.true., int(k%n,int64)*maxval(k%npart), k%trial(1,1,fe,side))
          Enddo
       Enddo
    Endif
    Call Dev_map_i(.true., size(k%sites,kind=int64), k%sites)
    Call Dev_map_z(.true., size(k%umat,kind=int64), k%umat)
    Call Dev_map_z(.true., size(k%omat,kind=int64), k%omat)
    Call Dev_map_d(.true., size(k%eval,kind=int64), k%eval)
    Call map_tables(.true.)
    k%ready = .true.
    End Associate
  End Subroutine Dev_model_setup

  !> k%apart: the vertices k%apart(n)..n act on different sites, for every computed flavour.
  Subroutine rows_apart(k)
    Type (dev_model_t), intent(inout) :: k
    Integer :: i, j, fe, q, last(k%n,k%nfe)                !< the last vertex on a site
    Allocate (k%apart(k%nop))
    last = 0
    Do i = 1, k%nop
       k%apart(i) = 1
       If (i > 1) k%apart(i) = k%apart(i-1)
       Do fe = 1, k%nfe
          Do j = 1, k%vnp(i,fe)
             q = k%sites(k%vps(i,fe)+j)
             k%apart(i) = max(k%apart(i), last(q,fe)+1)
          Enddo
       Enddo
       Do fe = 1, k%nfe
          Do j = 1, k%vnp(i,fe)
             last(k%sites(k%vps(i,fe)+j),fe) = i
          Enddo
       Enddo
    Enddo
  End Subroutine rows_apart

  !> The tables that the kernels take as map(to:) arguments stay on the device for the whole run. All groups share them: if one
  !> group mapped a column for its launch while another one mapped a single element of it, the maps would overlap in part, which
  !> OpenMP forbids. They are constant after the set-up.
  Subroutine map_tables(enter)
    Logical, intent(in) :: enter
    Call Dev_map_i(enter, size(model%fl,kind=int64), model%fl)
    If (model%nhop > 0) then
       Call Dev_map_i(enter, size(model%hops%tile,kind=int64), model%hops%tile)
       Call Dev_map_i(enter, size(model%hops%blk,kind=int64), model%hops%blk)
       Call Dev_map_i(enter, size(model%hops%site,kind=int64), model%hops%site)
       Call Dev_map_d(enter, size(model%hops%rm,kind=int64), model%hops%rm)
       Call Dev_map_z(enter, size(model%hops%cm,kind=int64), model%hops%cm)
    Endif
    If (model%nop > 0) then
       Call Dev_map_i(enter, size(model%vnp,kind=int64), model%vnp)
       Call Dev_map_i(enter, size(model%vnz,kind=int64), model%vnz)
       Call Dev_map_i(enter, size(model%vps,kind=int64), model%vps)
       Call Dev_map_i(enter, size(model%vus,kind=int64), model%vus)
       Call Dev_map_i(enter, size(model%ves,kind=int64), model%ves)
       Call Dev_map_i(enter, size(model%vms,kind=int64), model%vms)
       Call Dev_map_z(enter, size(model%vg,kind=int64), model%vg)
       Call Dev_map_z(enter, size(model%val,kind=int64), model%val)
    Endif
  End Subroutine map_tables

  ! The stored matrices are Hermitian and only their upper triangle is defined.
  Subroutine fill_square(n, A, B)
    Integer, intent(in) :: n
    Complex (dp), intent(in) :: A(n,n)
    Complex (dp), intent(out) :: B(n,n)
    Integer :: i, j
    Do j = 1, n
       Do i = 1, j
          B(i,j) = A(i,j)
          B(j,i) = conjg(A(i,j))
       Enddo
       B(j,j) = A(j,j)
    Enddo
  End Subroutine fill_square

  ! The four matrices of a time-dependent element at slice t (OpT_time_dependent_mod: with Symm the mean of g(t) and g(t-1)).
  Subroutine td_matrices(n, U, E, gt, t, symm_el, zero, B)
    Integer, intent(in) :: n, t
    Complex (dp), intent(in) :: U(:,:), gt(:)
    Real (dp), intent(in) :: E(:), zero
    Logical, intent(in) :: symm_el
    Complex (dp), intent(out) :: B(n,n,4)
    Complex (dp) :: g(4)
    Integer :: i, j, k, l, before
    g(1) = gt(t)
    If (symm_el) then
       before = t-1
       If (t == 1) before = size(gt)
       g(1) = 0.5d0*(gt(t)+gt(before))
    Endif
    If (real(g(1)*conjg(g(1))) <= zero) g(1) = 0.d0
    g(2) = -g(1)
    g(3) = 0.5d0*gt(t)
    If (real(gt(t)*conjg(gt(t))) <= zero) g(3) = 0.d0
    g(4) = -g(3)
    Do l = 1, 4
       Do j = 1, n
          Do i = 1, n
             B(i,j,l) = 0.d0
             Do k = 1, n
                B(i,j,l) = B(i,j,l)+U(i,k)*exp(g(l)*E(k))*conjg(U(j,k))
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine td_matrices

  Subroutine Dev_model_free()
    Integer :: fe, side
    Type (dev_model_t) :: fresh
    If (.not. model%ready) Return
    Associate (k => model)
    Call Dev_map_i(.false., size(k%sites,kind=int64), k%sites)
    Call Dev_map_z(.false., size(k%umat,kind=int64), k%umat)
    Call Dev_map_z(.false., size(k%omat,kind=int64), k%omat)
    Call Dev_map_d(.false., size(k%eval,kind=int64), k%eval)
    Call map_tables(.false.)
    If (allocated(k%trial)) then
       Do side = SL, SR
          Do fe = 1, k%nfe
             Call Dev_map_z(.false., int(k%n,int64)*maxval(k%npart), k%trial(1,1,fe,side))
          Enddo
       Enddo
    Endif
    End Associate
    model = fresh                                   ! no structure constructor: amdflang wants a value for every component
  End Subroutine Dev_model_free

  ! ---- the groups ---------------------------------------------------------------------------------------------------------
  Subroutine Dev_group_setup(ids, stab_nt, G, with_tau)
    Integer, intent(in) :: ids(:), stab_nt(0:)
    Complex (dp), contiguous, intent(inout) :: G(:,:,:,:)        !< the Green functions of the group: mapped here, used by every slot
    Logical, intent(in) :: with_tau
    Integer :: n, m, nw, nfe, q, ns

    Call Dev_model_setup()
    If (n_groups == MAXG) Call Dev_error('too many walker groups')
    n_groups = n_groups+1
    n = model%n
    nfe = model%nfe
    m = maxval(model%npart)
    nw = size(ids)
    q = model%qmax
    Associate (d => groups(n_groups))
    d%n = n
    d%m = m
    d%nfl = model%nfl
    d%nfe = nfe
    d%nw = nw
    d%nstm = ubound(stab_nt,1)
    d%first_id = ids(1)
    d%ids = ids
    Allocate (d%stab_nt(0:d%nstm))
    d%stab_nt = stab_nt
    Allocate (d%filled(nw), source=.false.)
    ns = merge(ST, SR, with_tau)                      ! the side ST belongs to the time-displaced walk
    Allocate (d%U(n,m,nw,nfe,ns), d%V(n,n,nw,nfe,ns), d%L(m,nw,nfe,ns), d%det(nw,nfe,ns))
    Allocate (d%SU(n,m,nw,nfe,d%nstm), d%SV(n,merge(1,n,model%projector),nw,nfe,d%nstm), d%SL(m,nw,nfe,d%nstm), d%Sdet(nw,nfe,d%nstm))
    Allocate (d%dv(d%n,nw), d%phi(max(model%nop,1),nw), d%vm(max(model%vsize*nw,q*q*nfe*nw)))
    Allocate (d%a(n,n,nw), d%b(n,n,nw), d%c(n,n,nw), d%d(n,n,nw), d%tau(n,nw), d%phase(nw))
    Allocate (d%norm(n,nw), d%logdet(nw), d%bad(nw), d%col(4,n,nw), d%check(4,nw), d%perm(n,nw), d%ipiv(n,nw))
    Allocate (d%K(q,q,nfe,nw), d%W(q,q,nfe,nw), d%C2(q,q,nfe,nw), d%D2(q,nfe,nw), d%X(n,q,nfe,nw), d%Y(q,n,nfe,nw), &
         & d%vdet(nfe,nw), d%force(nfe,max(model%nop,1),nw))
    d%L = 0.d0; d%det = 1.d0; d%SL = 0.d0; d%Sdet = 1.d0
    d%dv = 0.d0; d%phi = 0.d0; d%vm = 0.d0; d%tau = 0.d0; d%phase = 0.d0
    d%norm = 0.d0; d%logdet = 0.d0; d%bad = 0.d0; d%col = 0.d0; d%check = 0.d0; d%perm = 1; d%ipiv = 1
    d%K = 0.d0; d%W = 0.d0; d%C2 = 0.d0; d%D2 = 0.d0; d%X = 0.d0; d%Y = 0.d0; d%vdet = 0.d0; d%force = 0.d0
    G = 0.d0
    Call Dev_map_z(.true., size(G,kind=int64), G)
    If (with_tau) then
       Allocate (d%GT0(n,n,d%nfl,nw), d%G0T(n,n,d%nfl,nw), d%G00(n,n,d%nfl,nw), d%GTT(n,n,d%nfl,nw))
    Endif
    End Associate
    Call map_group(groups(n_groups), .true.)
  End Subroutine Dev_group_setup

  !> The large arrays: they live on the device only.
  Subroutine map_new(enter, n, x)
    Logical, intent(in) :: enter
    Integer(int64), intent(in) :: n
    Complex (dp), intent(inout) :: x(n)
    If (enter) then
       Call Dev_new_z(n, x)
    else
       Call Dev_map_z(.false., n, x)
    Endif
  End Subroutine map_new

  Subroutine map_group(d, enter)
    Type (dev_group_t), intent(inout) :: d
    Logical, intent(in) :: enter
    Call map_new(enter, size(d%U,kind=int64), d%U)
    Call map_new(enter, size(d%V,kind=int64), d%V)
    Call Dev_map_d(enter, size(d%L,kind=int64), d%L)
    Call Dev_map_z(enter, size(d%det,kind=int64), d%det)
    Call map_new(enter, size(d%SU,kind=int64), d%SU)
    Call map_new(enter, size(d%SV,kind=int64), d%SV)
    Call Dev_map_d(enter, size(d%SL,kind=int64), d%SL)
    Call Dev_map_z(enter, size(d%Sdet,kind=int64), d%Sdet)
    Call Dev_map_z(enter, size(d%phi,kind=int64), d%phi)
    Call Dev_map_z(enter, size(d%dv,kind=int64), d%dv)
    Call Dev_map_z(enter, size(d%vm,kind=int64), d%vm)
    Call map_new(enter, size(d%a,kind=int64), d%a)
    Call map_new(enter, size(d%b,kind=int64), d%b)
    Call map_new(enter, size(d%c,kind=int64), d%c)
    Call map_new(enter, size(d%d,kind=int64), d%d)
    Call Dev_map_z(enter, size(d%tau,kind=int64), d%tau)
    Call Dev_map_z(enter, size(d%phase,kind=int64), d%phase)
    Call Dev_map_d(enter, size(d%norm,kind=int64), d%norm)
    Call Dev_map_d(enter, size(d%logdet,kind=int64), d%logdet)
    Call Dev_map_d(enter, size(d%bad,kind=int64), d%bad)
    Call Dev_map_d(enter, size(d%col,kind=int64), d%col)
    Call Dev_map_d(enter, size(d%check,kind=int64), d%check)
    Call Dev_map_i(enter, size(d%perm,kind=int64), d%perm)
    Call Dev_map_i(enter, size(d%ipiv,kind=int64), d%ipiv)
    Call Dev_map_z(enter, size(d%K,kind=int64), d%K)
    Call Dev_map_z(enter, size(d%W,kind=int64), d%W)
    Call Dev_map_z(enter, size(d%C2,kind=int64), d%C2)
    Call Dev_map_z(enter, size(d%D2,kind=int64), d%D2)
    Call Dev_map_z(enter, size(d%X,kind=int64), d%X)
    Call Dev_map_z(enter, size(d%Y,kind=int64), d%Y)
    Call Dev_map_z(enter, size(d%vdet,kind=int64), d%vdet)
    Call Dev_map_z(enter, size(d%force,kind=int64), d%force)
    If (allocated(d%GT0)) then
       Call map_new(enter, size(d%GT0,kind=int64), d%GT0)
       Call map_new(enter, size(d%G0T,kind=int64), d%G0T)
       Call map_new(enter, size(d%G00,kind=int64), d%G00)
       Call map_new(enter, size(d%GTT,kind=int64), d%GTT)
    Endif
  End Subroutine map_group

  Subroutine Dev_group_free(d, G)
    Type (dev_group_t), intent(inout) :: d
    Complex (dp), contiguous, intent(inout) :: G(:,:,:,:)
    If (d%nw == 0) Return
    Call map_group(d, .false.)
    Call Dev_map_z(.false., size(G,kind=int64), G)
    If (allocated(d%GT0)) Deallocate (d%GT0, d%G0T, d%G00, d%GTT)
    If (allocated(d%Gst)) then
       Call Dev_map_z(.false., size(d%Gst,kind=int64), d%Gst)
       Deallocate (d%Gst)
    Endif
    If (allocated(d%Gsym)) then
       Call Dev_map_z(.false., size(d%Gsym,kind=int64), d%Gsym)
       Deallocate (d%Gsym)
    Endif
    d%nw = 0
    Deallocate (d%ids, d%stab_nt, d%U, d%V, d%L, d%det, d%SU, d%SV, d%SL, d%Sdet, d%phi, d%dv, d%vm, d%a, d%b, d%c, d%d, d%tau, d%phase, &
         & d%norm, d%logdet, d%bad, d%col, d%check, d%perm, d%ipiv, d%K, d%W, d%C2, d%D2, d%X, d%Y, d%vdet, d%force)
  End Subroutine Dev_group_free

  !> The group of the walker id and its lane there.
  Subroutine Dev_find_id(id, d, lane)
    Integer, intent(in) :: id
    Type (dev_group_t), pointer, intent(out) :: d
    Integer, intent(out) :: lane
    Integer :: i
    d => null()
    lane = 0
    Do i = 1, n_groups
       If (groups(i)%nw == 0) cycle
       lane = id-groups(i)%first_id+1
       If (lane < 1 .or. lane > groups(i)%nw) cycle
       d => groups(i)
       Return
    Enddo
    Call Dev_error('a slot was called for a walker that no group on the device holds')
  End Subroutine Dev_find_id

  Subroutine Dev_find(lanes, d, lane)
    Type (field_view_t), intent(in) :: lanes(:)
    Type (dev_group_t), pointer, intent(out) :: d
    Integer, intent(out) :: lane
    Call Dev_find_id(lanes(1)%logical_id, d, lane)
  End Subroutine Dev_find

  ! ---- factors of a time slice --------------------------------------------------------------------------------------------
  !> Phi of all vertices at slice t for the lanes, to the device.
  Subroutine Dev_slice_fields(d, w0, lanes, t)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, t
    Type (field_view_t), intent(in) :: lanes(:)
    Integer :: w, n
    Do w = 1, size(lanes)
       Do n = 1, model%nop
          d%phi(n,w0+w-1) = lanes(w)%sigma%Phi(n,t)
       Enddo
    Enddo
    Call Dev_put_z(size(d%phi,1)*size(lanes), d%phi(1,w0))
  End Subroutine Dev_slice_fields

  !> The matrices of all vertices of flavour fe at slice t, kind of Ker_vertex_matrices, from the fields on the device.
  Subroutine Dev_vertices(d, w0, nw, fe, t, kind_)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, fe, t, kind_
    Integer :: n, vert(model%nop), ms(model%nop)
    If (model%nop == 0) Return
    Do n = 1, model%nop
       vert(n) = n
       ms(n) = model%vms(n,fe)*nw
    Enddo
    Call Ker_vertex_matrices(model%nop, nw, size(d%phi,1), vert, kind_, model%vnp(:,fe), model%vus(:,fe), model%ves(:,fe), ms, &
         & model%vg(:,fe,t), d%phi(1,w0), size(model%umat), model%umat, size(model%eval), model%eval, size(d%vm), d%vm)
    d%launches = d%launches+1
  End Subroutine Dev_vertices

  !> The hopping of slice tl from the left and of slice tr from the right: A <- H_kl(tl) A H_kr(tr); kind 0: not on this side.
  !> A(n,nc) or A(nc,n) of every walker with distance sa in matrices, Y: work array of the same shape and distance 1.
  !> scale: the rows of the result times d%dv (needs the left side). moved present: the result may stay in Y, then moved = .true.
  Subroutine Dev_hop(d, nw, fe, kl, tl, kr, tr, nc, sa, A, Y, scale, moved)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, fe, kl, tl, kr, tr, nc, sa
    Complex (dp), intent(inout) :: A(*), Y(*)
    Logical, intent(in), optional :: scale
    Logical, intent(out), optional :: moved
    Logical :: in_y, last
    in_y = .false.
    last = .false.
    If (kr > 0) Call side(.false., kr, tr)
    If (present(scale)) last = scale
    If (kl > 0) Call side(.true., kl, tl)
    If (present(moved)) then
       moved = in_y
    elseif (in_y) then
       Call Ker_copy_out(model%n, nc, nw, sa, Y, A)
       d%launches = d%launches+1
    Endif
  Contains
    Subroutine side(left, kind_, slice)
      Logical, intent(in) :: left
      Integer, intent(in) :: kind_, slice
      Integer :: u, i, k, nu, np1, t, m0, j, todo(size(model%hops%pass)), n_todo
      Logical :: forward, final
      Associate (h => model%hops)
      nu = h%units(fe)
      t = slice
      If (t == 0) t = model%lt
      ! the matrix is the product of the units, in the order 1 ... nu for these kinds and nu ... 1 for the others
      forward = (kind_ == HOP .or. kind_ == HOP_HALF) .neqv. left
      n_todo = 0
      Do u = merge(1, nu, forward), merge(nu, 1, forward), merge(1, -1, forward)
         np1 = h%unit1(u+1,fe)-h%unit1(u,fe)
         Do i = 1, np1
            k = h%unit1(u,fe)+merge(np1-i, i-1, left)
            If (h%pass(k)%idle(min(kind_,size(h%pass(k)%idle,1)),min(t,size(h%pass(k)%idle,2)))) cycle
            n_todo = n_todo+1
            todo(n_todo) = k
         Enddo
      Enddo
      ! a scale needs a pass
      If (last .and. n_todo == 0) then
         n_todo = 1
         todo(1) = h%unit1(merge(nu, 1, forward),fe)
      Endif
      Do j = 1, n_todo
         k = todo(j)
         final = last .and. j == n_todo
         m0 = 0
         If (h%pass(k)%sk > 0) m0 = (kind_-1)*h%pass(k)%sk
         If (h%pass(k)%st > 0) m0 = m0+(t-1)*h%pass(k)%st
         If (h%pass(k)%sites > 0 .and. in_y) then
            Call Hop_by_products(h%pass(k), left, final, model%n, nc, nw, 1, sa, m0, h%cm, d%dv, Y, A)
            d%launches = d%launches+merge(2, 1, final)
            in_y = .false.
         elseif (h%pass(k)%sites > 0) then
            Call Hop_by_products(h%pass(k), left, final, model%n, nc, nw, sa, 1, m0, h%cm, d%dv, A, Y)
            d%launches = d%launches+merge(2, 1, final)
            in_y = .true.
         elseif (h%pass(k)%line > 0 .and. in_y) then
            Call in_place(k, m0, left, final, 1, Y)
         elseif (h%pass(k)%line > 0) then
            Call in_place(k, m0, left, final, sa, A)
         elseif (in_y) then
            Call one_pass(k, m0, left, final, 1, sa, Y, A)
            in_y = .false.
         else
            Call one_pass(k, m0, left, final, sa, 1, A, Y)
            in_y = .true.
         Endif
      Enddo
      End Associate
    End Subroutine side

    Subroutine one_pass(k, m0, left, scaled, sx, sy, X, Z)
      Integer, intent(in) :: k, m0, sx, sy
      Logical, intent(in) :: left, scaled
      Complex (dp), intent(inout) :: X(*), Z(*)
      Call Ker_lines(left, model%hops%pass(k)%is_real, scaled, merge(model%n,nc,left), merge(nc,model%n,left), model%n, nc, nw, sx, sy, &
           & model%hops%pass(k)%t1, model%hops%pass(k)%nt, size(model%hops%tile,2), model%hops%tile, size(model%hops%blk,2), model%hops%blk, &
           & size(model%hops%site), model%hops%site, m0, size(model%hops%rm), model%hops%rm, size(model%hops%cm), model%hops%cm, d%dv, X, Z)
      d%launches = d%launches+1
    End Subroutine one_pass

    Subroutine in_place(k, m0, left, scaled, sx, X)
      Integer, intent(in) :: k, m0, sx
      Logical, intent(in) :: left, scaled
      Complex (dp), intent(inout) :: X(*)
      Associate (h => model%hops)
        Call Ker_blocks(left, h%pass(k)%is_real, h%pass(k)%one, scaled, h%pass(k)%line, merge(model%n,nc,left), merge(nc,model%n,left), &
             & model%n, nc, nw, sx, h%pass(k)%b1, h%pass(k)%nb, size(h%blk,2), h%blk, size(h%site), h%site, m0+merge(0,h%pass(k)%tr,left), &
             & size(h%rm), h%rm, size(h%cm), h%cm, d%dv, X)
      End associate
      d%launches = d%launches+1
    End Subroutine in_place
  End Subroutine Dev_hop

  !> d%dv(i,w) = factor of the diagonal vertices n1..n2 (all of them by default) at site i, with the fields in d%phi.
  Subroutine Dev_site_factors(d, w0, nw, fe, t, adjoint, n1, n2)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, fe, t
    Logical, intent(in) :: adjoint
    Integer, intent(in), optional :: n1, n2
    Integer :: m1, m2
    m1 = 1
    m2 = model%nop
    If (present(n1)) m1 = n1
    If (present(n2)) m2 = n2
    Call Ker_site_factors(adjoint, d%n, nw, model%nop, m1, m2, model%vnp(1,fe), model%vps(1,fe), model%ves(1,fe), model%vg(1,fe,t), &
         & size(model%sites), model%sites, size(model%eval), model%eval, d%phi(1,w0), d%dv)
    d%launches = d%launches+2
  End Subroutine Dev_site_factors

  !> The same with the vertex matrices that Dev_vertices left in d%vm.
  Subroutine Dev_vertex_left(d, nw, fe, first, last, m, sa, A, Y)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, fe, first, last, m, sa
    Complex (dp), intent(inout) :: A(*), Y(*)
    Call run_chain(d, .true., nw, first, last, m, sa, A, model%nop, model%vnp(:,fe), model%vps(:,fe), model%vms(:,fe)*nw, &
         & model%vnp(:,fe)**2, size(d%vm), d%vm, Y)
  End Subroutine Dev_vertex_left

  Subroutine Dev_vertex_right(d, nw, fe, first, last, m, sa, A, Y)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, fe, first, last, m, sa
    Complex (dp), intent(inout) :: A(*), Y(*)
    Call run_chain(d, .false., nw, first, last, m, sa, A, model%nop, model%vnp(:,fe), model%vps(:,fe), model%vms(:,fe)*nw, &
         & model%vnp(:,fe)**2, size(d%vm), d%vm, Y)
  End Subroutine Dev_vertex_right

  ! Neighbouring small factors share one kernel, a large one gets its own.
  !> @brief One vertex on one side of A (m = n), for nw walkers. phi: the field of every walker.
  Subroutine Dev_one_vertex(d, left, nw, fe, n_op, t, kind_, phi, sa, A)
    Type (dev_group_t), intent(inout) :: d
    Logical, intent(in) :: left
    Integer, intent(in) :: nw, fe, n_op, t, kind_, sa
    Complex (dp), intent(in) :: phi(nw)
    Complex (dp), intent(inout) :: A(*)
    Integer :: np
    np = model%vnp(n_op,fe)
    If (np == 0) Return
    Call one_field(nw, phi, d%phi)
    Call Ker_vertex_matrices(1, nw, 1, [1], kind_, [np], model%vus(n_op,fe), model%ves(n_op,fe), [0], &
         & model%vg(n_op,fe,t), d%phi, size(model%umat), model%umat, size(model%eval), model%eval, size(d%vm), d%vm)
    d%launches = d%launches+1
    Call run_chain(d, left, nw, 1, 1, model%n, sa, A, 1, [np], model%vps(n_op,fe), [0], [np**2], size(d%vm), d%vm, d%X)
  End Subroutine Dev_one_vertex

  Subroutine one_field(nw, phi, buffer)
    Integer, intent(in) :: nw
    Complex (dp), intent(in) :: phi(nw)
    Complex (dp), intent(inout) :: buffer(nw)
    buffer = phi
    Call Dev_put_z(nw, buffer)
  End Subroutine one_field

  !> @brief A mapped array of the group that only some runs need.
  Subroutine Dev_need(d, what)
    Type (dev_group_t), intent(inout) :: d
    Character (len=*), intent(in) :: what
    Select case (what)
    case ('store')
       If (allocated(d%Gst)) Return
       Allocate (d%Gst(d%n,d%n,d%nfl,d%nw))
       Call map_new(.true., size(d%Gst,kind=int64), d%Gst)
    case ('symm')
       If (allocated(d%Gsym)) Return
       Allocate (d%Gsym(d%n,d%n,d%nfl,d%nw,merge(4,1,allocated(d%GT0))))
       Call map_new(.true., size(d%Gsym,kind=int64), d%Gsym)
    case default
       Call Dev_error('unknown array '//what)
    End select
  End Subroutine Dev_need

  Subroutine run_chain(d, left, nw, first, last, m, sa, A, nk, np, ps, ms, mw, nm, mats, Y)
    Type (dev_group_t), intent(inout) :: d
    Logical, intent(in) :: left
    Integer, intent(in) :: nw, first, last, m, sa, nk, np(nk), ps(nk), ms(nk), mw(nk), nm
    Complex (dp), intent(inout) :: A(*), Y(*)
    Complex (dp), intent(in) :: mats(nm)
    Integer :: step, k, c, list(nk)
    step = merge(1, -1, last >= first)
    If (nk == 0) Return
    c = 0
    Do k = first, last, step
       If (np(k) == 0) cycle
       If (np(k) <= NP_SMALL) then
          c = c+1
          list(c) = k
          cycle
       Endif
       Call flush_list()
       If (left) then
          Call Ker_big_left(model%n, m, nw, sa, A, np(k), ps(k), ms(k), mw(k), size(model%sites), model%sites, nm, mats, Y)
       else
          Call Ker_big_right(model%n, m, nw, sa, A, np(k), ps(k), ms(k), mw(k), size(model%sites), model%sites, nm, mats, Y)
       Endif
       d%launches = d%launches+2
    Enddo
    Call flush_list()
  Contains
    Subroutine flush_list()
      If (c == 0) Return
      If (left) then
         Call Ker_chain_left(model%n, m, nw, sa, A, c, np(list(1:c)), ps(list(1:c)), ms(list(1:c)), mw(list(1:c)), size(model%sites), &
              & model%sites, nm, mats)
      else
         Call Ker_chain_right(model%n, m, nw, sa, A, c, np(list(1:c)), ps(list(1:c)), ms(list(1:c)), mw(list(1:c)), size(model%sites), &
              & model%sites, nm, mats)
      Endif
      d%launches = d%launches+1
      c = 0
    End Subroutine flush_list
  End Subroutine run_chain

End Module dev_group_mod
#endif
