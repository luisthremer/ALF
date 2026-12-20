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
!> The kernel table: the device kernels a backend may replace by its own (ticket #35, ADR 0002).
!>
!> @details
!> A kernel is one device routine inside a device variant (gpu_*_mod in Prog/); a slot is an algorithm step whose variant
!> is chosen per run (slots/). Every replaceable kernel has an abstract interface here (its dummies are those the generic
!> kernel passes) and a procedure pointer kn_<name>, null by default. The generic kernel in Prog/ asks
!>     if (associated(kn_<name>)) then; call kn_<name>(...); return; endif
!> and else runs its own OpenMP body, so a backend that fills nothing runs every generic kernel. A backend fills an
!> accel_kernels_t and hands it to Kernels_install:
!>  - in Backend_install (Accel_init): the routines a build must use (work-arounds, native queue handles);
!>  - in Backend_start (Accel_start, after the settings are read): its own kernels. The debug key generic_kernels = .true.
!>    skips Backend_start, so every backend then runs the generic kernels (A/B check).
!> Kernels_get returns the table installed now (tests swap it). The blk_* entries are provisional, moved as is: the
!> backend's own sequence of a submatrix block; Prog runs correctly with all of them null.
!> Vendor-free: no technology name, no #if (CI check_vendor_names.py).
!--------------------------------------------------------------------
module accel_kernels_mod
  use iso_c_binding, only: c_int, c_ptr
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: accel_kernels_t, Kernels_install, Kernels_get
  public :: kn_copyz, kn_ident, kn_setd, kn_setl, kn_scale_cols, kn_diagabs, kn_divrows, kn_phase, &
       &    kn_scale_row1, kn_scale_col1, kn_triu, kn_perm, kn_perm_vec, kn_ct, kn_rowdiv, kn_colinv, &
       &    kn_tpup, kn_det_phase, kn_cgr_phase, kn_testscale, kn_prec, kn_scatter_rows, kn_vslice_r, kn_blk_gather, &
       &    kn_blk_scale, kn_sub_flush_gather, kn_corr, kn_cb_left, kn_cb_right, kn_dly_gpp, kn_dly_wrap, kn_nd, &
       &    kn_rk_gpp, kn_rk_accept, kn_tcorr, kn_lu_rhs, kn_vxb_init, kn_vxb_stream, kn_blk_setup, kn_blk_begin, &
       &    kn_blk_end, kn_blk_drain, kn_blk_report
  public :: kn_corr_note, kn_free_bytes

  abstract interface
    subroutine kn_copyz_if(n, a, b)
      integer, intent(in) :: n
      complex(kind=kind(0.d0)), target :: a(*), b(*)
    end subroutine kn_copyz_if
    subroutine kn_ident_if(n, ld, U)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*)
    end subroutine kn_ident_if
    subroutine kn_setd_if(n, D)
      integer, intent(in) :: n
      complex(kind=kind(0.d0)), target :: D(*)
    end subroutine kn_setd_if
    subroutine kn_setl_if(n, L)
      integer, intent(in) :: n
      real(kind=kind(0.d0)), target :: L(*)
    end subroutine kn_setl_if
    subroutine kn_scale_cols_if(n, ld, U, D)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*), D(*)
    end subroutine kn_scale_cols_if
    subroutine kn_diagabs_if(n, ld, U, D)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*), D(*)
    end subroutine kn_diagabs_if
    subroutine kn_divrows_if(n, ld, U, D)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*), D(*)
    end subroutine kn_divrows_if
    subroutine kn_phase_if(n, ld, U, sgn, cj, tau, cs)
      integer, intent(in) :: n, ld, sgn
      logical, intent(in) :: cj
      complex(kind=kind(0.d0)), target :: U(*), tau(*), cs(*)
    end subroutine kn_phase_if
    subroutine kn_scale_row1_if(n, ld, U, cs)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*), cs(*)
    end subroutine kn_scale_row1_if
    subroutine kn_scale_col1_if(n, ld, U, cs)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: U(*), cs(*)
    end subroutine kn_scale_col1_if
    subroutine kn_triu_if(n, ld, U, ldr, R)
      integer, intent(in) :: n, ld, ldr
      complex(kind=kind(0.d0)), target :: U(*), R(*)
    end subroutine kn_triu_if
    subroutine kn_perm_if(mode, n, X, ldx, perm, W, ldw)
      integer, intent(in) :: mode, n, ldx, ldw
      complex(kind=kind(0.d0)), target :: X(*), W(*)
      integer, target :: perm(*)
    end subroutine kn_perm_if
    subroutine kn_perm_vec_if(n, L, perm, W)
      integer, intent(in) :: n
      real(kind=kind(0.d0)), target :: L(*), W(*)
      integer, target :: perm(*)
    end subroutine kn_perm_vec_if
    subroutine kn_ct_if(n, A, lda, B, ldb)
      integer, intent(in) :: n, lda, ldb
      complex(kind=kind(0.d0)), target :: A(*), B(*)
    end subroutine kn_ct_if
    subroutine kn_rowdiv_if(n, lda, A, D)
      integer, intent(in) :: n, lda
      complex(kind=kind(0.d0)), target :: A(*), D(*)
    end subroutine kn_rowdiv_if
    subroutine kn_colinv_if(n, lda, A, D)
      integer, intent(in) :: n, lda
      complex(kind=kind(0.d0)), target :: A(*), D(*)
    end subroutine kn_colinv_if
    subroutine kn_tpup_if(n, T, R, Dr, Dl)
      integer, intent(in) :: n
      complex(kind=kind(0.d0)), target :: T(*), R(*), Dr(*), Dl(*)
    end subroutine kn_tpup_if
    subroutine kn_det_phase_if(n, ld, A, ipiv, cs)
      integer, intent(in) :: n, ld
      complex(kind=kind(0.d0)), target :: A(*), cs(*)
      integer, target :: ipiv(*)
    end subroutine kn_det_phase_if
    subroutine kn_cgr_phase_if(n, ld, T, tau, cs, nvar, sgn, bad, ph0, dev)
      integer, intent(in) :: n, ld, nvar, sgn, bad, dev
      complex(kind=kind(0.d0)), intent(in) :: ph0
      complex(kind=kind(0.d0)), target :: T(*), tau(*), cs(*)
    end subroutine kn_cgr_phase_if
    subroutine kn_testscale_if(n, D, r, bad)
      integer, intent(in) :: n, bad
      complex(kind=kind(0.d0)), target :: D(*)
      real(kind=kind(0.d0)), target :: r(*)
    end subroutine kn_testscale_if
    subroutine kn_prec_if(n, A, B, r)
      integer, intent(in) :: n
      complex(kind=kind(0.d0)), target :: A(*), B(*)
      real(kind=kind(0.d0)), target :: r(*)
    end subroutine kn_prec_if
    subroutine kn_scatter_rows_if(nd, ncol, P, M, ld, W, ldw)
      integer, intent(in) :: nd, ncol, ld, ldw
      integer, target :: P(*)
      complex(kind=kind(0.d0)), target :: M(*), W(*)
    end subroutine kn_scatter_rows_if
    subroutine kn_vslice_r_if(nd, ncol, ld, nf, t, cj, desc, ldptr, ldm, nop, ldn, vr_ptr, vr_ent, &
        & V_meta, V_type, nsig, V_exp, M)
      integer, intent(in) :: nd, ncol, ld, nf, t, ldptr, ldm, nop, ldn
      logical, intent(in) :: cj, desc
      integer, target :: vr_ptr(*), vr_ent(*), V_meta(*), V_type(*)
      complex(kind=kind(0.d0)), target :: nsig(*), V_exp(*), M(*)
    end subroutine kn_vslice_r_if
    subroutine kn_blk_gather_if(nfl, nfa, nfb, ld, b, nd, G, bsk, gbk)
      integer, intent(in) :: nfl, nfa, nfb, ld, b, nd
      complex(kind=kind(0.d0)), target :: G(*), gbk(*)
      integer, target :: bsk(*)
    end subroutine kn_blk_gather_if
    subroutine kn_blk_scale_if(nfl, nfa, nfb, ld, b, nd, ldc, G, bsk, cbk)
      integer, intent(in) :: nfl, nfa, nfb, ld, b, nd, ldc
      complex(kind=kind(0.d0)), target :: G(*), cbk(*)
      integer, target :: bsk(*)
    end subroutine kn_blk_scale_if
    subroutine kn_sub_flush_gather_if(G, ld, nrow, S, k, nf, C, Qt, slot, ldslot)
      integer, intent(in) :: ld, nrow, k, nf, ldslot
      complex(kind=kind(0.d0)), target :: G(*), C(*), Qt(*)
      integer, target :: S(*), slot(*)
    end subroutine kn_sub_flush_gather_if
    subroutine kn_corr_if(kind_k, k, n, norb, nfl, ns, sq3, wr, wi, ld, g, jc, inv, acc, acc0)
      integer, intent(in) :: kind_k, k, n, norb, nfl, ld
      real(kind=kind(0.d0)), intent(in) :: ns, sq3, wr, wi
      complex(kind=kind(0.d0)), target :: g(*), acc(*), acc0(*)
      integer, target :: jc(*), inv(*)
    end subroutine kn_corr_if
    subroutine kn_cb_left_if(M, ld, ncol, e1, e2, k, tl, meta, P, R, C)
      integer, intent(in) :: ld, ncol, e1, e2, k, tl
      complex(kind=kind(0.d0)), target :: M(*), C(*)
      integer, target :: meta(*), P(*)
      real(kind=kind(0.d0)), target :: R(*)
    end subroutine kn_cb_left_if
    subroutine kn_cb_right_if(M, ld, nrow, e1, e2, k, tl, meta, P, R, C)
      integer, intent(in) :: ld, nrow, e1, e2, k, tl
      complex(kind=kind(0.d0)), target :: M(*), C(*)
      integer, target :: meta(*), P(*)
      real(kind=kind(0.d0)), target :: R(*)
    end subroutine kn_cb_right_if
    subroutine kn_dly_gpp_if(G, X, Y, ld, jcnt, p, res)
      integer, intent(in) :: ld, jcnt, p
      complex(kind=kind(0.d0)), target :: G(*), X(*), Y(*)
      real(kind=kind(0.d0)), target :: res(*)
    end subroutine kn_dly_gpp_if
    subroutine kn_dly_wrap_if(G, X, Y, ld, nd, jcnt, n, t, dir, r, eo, nt, nsig, ldn, vexp)
      integer, intent(in) :: ld, nd, jcnt, n, t, dir, r, eo, nt, ldn
      complex(kind=kind(0.d0)), target :: G(*), X(*), Y(*), nsig(*), vexp(*)
    end subroutine kn_dly_wrap_if
    subroutine kn_nd_if(rows, M, ld, len, nf, t, n1, n2, mode, sf, tw, ldm, nop, ldn, ldg, Vmeta, Vtype, &
        & Vg, VE, ph4, nsig, VP, VM, VU, Vx)
      logical, intent(in) :: rows
      integer, intent(in) :: ld, len, nf, t, n1, n2, mode, sf, tw, ldm, nop, ldn, ldg
      complex(kind=kind(0.d0)), target :: M(*), Vg(*), nsig(*), VM(*), VU(*), Vx(*)
      integer, target :: Vmeta(*), Vtype(*), VP(*)
      real(kind=kind(0.d0)), target :: VE(*), ph4(*)
    end subroutine kn_nd_if
    subroutine kn_rk_gpp_if(G, ld, P, r, buf)
      integer, intent(in) :: ld, r
      complex(kind=kind(0.d0)), target :: G(*), buf(*)
      integer, target :: P(*)
    end subroutine kn_rk_gpp_if
    subroutine kn_rk_accept_if(G, ld, nd, P, r, W, C, T)
      integer, intent(in) :: ld, nd, r
      complex(kind=kind(0.d0)), target :: G(*), W(*), C(*), T(*)
      integer, target :: P(*)
    end subroutine kn_rk_accept_if
    !> time-displaced correlation sums of one observable kind (gpu_measure_mod k_tcorr): tacc(:,nt+1,:,:,k..)
    subroutine kn_tcorr_if(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, nd, GT0, G0T, G00, GTT, inv)
      integer, intent(in) :: k, kind_k, nt, N, Norb, NFL, NSUN, nd
      real(kind=kind(0.d0)), intent(in) :: wr, wi
      complex(kind=kind(0.d0)), intent(in) :: GT0(nd,nd,NFL), G0T(nd,nd,NFL), G00(nd,nd,NFL), GTT(nd,nd,NFL)
      integer, intent(in) :: inv(N,Norb)
    end subroutine kn_tcorr_if
    !> LU of the right-hand side of the stabilisation's CGR (sA, st_ipiv of device_memory_mod),
    !> as la_zgetrf(n, n, sA, n, st_ipiv, info)
    subroutine kn_lu_rhs_if(n, info)
      integer, intent(in) :: n
      integer, intent(out) :: info
    end subroutine kn_lu_rhs_if
    !> start of the native vertex-block kernel on the backend's queue; 0 = ready
    integer(c_int) function kn_vxb_init_if()
      import :: c_int
    end function kn_vxb_init_if
    !> the stream the native vertex-block kernel is launched on (c_null_ptr: the default stream)
    integer(int64) function kn_free_bytes_if()
      import :: int64
    end function kn_free_bytes_if
    type(c_ptr) function kn_vxb_stream_if()
      import :: c_ptr
    end function kn_vxb_stream_if
    !> PROVISIONAL, moved as is (ticket #35; the speed phase redesigns the submissions): the backend's own sequence of the
    !> device steps of a submatrix block (gpu_lowrank_mod).  Setup once at the first block: .true. = the backend runs the
    !> blocks; line = the info line to write (also when .false.).
    logical function kn_blk_setup_if(nd, ndim, line)
      integer, intent(in) :: nd, ndim
      character(len=*), intent(out) :: line
    end function kn_blk_setup_if
    !> open a block: the principal block G0(B,B) of the sites bsd (device_memory_mod) into gb(1:b,1:b,1:nfl)
    subroutine kn_blk_begin_if(nfl, nfm, b, nd, v1, dv, gb)
      integer, intent(in) :: nfl, nfm(2), b, nd, v1, dv
      complex(kind=kind(0.d0)), intent(inout) :: gb(nd,nd,2)
    end subroutine kn_blk_begin_if
    !> close a block at slice t: scale G0 with the block's wrap factors zab, flush the pending sites (jc, S, M) of every
    !> flavour, upload the block's fields; vsite(v,nf) = site of vertex v, bidx = block index of a site (both read only)
    subroutine kn_blk_end_if(t, nfl, nfm, b, nd, ndim, v1, dv, vlast, zab, jc, S, M, bidx, vsite, nv, nflg)
      integer, intent(in) :: t, nfl, nfm(2), b, nd, ndim, v1, dv, vlast, nv, nflg
      complex(kind=kind(0.d0)), intent(in) :: zab(nd,2,2), M(nd,nd,nflg)
      integer, intent(in) :: jc(nflg), S(nd,nflg), bidx(ndim,nflg), vsite(nv,nflg)
    end subroutine kn_blk_end_if
    !> wait for every queued block operation (before any other device work or host read of G)
    subroutine kn_blk_drain_if()
    end subroutine kn_blk_drain_if
    !> end of run: drain, and the info line of the block path ('' = none)
    subroutine kn_blk_report_if(line)
      character(len=*), intent(out) :: line
    end subroutine kn_blk_report_if
  end interface

  !> the table a backend fills (null components: the generic kernel runs)
  type :: accel_kernels_t
     procedure(kn_copyz_if), pointer, nopass :: copyz => null()
     procedure(kn_ident_if), pointer, nopass :: ident => null()
     procedure(kn_setd_if), pointer, nopass :: setd => null()
     procedure(kn_setl_if), pointer, nopass :: setl => null()
     procedure(kn_scale_cols_if), pointer, nopass :: scale_cols => null()
     procedure(kn_diagabs_if), pointer, nopass :: diagabs => null()
     procedure(kn_divrows_if), pointer, nopass :: divrows => null()
     procedure(kn_phase_if), pointer, nopass :: phase => null()
     procedure(kn_scale_row1_if), pointer, nopass :: scale_row1 => null()
     procedure(kn_scale_col1_if), pointer, nopass :: scale_col1 => null()
     procedure(kn_triu_if), pointer, nopass :: triu => null()
     procedure(kn_perm_if), pointer, nopass :: perm => null()
     procedure(kn_perm_vec_if), pointer, nopass :: perm_vec => null()
     procedure(kn_ct_if), pointer, nopass :: ct => null()
     procedure(kn_rowdiv_if), pointer, nopass :: rowdiv => null()
     procedure(kn_colinv_if), pointer, nopass :: colinv => null()
     procedure(kn_tpup_if), pointer, nopass :: tpup => null()
     procedure(kn_det_phase_if), pointer, nopass :: det_phase => null()
     procedure(kn_cgr_phase_if), pointer, nopass :: cgr_phase => null()
     procedure(kn_testscale_if), pointer, nopass :: testscale => null()
     procedure(kn_prec_if), pointer, nopass :: prec => null()
     procedure(kn_scatter_rows_if), pointer, nopass :: scatter_rows => null()
     procedure(kn_vslice_r_if), pointer, nopass :: vslice_r => null()
     procedure(kn_blk_gather_if), pointer, nopass :: blk_gather => null()
     procedure(kn_blk_scale_if), pointer, nopass :: blk_scale => null()
     procedure(kn_sub_flush_gather_if), pointer, nopass :: sub_flush_gather => null()
     procedure(kn_corr_if), pointer, nopass :: corr => null()
     procedure(kn_cb_left_if), pointer, nopass :: cb_left => null()
     procedure(kn_cb_right_if), pointer, nopass :: cb_right => null()
     procedure(kn_dly_gpp_if), pointer, nopass :: dly_gpp => null()
     procedure(kn_dly_wrap_if), pointer, nopass :: dly_wrap => null()
     procedure(kn_nd_if), pointer, nopass :: nd => null()
     procedure(kn_rk_gpp_if), pointer, nopass :: rk_gpp => null()
     procedure(kn_rk_accept_if), pointer, nopass :: rk_accept => null()
     procedure(kn_tcorr_if), pointer, nopass :: tcorr => null()
     procedure(kn_lu_rhs_if), pointer, nopass :: lu_rhs => null()
     procedure(kn_vxb_init_if), pointer, nopass :: vxb_init => null()
     procedure(kn_free_bytes_if), pointer, nopass :: free_bytes => null()
     procedure(kn_vxb_stream_if), pointer, nopass :: vxb_stream => null()
     procedure(kn_blk_setup_if), pointer, nopass :: blk_setup => null()
     procedure(kn_blk_begin_if), pointer, nopass :: blk_begin => null()
     procedure(kn_blk_end_if), pointer, nopass :: blk_end => null()
     procedure(kn_blk_drain_if), pointer, nopass :: blk_drain => null()
     procedure(kn_blk_report_if), pointer, nopass :: blk_report => null()
     character(len=64) :: corr_note = ''   ! appended to the info line of the device observables
  end type accel_kernels_t

  ! the installed table, as module procedure pointers (a call through a pointer component with an assumed-size actual
  ! is rejected by gfortran 16, see linalg_mod)
  procedure(kn_copyz_if), pointer, protected :: kn_copyz => null()
  procedure(kn_ident_if), pointer, protected :: kn_ident => null()
  procedure(kn_setd_if), pointer, protected :: kn_setd => null()
  procedure(kn_setl_if), pointer, protected :: kn_setl => null()
  procedure(kn_scale_cols_if), pointer, protected :: kn_scale_cols => null()
  procedure(kn_diagabs_if), pointer, protected :: kn_diagabs => null()
  procedure(kn_divrows_if), pointer, protected :: kn_divrows => null()
  procedure(kn_phase_if), pointer, protected :: kn_phase => null()
  procedure(kn_scale_row1_if), pointer, protected :: kn_scale_row1 => null()
  procedure(kn_scale_col1_if), pointer, protected :: kn_scale_col1 => null()
  procedure(kn_triu_if), pointer, protected :: kn_triu => null()
  procedure(kn_perm_if), pointer, protected :: kn_perm => null()
  procedure(kn_perm_vec_if), pointer, protected :: kn_perm_vec => null()
  procedure(kn_ct_if), pointer, protected :: kn_ct => null()
  procedure(kn_rowdiv_if), pointer, protected :: kn_rowdiv => null()
  procedure(kn_colinv_if), pointer, protected :: kn_colinv => null()
  procedure(kn_tpup_if), pointer, protected :: kn_tpup => null()
  procedure(kn_det_phase_if), pointer, protected :: kn_det_phase => null()
  procedure(kn_cgr_phase_if), pointer, protected :: kn_cgr_phase => null()
  procedure(kn_testscale_if), pointer, protected :: kn_testscale => null()
  procedure(kn_prec_if), pointer, protected :: kn_prec => null()
  procedure(kn_scatter_rows_if), pointer, protected :: kn_scatter_rows => null()
  procedure(kn_vslice_r_if), pointer, protected :: kn_vslice_r => null()
  procedure(kn_blk_gather_if), pointer, protected :: kn_blk_gather => null()
  procedure(kn_blk_scale_if), pointer, protected :: kn_blk_scale => null()
  procedure(kn_sub_flush_gather_if), pointer, protected :: kn_sub_flush_gather => null()
  procedure(kn_corr_if), pointer, protected :: kn_corr => null()
  procedure(kn_cb_left_if), pointer, protected :: kn_cb_left => null()
  procedure(kn_cb_right_if), pointer, protected :: kn_cb_right => null()
  procedure(kn_dly_gpp_if), pointer, protected :: kn_dly_gpp => null()
  procedure(kn_dly_wrap_if), pointer, protected :: kn_dly_wrap => null()
  procedure(kn_nd_if), pointer, protected :: kn_nd => null()
  procedure(kn_rk_gpp_if), pointer, protected :: kn_rk_gpp => null()
  procedure(kn_rk_accept_if), pointer, protected :: kn_rk_accept => null()
  procedure(kn_tcorr_if), pointer, protected :: kn_tcorr => null()
  procedure(kn_lu_rhs_if), pointer, protected :: kn_lu_rhs => null()
  procedure(kn_vxb_init_if), pointer, protected :: kn_vxb_init => null()
  procedure(kn_free_bytes_if), pointer, protected :: kn_free_bytes => null()
  procedure(kn_vxb_stream_if), pointer, protected :: kn_vxb_stream => null()
  procedure(kn_blk_setup_if), pointer, protected :: kn_blk_setup => null()
  procedure(kn_blk_begin_if), pointer, protected :: kn_blk_begin => null()
  procedure(kn_blk_end_if), pointer, protected :: kn_blk_end => null()
  procedure(kn_blk_drain_if), pointer, protected :: kn_blk_drain => null()
  procedure(kn_blk_report_if), pointer, protected :: kn_blk_report => null()
  character(len=64), protected :: kn_corr_note = ''
  type(accel_kernels_t), save :: installed

contains

  !> @brief Installs the table \p t: every kn_<name> points to its component (null: the generic kernel).
  subroutine Kernels_install(t)
    type(accel_kernels_t), intent(in) :: t
    installed = t
    kn_copyz => t%copyz
    kn_ident => t%ident
    kn_setd => t%setd
    kn_setl => t%setl
    kn_scale_cols => t%scale_cols
    kn_diagabs => t%diagabs
    kn_divrows => t%divrows
    kn_phase => t%phase
    kn_scale_row1 => t%scale_row1
    kn_scale_col1 => t%scale_col1
    kn_triu => t%triu
    kn_perm => t%perm
    kn_perm_vec => t%perm_vec
    kn_ct => t%ct
    kn_rowdiv => t%rowdiv
    kn_colinv => t%colinv
    kn_tpup => t%tpup
    kn_det_phase => t%det_phase
    kn_cgr_phase => t%cgr_phase
    kn_testscale => t%testscale
    kn_prec => t%prec
    kn_scatter_rows => t%scatter_rows
    kn_vslice_r => t%vslice_r
    kn_blk_gather => t%blk_gather
    kn_blk_scale => t%blk_scale
    kn_sub_flush_gather => t%sub_flush_gather
    kn_corr => t%corr
    kn_cb_left => t%cb_left
    kn_cb_right => t%cb_right
    kn_dly_gpp => t%dly_gpp
    kn_dly_wrap => t%dly_wrap
    kn_nd => t%nd
    kn_rk_gpp => t%rk_gpp
    kn_rk_accept => t%rk_accept
    kn_tcorr => t%tcorr
    kn_lu_rhs => t%lu_rhs
    kn_vxb_init => t%vxb_init
    kn_free_bytes => t%free_bytes
    kn_vxb_stream => t%vxb_stream
    kn_blk_setup => t%blk_setup
    kn_blk_begin => t%blk_begin
    kn_blk_end => t%blk_end
    kn_blk_drain => t%blk_drain
    kn_blk_report => t%blk_report
    kn_corr_note = t%corr_note
  end subroutine Kernels_install

  !> @brief The table installed now (a backend adds to it; tests save and restore it).
  function Kernels_get() result(t)
    type(accel_kernels_t) :: t
    t = installed
  end function Kernels_get

end module accel_kernels_mod
