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
!> The owner of all device memory of the device path, and its synchronisation points (ticket luisthremer/ALF#21,
!> spec stories 28-31, design principle 16).
!>
!> @details
!> Every array that lives on the device is declared here and is mapped and unmapped only here (Dev_map_* /
!> Dev_unmap_*: `target enter data` / `target exit data`). The kernels of the device variants in Prog use the arrays (use association) in
!> their target regions and pass them to the la_* building blocks; they never map, unmap or copy.
!>
!> Every host <-> device copy is a synchronisation point: Sync_to_device(name, n, x) / Sync_to_host(name, n, x) copy the n
!> contiguous elements that start at x (complex; _r real, _i integer) and add n * (bytes per element) to the counter of the
!> point `name`. No generic name: x is passed by sequence association (an element such as G_d(1,1,nf) starts the copy),
!> which a generic interface does not allow. The name is
!> written at the call site, so every copy is visible in the code; the counters are printed at the end of the run (GPU INFO
!> box "host/device copies", Sync_write_info): bytes per sweep and per point. The copy is never switched off: on the host
!> backend (GPU=host, no device) the OpenMP runtime makes it a no-op, the count stays, so CI sees the same bytes per sweep
!> as a device. A copy that depends on a run-time switch could be skipped by mistake: the stale copy of G14 again.
!>
!> Why the copies go through these routines (KNOWN_ISSUES G14): with nvfortran 26.11 a `target update` of an array that is
!> use-associated from another module, in a module whose target regions do not name it, did not reach the mapped copy
!> (stale data, no error). Here the update names the explicit-shape dummy x, whose address the OpenMP runtime looks up in
!> its table of mapped data; it does not depend on where the array is declared. So no `!$omp target update` may appear
!> outside this module, and no `target enter/exit data` of these arrays (CI check testsuite/Build.tests/check_device_memory.py).
!> The actual of x must be contiguous (a whole array or a section such as G_d(:,:,nf), passed as G_d(1,1,nf)).
!>
!> Debug build: `sync_skip = "<name>"` in the debug namelist makes the point <name> skip its copy (it is still counted and
!> marked). It is the negative control of the replay test: on a device the stale copy must be seen (seam S2).
!>
!> Layout of the arrays: see the header of Prog/montecarlo/gpu_state_mod.F90 (model mirror, walker state) and the modules named
!> in the sections below (their kernels are the only users).
!--------------------------------------------------------------------
module device_memory_mod
  Use iso_fortran_env, only: int64, error_unit
  Use field_state_mod, only: local_update_t
  Use iso_c_binding, only: c_intptr_t, c_loc, c_associated
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use linalg_mod, only: la_device_sync
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan, Resident_error, Resident_add
  Use accel_kernels_mod, only: kn_free_bytes
  !$ Use omp_lib, only: omp_is_initial_device
  Use debug_config_mod, only: Debug_get
  Use config_text_mod, only: CFG_VLEN
  Implicit none
  Private

  ! ---- synchronisation points ----
  Public :: Sync_to_device, Sync_to_host, Sync_to_device_r, Sync_to_host_r, Sync_to_device_i, Sync_to_host_i
  Public :: Sync_to_device_addr
  Public :: Sync_sweep, Sync_write_info, Sync_reset, Sync_bytes, Sync_skipped
  Public :: SYNC_SETUP, SYNC_RUN
  Public :: Sync_count, SYNC_H2D, SYNC_D2H                                             ! copies a backend makes itself
  ! ---- model mirror and walker state (gpu_state_mod) ----
  Public :: V_NMAX
  Public :: hop_start, hop_meta, hop_P, hop_Rval, hop_Cval, hop_gptr, hop_aux, hop_At, hop_Ac, vr_ptr, vr_ent
  Public :: V_meta, V_type, V_P, V_exp, V_U, V_M, V_E, V_g, V_phi4, nsigma_d, nsigma_t
  Public :: G_d, udv_U, udv_V, udv_D, udv_L, udw_U, udw_V, udw_D, udw_L, GT0_d, G0T_d, GTT_d
  Public :: scr_c, scr_vec, scr_r, scr_ipiv, scr_work
  Public :: Dev_model_bytes, Dev_map_state, Dev_unmap_state, Dev_map_g, Dev_unmap_g
  ! ---- kernel work arrays ----
  Public :: Hd, Dev_map_hopd                                                           ! gpu_wrap_mod
  Public :: dev_test, Dev_map_test, Dev_unmap_test                                     ! self-tests of gpu_wrap_mod
  Public :: rk_g, rk_w, rk_c, rk_t, rk_p, G_st_d                                       ! gpu_update_mod
  Public :: Dev_map_rank, Dev_unmap_rank, Dev_map_gstore, Dev_unmap_gstore
  Public :: X_d, Y_d, gbuf, res2, S_d, M_d, slot_d, M_pk, bsd, bS_d, gbd, cbuf, bsd2, pk_d   ! gpu_lowrank_mod
  Public :: gp_d, gb_d, gw_d, gt_d
  Public :: Dev_map_lowrank, Dev_unmap_lowrank, Dev_map_lowrank_blk, Dev_unmap_lowrank_blk
  Public :: Dev_map_lowrank_gen, Dev_unmap_lowrank_gen, Dev_map_lowrank_fuse, Dev_unmap_lowrank_fuse
  Public :: vrk, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d             ! gpu_vxblock_mod
  Public :: Gs, Bm, KA, CT, RT, TC, BR, WM, WI
  Public :: Dev_map_vxblock, Dev_unmap_vxblock, XP, Dev_map_vxhost, Dev_unmap_vxhost
  Public :: sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_nrm, st_Lt, st_pw   ! gpu_stab_mod
  Public :: st_ipvt, st_perm, st_ipiv, udw_det, udv_det, p_wf, p_S, p_R, wk_c, wk_r
  Public :: Dev_map_stab, Dev_unmap_stab, Dev_map_proj, Dev_unmap_proj, Dev_map_walkers, Dev_unmap_walkers
  Public :: bg_G, bg_T, bg_T2, bg_W, bg_s, Dev_map_bgs, Dev_unmap_bgs                ! gpu_stab_mod, decompose gpu_stab_bgs
  Public :: G00_d, t_H1, t_H2, t_V1i, t_U2h, t_old, t_GR, t_tau, t_D3, t_Dm1, t_Dm2, t_Rs  ! gpu_tau_mod
  Public :: t_ipvt, t_ipiv, t_work
  Public :: Dev_map_tau, Dev_map_tau_work, Dev_unmap_tau
  Public :: o_jc, ob_ti, ob_te, ob_tc, ob_tg, ob_vacc, ob_tx, ob_w, acc, acc0, tacc, tacc0   ! gpu_measure_mod
  Public :: Asy, Bsy, Tmp, Gw, Ts, ft_P, ft_X, ft_Y
  Public :: Dev_obs_table_bytes, Dev_resident_idle, ob_scalar_d, ob_weight_d
  Public :: Dev_map_obs, Dev_unmap_obs, Dev_map_obs_tau, Dev_unmap_obs_tau, Dev_map_symm, Dev_unmap_symm
  Public :: Dev_map_obs_gw, Dev_unmap_obs_gw, Dev_map_obs_ts, Dev_unmap_obs_ts
  Public :: Dev_map_ft_phase, Dev_unmap_ft_phase, Dev_map_ft_work, Dev_unmap_ft_work
  Public :: lg_O, lg_ooff, lg_alpha, lg_Z, lg_F, Dev_map_langevin, Dev_unmap_langevin  ! gpu_langevin_mod

  ! Width one: only the mapping lifetime belongs to the physical allocation.
  ! No walker, host address or validity is selected through module state.
  Logical :: g_mapped = .false., g_busy = .false.
  Logical :: obs_tables_mapped = .false.
  Integer(int64) :: g_revision = 0, g_epoch = 0
  ! Each wk_c slot may be consumed only once, even through copied metadata.
  Integer(int64), allocatable :: g_saved(:)
  Public :: Dev_require_free_slot, Dev_check_updates

  !> @brief Exclusive use of the mapped G_d by one explicitly named walker.
  !> @details Allocate once with Dev_map_g. A host allocation must remain
  !> contiguous and in place until release. Its address is compared only,
  !> never dereferenced. The caller passes the actual GR for each copy.
  Type, public :: G_mirror_t
     private
     Integer :: walker = -1, slot = 0
     Integer(int64) :: revision = -1, epoch = -1
     Integer(c_intptr_t) :: host_base = 0
     Logical :: outstanding = .false., parked = .false.
     Logical, allocatable :: host_ok(:), device_ok(:)
   contains
     procedure :: acquire => g_acquire
     procedure :: owner => g_owner
     procedure :: bind_updates => g_bind_updates
     procedure :: bound => g_bound
     procedure :: device_valid => g_device_valid
     procedure :: park => g_park
     procedure :: resume => g_resume
     procedure :: retire => g_retire
     procedure :: dealloc => g_dealloc
     procedure :: host_read => g_host_read
     procedure :: device_read => g_device_read
     procedure :: host_wrote => g_host_wrote
     procedure :: device_wrote => g_device_wrote
     procedure :: to_device => g_to_device
     procedure :: to_host => g_to_host
     procedure :: fetch => g_fetch
     procedure :: complete => g_complete
     procedure :: release => g_release
  End type G_mirror_t

  ! One physical entry per resident ID. Only allocation state and a monotonically
  ! increasing stamp live here. Each walker carries its own capability.
  Type, public :: resident_range_t
     Private
     Integer :: pos=0
     Integer(int64) :: stamp=0
  End type
  Type :: mapping_t
     Integer(int64) :: stamp=0
     Logical :: pending=.false., host_valid=.false., proposal=.false.
  End type
  Type(mapping_t), allocatable :: mapped(:)
  Integer(int64) :: next_stamp=0
  Type(resident_plan_t), protected, public :: residence
  Complex(Kind=Kind(0.d0)), allocatable, public :: phase_d(:,:)
  Real(Kind=Kind(0.d0)), allocatable, public :: prepared_d(:,:)
  Integer(int64), allocatable, public :: philox_request_d(:,:), philox_words_d(:,:)
  Real(Kind=Kind(0.d0)), allocatable, public :: philox_draws_d(:,:)
  Public :: Sync_to_device_i64, Sync_to_host_i64
  Public :: Dev_resident_proposal
  Integer, allocatable, public :: local_fl_d(:)
  Complex(Kind=Kind(0.d0)), allocatable, public :: local_xy_d(:,:,:,:), local_factor_d(:,:,:)
  Complex(Kind=Kind(0.d0)), allocatable, public :: local_ratio_d(:,:), local_command_d(:,:)
  Public :: Dev_resident_factor, Dev_resident_origin, Dev_resident_active, Dev_map_tables, Dev_unmap_tables
  Complex(Kind=Kind(0.d0)), allocatable, public :: group_hop(:,:,:,:,:), hop_work(:,:,:)
  Public :: Dev_resident_member, Dev_initial_target
  Public :: Dev_resident_map, Dev_resident_publish, Dev_resident_begin, Dev_resident_end
  Public :: Dev_resident_check, Dev_resident_fetch, Dev_resident_unmap, Dev_resident_host_valid

  !> @brief Per-walker device state.
  !> @details A walker holds either a width-one G lease or a resident range.
  !> The latter keeps its own stack boundary and tau interval across visits.
  Type, public :: Device_workspace
     Type(G_mirror_t) :: g
     Type(resident_range_t) :: range
     Logical :: stack_on_device=.false., host_sweep=.false., tau_active=.false.
     Integer :: stack_front=0, stack_direction=0, tau_interval=0
     Real (Kind=Kind(0.d0)), allocatable :: t_rw(:), st_rw(:)
     Complex (Kind=Kind(0.d0)), allocatable :: st_work(:), bg_hc(:,:)
     Logical, allocatable :: w_det_ok(:,:), st_det_ok(:,:)
   contains
     procedure :: require_idle => device_require_idle
     procedure :: dealloc => device_dealloc
  End type Device_workspace

  !> Copies of one synchronisation point before the first sweep (set-up) and during the sweeps.
  Integer, Parameter :: SYNC_SETUP = 1, SYNC_RUN = 2
  Integer, Parameter :: H2D = 1, D2H = 2
  Integer, Parameter :: SYNC_H2D = H2D, SYNC_D2H = D2H
  Integer, Parameter :: SP_MAX = 128, SP_LEN = 48

  Integer :: phase = SYNC_SETUP
  Integer(int64) :: n_sweeps = 0
  Integer :: n_sp = 0
  Character (len=SP_LEN) :: sp_name(SP_MAX)
  Integer :: sp_dir(SP_MAX)
  Integer(int64) :: sp_calls(SP_MAX, 2), sp_bytes(SP_MAX, 2)
  Logical :: skip_read = .false.
  Character (len=CFG_VLEN) :: skip_name = ''      ! the full setting value: a longer one never matches a point (SP_LEN)
  Integer(int64) :: n_skipped = 0

  ! ================= model mirror and walker state (filled and documented by Prog/montecarlo/gpu_state_mod.F90) =================
  Integer, Parameter :: V_NMAX = 8         ! largest operator N the device kernels accept (gpu_supported refuses larger)
  Integer,                 Allocatable :: hop_start(:), hop_meta(:,:), hop_P(:)
  Real    (Kind=Kind(0.d0)), Allocatable :: hop_Rval(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: hop_Cval(:)
  Integer,                 Allocatable :: V_meta(:,:,:), V_type(:), V_P(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: V_exp(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: V_U(:), V_M(:), V_g(:,:)
  Real    (Kind=Kind(0.d0)), Allocatable :: V_E(:)
  Real    (Kind=Kind(0.d0)) :: V_phi4(-2:2)
  Complex (Kind=Kind(0.d0)), Allocatable :: nsigma_d(:,:)
  Integer,                 Allocatable :: nsigma_t(:)
  Integer,                 Allocatable :: hop_gptr(:), hop_aux(:,:), vr_ptr(:,:), vr_ent(:,:)
  Real    (Kind=Kind(0.d0)), Allocatable :: hop_At(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: hop_Ac(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: G_d(:,:,:)                       ! (Ndim,Ndim,N_FL)
  Complex (Kind=Kind(0.d0)), Allocatable :: udv_U(:,:,:,:), udv_V(:,:,:,:)   ! (Ndim,Ndim,NSTM,N_FL_eff)
  Complex (Kind=Kind(0.d0)), Allocatable :: udv_D(:,:,:)                     ! (Ndim,NSTM,N_FL_eff)  default
  Real    (Kind=Kind(0.d0)), Allocatable :: udv_L(:,:,:)                     ! (Ndim,NSTM,N_FL_eff)  STABLOG
  Complex (Kind=Kind(0.d0)), Allocatable :: udw_U(:,:,:,:), udw_V(:,:,:,:)   ! (Ndim,Ndim,2,N_FL_eff) udvl, udvr
  Complex (Kind=Kind(0.d0)), Allocatable :: udw_D(:,:,:)                     ! (Ndim,2,N_FL_eff)
  Real    (Kind=Kind(0.d0)), Allocatable :: udw_L(:,:,:)                     ! (Ndim,2,N_FL_eff)
  ! only if Ltau = 1; target: the device variant of the slot time_displaced hands pointers to them to TAU_M
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: GT0_d(:,:,:), G0T_d(:,:,:), GTT_d(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: scr_c(:,:,:), scr_vec(:,:), scr_work(:)
  Real    (Kind=Kind(0.d0)), Allocatable :: scr_r(:,:)
  Integer,                 Allocatable :: scr_ipiv(:)

  ! ================= gpu_wrap_mod: dense hopping product (gpu_hopd); self-test buffer =================
  Complex (Kind=Kind(0.d0)), Allocatable :: Hd(:,:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: dev_test(:,:)

  ! ================= gpu_update_mod: rank-r update scratch, copy of G of the global tau moves =================
  Complex (Kind=Kind(0.d0)), Allocatable :: rk_g(:), rk_w(:), rk_c(:), rk_t(:)
  Integer, Allocatable :: rk_p(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: G_st_d(:,:,:)

  ! ================= gpu_lowrank_mod: delayed / submatrix update =================
  Complex (Kind=Kind(0.d0)), Allocatable :: X_d(:,:,:), Y_d(:,:,:)       ! (Ndim, nd, N_FL)
  Complex (Kind=Kind(0.d0)), Allocatable :: gbuf(:)                      ! (2*nd+1) gather buffer, device + host
  Real    (Kind=Kind(0.d0)), Allocatable :: res2(:)                      ! (2) single-thread result
  Integer, Allocatable :: S_d(:)                                         ! (nd) S of one flavour
  Complex (Kind=Kind(0.d0)), Allocatable :: M_d(:,:)                     ! (nd, nd) M of one flavour (flush)
  Integer, Allocatable :: slot_d(:,:)                                    ! (Ndim, N_FL) site -> position in S
  Complex (Kind=Kind(0.d0)), Allocatable :: M_pk(:)                      ! (nd*nd) packed M of one flavour (flush)
  Complex (Kind=Kind(0.d0)), Allocatable :: gbd(:,:,:), cbuf(:,:)        ! block mode
  Integer, Allocatable :: bsd(:,:), bS_d(:,:)
  Integer, Allocatable :: bsd2(:,:)                                      ! sycl_blkfuse: second buffer of the block sites
  Complex (Kind=Kind(0.d0)), Allocatable :: pk_d(:)                      ! sycl_blkfuse: packed block-end data
  Integer :: gp_d(V_NMAX) = 0                                            ! general vertices: sites, block, W, Tri
  Complex (Kind=Kind(0.d0)) :: gb_d(V_NMAX*V_NMAX), gw_d(V_NMAX*V_NMAX), gt_d(V_NMAX*V_NMAX)

  ! ================= gpu_vxblock_mod: vertex blocks (Target: the native kernels take their addresses) =================
  Integer, Allocatable, Target :: vrk(:), vn(:), vact(:), vacc(:), vpl(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: vex(:,:,:), vhs(:)
  Real    (Kind=Kind(0.d0)), Allocatable, Target :: vrw(:,:)
  Integer, Allocatable, Target :: bv(:,:), bS(:,:), bsz(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: ph_d(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: WM(:,:,:,:,:,:)
  Integer, Allocatable, Target :: WI(:,:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: Gs(:,:,:), Bm(:,:,:), KA(:,:,:), CT(:,:,:), RT(:,:,:), TC(:,:,:), BR(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: XP(:,:)        ! gpu_vxb_host: packed block buffer (allocated by vxb_alloc)

  ! ================= gpu_stab_mod: stabilisation work, determinants, projector, walker slots =================
  Complex (Kind=Kind(0.d0)), Allocatable :: sA(:,:), sB(:,:), sC(:,:), st_Gn(:,:), st_Gt(:,:), st_tau(:), st_Dl(:), st_c(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: udw_det(:,:), udv_det(:,:)

  ! Resident QR, one matrix per simultaneous walker. Only the block
  ! reflector and norm scratch are also used by the larger tau solve.
  Complex (Kind=Kind(0.d0)), allocatable, public :: gs_a(:,:,:), gs_b(:,:,:), gs_c(:,:,:)
  Complex (Kind=Kind(0.d0)), allocatable, public :: gs_vectors(:,:,:), gs_gram(:,:,:), gs_work(:,:,:)
  Complex (Kind=Kind(0.d0)), allocatable, public :: gs_tau(:,:), gs_d(:,:), gs_phase(:,:), gs_result(:)
  Real (Kind=Kind(0.d0)), allocatable, public :: gs_norm(:,:), gs_check(:,:)
  Integer, allocatable, public :: gs_perm(:,:), gs_sign(:)
  Real    (Kind=Kind(0.d0)), Allocatable :: st_r(:), st_nrm(:), st_Lt(:), st_pw(:)
  Integer, Allocatable :: st_ipvt(:), st_perm(:), st_ipiv(:)
  ! experimental decompose gpu_stab_bgs (block Gram-Schmidt): b x b Gram / Cholesky factor, panel triangle and its update,
  ! N x b projection coefficients, b power-of-two column scales
  Complex (Kind=Kind(0.d0)), Allocatable :: bg_G(:,:), bg_T(:,:), bg_T2(:,:), bg_W(:,:)
  Real    (Kind=Kind(0.d0)), Allocatable :: bg_s(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: p_wf(:,:,:,:), p_S(:,:), p_R(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: wk_c(:,:)
  Real    (Kind=Kind(0.d0)), Allocatable :: wk_r(:,:)

  ! ================= gpu_tau_mod: time-displaced pass =================
  Complex (Kind=Kind(0.d0)), Allocatable, Target :: G00_d(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: t_H1(:,:), t_H2(:,:), t_V1i(:,:), t_U2h(:,:), t_old(:,:,:), t_GR(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: t_tau(:), t_D3(:), t_Dm1(:), t_Dm2(:), t_work(:)
  Real    (Kind=Kind(0.d0)), Allocatable :: t_Rs(:,:)
  Integer, Allocatable :: t_ipvt(:), t_ipiv(:)

  ! Grouped CGR2_2, one pair of extended systems per simultaneous walker.
  Complex (Kind=Kind(0.d0)), allocatable, public :: gt_h1(:,:,:), gt_h2(:,:,:), gt_columns(:,:,:)
  Complex (Kind=Kind(0.d0)), allocatable, public :: gt_tau(:,:), gt_d3(:,:)
  Integer, allocatable, public :: gt_perm(:,:)
  Real (Kind=Kind(0.d0)), allocatable, public :: gt_check(:,:)

  ! ================= gpu_measure_mod: observables, Fourier transform =================
  ! plan tables of Predefined_Obs_device: index tables (ob_ti), Wick terms (ob_te, ob_tc), targets of local helpers (ob_tg);
  ! partner table o_jc of Latt%imj; accumulators: correlations (acc, acc0, tacc, tacc0), local observables (ob_vacc);
  ! sign tables of the reconstruction steps (ob_tx, static), weights of the bosonic fields of a measurement (ob_w, per call)
  Integer, Allocatable :: o_jc(:,:), ob_ti(:), ob_te(:,:), ob_tg(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: ob_scalar_d(:,:), ob_weight_d(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: ob_tc(:), ob_vacc(:)
  Real (Kind=Kind(0.d0)), Allocatable :: ob_tx(:), ob_w(:)
  Complex (Kind=Kind(0.d0)), Allocatable :: acc(:,:,:,:,:), acc0(:,:), tacc(:,:,:,:,:), tacc0(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: Asy(:,:,:), Bsy(:,:,:), Tmp(:,:), Gw(:,:,:), Ts(:,:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable :: ft_P(:,:), ft_X(:,:), ft_Y(:,:)

  ! ================= gpu_langevin_mod: Langevin forces =================
  Complex (Kind=Kind(0.d0)), Allocatable :: lg_O(:), lg_alpha(:,:), lg_Z(:,:), lg_F(:,:)
  Integer, Allocatable :: lg_ooff(:,:)

contains

  !====================================================================
  ! Synchronisation points
  !====================================================================

  !> @brief One sweep of one walker begins (hook Device_load): later copies count as copies of the sweeps.
  Subroutine Sync_sweep()
    phase = SYNC_RUN
    n_sweeps = n_sweeps + 1
  end Subroutine Sync_sweep

  !> @brief Counters to zero, set-up phase, nothing skipped (unit tests).
  Subroutine Sync_reset()
    n_sp = 0; phase = SYNC_SETUP; n_sweeps = 0; n_skipped = 0
  end Subroutine Sync_reset

  !> Bytes copied so far in phase \p ph (SYNC_SETUP, SYNC_RUN) at the points named \p name (all points if name = '').
  Integer(int64) Function Sync_bytes(ph, name)
    Integer, intent(in) :: ph
    Character (len=*), intent(in) :: name
    Integer :: i
    Sync_bytes = 0
    Do i = 1, n_sp
       If (len_trim(name) == 0 .or. sp_name(i) == name) Sync_bytes = Sync_bytes + sp_bytes(i, ph)
    Enddo
  end Function Sync_bytes

  !> Copies skipped so far by the debug switch sync_skip.
  Integer(int64) Function Sync_skipped()
    Sync_skipped = n_skipped
  end Function Sync_skipped

  !> Counts a copy of n elements of nb bytes at the point (name, dir); .true. = skip the copy (debug switch sync_skip).
  Logical Function count_point(name, dir, n, nb)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: dir, n, nb
    Character (len=CFG_VLEN) :: v
    If (.not. skip_read) then
       skip_read = .true.
       If (Debug_get('sync_skip', v)) skip_name = v
    Endif
    call add_bytes(name, dir, int(n, int64)*int(nb, int64))
    count_point = .false.
    If (len_trim(skip_name) > 0) count_point = (trim(skip_name) == trim(name))
    If (count_point) n_skipped = n_skipped + 1
  end Function count_point

  !> One call of the point (name, dir) with nbytes bytes in the current phase (a new point is registered).
  Subroutine add_bytes(name, dir, nbytes)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: dir
    Integer(int64), intent(in) :: nbytes
    Integer :: i, k
    k = 0
    Do i = 1, n_sp
       If (sp_dir(i) == dir) then
          If (sp_name(i) == name) then
             k = i
             Exit
          Endif
       Endif
    Enddo
    If (k == 0 .and. n_sp < SP_MAX) then
       n_sp = n_sp + 1; k = n_sp
       sp_name(k) = name; sp_dir(k) = dir
       sp_calls(k, :) = 0; sp_bytes(k, :) = 0
    Endif
    If (k > 0) then
       sp_calls(k, phase) = sp_calls(k, phase) + 1
       sp_bytes(k, phase) = sp_bytes(k, phase) + nbytes
    Endif
  end Subroutine add_bytes

  !> @brief Counts a copy that a backend makes itself (an init map, a copy on its own queue) at the point \p name:
  !> \p dir = SYNC_H2D or SYNC_D2H, \p nbytes bytes. The debug switch sync_skip does not apply (the copy is made).
  Subroutine Sync_count(name, dir, nbytes)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: dir
    Integer(int64), intent(in) :: nbytes
    If (nbytes <= 0) Return
    call add_bytes(name, dir, nbytes)
  end Subroutine Sync_count

  !> @brief H->D of the n complex numbers at x (a mapped array or a contiguous part of it), point \p name.
  Subroutine Sync_to_device(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: x(n)
    If (n <= 0) Return
    If (count_point(name, H2D, n, 16)) Return
    !$omp target update to(x)
  end Subroutine Sync_to_device

  !> @brief D->H of the n complex numbers at x, point \p name.
  Subroutine Sync_to_host(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(n)
    If (n <= 0) Return
    If (count_point(name, D2H, n, 16)) Return
    !$omp target update from(x)
  end Subroutine Sync_to_host

  !> @brief H->D of the n reals at x, point \p name.
  Subroutine Sync_to_device_r(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(in) :: x(n)
    If (n <= 0) Return
    If (count_point(name, H2D, n, 8)) Return
    !$omp target update to(x)
  end Subroutine Sync_to_device_r

  !> @brief D->H of the n reals at x, point \p name.
  Subroutine Sync_to_host_r(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: x(n)
    If (n <= 0) Return
    If (count_point(name, D2H, n, 8)) Return
    !$omp target update from(x)
  end Subroutine Sync_to_host_r

  !> @brief Upload packed 64-bit integers through a counted synchronisation point.
  Subroutine Sync_to_device_i64(name,n,x)
    Character(*), intent(in) :: name
    Integer, intent(in) :: n
    Integer(int64), intent(in) :: x(n)
    If (n<=0) return
    If (count_point(name,H2D,n,storage_size(x)/8)) return
    !$omp target update to(x)
  End Subroutine Sync_to_device_i64

  !> @brief Retrieve packed 64-bit integers through a counted synchronisation point.
  Subroutine Sync_to_host_i64(name,n,x)
    Character(*), intent(in) :: name
    Integer, intent(in) :: n
    Integer(int64), intent(inout) :: x(n)
    If (n<=0) return
    If (count_point(name,D2H,n,storage_size(x)/8)) return
    !$omp target update from(x)
  End Subroutine Sync_to_host_i64

  !> @brief Copy a backend list of mapped matrix addresses.
  !> @details The address kind determines the transfer size.
  Subroutine Sync_to_device_addr(name,n,x)
    Character(*), intent(in) :: name
    Integer, intent(in) :: n
    Integer(c_intptr_t), intent(in) :: x(n)
    If (n<=0) Return
    If (count_point(name,H2D,n,storage_size(x)/8)) Return
    !$omp target update to(x)
  End Subroutine

  !> @brief H->D of the n integers at x, point \p name.
  Subroutine Sync_to_device_i(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Integer, intent(in) :: x(n)
    If (n <= 0) Return
    If (count_point(name, H2D, n, storage_size(x)/8)) Return
    !$omp target update to(x)
  end Subroutine Sync_to_device_i

  !> @brief D->H of the n integers at x, point \p name.
  Subroutine Sync_to_host_i(name, n, x)
    Character (len=*), intent(in) :: name
    Integer, intent(in) :: n
    Integer, intent(inout) :: x(n)
    If (n <= 0) Return
    If (count_point(name, D2H, n, storage_size(x)/8)) Return
    !$omp target update from(x)
  end Subroutine Sync_to_host_i

  !> @brief Writes the box "host/device copies" (bytes per sweep, per point) to the open \p unit.
  Subroutine Sync_write_info(unit)
    Integer, intent(in) :: unit
    Integer(int64) :: b(2, 2), per
    Integer :: i, ph, d
    Character (len=9), parameter :: dname(2) = [ 'to device', 'to host  ' ]
    b = 0
    Do i = 1, n_sp
       Do ph = 1, 2
          b(sp_dir(i), ph) = b(sp_dir(i), ph) + sp_bytes(i, ph)
       Enddo
    Enddo
    per = 0
    If (n_sweeps > 0) per = nint(real(b(1,SYNC_RUN) + b(2,SYNC_RUN), kind(0.d0))/real(n_sweeps, kind(0.d0)), int64)
    Write(unit,'(A)') ' ---------------------- GPU INFO: host/device copies ----------------------'
    Write(unit,'(A,I0)') ' Sweeps (walker sweeps) : ', n_sweeps
    Write(unit,'(A,I0,A,I0,A,I0,A)') ' Bytes per sweep        : ', per, ' (sweeps: to device ', b(H2D,SYNC_RUN), &
         & ', to host ', b(D2H,SYNC_RUN), ' bytes in all)'
    Write(unit,'(A,I0,A,I0,A)') ' Bytes at set-up        : to device ', b(H2D,SYNC_SETUP), ', to host ', b(D2H,SYNC_SETUP), &
         & ' (before the first sweep)'
    If (len_trim(skip_name) > 0) Write(unit,'(A,I0,A)') ' DEBUG sync_skip        : "'//trim(skip_name)//'", ', n_skipped, &
         & ' copies skipped'
    Write(unit,'(A)') ' Synchronisation point                             direction   calls set-up/sweeps   bytes set-up/sweeps'
    Do i = 1, n_sp
       d = sp_dir(i)
       Write(unit,'(1X,A48,2X,A9,2X,I8,A1,I0,2X,I12,A1,I0)') sp_name(i), dname(d), sp_calls(i,1), '/', sp_calls(i,2), &
            & sp_bytes(i,1), '/', sp_bytes(i,2)
    Enddo
    Write(unit,'(A)') ' --------------------------------------------------------------------------'
  end Subroutine Sync_write_info

  !====================================================================
  ! Residency: device allocation of each group of arrays (the host arrays are allocated and filled by their module first)
  !====================================================================

  !> @brief Bytes of the immutable model tables, including any padding.
  !> @details Measure the actual flattened model after construction. Mutable
  !> fields are counted per owner by Resident_plan. Each table is uploaded
  !> by an explicit-shape Sync_* call with a default integer element count.
  Integer(int64) Function Dev_model_bytes() Result(total)
    total=0
    Call table(size(hop_start,kind=int64),storage_size(hop_start)/8)
    Call table(size(hop_meta,kind=int64),storage_size(hop_meta)/8)
    Call table(size(hop_P,kind=int64),storage_size(hop_P)/8)
    Call table(size(hop_Rval,kind=int64),storage_size(hop_Rval)/8)
    Call table(size(hop_Cval,kind=int64),storage_size(hop_Cval)/8)
    Call table(size(V_meta,kind=int64),storage_size(V_meta)/8)
    Call table(size(V_type,kind=int64),storage_size(V_type)/8)
    Call table(size(V_P,kind=int64),storage_size(V_P)/8)
    Call table(size(V_exp,kind=int64),storage_size(V_exp)/8)
    Call table(size(V_U,kind=int64),storage_size(V_U)/8)
    Call table(size(V_M,kind=int64),storage_size(V_M)/8)
    Call table(size(V_E,kind=int64),storage_size(V_E)/8)
    Call table(size(V_g,kind=int64),storage_size(V_g)/8)
    Call table(size(V_phi4,kind=int64),storage_size(V_phi4)/8)
    Call table(size(nsigma_t,kind=int64),storage_size(nsigma_t)/8)
    Call table(size(hop_gptr,kind=int64),storage_size(hop_gptr)/8)
    Call table(size(hop_aux,kind=int64),storage_size(hop_aux)/8)
    Call table(size(hop_At,kind=int64),storage_size(hop_At)/8)
    Call table(size(hop_Ac,kind=int64),storage_size(hop_Ac)/8)
    Call table(size(vr_ptr,kind=int64),storage_size(vr_ptr)/8)
    Call table(size(vr_ent,kind=int64),storage_size(vr_ent)/8)
  Contains
    Subroutine table(n,bytes)
      Integer(int64), intent(in) :: n
      Integer, intent(in) :: bytes
      If (n>huge(0)) Call Resident_error('size overflow in model table')
      Call Resident_add(total,n*bytes)
    End Subroutine
  End Function

  !> @brief Establish the physical arrays for all groups before any sweep.
  !> @details Capacity on a real target, first that applies: the optional limit (setting device_memory_gb) together with the
  !> free bytes the backend reports; the reported free bytes alone; without a query of the backend one trial allocation of
  !> the planned total, released again. On the initial device the limit exercises the check without a fictitious size.
  Subroutine Dev_resident_map(s,free_limit)
    Type(resident_shape_t), intent(in) :: s
    Integer(int64), optional, intent(in) :: free_limit
    Integer(int64) :: free,budget
    Integer :: n,nf,ne,ns,nw,eq,nt,nb,stat
    Logical :: initial
    Character(192) :: diagnostic,philox_reason
    If (allocated(mapped) .or. allocated(G_d) .or. g_mapped) Call Resident_error('mapping already live')
    Call Resident_plan(s,residence)
    initial=Dev_initial_target()
    residence%initial=initial
    free=huge(free)
    If (.not.initial.and.associated(kn_free_bytes)) free=kn_free_bytes()
    If (present(free_limit)) free=min(free,free_limit)
    If (free<0) Call Resident_error('invalid free memory')
    budget=(free/5)*4+mod(free,5_int64)*4/5
    If (.not.initial.and..not.associated(kn_free_bytes).and..not.present(free_limit)) budget=trial_bytes(residence%total_bytes)
    residence%budget=budget
    Write(diagnostic,'(a,i0,a,i0,a,i0)') ' width=',s%width,' bytes=',residence%total_bytes,' budget=',budget
    If (residence%total_bytes>budget) Call Resident_error('insufficient device memory'//trim(diagnostic))
    n=s%n
    nw=s%owners
    nf=nw*s%nfl
    ne=nw*s%nfe
    ns=s%nstm
    nb=s%bands
    eq=max(1,s%eq_slots*nw)
    nt=max(1,s%tau_slots*nw)
    Allocate(mapped(nw),G_d(n,n,nf),nsigma_d(s%nop,s%ltrot*nw),phase_d(s%nfl+1,nw),prepared_d(2,nw), &
         & udv_U(n,n,ns,ne),udv_V(n,n,ns,ne),udv_D(n,ns,ne),udv_det(ns,ne), &
         & udw_U(n,n,2,ne),udw_V(n,n,2,ne),udw_D(n,2,ne),udw_det(2,ne), &
         & acc(s%sites,1,nb,nb,eq),acc0(nb,eq),ob_vacc(max(1,s%local_values*nw)),stat=stat)
    If (stat/=0) Call Resident_error('allocation failed'//trim(diagnostic))
    If (s%measure_steps>0) Then
       nf=s%width*s%nfl
       Allocate(ob_scalar_d(s%measure_steps,s%width),ob_weight_d(s%measure_steps,s%width),Gw(n,n,nf),stat=stat)
       If (stat/=0) Call Resident_error('measurement allocation failed'//trim(diagnostic))
       If (s%with_tau) Then
          Allocate(Ts(n,n,nf,4),stat=stat)
          If (stat/=0) Call Resident_error('measurement allocation failed'//trim(diagnostic))
       Endif
    Endif
    If (s%with_local) Then
       Allocate(local_fl_d(s%nfe),local_xy_d(n,2,s%nfe,s%width),local_factor_d(2,s%nfe,s%width), &
            & local_ratio_d(s%nfe,s%width),local_command_d(2,s%width),stat=stat)
       If (stat/=0) Call Resident_error('allocation failed'//trim(diagnostic))
    Endif
    If (s%with_tau) Then
       nf=s%width*s%nfl
       Allocate(GT0_d(n,n,nf),G0T_d(n,n,nf),GTT_d(n,n,nf),G00_d(n,n,nf), &
            & tacc(s%sites,s%times,nb,nb,nt),tacc0(nb,nt),stat=stat)
       If (stat/=0) Call Resident_error('allocation failed'//trim(diagnostic))
    Endif
    If (s%with_stab) Then
       Block
         Integer :: m,width
         Character(192) :: reason
         m=n*merge(2,1,s%with_tau)
         width=s%width
         Allocate(gs_a(n,n,width),gs_b(n,n,width),gs_c(n,n,width), &
              & gs_vectors(m,m,width),gs_gram(m,m,width),gs_work(m,m,width), &
              & gs_tau(n,width),gs_d(n,width),gs_phase(8,width),gs_result(width), &
              & gs_norm(m,width),gs_check(4,width),gs_perm(n,width),gs_sign(width),stat=stat,errmsg=reason)
         If (stat/=0) Call Resident_error('stabilisation allocation failed'//trim(diagnostic)//' '//trim(reason))
       End Block
    Endif
    If (s%with_tau_solver) Then
       Allocate(gt_h1(2*n,2*n,s%width),gt_h2(2*n,2*n,s%width),gt_tau(2*n,s%width),gt_d3(2*n,s%width), &
            & gt_perm(2*n,s%width),gt_columns(4,n,s%width),gt_check(9,s%width),stat=stat)
       If (stat/=0) Call Resident_error('tau allocation failed'//trim(diagnostic))
    Endif
    If (s%dense) Then
       Allocate(group_hop(n,n,s%width,s%nfl,4),hop_work(n,n,s%width),stat=stat)
       If (stat/=0) Call Resident_error('allocation failed'//trim(diagnostic))
    Endif
    If (s%with_philox) Then
       Allocate(philox_request_d(8,s%width),philox_words_d(8,s%width),philox_draws_d(4,s%width), &
            & stat=stat,errmsg=philox_reason)
       If (stat/=0) Call Resident_error('Philox allocation failed'//trim(diagnostic)//' '//trim(philox_reason))
    Endif
    ! A target enter data failure is fatal in the OpenMP runtime (no STAT).
    ! Publish the sizes before invoking it, including on an allocation race.
    If (.not.initial) Then
       Write(error_unit,'(2a)') 'Resident group mapping',trim(diagnostic)
       Flush(error_unit)
    Endif
    If (s%dense) Then
       !$omp target enter data map(alloc:group_hop,hop_work)
    Endif
    If (s%with_local) Then
       !$omp target enter data map(alloc:local_fl_d,local_xy_d,local_factor_d,local_ratio_d,local_command_d)
    Endif
    If (s%with_philox) Then
       !$omp target enter data map(alloc:philox_request_d,philox_words_d,philox_draws_d)
    Endif
    !$omp target enter data map(alloc:G_d,nsigma_d,phase_d,prepared_d)
    !$omp target enter data map(alloc:udv_U,udv_V,udv_D,udv_det,udw_U,udw_V,udw_D,udw_det)
    !$omp target enter data map(alloc:acc,acc0,ob_vacc)
    If (s%measure_steps>0) Then
       !$omp target enter data map(alloc:ob_scalar_d,ob_weight_d,Gw)
       If (s%with_tau) Then
          !$omp target enter data map(alloc:Ts)
       Endif
       ! Unused entries of the single packed scalar download stay zero.
       ob_scalar_d=0
       Call Sync_to_device('observable tables',size(ob_scalar_d),ob_scalar_d)
       Call map_obs_tables()
    Endif
    If (s%with_stab) Then
       !$omp target enter data map(alloc:gs_a,gs_b,gs_c,gs_vectors,gs_gram,gs_work)
       !$omp target enter data map(alloc:gs_tau,gs_d,gs_phase,gs_result,gs_norm,gs_check,gs_perm,gs_sign)
    Endif
    If (s%with_tau_solver) Then
       !$omp target enter data map(alloc:gt_h1,gt_h2,gt_tau,gt_d3,gt_perm,gt_columns,gt_check)
    Endif
    If (s%with_tau) Then
       !$omp target enter data map(alloc:GT0_d,G0T_d,GTT_d,G00_d,tacc,tacc0)
       tacc=0
       tacc0=0
    Endif
    acc=0
    acc0=0
    ob_vacc=0
  End Subroutine

  !> Largest known size of the device memory without a query: the wanted bytes if one allocation of them works, else 0.
  Integer(int64) Function trial_bytes(wanted)
    Use omp_lib, only: omp_get_default_device
    Use iso_c_binding, only: c_size_t,c_int,c_ptr,c_associated
    Integer(int64), intent(in) :: wanted
    Type(c_ptr) :: trial
    Interface
       Type(c_ptr) Function target_alloc(bytes,device) bind(c,name='omp_target_alloc')
         Import :: c_ptr,c_size_t,c_int
         Integer(c_size_t), value :: bytes
         Integer(c_int), value :: device
       End Function
       Subroutine target_free(pointer,device) bind(c,name='omp_target_free')
         Import :: c_ptr,c_int
         Type(c_ptr), value :: pointer
         Integer(c_int), value :: device
       End Subroutine
    End Interface
    trial_bytes=0
    trial=target_alloc(int(wanted,c_size_t),int(omp_get_default_device(),c_int))
    If (.not.c_associated(trial)) Return
    Call target_free(trial,int(omp_get_default_device(),c_int))
    trial_bytes=wanted
  End Function

  Subroutine renew(r)
    Type(resident_range_t), intent(inout) :: r
    If (next_stamp==huge(next_stamp)) Call Resident_error('range generation exhausted')
    next_stamp=next_stamp+1
    r%stamp=next_stamp
    mapped(r%pos)%stamp=r%stamp
  End Subroutine

  Subroutine validate(r)
    Type(resident_range_t), intent(in) :: r
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (r%pos<1 .or. r%pos>size(mapped)) Call Resident_error('invalid range')
    If (r%stamp==0 .or. mapped(r%pos)%stamp/=r%stamp) Call Resident_error('stale range')
  End Subroutine

  !> @brief Check an explicit physical flavour origin against its logical owner.
  !> @details A pending write makes the entire owner inaccessible to readers.
  Subroutine Dev_resident_check(r,id,parameter_group,flavour)
    Type(resident_range_t), intent(in) :: r
    Integer, intent(in) :: id,parameter_group,flavour
    Call validate(r)
    Associate(s=>residence%shape)
      If (id/=s%first_id+(r%pos-1) .or. parameter_group/=s%parameter_group) Call Resident_error('wrong owner')
      If (flavour/=1+(r%pos-1)*s%nfl) Call Resident_error('wrong flavour')
    End Associate
    If (mapped(r%pos)%pending) Call Resident_error('pending work')
  End Subroutine

  !> @brief Is the full host copy current?
  !> @details A checkpoint can consume it after a successful fetch.
  Logical Function Dev_resident_host_valid(r,id,parameter_group)
    Type(resident_range_t), intent(in) :: r
    Integer, intent(in) :: id,parameter_group
    Call validate(r)
    Call Dev_resident_check(r,id,parameter_group,1+(r%pos-1)*residence%shape%nfl)
    Dev_resident_host_valid=mapped(r%pos)%host_valid
  End Function

  !> @brief Upload a new owner's entire initial state and its empty bin.
  !> @details Calls after setup cannot overwrite live state, even via copied metadata.
  Subroutine Dev_resident_publish(r,id,parameter_group)
    Type(resident_range_t), intent(inout) :: r
    Integer, intent(in) :: id,parameter_group
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (r%stamp/=0) Call Resident_error('range already published')
    Associate(s=>residence%shape)
      If (id<s%first_id .or. id>s%first_id+(s%owners-1) .or. parameter_group/=s%parameter_group) &
           & Call Resident_error('wrong owner')
      r%pos=1+(id-s%first_id)
    End Associate
    If (mapped(r%pos)%stamp/=0) Call Resident_error('duplicate owner')
    Call resident_copy(r%pos,.true.)
    Call renew(r)
    mapped(r%pos)%host_valid=.true.
  End Subroutine

  !> @brief Lock an entire group, including exclusive use of concurrent scratch.
  !> @details Every owner must be initialised before the first group starts.
  !> Validate every ID before invalidating any host copy.
  Subroutine Dev_resident_begin(r,ids,parameter_group,first)
    Type(resident_range_t), intent(inout) :: r(:)
    Integer, intent(in) :: ids(:),parameter_group
    Integer, intent(out) :: first
    Integer :: k
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (any(mapped%stamp==0)) Call Resident_error('incomplete setup')
    If (any(mapped%pending)) Call Resident_error('pending work')
    If (size(r)/=residence%shape%width .or. size(ids)/=size(r)) Call Resident_error('incomplete group')
    Call validate(r(1))
    first=r(1)%pos
    If (mod(first-1,size(r))/=0) Call Resident_error('crossed group')
    Do k=1,size(r)
       Call validate(r(k))
       Call Dev_resident_check(r(k),ids(k),parameter_group,1+(r(k)%pos-1)*residence%shape%nfl)
       If (r(k)%pos-first/=k-1) Call Resident_error('noncontiguous group')
    Enddo
    Do k=1,size(r)
       Call renew(r(k))
       mapped(r(k)%pos)%pending=.true.
       mapped(r(k)%pos)%host_valid=.false.
    Enddo
  End Subroutine

  !> @brief Check where a target region actually executes.
  !> @details A selected backend and the reported device count alone do not prove offload.
  Logical Function Dev_initial_target() Result(initial)
    initial=.true.
    !$omp target map(from:initial)
    !$ initial=omp_is_initial_device()
    !$omp end target
  End Function

  !> @brief Validate a complete locked range used by one numerical operation.
  !> @details Indices refer to the physical reservation and are one-based.
  Subroutine Dev_resident_active(first,width,accepting)
    Integer, intent(in) :: first,width
    Logical, intent(in), optional :: accepting
    Logical :: proposal
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (width/=residence%shape%width) Call Resident_error('incomplete group')
    If (first<1 .or. first>size(mapped)-width+1) Call Resident_error('crossed group')
    If (mod(first-1,width)/=0) Call Resident_error('crossed group')
    If (.not.all(mapped(first:first+(width-1))%pending)) Call Resident_error('inactive range')
    proposal=.false.
    If (present(accepting)) proposal=accepting
    If (any(mapped(first:first+(width-1))%proposal.neqv.proposal)) Call Resident_error('unfinished proposal')
  End Subroutine

  !> @brief Reserve the current group scratch between a proposal and its decision.
  !> @details Ending the group, starting another ratio or accepting twice would lose ownership.
  Subroutine Dev_resident_proposal(first,width,opening)
    Integer, intent(in) :: first,width
    Logical, intent(in) :: opening
    Call Dev_resident_active(first,width,.not.opening)
    If (.not.residence%shape%with_local) Call Resident_error('local scheme')
    mapped(first:first+(width-1))%proposal=opening
  End Subroutine

  !> @brief Verify a member against the physical order of a group operation.
  !> @details Staging may write only a fresh slot. Its later users must
  !> hold the current capability of a locked range, even after a re-entry.
  Subroutine Dev_resident_member(r,position,staging)
    Type(resident_range_t), intent(in) :: r
    Integer, intent(in) :: position
    Logical, intent(in) :: staging
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (position<1 .or. position>size(mapped)) Call Resident_error('invalid range')
    If (staging) Then
       If (r%stamp/=0 .or. mapped(position)%stamp/=0) Call Resident_error('range already published')
    Else
       Call validate(r)
       If (r%pos/=position .or. .not.mapped(position)%pending) Call Resident_error('inactive member')
    Endif
  End Subroutine Dev_resident_member

  !> @brief Require the left or right U of the declared flavour and owner.
  !> @details Validate both the physical origin and stride before modifying a factor.
  Subroutine Dev_resident_factor(U,n,gap,width,fe,first,side)
    Complex(Kind=Kind(0.d0)), target, intent(in) :: U(*)
    Integer, intent(in) :: n,gap,width,fe,first,side
    Integer :: e
    Call Dev_resident_active(first,width)
    Associate(s=>residence%shape)
      If (n/=s%n .or. gap/=2*s%nfe .or. fe<1 .or. fe>s%nfe .or. side<1 .or. side>2) &
           & Call Resident_error('wrong working factor')
      e=(first-1)*s%nfe+fe
      If (.not.same_factor(udw_U(1,1,side,e))) Call Resident_error('wrong working factor')
    End Associate
  Contains
    Logical Function same_factor(x)
      Complex(Kind=Kind(0.d0)), target, intent(in) :: x
      same_factor=c_associated(c_loc(U(1)),c_loc(x))
    End Function
  End Subroutine

  !> @brief Resolve a slot argument to the locked physical G range.
  !> @details Reject a host staging copy, a wrong flavour or a neighbouring group.
  Integer Function Dev_resident_origin(g,n,nfl,width,accepting) Result(first)
    Logical, intent(in), optional :: accepting
    Integer, intent(in) :: n,nfl,width
    Complex(Kind=Kind(0.d0)), target, intent(in) :: g(*)
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (n/=residence%shape%n .or. nfl/=residence%shape%nfl) Call Resident_error('wrong flavour')
    If (width/=residence%shape%width) Call Resident_error('incomplete group')
    Do first=1,size(mapped),width
       If (same_address(G_d(1,1,1+(first-1)*nfl))) Then
          Call Dev_resident_active(first,width,accepting)
          Return
       Endif
    Enddo
    Call Resident_error('crossed group')
  Contains
    Logical Function same_address(x)
      Complex(Kind=Kind(0.d0)), target, intent(in) :: x
      same_address=c_associated(c_loc(g(1)),c_loc(x))
    End Function
  End Function

  !> @brief Complete target tasks and backend work before the next reader.
  !> @details Require the complete locked set in physical order.
  Subroutine Dev_resident_end(r)
    Type(resident_range_t), intent(inout) :: r(:)
    Integer :: k
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (size(r)/=residence%shape%width) Call Resident_error('incomplete group')
    Do k=1,size(r)
       Call validate(r(k))
       If (mapped(r(k)%pos)%proposal) Call Resident_error('unfinished proposal')
       If (.not.mapped(r(k)%pos)%pending .or. r(k)%pos-r(1)%pos/=k-1) Call Resident_error('wrong completion')
    Enddo
    !$omp taskwait
    Call la_device_sync()
    Do k=1,size(r)
       mapped(r(k)%pos)%pending=.false.
       Call renew(r(k))
    Enddo
  End Subroutine

  !> @brief Synchronise one owner for a checkpoint or explicit host read.
  !> @details Observables and working factors stay disjoint even in inactive groups.
  Subroutine Dev_resident_fetch(r,id,parameter_group)
    Type(resident_range_t), intent(in) :: r
    Integer, intent(in) :: id,parameter_group
    If (Dev_resident_host_valid(r,id,parameter_group)) Return
    Call resident_copy(r%pos,.false.)
    mapped(r%pos)%host_valid=.true.
  End Subroutine

  Subroutine resident_copy(i,upload)
    Integer, intent(in) :: i
    Logical, intent(in) :: upload
    Integer :: f,e,n,ns,nf,ne,b,eq,nt,v
    Integer(int64) :: before
    before=Sync_skipped()
    Associate(s=>residence%shape)
      n=s%n
      ns=s%nstm
      nf=s%nfl
      ne=s%nfe
      b=s%bands
      f=1+(i-1)*nf
      e=1+(i-1)*ne
      Call transfer_z('G',n*n*nf,G_d(1,1,f))
      If (s%nop>0) Call transfer_z('fields',s%nop*s%ltrot,nsigma_d(1,1+(i-1)*s%ltrot))
      Call transfer_z('phase',nf+1,phase_d(1,i))
      If (upload) Then
         Call Sync_to_device_r('resident setup draws',2,prepared_d(1,i))
      Else
         Call Sync_to_host_r('resident fetch draws',2,prepared_d(1,i))
      Endif
      Call transfer_z('stack',n*n*ns*ne,udv_U(1,1,1,e))
      Call transfer_z('stack',n*n*ns*ne,udv_V(1,1,1,e))
      Call transfer_z('stack',n*ns*ne,udv_D(1,1,e))
      Call transfer_z('stack',ns*ne,udv_det(1,e))
      Call transfer_z('work',n*n*2*ne,udw_U(1,1,1,e))
      Call transfer_z('work',n*n*2*ne,udw_V(1,1,1,e))
      Call transfer_z('work',n*2*ne,udw_D(1,1,e))
      Call transfer_z('work',2*ne,udw_det(1,e))
      If (s%eq_slots>0) Then
         eq=1+(i-1)*s%eq_slots
         Call transfer_z('eq',s%sites*b*b*s%eq_slots,acc(1,1,1,1,eq))
         Call transfer_z('eq',b*s%eq_slots,acc0(1,eq))
      Endif
      If (s%local_values>0) Then
         v=1+(i-1)*s%local_values
         Call transfer_z('local',s%local_values,ob_vacc(v))
      Endif
      If (s%tau_slots>0) Then
         nt=1+(i-1)*s%tau_slots
         Call transfer_z('tau',s%sites*s%times*b*b*s%tau_slots,tacc(1,1,1,1,nt))
         Call transfer_z('tau',b*s%tau_slots,tacc0(1,nt))
      Endif
    End Associate
    If (before/=Sync_skipped()) Call Resident_error('missing transfer')
  Contains
    Subroutine transfer_z(part,count,x)
      Character(*), intent(in) :: part
      Integer, intent(in) :: count
      Complex(Kind=Kind(0.d0)), intent(inout) :: x(count)
      If (upload) Then
         Call Sync_to_device('resident setup '//part,count,x)
      Else
         Call Sync_to_host('resident fetch '//part,count,x)
      Endif
    End Subroutine
  End Subroutine

  !> @brief Require a complete group boundary for an observable flush.
  !> @details All writers share the pool. Finish every group before draining it.
  Subroutine Dev_resident_idle()
    If (.not.allocated(mapped)) Call Resident_error('no mapping')
    If (any(mapped%pending)) Call Resident_error('pending work')
  End Subroutine

  !> @brief Retire every physical range and release the mapping.
  !> @details No outstanding group or stale binding may tear down shared arrays.
  Subroutine Dev_resident_unmap(r)
    Type(resident_range_t), intent(inout) :: r(:)
    Integer :: i
    Call Dev_resident_idle()
    If (obs_tables_mapped) Call Resident_error('measurement tables still mapped')
    If (size(r)/=size(mapped)) Call Resident_error('incomplete teardown')
    Do i=1,size(r)
       Call validate(r(i))
       If (r(i)%pos/=i) Call Resident_error('wrong owner')
    Enddo
    !$omp taskwait
    Call la_device_sync()
    If (residence%shape%with_tau_solver) Then
       !$omp target exit data map(delete:gt_h1,gt_h2,gt_tau,gt_d3,gt_perm,gt_columns,gt_check)
       Deallocate(gt_h1,gt_h2,gt_tau,gt_d3,gt_perm,gt_columns,gt_check)
    Endif
    If (residence%shape%with_tau) Then
       !$omp target exit data map(delete:GT0_d,G0T_d,GTT_d,G00_d,tacc,tacc0)
       Deallocate(GT0_d,G0T_d,GTT_d,G00_d,tacc,tacc0)
    Endif
    If (residence%shape%with_philox) Then
       !$omp target exit data map(delete:philox_request_d,philox_words_d,philox_draws_d)
       Deallocate(philox_request_d,philox_words_d,philox_draws_d)
    Endif
    If (residence%shape%with_local) Then
       !$omp target exit data map(delete:local_fl_d,local_xy_d,local_factor_d,local_ratio_d,local_command_d)
       Deallocate(local_fl_d,local_xy_d,local_factor_d,local_ratio_d,local_command_d)
    Endif
    If (residence%shape%with_stab) Then
       !$omp target exit data map(delete:gs_tau,gs_d,gs_phase,gs_result,gs_norm,gs_check,gs_perm,gs_sign)
       !$omp target exit data map(delete:gs_a,gs_b,gs_c,gs_vectors,gs_gram,gs_work)
       Deallocate(gs_tau,gs_d,gs_phase,gs_result,gs_norm,gs_check,gs_perm,gs_sign)
       Deallocate(gs_a,gs_b,gs_c,gs_vectors,gs_gram,gs_work)
    Endif
    If (residence%shape%measure_steps>0) Then
       !$omp target exit data map(delete:ob_scalar_d,ob_weight_d,Gw)
       Deallocate(ob_scalar_d,ob_weight_d,Gw)
       If (residence%shape%with_tau) Then
          !$omp target exit data map(delete:Ts)
          Deallocate(Ts)
       Endif
    Endif
    !$omp target exit data map(delete:acc,acc0,ob_vacc)
    !$omp target exit data map(delete:udv_U,udv_V,udv_D,udv_det,udw_U,udw_V,udw_D,udw_det)
    !$omp target exit data map(delete:G_d,nsigma_d,phase_d,prepared_d)
    Deallocate(acc,acc0,ob_vacc,udv_U,udv_V,udv_D,udv_det,udw_U,udw_V,udw_D,udw_det)
    If (residence%shape%dense) Then
       !$omp target exit data map(delete:group_hop,hop_work)
       Deallocate(group_hop,hop_work)
    Endif
    Deallocate(G_d,nsigma_d,phase_d,prepared_d,mapped)
    r=resident_range_t()
    ! A component without a default initializer of its own must be given (amdflang 23.0.0git, KNOWN_ISSUES AF1).
    residence=resident_plan_t(shape=resident_shape_t())
  End Subroutine

  !> @brief Require the last host sweep and device tau pass to have completed.
  Subroutine device_require_idle(self)
    Class(Device_workspace), intent(in) :: self
    If (self%host_sweep .or. self%tau_active .or. self%stack_direction/=0) Call g_error('walker workspace still in use')
  End Subroutine device_require_idle

  !> @brief Release the walker scratch after the last use of the mapping.
  Subroutine device_dealloc(self)
    Class(Device_workspace), intent(inout) :: self
    Call self%require_idle()
    If (self%range%stamp/=0) Call Resident_error('release before teardown')
    Call self%g%dealloc()
    If (allocated(self%t_rw)) Deallocate(self%t_rw)
    If (allocated(self%st_rw)) Deallocate(self%st_rw)
    If (allocated(self%st_work)) Deallocate(self%st_work)
    If (allocated(self%bg_hc)) Deallocate(self%bg_hc)
    If (allocated(self%w_det_ok)) Deallocate(self%w_det_ok)
    If (allocated(self%st_det_ok)) Deallocate(self%st_det_ok)
    self%stack_on_device=.false.
    self%stack_front=0
    self%stack_direction=0
    self%tau_interval=0
  End Subroutine device_dealloc

  Subroutine g_error(message)
    Character (len=*), intent(in) :: message
    Write(error_unit,'(2A)') 'G mirror: ', trim(message)
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Subroutine g_error

  ! Reject a copy of an old context even if the same walker has acquired G_d again.
  Subroutine g_advance(mirror)
    Class(G_mirror_t), intent(inout) :: mirror
    If (g_revision==huge(g_revision)) Call g_error('revision overflow')
    g_revision = g_revision + 1
    mirror%revision = g_revision
  End Subroutine g_advance

  Subroutine g_check(mirror, walker, nf)
    Class(G_mirror_t), intent(in) :: mirror
    Integer, optional, intent(in) :: walker, nf
    If (.not.g_mapped .or. .not.g_busy .or. mirror%revision/=g_revision .or. &
         & mirror%epoch/=g_epoch .or. mirror%parked) Call g_error('inactive context')
    If (present(walker)) then
       If (walker < 0 .or. walker /= mirror%walker) Call g_error('wrong walker')
    Endif
    If (present(nf)) then
       If (nf < 1 .or. nf > size(mirror%host_ok)) Call g_error('invalid flavour')
    Endif
  End Subroutine g_check

  Integer(c_intptr_t) Function g_base(GR)
    Complex (Kind=Kind(0.d0)), target, intent(in) :: GR(:,:,:)
    If (.not. is_contiguous(GR) .or. any(shape(GR) /= shape(G_d))) Call g_error('invalid host layout')
    g_base = transfer(c_loc(GR(1,1,1)), 0_c_intptr_t)
  End Function g_base

  ! Called once per walker during setup. Other walkers share the same
  ! mapping, with their own host and device validity for each flavour.
  Subroutine g_prepare(self)
    Class(G_mirror_t), intent(inout) :: self
    Integer :: stat
    Character(len=256) :: message
    If (allocated(self%host_ok)) then
       If (self%epoch/=g_epoch) Call g_error('inactive context')
       return
    Endif
    Allocate(self%host_ok(size(G_d,3)),self%device_ok(size(G_d,3)),stat=stat,errmsg=message)
    If (stat/=0) Call g_error(message)
    self%epoch=g_epoch
    self%host_ok=.false.
    self%device_ok=.false.
  End Subroutine g_prepare

  !> @brief Map the one physical G_d allocation of Dev_map_state.
  Subroutine Dev_map_g(mirror)
    Type(G_mirror_t), intent(inout) :: mirror
    If (allocated(mapped)) Call Resident_error('mapping already live')
    If (g_mapped) Call g_error('already mapped')
    If (.not. allocated(G_d)) Call g_error('missing G allocation')
    If (any(shape(G_d) <= 0) .or. size(G_d,1) /= size(G_d,2)) Call g_error('invalid G layout')
    If (size(G_d,1,kind=int64)*size(G_d,2) > huge(0)) Call g_error('G flavour too large for transfer')
    Call g_advance(mirror)
    g_epoch = g_revision
    Call g_prepare(mirror)
    Call g_reserve_slots(1)
    !$omp target enter data map(alloc: G_d)
    g_mapped = .true.
  End Subroutine Dev_map_g

  !> @brief Tear down G_d after its last user has released it.
  !> @details As in Dev_unmap_state, the caller still owns the host allocation.
  Subroutine Dev_unmap_g(mirror)
    Type(G_mirror_t), intent(inout) :: mirror
    If (.not.g_mapped .or. mirror%epoch/=g_epoch) Call g_error('unmatched unmap')
    If (g_busy) Call g_error('still acquired')
    If (any(g_saved/=0)) Call g_error('parked reservation')
    If (mirror%walker>=0 .or. mirror%revision/=g_revision) Call g_error('inactive context')
    Deallocate(g_saved)
    Call mirror%dealloc()
    !$omp target exit data map(delete: G_d)
    g_mapped = .false.
  End Subroutine Dev_unmap_g

  !> @brief Bind host-authoritative GR. No device data survives a new binding.
  !> @details New walkers allocate their two small flag arrays at setup.
  Subroutine g_acquire(self,walker,GR)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker
    Complex(Kind=Kind(0.d0)), target, intent(in) :: GR(:,:,:)
    If (.not.g_mapped) Call g_error('inactive context')
    If (g_busy .or. self%walker>=0) Call g_error('still acquired')
    If (walker<0) Call g_error('wrong walker')
    Call g_prepare(self)
    self%host_base = g_base(GR)
    self%walker = walker
    self%host_ok = .true.
    self%device_ok = .false.
    g_busy=.true.
    Call g_advance(self)
  End Subroutine g_acquire

  !> @brief Whether this walker holds the physical mapping.
  Logical Function g_bound(self)
    Class(G_mirror_t), intent(in) :: self
    g_bound=self%walker>=0 .and. .not.self%parked
    If (g_bound) Call g_check(self)
  End Function g_bound

  !> @brief ID of the owner explicitly supplied to a slot.
  Integer Function g_owner(self)
    Class(G_mirror_t), intent(in) :: self
    Call g_check(self)
    g_owner=self%walker
  End Function g_owner

  !> @brief Lend the exclusive G mapping to the local update slot.
  !> @details Even the same ID must renew this binding after park and resume.
  Subroutine g_bind_updates(self, work)
    Class(G_mirror_t), intent(in) :: self
    Type(local_update_t), intent(inout) :: work
    Call g_check(self)
    If (work%gsave_on .or. work%valid) Call g_error('unfinished local update')
    work%device_owner = self%walker
    work%device_revision = self%revision
  End Subroutine g_bind_updates

  !> @brief Validate the walker and the lifetime of the mapped local update buffers.
  !> @details A transfer or reassignment of G invalidates an earlier binding.
  Subroutine Dev_check_updates(work, id)
    Type(local_update_t), intent(in) :: work
    Integer, intent(in) :: id
    If (.not.g_mapped .or. .not.g_busy .or. work%device_revision /= g_revision .or. &
         & id < 0 .or. work%device_owner /= id) Call g_error('wrong local update owner')
  End Subroutine Dev_check_updates

  !> @brief Choose between a device copy of G and direct host upload of G00.
  Logical Function g_device_valid(self,walker,nf)
    Class(G_mirror_t), intent(in) :: self
    Integer, intent(in) :: walker,nf
    Call g_check(self,walker,nf)
    g_device_valid=self%device_ok(nf)
  End Function g_device_valid

  ! Reserve once at setup. A direct mirror user has a single slot.
  Subroutine g_reserve_slots(count)
    Integer, intent(in) :: count
    Integer :: ierr
    If (allocated(g_saved)) then
       If (any(g_saved/=0)) Call g_error('parked reservation')
       If (count==size(g_saved)) Return
       Deallocate(g_saved)
    Endif
    Allocate(g_saved(count),stat=ierr)
    If (ierr/=0) Call g_error('cannot allocate saved slots')
    g_saved=0
  End Subroutine g_reserve_slots

  !> @brief Reject an occupied slot before the first copy to wk_c.
  Subroutine Dev_require_free_slot(slot)
    Integer, intent(in) :: slot
    If (.not.g_mapped) Call g_error('inactive context')
    If (slot<1 .or. slot>size(g_saved)) Call g_error('wrong saved slot')
    If (g_saved(slot)/=0) Call g_error('parked reservation')
  End Subroutine Dev_require_free_slot

  ! Consume the original reservation on resume or final retirement.
  Subroutine g_consume(self)
    Class(G_mirror_t), intent(inout) :: self
    If (.not.g_mapped .or. self%epoch/=g_epoch) Call g_error('inactive context')
    If (self%slot<1 .or. self%slot>size(g_saved)) Call g_error('wrong saved slot')
    If (g_saved(self%slot)/=self%revision) Call g_error('consumed reservation')
    g_saved(self%slot)=0
    self%slot=0
    self%parked=.false.
  End Subroutine g_consume

  !> @brief Release G_d after its completed device-to-device copy to wk_c.
  !> @details Keep the per-flavour validity with the walker. A unique stamp
  !> connects the saved slot to this exact generation of that walker.
  Subroutine g_park(self,walker,slot)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker
    Integer, intent(in) :: slot
    Call g_check(self,walker)
    If (self%outstanding) Call g_error('incomplete device work')
    Call Dev_require_free_slot(slot)
    Call g_advance(self)
    self%slot=slot
    g_saved(slot)=self%revision
    self%parked=.true.
    g_busy=.false.
  End Subroutine g_park

  !> @brief Claim G_d for a synchronous restoration from a specific wk_c slot.
  !> @details Check ownership before the first copy. No host validity changes.
  Subroutine g_resume(self,walker,GR,slot)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker
    Complex(Kind=Kind(0.d0)), target, intent(in) :: GR(:,:,:)
    Integer, intent(in) :: slot
    If (g_busy) Call g_error('still acquired')
    If (.not.g_mapped .or. self%epoch/=g_epoch) Call g_error('inactive context')
    If (.not.self%parked .or. slot/=self%slot) Call g_error('wrong saved slot')
    If (walker/=self%walker) Call g_error('wrong walker')
    If (g_base(GR)/=self%host_base) Call g_error('different host array')
    Call g_consume(self)
    g_busy=.true.
    Call g_advance(self)
  End Subroutine g_resume

  !> @brief Retire a completed result after its final reader at run teardown.
  !> @details No further checkpoint or host reader consumes GR. A walker
  !> switch must use park or release and cannot discard a device-only result.
  Subroutine g_retire(self,walker,pending)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker,pending
    If (self%parked) then
       If (g_busy) Call g_error('still acquired')
       If (self%epoch/=g_epoch .or. self%walker/=walker) Call g_error('wrong walker')
       If (self%outstanding .or. pending/=0) Call g_error('incomplete device work')
       Call g_consume(self)
    Else
       Call self%complete(walker,pending)
       g_busy=.false.
    Endif
    self%walker=-1
    self%host_base=0
    self%host_ok=.false.
    self%device_ok=.false.
    Call g_advance(self)
  End Subroutine g_retire

  !> @brief Drop walker metadata after the device mapping has been retired.
  !> @details Every parked walker must retire before Dev_unmap_g.
  Subroutine g_dealloc(self)
    Class(G_mirror_t), intent(inout) :: self
    If (g_mapped .and. self%epoch==g_epoch .and. self%walker>=0) Call g_error('still acquired')
    If (allocated(self%host_ok)) Deallocate(self%host_ok,self%device_ok)
    self%walker=-1
    self%slot=0
    self%revision=-1
    self%epoch=-1
    self%host_base=0
    self%outstanding=.false.
    self%parked=.false.
  End Subroutine g_dealloc

  !> @brief Check a host read without silently fetching stale data.
  !> @details Use to_host first when the device may have written this flavour.
  Subroutine g_host_read(self, walker, nf)
    Class(G_mirror_t), intent(in) :: self
    Integer, intent(in) :: walker, nf
    Call g_check(self, walker, nf)
    If (.not. self%host_ok(nf)) Call g_error('stale host')
  End Subroutine g_host_read

  !> @brief Check a device read and retain the mapping for the reader.
  !> @details One completion covers all readers of the width-one mapping.
  Subroutine g_device_read(self, walker, nf)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, nf
    Call g_check(self, walker, nf)
    If (.not. self%device_ok(nf)) Call g_error('stale device')
    self%outstanding = .true.
    Call g_advance(self)
  End Subroutine g_device_read

  !> @brief Invalidate a device flavour after a host replacement.
  !> @details A read-modify-write must first check or fetch the host G.
  Subroutine g_host_wrote(self, walker, nf)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, nf
    Call g_check(self, walker, nf)
    If (self%outstanding) Call g_error('incomplete device work')
    self%host_ok(nf) = .true.
    self%device_ok(nf) = .false.
    Call g_advance(self)
  End Subroutine g_host_wrote

  !> @brief Record a device replacement, including a freshly stabilised G.
  !> @details A read-modify-write must first check or fetch the device G.
  Subroutine g_device_wrote(self, walker, nf)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, nf
    Call g_check(self, walker, nf)
    self%device_ok(nf) = .true.
    self%host_ok(nf) = .false.
    self%outstanding = .true.
    Call g_advance(self)
  End Subroutine g_device_wrote

  !> @brief Upload one stale flavour at the caller's named point.
  !> @details Return whether to increment the local update transfer counters.
  Subroutine g_to_device(self, walker, nf, GR, name, copied)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, nf
    Complex (Kind=Kind(0.d0)), target, intent(in) :: GR(:,:,:)
    Character (len=*), intent(in) :: name
    Logical, optional, intent(out) :: copied
    Integer(int64) :: skipped
    Call g_check(self, walker, nf)
    If (g_base(GR) /= self%host_base) Call g_error('different host array')
    If (present(copied)) copied = .not. self%device_ok(nf)
    If (self%device_ok(nf)) Return
    Call self%host_read(walker, nf)
    G_d(:,:,nf) = GR(:,:,nf)
    skipped = n_skipped
    Call Sync_to_device(name, size(G_d,1)*size(G_d,2), G_d(1,1,nf))
    If (n_skipped /= skipped) Call g_error('skipped G upload')
    self%device_ok(nf) = .true.
    Call g_advance(self)
  End Subroutine g_to_device

  !> @brief Download one stale flavour at the caller's named point.
  !> @details Only write GR after the device update and its transfer complete.
  Subroutine g_to_host(self, walker, nf, GR, name, copied, force)
    Logical, optional, intent(in) :: force
    Logical :: needed
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, nf
    Complex (Kind=Kind(0.d0)), target, intent(inout) :: GR(:,:,:)
    Character (len=*), intent(in) :: name
    Logical, optional, intent(out) :: copied
    Call g_check(self, walker, nf)
    If (g_base(GR) /= self%host_base) Call g_error('different host array')
    needed = .not.self%host_ok(nf)
    If (present(force)) needed = needed .or. force
    If (present(copied)) copied = needed
    If (.not.needed) Return
    If (self%outstanding) Call g_error('incomplete device work')
    Call g_download(self,nf,GR,name)
  End Subroutine g_to_host

  !> @brief Complete the work and fetch the stale flavours for a host reader.
  !> @details Sync_to_host uses a synchronous mapped update. On this width-one
  !> mapping it completes preceding G work, including work on other flavours.
  !> Without a transfer, wait for any outstanding readers explicitly. Solver
  !> status checks remain at the stabilisation and tau boundaries.
  Subroutine g_fetch(self,walker,pending_updates,flavours,GR,name,copies)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker,pending_updates,flavours(:)
    Complex (Kind=Kind(0.d0)), target, intent(inout) :: GR(:,:,:)
    Character (len=*), intent(in) :: name
    Integer, intent(out) :: copies
    Integer :: i,nf
    Call g_check(self,walker)
    If (pending_updates/=0) Call g_error('pending updates')
    If (g_base(GR)/=self%host_base) Call g_error('different host array')
    copies=0
    Do i=1,size(flavours)
       nf=flavours(i)
       Call g_check(self,walker,nf)
       If (self%host_ok(nf)) Cycle
       Call g_download(self,nf,GR,name)
       copies=copies+1
    Enddo
    If (self%outstanding) Call self%complete(walker,pending_updates)
  End Subroutine g_fetch

  ! A skipped debug copy neither completes the work nor publishes host data.
  Subroutine g_download(self,nf,GR,name)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: nf
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Character (len=*), intent(in) :: name
    Integer(int64) :: skipped
    If (.not. self%device_ok(nf)) Call g_error('stale device')
    skipped = n_skipped
    Call Sync_to_host(name, size(G_d,1)*size(G_d,2), G_d(1,1,nf))
    If (n_skipped /= skipped) then
       If (self%outstanding) Call la_device_sync()
       Call g_error('skipped G download')
    Endif
    self%outstanding = .false.
    GR(:,:,nf) = G_d(:,:,nf)
    self%host_ok(nf) = .true.
    Call g_advance(self)
  End Subroutine g_download

  !> @brief Finish readers and writers of this mapping at the caller's boundary.
  !> @details The caller must flush delayed or submatrix updates first.
  Subroutine g_complete(self, walker, pending_updates)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker, pending_updates
    Call g_check(self, walker)
    If (pending_updates /= 0) Call g_error('pending updates')
    If (self%outstanding) Call la_device_sync()
    self%outstanding = .false.
    Call g_advance(self)
  End Subroutine g_complete

  !> @brief Invalidate the binding without losing a device-only result.
  !> @details No implicit copy or wait when another walker wants the mapping.
  Subroutine g_release(self, walker)
    Class(G_mirror_t), intent(inout) :: self
    Integer, intent(in) :: walker
    Call g_check(self, walker)
    If (self%outstanding) Call g_error('incomplete device work')
    If (.not. all(self%host_ok)) Call g_error('device-only result')
    g_busy=.false.
    self%walker = -1
    self%host_base = 0
    self%host_ok = .false.
    self%device_ok = .false.
    Call g_advance(self)
  End Subroutine g_release

  !> @brief Model mirror (copied once) and walker state (device allocation only) of gpu_state_mod.
  Subroutine Dev_map_state(have_tau,mirror)
    Type(G_mirror_t), intent(inout) :: mirror
    Logical, intent(in) :: have_tau
    Call Dev_map_tables()
    !$omp target enter data map(alloc: nsigma_d)
    call Sync_to_device('fields', size(nsigma_d), nsigma_d)
    Call Dev_map_g(mirror)
    !$omp target enter data map(alloc: udv_U, udv_V, udw_U, udw_V)
    !$omp target enter data map(alloc: udv_D, udv_L, udw_D, udw_L)
    !$omp target enter data map(alloc: scr_c, scr_vec, scr_r, scr_ipiv, scr_work)
    if (have_tau) then
       !$omp target enter data map(alloc: GT0_d, G0T_d, GTT_d)
    endif
  end Subroutine Dev_map_state

  !> @brief Releases the device copies of Dev_map_state (the host arrays stay allocated).
  Subroutine Dev_unmap_state(have_tau,mirror)
    Type(G_mirror_t), intent(inout) :: mirror
    Logical, intent(in) :: have_tau
    if (have_tau) then
       !$omp target exit data map(delete: GT0_d, G0T_d, GTT_d)
    endif
    !$omp target exit data map(delete: scr_c, scr_vec, scr_r, scr_ipiv, scr_work)
    !$omp target exit data map(delete: udv_D, udv_L, udw_D, udw_L)
    !$omp target exit data map(delete: udv_U, udv_V, udw_U, udw_V)
    Call Dev_unmap_g(mirror)
    !$omp target exit data map(delete: nsigma_d)
    Call Dev_unmap_tables()
  end Subroutine Dev_unmap_state

  !> @brief Upload the immutable model once for either mapping lifetime.
  !> @details Mutable fields are separate and have one range per owner.
  Subroutine Dev_map_tables()
    Character (len=*), parameter :: P = 'model tables (mirror)'
    !$omp target enter data map(alloc: hop_start, hop_meta, hop_P, hop_Rval, hop_Cval)
    !$omp target enter data map(alloc: V_meta, V_type, V_P, V_exp)
    !$omp target enter data map(alloc: V_U, V_M, V_E, V_g, V_phi4)
    !$omp target enter data map(alloc: nsigma_t)
    !$omp target enter data map(alloc: hop_gptr, hop_aux, hop_At, hop_Ac, vr_ptr, vr_ent)
    call Sync_to_device_i(P, size(hop_start), hop_start); call Sync_to_device_i(P, size(hop_meta), hop_meta)
    call Sync_to_device_i(P, size(hop_P), hop_P); call Sync_to_device_r(P, size(hop_Rval), hop_Rval)
    call Sync_to_device(P, size(hop_Cval), hop_Cval)
    call Sync_to_device_i(P, size(V_meta), V_meta); call Sync_to_device_i(P, size(V_type), V_type)
    call Sync_to_device_i(P, size(V_P), V_P); call Sync_to_device(P, size(V_exp), V_exp)
    call Sync_to_device(P, size(V_U), V_U); call Sync_to_device(P, size(V_M), V_M); call Sync_to_device_r(P, size(V_E), V_E)
    call Sync_to_device(P, size(V_g), V_g); call Sync_to_device_r(P, size(V_phi4), V_phi4)
    call Sync_to_device_i('fields', size(nsigma_t), nsigma_t)
    call Sync_to_device_i(P, size(hop_gptr), hop_gptr); call Sync_to_device_i(P, size(hop_aux), hop_aux)
    call Sync_to_device_r(P, size(hop_At), hop_At); call Sync_to_device(P, size(hop_Ac), hop_Ac)
    call Sync_to_device_i(P, size(vr_ptr), vr_ptr); call Sync_to_device_i(P, size(vr_ent), vr_ent)
  End Subroutine

  !> @brief Release the immutable model after all users have finished.
  !> @details The host tables are still owned by the model mirror.
  Subroutine Dev_unmap_tables()
    !$omp target exit data map(delete: hop_gptr, hop_aux, hop_At, hop_Ac, vr_ptr, vr_ent)
    !$omp target exit data map(delete: nsigma_t)
    !$omp target exit data map(delete: V_meta, V_type, V_P, V_exp)
    !$omp target exit data map(delete: V_U, V_M, V_E, V_g, V_phi4)
    !$omp target exit data map(delete: hop_start, hop_meta, hop_P, hop_Rval, hop_Cval)
  End Subroutine


  !> @brief Dense hopping product Hd (gpu_wrap_mod, gpu_hopd): device allocation, kept to the end of the run.
  Subroutine Dev_map_hopd()
    !$omp target enter data map(alloc: Hd)
  end Subroutine Dev_map_hopd

  !> @brief Self-test buffer dev_test(nr, nc) of gpu_wrap_mod, device allocation (upload with Sync_to_device).
  Subroutine Dev_map_test(nr, nc)
    Integer, intent(in) :: nr, nc
    allocate(dev_test(nr, nc))
    !$omp target enter data map(alloc: dev_test)
  end Subroutine Dev_map_test

  !> @brief Releases the self-test buffer.
  Subroutine Dev_unmap_test()
    !$omp target exit data map(delete: dev_test)
    deallocate(dev_test)
  end Subroutine Dev_unmap_test

  !> @brief Rank-r update scratch of gpu_update_mod (allocated and zeroed by rk_alloc), copied once.
  Subroutine Dev_map_rank()
    Character (len=*), parameter :: P = 'rank-r update scratch'
    !$omp target enter data map(alloc: rk_g, rk_w, rk_c, rk_t, rk_p)
    call Sync_to_device(P, size(rk_g), rk_g); call Sync_to_device(P, size(rk_w), rk_w)
    call Sync_to_device(P, size(rk_c), rk_c); call Sync_to_device(P, size(rk_t), rk_t)
    call Sync_to_device_i(P, size(rk_p), rk_p)
  end Subroutine Dev_map_rank

  !> @brief Releases the rank-r update scratch.
  Subroutine Dev_unmap_rank()
    !$omp target exit data map(delete: rk_g, rk_w, rk_c, rk_t, rk_p)
  end Subroutine Dev_unmap_rank

  !> @brief Copy G_st_d of G for the global tau moves (gpu_update_mod), device allocation.
  Subroutine Dev_map_gstore()
    !$omp target enter data map(alloc: G_st_d)
  end Subroutine Dev_map_gstore

  !> @brief Releases G_st_d.
  Subroutine Dev_unmap_gstore()
    !$omp target exit data map(delete: G_st_d)
  end Subroutine Dev_unmap_gstore

  !> @brief Delayed / submatrix buffers of gpu_lowrank_mod (Y_d only for delayed); slot_d copied once.
  Subroutine Dev_map_lowrank(delayed)
    Logical, intent(in) :: delayed
    if (delayed) then
       !$omp target enter data map(alloc: X_d, Y_d)
    else
       !$omp target enter data map(alloc: X_d)
    endif
    !$omp target enter data map(alloc: gbuf, res2, S_d, M_d, M_pk)
    !$omp target enter data map(alloc: slot_d)
    call Sync_to_device_i('low-rank site slots', size(slot_d), slot_d)
  end Subroutine Dev_map_lowrank

  !> @brief Releases the buffers of Dev_map_lowrank.
  Subroutine Dev_unmap_lowrank(delayed)
    Logical, intent(in) :: delayed
    !$omp target exit data map(delete: gbuf, res2, S_d, M_d, M_pk, slot_d)
    !$omp target exit data map(delete: X_d)
    if (delayed) then
       !$omp target exit data map(delete: Y_d)
    endif
  end Subroutine Dev_unmap_lowrank

  !> @brief Block-mode buffers of gpu_lowrank_mod (submatrix), device allocation.
  Subroutine Dev_map_lowrank_blk()
    !$omp target enter data map(alloc: bsd, bS_d, gbd, cbuf)
  end Subroutine Dev_map_lowrank_blk

  !> @brief Releases the block-mode buffers.
  Subroutine Dev_unmap_lowrank_blk()
    !$omp target exit data map(delete: bsd, bS_d, gbd, cbuf)
  end Subroutine Dev_unmap_lowrank_blk

  !> @brief Fused SYCL block path (sycl_blkfuse): packed block-end data and second site buffer, device allocation.
  Subroutine Dev_map_lowrank_fuse()
    !$omp target enter data map(alloc: pk_d)
    !$omp target enter data map(alloc: bsd2)
  end Subroutine Dev_map_lowrank_fuse

  !> @brief Releases the fused-block buffers.
  Subroutine Dev_unmap_lowrank_fuse()
    !$omp target exit data map(delete: pk_d)
    !$omp target exit data map(delete: bsd2)
  end Subroutine Dev_unmap_lowrank_fuse

  !> @brief General vertices of the delayed update (fixed size), copied once.
  Subroutine Dev_map_lowrank_gen()
    Character (len=*), parameter :: P = 'low-rank general vertex buffers'
    !$omp target enter data map(alloc: gp_d, gb_d, gw_d, gt_d)
    call Sync_to_device_i(P, size(gp_d), gp_d); call Sync_to_device(P, size(gb_d), gb_d)
    call Sync_to_device(P, size(gw_d), gw_d); call Sync_to_device(P, size(gt_d), gt_d)
  end Subroutine Dev_map_lowrank_gen

  !> @brief Releases the general-vertex buffers.
  Subroutine Dev_unmap_lowrank_gen()
    !$omp target exit data map(delete: gp_d, gb_d, gw_d, gt_d)
  end Subroutine Dev_unmap_lowrank_gen

  !> @brief Vertex-block arrays of gpu_vxblock_mod (allocated and set by vxb_alloc), copied once; WM, WI device only.
  Subroutine Dev_map_vxblock()
    Character (len=*), parameter :: P = 'vertex-block tables'
    !$omp target enter data map(alloc: vrk)
    call Sync_to_device_i(P, size(vrk), vrk)
    !$omp target enter data map(alloc: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    call Sync_to_device_i(P, size(vn), vn)
    call Sync_to_device_i(P, size(vact), vact)
    call Sync_to_device_i(P, size(vacc), vacc)
    call Sync_to_device_i(P, size(vpl), vpl); call Sync_to_device(P, size(vex), vex); call Sync_to_device(P, size(vhs), vhs)
    call Sync_to_device_r(P, size(vrw), vrw); call Sync_to_device_i(P, size(bv), bv); call Sync_to_device_i(P, size(bS), bS)
    call Sync_to_device_i(P, size(bsz), bsz); call Sync_to_device(P, size(ph_d), ph_d)
    !$omp target enter data map(alloc: Gs, Bm, KA, CT, RT, TC, BR)
    call Sync_to_device(P, size(Gs), Gs); call Sync_to_device(P, size(Bm), Bm); call Sync_to_device(P, size(KA), KA)
    call Sync_to_device(P, size(CT), CT); call Sync_to_device(P, size(RT), RT); call Sync_to_device(P, size(TC), TC)
    call Sync_to_device(P, size(BR), BR)
    !$omp target enter data map(alloc: WM, WI)
  end Subroutine Dev_map_vxblock

  !> @brief Packed block buffer XP of the host vertex chain (gpu_vxb_host; allocated and set by vxb_alloc).
  Subroutine Dev_map_vxhost()
    !$omp target enter data map(alloc: XP)
    call Sync_to_device('vertex-block host chain', size(XP), XP)
  end Subroutine Dev_map_vxhost

  !> @brief Releases XP.
  Subroutine Dev_unmap_vxhost()
    !$omp target exit data map(delete: XP)
  end Subroutine Dev_unmap_vxhost

  !> @brief Releases the vertex-block arrays.
  Subroutine Dev_unmap_vxblock()
    !$omp target exit data map(delete: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    !$omp target exit data map(delete: Gs, Bm, KA, CT, RT, TC, BR, WM, WI, vrk)
  end Subroutine Dev_unmap_vxblock

  !> @brief Stabilisation work arrays and determinants of gpu_stab_mod, device allocation.
  Subroutine Dev_map_stab()
    !$omp target enter data map(alloc: sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c)
    !$omp target enter data map(alloc: st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, st_ipiv, udw_det, udv_det)
  end Subroutine Dev_map_stab

  !> @brief Releases the stabilisation arrays.
  Subroutine Dev_unmap_stab()
    !$omp target exit data map(delete: sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c)
    !$omp target exit data map(delete: st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, st_ipiv, udw_det, udv_det)
  end Subroutine Dev_unmap_stab

  !> @brief Work arrays of the experimental decompose gpu_stab_bgs (gpu_stab_mod), device allocation.
  Subroutine Dev_map_bgs()
    !$omp target enter data map(alloc: bg_G, bg_T, bg_T2, bg_W, bg_s)
  end Subroutine Dev_map_bgs

  !> @brief Releases the gpu_stab_bgs arrays.
  Subroutine Dev_unmap_bgs()
    !$omp target exit data map(delete: bg_G, bg_T, bg_T2, bg_W, bg_s)
  end Subroutine Dev_unmap_bgs

  !> @brief Projector: trial wave functions (copied once) and the CGRP work arrays of gpu_stab_mod.
  Subroutine Dev_map_proj()
    !$omp target enter data map(alloc: p_wf, p_S, p_R)
    call Sync_to_device('trial wave functions', size(p_wf), p_wf)
  end Subroutine Dev_map_proj

  !> @brief Releases the projector arrays.
  Subroutine Dev_unmap_proj()
    !$omp target exit data map(delete: p_wf, p_S, p_R)
  end Subroutine Dev_unmap_proj

  !> @brief Device slots of the walkers (N_walkers > 1, gpu_stab_mod), device allocation.
  Subroutine Dev_map_walkers()
    Call g_reserve_slots(size(wk_c,2))
    !$omp target enter data map(alloc: wk_c, wk_r)
  end Subroutine Dev_map_walkers

  !> @brief Releases the walker slots.
  Subroutine Dev_unmap_walkers()
    If (any(g_saved/=0)) Call g_error('parked reservation')
    !$omp target exit data map(delete: wk_c, wk_r)
  end Subroutine Dev_unmap_walkers

  !> @brief Work arrays of the tau pass (gpu_tau_mod), device allocation (t_work: Dev_map_tau_work, after the work-space query).
  Subroutine Dev_map_tau()
    !$omp target enter data map(alloc: t_H1, t_H2, t_V1i, t_U2h, t_old, t_GR, t_tau)
    !$omp target enter data map(alloc: t_D3, t_Dm1, t_Dm2, t_Rs, t_ipvt, t_ipiv, G00_d)
  end Subroutine Dev_map_tau

  !> @brief LAPACK work space of the tau pass, device allocation.
  Subroutine Dev_map_tau_work()
    !$omp target enter data map(alloc: t_work)
  end Subroutine Dev_map_tau_work

  !> @brief Releases the tau pass arrays.
  Subroutine Dev_unmap_tau()
    !$omp target exit data map(delete: t_H1, t_H2, t_V1i, t_U2h, t_old, t_GR, t_tau)
    !$omp target exit data map(delete: t_D3, t_Dm1, t_Dm2, t_Rs, t_ipvt, t_ipiv, G00_d, t_work)
  end Subroutine Dev_unmap_tau

  !> @brief Size of the immutable observable tables before device mapping.
  !> @details The same tables serve all IDs. Include unused minimum extents.
  Integer(int64) Function Dev_obs_table_bytes() Result(total)
    total=0
    Call table(size(o_jc,kind=int64),storage_size(o_jc)/8)
    Call table(size(ob_ti,kind=int64),storage_size(ob_ti)/8)
    Call table(size(ob_te,kind=int64),storage_size(ob_te)/8)
    Call table(size(ob_tc,kind=int64),storage_size(ob_tc)/8)
    Call table(size(ob_tg,kind=int64),storage_size(ob_tg)/8)
    Call table(size(ob_tx,kind=int64),storage_size(ob_tx)/8)
    Call table(size(ob_w,kind=int64),storage_size(ob_w)/8)
  Contains
    Subroutine table(n,bytes)
      Integer(int64), intent(in) :: n
      Integer, intent(in) :: bytes
      If (n>huge(0)) Call Resident_error('size overflow in observable table')
      Call Resident_add(total,n*bytes)
    End Subroutine
  End Function

  Subroutine map_obs_tables()
    Character (len=*), parameter :: P = 'observable tables'
    If (obs_tables_mapped) Call Resident_error('repeated observable mapping')
    !$omp target enter data map(alloc: o_jc, ob_ti, ob_te, ob_tc, ob_tg, ob_tx, ob_w)
    obs_tables_mapped=.true.
    ! the sign tables only if a reconstruction step has one (all zero: no table; the copy form reads none). ob_tx and ob_w
    ! are optional for an owner without weighted or reconstruction steps (e.g. the kernel test of k_corr): not allocated,
    ! nothing is mapped or copied
    if (allocated(ob_tx)) then
       if (any(ob_tx /= 0.d0)) call Sync_to_device_r(P, size(ob_tx), ob_tx)
    endif
    call Sync_to_device_i(P, size(o_jc), o_jc)
    call Sync_to_device_i(P, size(ob_ti), ob_ti)
    call Sync_to_device_i(P, size(ob_te), ob_te)
    call Sync_to_device(P, size(ob_tc), ob_tc)
    call Sync_to_device_i(P, size(ob_tg), ob_tg)
  End Subroutine map_obs_tables

  !> @brief Plan tables and zeroed accumulators of gpu_measure_mod, copied once.
  Subroutine Dev_map_obs()
    Character (len=*), parameter :: P = 'observable tables'
    Call map_obs_tables()
    !$omp target enter data map(alloc:ob_vacc,acc,acc0)
    call Sync_to_device(P, size(ob_vacc), ob_vacc)
    call Sync_to_device(P, size(acc), acc)
    call Sync_to_device(P, size(acc0), acc0)
  end Subroutine Dev_map_obs

  !> @brief Releases the plan tables and accumulators.
  Subroutine Dev_unmap_obs()
    If (.not.obs_tables_mapped) Call Resident_error('observable tables not mapped')
    If (residence%shape%measure_steps>0) Call Dev_resident_idle()
    !$omp target exit data map(delete: o_jc, ob_ti, ob_te, ob_tc, ob_tg, ob_tx, ob_w)
    obs_tables_mapped=.false.
    If (residence%shape%measure_steps==0) Then
       !$omp target exit data map(delete:ob_vacc,acc,acc0)
    Endif
  end Subroutine Dev_unmap_obs

  !> @brief Zeroed tau accumulators of gpu_measure_mod, copied once.
  Subroutine Dev_map_obs_tau()
    !$omp target enter data map(alloc: tacc, tacc0)
    call Sync_to_device('observable tables', size(tacc), tacc); call Sync_to_device('observable tables', size(tacc0), tacc0)
  end Subroutine Dev_map_obs_tau

  !> @brief Releases the tau accumulators.
  Subroutine Dev_unmap_obs_tau()
    !$omp target exit data map(delete: tacc, tacc0)
  end Subroutine Dev_unmap_obs_tau

  !> @brief Symm matrices of gpu_measure_mod, device allocation.
  Subroutine Dev_map_symm()
    !$omp target enter data map(alloc: Asy, Bsy, Tmp)
  end Subroutine Dev_map_symm

  !> @brief Releases the Symm matrices.
  Subroutine Dev_unmap_symm()
    !$omp target exit data map(delete: Asy, Bsy, Tmp)
  end Subroutine Dev_unmap_symm

  !> @brief Symmetrised G of gpu_measure_mod, device allocation.
  Subroutine Dev_map_obs_gw()
    !$omp target enter data map(alloc: Gw)
  end Subroutine Dev_map_obs_gw

  !> @brief Releases Gw.
  Subroutine Dev_unmap_obs_gw()
    !$omp target exit data map(delete: Gw)
  end Subroutine Dev_unmap_obs_gw

  !> @brief Symmetrised tau matrices of gpu_measure_mod, device allocation.
  Subroutine Dev_map_obs_ts()
    !$omp target enter data map(alloc: Ts)
  end Subroutine Dev_map_obs_ts

  !> @brief Releases Ts.
  Subroutine Dev_unmap_obs_ts()
    !$omp target exit data map(delete: Ts)
  end Subroutine Dev_unmap_obs_ts

  !> @brief Phase table of the device Fourier transform (gpu_measure_mod), copied once per lattice.
  Subroutine Dev_map_ft_phase()
    !$omp target enter data map(alloc: ft_P)
    call Sync_to_device('Fourier phase table', size(ft_P), ft_P)
  end Subroutine Dev_map_ft_phase

  !> @brief Releases the phase table.
  Subroutine Dev_unmap_ft_phase()
    !$omp target exit data map(delete: ft_P)
  end Subroutine Dev_unmap_ft_phase

  !> @brief Input and output of the device Fourier transform, device allocation.
  Subroutine Dev_map_ft_work()
    !$omp target enter data map(alloc: ft_X, ft_Y)
  end Subroutine Dev_map_ft_work

  !> @brief Releases ft_X, ft_Y.
  Subroutine Dev_unmap_ft_work()
    !$omp target exit data map(delete: ft_X, ft_Y)
  end Subroutine Dev_unmap_ft_work

  !> @brief Operator data and zeroed force arrays of gpu_langevin_mod, copied once.
  Subroutine Dev_map_langevin()
    Character (len=*), parameter :: P = 'Langevin operator tables'
    !$omp target enter data map(alloc: lg_O, lg_ooff, lg_alpha, lg_Z, lg_F)
    call Sync_to_device(P, size(lg_O), lg_O); call Sync_to_device_i(P, size(lg_ooff), lg_ooff)
    call Sync_to_device(P, size(lg_alpha), lg_alpha); call Sync_to_device(P, size(lg_Z), lg_Z)
    call Sync_to_device(P, size(lg_F), lg_F)
  end Subroutine Dev_map_langevin

  !> @brief Releases the Langevin arrays.
  Subroutine Dev_unmap_langevin()
    !$omp target exit data map(delete: lg_O, lg_ooff, lg_alpha, lg_Z, lg_F)
  end Subroutine Dev_unmap_langevin

end module device_memory_mod
