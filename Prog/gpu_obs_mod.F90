!  Copyright (C) 2016 - 2025 The ALF project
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
!> @brief
!> GPU port: equal-time and time-displaced measurements on the device, for every model that describes them (obs_dev_mod).
!> Compiled only with -DALF_GPU.
!>
!> @details
!> P2.18 (decision D3.2): general layer.  A model describes in Alloc_obs which predefined correlations fill which Obs_eq / Obs_tau
!> entries and its scalar / local observables as a sparse Wick term list (obs_dev_mod); gpu_obs_report reads that description once
!> and sets the hook obs_dev_hook, so ham%Obser (first line obs_dev_obser) measures on the device.  No model-specific code here.
!>  * Wick terms (scalars Obs_scal, local Obs_local): target t = const_t + sum_k c_k E1_k [E2_k], E = GRC(i,j,f) = delta_ij - G(j,i,f)
!>    or GR(i,j,f) = G(i,j,f); summed in a fixed order (chunks of TCH terms serially, then the chunks of a target in order: the
!>    scalars are bit-identical from run to run), accumulated on the device in acc_tg (times ZP ZS); gpu_obs_flush adds them to the
!>    host arrays once per bin.  (The correlation kernels below use OpenMP reductions: their order may vary with the scheduling.)
!>  * correlations (Obs_Latt / Obs_Latt0): for every output element (imj, no_I, no_J) one gather over the sites I (the partner J at
!>    displacement imj is unique, table o_jc), kinds Green, SpinSUN (N_FL = 1), SpinMz (N_FL = 2, three outputs), Den, dimer of a
!>    bond table (N_FL = 1, N_SUN = 2); accumulated in acc / acc0 (slot per output entry).  The sum over I is a team reduction, so
!>    the summation order differs from the host at the 1e-13 level.
!>  * tau correlations (Ltau = 1, kinds Green, SpinSUN, SpinMz, Den, dimer and cotunneling of the bond table): gpu_obs_tau_measure on the device matrices GT0, G0T, G00, GTT
!>    of the tau pass (gpu_tau_mod), accumulated in tacc / tacc0.  A model whose tau part is not complete keeps the host ObserT
!>    through the bridge of gpu_tau_mod (P2.18 step 1).
!> Device measurement needs: the description complete (obs_dev_done), every kind supported for the model's N_FL / N_SUN, device
!> stabilisation (G_d authoritative), no time-dependent Symm half step, no Calc_Fl reconstruction, not Langevin/HMC/global MALA
!> with Ltau = 1.  gpu_obs_report writes one info line (DEVICE or HOST with the reason).
!> Symm: the measurement is made on a symmetrised copy of G (A G B, built once from the hopping elements by gpu_symm_build);
!> G_d itself is not changed.
!> Fourier transform of every tau-resolved lattice observable (any model, Ltau = 1) in Print_bin_Latt: gpu_ft_latt through the hook
!> Obs_FT_hook of observables_mod, one ZGEMM with the phase table per observable and bin.  ALF_GPU_HOSTFT=1 keeps the host transform.
!>
!> Negative control ALF_GPU_FAULT=obs: every Wick coefficient and the dimer are multiplied by 1 + 1e-3.
!> Debug switch ALF_GPU_NOOBS=1 keeps the host Obser (A/B tests).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_obs_mod
  Use iso_fortran_env, only: output_unit
  Use Lattices_v3, only: Lattice, Iscalar
  Use Observables, only: Obs_FT_hook
  Use Hamiltonian_main, only: Obs_scal, Obs_eq, Obs_tau, Obs_local, reconstruction_needed, Symm
  Use QMC_runtime_var, only: get_Langevin, get_HMC, get_Global_MALA_moves, get_Ltau
  Use linalg_mod, only: la_zgemm, la_device_sync
  Use obs_dev_mod, only: obs_dev_hook, od_set, od_eq_done, od_tau_done, od_tau_dev, od_reason, od_N, od_Norb, od_Ndim, &
       &                 od_NFL, od_NSUN, od_inv, od_imj, od_neq, od_ntau, od_eq_kind, od_eq_obs, od_tau_kind, od_tau_obs, &
       &                 od_bond, od_ntg, od_nt, od_tg_typ, od_tg_a, od_tg_b, od_tg_c, od_tg_const, od_t_tg, od_t_e, od_t_c, &
       &                 od_eq_norb, od_eq_orbs, od_tau_norb, od_tau_orbs, &
       &                 obs_dev_release, od_keep, &
       &                 od_eq_l0, od_tau_l0, od_eq_sc, od_tau_sc, od_rc_mode, od_rc_r, od_rc_c, od_rc_conj_eq, &
       &                 od_rc_conj_tau, od_rc_s, OD_RC_NONE, OD_RC_PH, &
       &                 OD_GREEN, OD_SPINSUN, OD_DEN, OD_SPINMZ, OD_DIMER, OD_COTUN, OD_T_SCAL
#if defined(ALF_LA_HIP)
  Use alf_hipk_mod, only: hk_enabled, hk_corr
#endif
  Use gpu_state_mod, only: gpu_active, G_d, g_dev_ok, td_symm_active, info_line, gpu_env_is, gpu_h2d
#if defined(ALF_LA_ONEMKL)
  Use iso_c_binding, only: c_ptr, c_int, c_double, c_loc
  Use iso_fortran_env, only: error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use linalg_onemkl_mod, only: om_get_queue
#endif
  Use gpu_stab_mod, only: gpu_stab_on, k_copy_c
  Use gpu_wrap_mod, only: gpu_symm_build
  Implicit none
  Private
  Public :: gpu_obs_report, gpu_obs_active, gpu_obs_measure, gpu_obs_flush, gpu_obs_finalize
  Public :: gpu_obs_tau_active, gpu_obs_tau_measure, gpu_ft_latt

  Logical, Save :: o_ok = .false.          ! the description is complete and supported (equal time)
  Logical, Save :: o_active = .false.      ! decided once by gpu_obs_report
  Logical, Save :: o_dev = .false.         ! device arrays allocated
  Logical, Save :: o_off = .false.         ! ALF_GPU_NOOBS=1
  Logical, Save :: o_fault = .false.       ! ALF_GPU_FAULT=obs
  Logical, Save :: o_tau = .false., o_tdev = .false.     ! device tau observables supported / device arrays allocated
  Logical, Save :: symm_built = .false.
  ! device Fourier transform of the tau-resolved observables (hook of Print_bin_Latt): phase table of one lattice, X and Y
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: ft_P(:,:), ft_X(:,:), ft_Y(:,:)
  Integer, Allocatable, Save :: ft_list(:,:), ft_listk(:,:)
  Real (Kind=Kind(0.d0)), Save :: ft_vec(8) = 0.d0
  Integer, Save :: n_ft = 0                ! calls of the device Fourier transform (info line at the end)
  Character (len=200), Save :: o_reason = 'not set up'
  Character (len=200), Save :: o_treason = 'not set up'
#if defined(ALF_LA_ONEMKL)
  Logical, Save :: o_corr_sycl = .false.   ! ALFSH_OBSCORR=1: corr as a SYCL kernel (libalfsb alfsb_corr) on the OpenMP interop queue
  Logical, Parameter :: OBSCORR_DEFAULT = .true.    ! when ALFSH_OBSCORR is not set (an explicit 0|1 always wins); on since gpu-intel-speed (Q4b)
  Interface
    Integer (c_int) Function alfsb_corr(q, kind, k, n, norb, nfl, ns, sq3, wr, wi, ld, g, jc, inv, acc, acc0) Bind(C, name='alfsb_corr')
      Import :: c_ptr, c_int, c_double
      Type (c_ptr), Value :: q, g, jc, inv, acc, acc0
      Integer (c_int), Value :: kind, k, n, norb, nfl, ld
      Real (c_double), Value :: ns, sq3, wr, wi
    End Function
  End Interface
#endif
  Integer, Save :: o_N = 0, o_Norb = 0, o_NFL = 0, o_NSUN = 0, o_Ndim = 0, o_Nt = 0, o_nb = 0, o_nd2 = 0
  ! equal-time correlations: registration r -> kind o_ck(r), first slot o_cs(r); slot s -> Obs_eq(o_sobs(s)); o_nacc slots
  Integer, Save :: o_ncr = 0, o_nacc = 0, o_ck(32) = 0, o_cs(32) = 0, o_sobs(96) = 0
  ! tau correlations, the same for Obs_tau
  Integer, Save :: o_ntr = 0, o_ntacc = 0, o_tk(32) = 0, o_ts(32) = 0, o_tsobs(96) = 0
  Integer, Allocatable, Save :: o_inv(:,:), o_jc(:,:), o_bond(:,:,:)
  ! per registration rr (equal time: rr = r, tau: rr = o_ncr + r): orbitals of the observable's unit cell o_nor(rr) and the
  ! Ndim index o_invr(I, no, rr) of its orbital no in unit cell I; o_idm(rr): the identity map (all orbitals in order)
  Integer, Save :: o_nor(64) = 0
  Logical, Save :: o_idm(64) = .false.
  Integer, Allocatable, Save :: o_invr(:,:,:)
  ! P2.19 (G15): per registration rr: output factor o_sc(rr) and background term on/off o_l0(rr); Calc_Fl reconstruction
  Real (Kind=Kind(0.d0)), Save :: o_sc(64) = 1.d0
  Logical, Save :: o_l0(64) = .true.
  Integer, Save :: o_rc = 0, o_rcr = 0, o_rcc = 0           ! mode (0 none, 1 copy, 2 particle-hole), reconstructed, computed flavour
  Logical, Save :: o_rcq = .false., o_rcqt = .true.        ! conjugate (equal time, tau)
  Real (Kind=Kind(0.d0)), Allocatable, Save :: o_rcs(:)    ! site signs
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: o_a0s(:,:) ! saved background slots (o_l0 = .false.)
  ! Wick terms in CSR by target: terms tp(t) .. tp(t+1)-1 of target t; te(1:8,k) = i1, j1, f1, y1, i2, j2, f2, y2
  Integer, Save :: o_ntg = 0, o_nterm = 0
  Integer, Allocatable, Save :: tp(:), te(:,:), tg_typ(:), tg_a(:), tg_b(:), tg_c(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: tcf(:), tconst(:), acc_tg(:)
  ! deterministic sum (fixed order, no reduction clause: a build gives bit-identical scalars from run to run): chunks of at most TCH terms of one
  ! target, chunk c = terms ch_a(c) .. ch_b(c), summed serially into ch_s(c); the chunks of target t are cp(t) .. cp(t+1)-1
  Integer, Parameter :: TCH = 256
  Integer, Save :: o_nch = 0
  Integer, Allocatable, Save :: ch_a(:), ch_b(:), cp(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: ch_s(:)
  Logical, Allocatable, Save :: o_loc_cnt(:)          ! Obs_local entries with a registered target (counted per measurement)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: acc(:,:,:,:,:)    ! (N,1,nd2,nd2,nacc)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: acc0(:,:)        ! (nd2,nacc)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: tacc(:,:,:,:,:)  ! (N,Nt,nd2,nd2,ntacc)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: tacc0(:,:)       ! (nd2,ntacc)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Asy(:,:,:), Bsy(:,:,:), Tmp(:,:), Gw(:,:,:), Ts(:,:,:,:)

Contains

!> number of output entries of a correlation kind (SpinMz: SpinZ, SpinXY, SpinT)
  Integer Function n_out(kind)
    Implicit none
    Integer, intent(in) :: kind
    n_out = 1
    if (kind == OD_SPINMZ) n_out = 3
  End Function n_out

!> '' if the correlation kind can be measured on the device for this model (tau: time-displaced), else the reason
  Function kind_check(kind, tau) result(r)
    ! (bond kinds use o_bond; the others the orbital table of their registration)
    Implicit none
    Integer, intent(in) :: kind
    Logical, intent(in) :: tau
    Character (len=120) :: r
    r = ''
    select case (kind)
    case (OD_GREEN, OD_DEN)
    case (OD_SPINSUN)
       if (od_NFL /= 1) r = 'SpinSUN needs N_FL = 1'
    case (OD_SPINMZ)
       if (od_NFL /= 2) r = 'SpinMz needs N_FL = 2'
    case (OD_DIMER, OD_COTUN)
       if (kind == OD_COTUN .and. .not. tau) then
          r = 'cotunneling is a time-displaced correlation'
       elseif (od_NFL /= 1 .or. od_NSUN /= 2) then
          r = 'dimer / cotunneling correlation needs N_FL = 1 and N_SUN = 2'
       elseif (.not. allocated(od_bond)) then
          r = 'dimer / cotunneling correlation without a bond table'
       endif
    case default
       r = 'unknown correlation kind'
    end select
  End Function kind_check

!--------------------------------------------------------------------
!> @brief
!> Reads the description of obs_dev_mod (host tables; the device arrays are made at the first measurement).
!> @details
!> Sets o_ok / o_reason (equal time) and o_tau / o_treason (time displaced).
!--------------------------------------------------------------------
  Subroutine obs_setup()
    Implicit none
    Integer :: I, J, k, r, s, t, nb
    Integer, Allocatable :: cnt(:,:), pos(:)
    Character (len=120) :: why
    Character (len=16) :: sv
#if defined(ALF_LA_ONEMKL)
    Integer :: st_env
#endif

    call gpu_obs_finalize()
    o_ok = .false.; o_active = .false.; o_tau = .false.
    o_reason = trim(od_reason); o_treason = trim(od_reason)
    call get_environment_variable('ALF_GPU_NOOBS', sv)
    o_off = (trim(sv) == '1')
    o_fault = gpu_env_is('ALF_GPU_FAULT', 'obs')
#if defined(ALF_LA_ONEMKL)
    sv = ''
    call get_environment_variable('ALFSH_OBSCORR', sv, status=st_env)
    o_corr_sycl = OBSCORR_DEFAULT
    if (st_env == 0) o_corr_sycl = (trim(sv) == '1')
#endif
    if (.not. od_set) return
    ! the device measurement reads G of every flavour; with Calc_Fl the host Obser measures after GR_reconstruction
    o_reason = 'Calc_Fl (weight reconstruction) without a device reconstruction rule (obs_dev_recon)'
    if (reconstruction_needed .and. od_rc_mode == OD_RC_NONE) return
    ! Langevin, HMC or global MALA with Ltau = 1: the measurements are made by the host Tau_m on its own host copies
    o_reason = 'Langevin, HMC or global MALA with Ltau = 1 (measurements in the host Tau_m)'
    if ((get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves()) .and. get_Ltau() == 1) return
    o_reason = 'model description incomplete: '//trim(od_reason)
    if (.not. od_eq_done) return
    o_reason = 'Obs_scal is not allocated'
    if (od_ntg > 0 .and. .not. allocated(Obs_scal)) return
    do r = 1, od_neq
       why = kind_check(od_eq_kind(r), .false.)
       if (len_trim(why) > 0) then
          o_reason = trim(why); return
       endif
    enddo
    o_N = od_N; o_Norb = od_Norb; o_NFL = od_NFL; o_NSUN = od_NSUN; o_Ndim = od_Ndim
    o_rc = 0
    if (reconstruction_needed) then
       o_reason = 'reconstruction rule needs N_FL = 2 and two different flavours'
       if (od_NFL /= 2 .or. od_rc_r == od_rc_c .or. min(od_rc_r, od_rc_c) < 1 .or. max(od_rc_r, od_rc_c) > 2) return
       o_rc = od_rc_mode; o_rcr = od_rc_r; o_rcc = od_rc_c; o_rcq = od_rc_conj_eq; o_rcqt = od_rc_conj_tau
       if (allocated(o_rcs)) deallocate(o_rcs)
       allocate(o_rcs(o_Ndim)); o_rcs = od_rc_s
    endif
    o_nb = 0
    if (allocated(od_bond)) o_nb = size(od_bond,2)
    o_nd2 = max(o_Norb, o_nb)
    allocate(o_inv(o_N,o_Norb), o_jc(o_N,o_N))
    o_inv = od_inv
    if (o_nb > 0) then
       allocate(o_bond(o_N,o_nb,2)); o_bond = od_bond
    else
       allocate(o_bond(1,1,2)); o_bond = 1
    endif
    ! partner table: o_jc(I, imj) = the J with imj(I,J) = imj; it must be a bijection per I
    allocate(cnt(o_N,o_N)); cnt = 0; o_jc = 0
    do I = 1, o_N
       do J = 1, o_N
          k = od_imj(I,J)
          if (k < 1 .or. k > o_N) then
             o_reason = 'imj is not a bijection per site'; deallocate(cnt); return
          endif
          o_jc(I,k) = J; cnt(I,k) = cnt(I,k) + 1
       enddo
    enddo
    if (any(cnt /= 1)) then
       o_reason = 'imj is not a bijection per site'; deallocate(cnt); return
    endif
    deallocate(cnt)
    ! equal-time correlation slots
    o_ncr = od_neq; o_nacc = 0
    do r = 1, o_ncr
       o_ck(r) = od_eq_kind(r); o_cs(r) = o_nacc + 1
       do s = 1, n_out(o_ck(r))
          o_nacc = o_nacc + 1; o_sobs(o_nacc) = od_eq_obs(s,r)
       enddo
    enddo
    ! orbital tables of all registrations (equal time, then tau)
    allocate(o_invr(o_N, o_Norb, max(o_ncr + od_ntau, 1)))
    o_invr = 1
    do r = 1, o_ncr + od_ntau
       if (r <= o_ncr) then
          o_nor(r) = od_eq_norb(r)
          do s = 1, o_nor(r)
             o_invr(:,s,r) = o_inv(:,od_eq_orbs(s,r))
          enddo
          o_idm(r) = (o_nor(r) == o_Norb) .and. all(od_eq_orbs(1:o_nor(r),r) == (/ (s, s = 1, o_nor(r)) /))
          o_sc(r) = od_eq_sc(r); o_l0(r) = od_eq_l0(r)
       else
          o_nor(r) = od_tau_norb(r-o_ncr)
          do s = 1, o_nor(r)
             o_invr(:,s,r) = o_inv(:,od_tau_orbs(s,r-o_ncr))
          enddo
          o_idm(r) = (o_nor(r) == o_Norb) .and. all(od_tau_orbs(1:o_nor(r),r-o_ncr) == (/ (s, s = 1, o_nor(r)) /))
          o_sc(r) = od_tau_sc(r-o_ncr); o_l0(r) = od_tau_l0(r-o_ncr)
       endif
    enddo
    ! Wick terms: CSR by target (stable: the order of registration within a target)
    o_ntg = od_ntg; o_nterm = od_nt
    allocate(tp(o_ntg+1), te(8,max(o_nterm,1)), tcf(max(o_nterm,1)), tconst(max(o_ntg,1)), acc_tg(max(o_ntg,1)), pos(o_ntg+1))
    allocate(tg_typ(max(o_ntg,1)), tg_a(max(o_ntg,1)), tg_b(max(o_ntg,1)), tg_c(max(o_ntg,1)))
    te = 0; te(8,:) = -1; tcf = (0.d0, 0.d0); tconst = (0.d0, 0.d0); acc_tg = (0.d0, 0.d0)
    tp = 0
    do k = 1, o_nterm
       tp(od_t_tg(k)+1) = tp(od_t_tg(k)+1) + 1
    enddo
    tp(1) = 1
    do t = 1, o_ntg
       tp(t+1) = tp(t+1) + tp(t)
    enddo
    pos = tp
    do k = 1, o_nterm
       t = od_t_tg(k)
       te(:,pos(t)) = od_t_e(:,k); tcf(pos(t)) = od_t_c(k)
       pos(t) = pos(t) + 1
    enddo
    deallocate(pos)
    ! chunks of each target
    allocate(cp(o_ntg+1))
    o_nch = 0
    do t = 1, o_ntg
       cp(t) = o_nch + 1
       o_nch = o_nch + (tp(t+1) - tp(t) + TCH - 1)/TCH
    enddo
    cp(o_ntg+1) = o_nch + 1
    allocate(ch_a(max(o_nch,1)), ch_b(max(o_nch,1)), ch_s(max(o_nch,1)))
    ch_a = 1; ch_b = 0; ch_s = (0.d0, 0.d0)
    do t = 1, o_ntg
       do k = cp(t), cp(t+1) - 1
          ch_a(k) = tp(t) + (k - cp(t))*TCH
          ch_b(k) = min(ch_a(k) + TCH - 1, tp(t+1) - 1)
       enddo
    enddo
    do t = 1, o_ntg
       tconst(t) = od_tg_const(t)
       tg_typ(t) = od_tg_typ(t); tg_a(t) = od_tg_a(t); tg_b(t) = od_tg_b(t); tg_c(t) = od_tg_c(t)
    enddo
    if (allocated(Obs_local)) then
       allocate(o_loc_cnt(size(Obs_local,1))); o_loc_cnt = .false.
       do t = 1, o_ntg
          if (tg_typ(t) /= OD_T_SCAL) o_loc_cnt(tg_a(t)) = .true.
       enddo
    endif
    o_reason = ''
    o_ok = .true.
    ! tau-resolved observables (allocated by Alloc_obs only for Ltau = 1)
    o_treason = 'Ltau = 0'
    if (.not. allocated(Obs_tau)) return
    o_treason = 'model description of the tau part incomplete: '//trim(od_reason)
    if (.not. od_tau_done) return
    o_treason = 'no tau correlation registered'
    if (od_ntau == 0) return
    do r = 1, od_ntau
       why = kind_check(od_tau_kind(r), .true.)
       if (len_trim(why) > 0) then
          o_treason = trim(why); return
       endif
    enddo
    o_ntr = od_ntau; o_ntacc = 0
    do r = 1, o_ntr
       o_tk(r) = od_tau_kind(r); o_ts(r) = o_ntacc + 1
       do s = 1, n_out(o_tk(r))
          o_ntacc = o_ntacc + 1; o_tsobs(o_ntacc) = od_tau_obs(s,r)
       enddo
    enddo
    o_Nt = size(Obs_tau(o_tsobs(1))%Obs_Latt,2)
    o_treason = ''
    o_tau = .true.
  End Subroutine obs_setup

!--------------------------------------------------------------------
!> @brief
!> Decides once whether the device observables are used and writes the info lines about it.
!> @details
!> Called at the end of Setup_gpu (device stabilisation set up, so gpu_stab_on is final).  Device observables need the
!> device stabilisation (G_d is then authoritative) and no time-dependent Symm half step.
!--------------------------------------------------------------------
  Subroutine gpu_obs_report()
    Implicit none
    Character (len=400) :: line
    ! the description first: obs_setup starts with gpu_obs_finalize, which resets Obs_FT_hook
    call obs_setup()
    ! the term lists were copied into this module: free the registry (LRC: ~Ndim^2 terms) unless a test reads it again (od_keep)
    if (.not. od_keep) call obs_dev_release()
    ! Fourier transform of the tau-resolved observables in Print_bin_Latt: device GEMM (any model), unless ALF_GPU_HOSTFT=1
    if (gpu_active .and. .not. gpu_env_is('ALF_GPU_HOSTFT', '1')) then
       Obs_FT_hook => gpu_ft_latt
       call info_line('GPU Fourier transform of tau-resolved observables: phase-table GEMM through la_zgemm (device BLAS, host BLAS with GPU=host)')
    else
       Obs_FT_hook => null()
       if (gpu_active) call info_line('GPU Fourier transform of tau-resolved observables: HOST (ALF_GPU_HOSTFT=1)')
    endif
    o_active = .false.
    obs_dev_hook => null()
    od_tau_dev = .false.
    if (.not. o_ok) then
       line = 'GPU observables (step 1e): HOST, reason: '//trim(o_reason)
    elseif (o_off) then
       line = 'GPU observables (step 1e): HOST, reason: ALF_GPU_NOOBS=1 (debug)'
    elseif (.not. gpu_active .or. .not. gpu_stab_on) then
       line = 'GPU observables (step 1e): HOST, reason: device stabilisation inactive'
    elseif (td_symm_active .and. Symm) then
       line = 'GPU observables (step 1e): HOST, reason: time-dependent Symm half step'
    else
       o_active = .true.
       obs_dev_hook => obs_hook
       write(line,'(A,I0,A,I0,A,L1,A,I0,A,I0,A,I0,A,L1,A)') 'GPU observables (step 1e): DEVICE (N_FL ', o_NFL, ', N_SUN ', o_NSUN, &
            & ', Symm ', Symm, ', correlations ', o_nacc, ', Wick targets ', o_ntg, ', terms ', o_nterm, ', tau-resolved ', o_tau, &
            & '; P2.18 general layer)'
#if defined(ALF_LA_ONEMKL)
       if (o_corr_sycl) then
          line = trim(line)//', ALFSH_OBSCORR=1 (SYCL correlation kernel)'
       else
          line = trim(line)//', ALFSH_OBSCORR=0'
       endif
#endif
       call info_line(trim(line))
       if (.not. o_tau .and. allocated(Obs_tau)) line = 'GPU tau observables: HOST ObserT, reason: '//trim(o_treason)
       if (o_tau) line = 'GPU tau observables: DEVICE'
       if (allocated(Obs_tau)) call info_line(trim(line))
       return
    endif
    call info_line(trim(line))
  End Subroutine gpu_obs_report

!> .true. when the device measurement replaces ham%Obser
  Logical Function gpu_obs_active()
    Implicit none
    gpu_obs_active = o_ok .and. o_active .and. gpu_stab_on
  End Function gpu_obs_active

!> .true. when the device tau-resolved measurement replaces ham%OBSERT (checked by gpu_tau_mod)
  Logical Function gpu_obs_tau_active()
    Implicit none
    gpu_obs_tau_active = gpu_obs_active() .and. o_tau
  End Function gpu_obs_tau_active

!> obs_dev_hook: the device measurement when it is active (not in a host sweep), else .false. (the host Obser measures)
  Logical Function obs_hook(GR, Phase, Ntau, Mc_step_weight)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:), Phase
    Integer, intent(in) :: Ntau
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
    obs_hook = gpu_obs_active()
    if (obs_hook) call gpu_obs_measure(GR, Phase, Ntau, Mc_step_weight)
  End Function obs_hook

!> out = Symm(inn) = A inn B (A, B built once from the hopping elements); inn and out must be different arrays
  Subroutine symm_apply(nd, inn, out, nf)
    Implicit none
    Integer, intent(in) :: nd, nf
    Complex (Kind=Kind(0.d0)), intent(in) :: inn(nd,nd)
    Complex (Kind=Kind(0.d0)), intent(inout) :: out(nd,nd)
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    Integer :: kb
    if (.not. symm_built) then
       allocate(Asy(nd,nd,o_NFL), Bsy(nd,nd,o_NFL), Tmp(nd,nd))
       !$omp target enter data map(alloc: Asy, Bsy, Tmp)
       do kb = 1, o_NFL
          call gpu_symm_build(Asy(1,1,kb), Bsy(1,1,kb), nd, nd, kb)
       enddo
       symm_built = .true.
    endif
    call la_zgemm('N', 'N', nd, nd, nd, cone, Asy(1,1,nf), nd, inn, nd, czero, Tmp, nd)
    call la_zgemm('N', 'N', nd, nd, nd, cone, Tmp, nd, Bsy(1,1,nf), nd, czero, out, nd)
  End Subroutine symm_apply

  Subroutine alloc_dev()
    Implicit none
    allocate(acc(o_N,1,o_nd2,o_nd2,max(o_nacc,1)), acc0(o_nd2,max(o_nacc,1)), o_a0s(o_nd2,3))
    if (.not. allocated(o_rcs)) then
       allocate(o_rcs(1)); o_rcs = 1.d0
    endif
    acc = (0.d0, 0.d0); acc0 = (0.d0, 0.d0)
    if (o_fault) tcf = tcf*(1.d0 + 1.d-3)       ! negative control ALF_GPU_FAULT=obs
    ! one-time upload of the constant tables and the zeroed accumulators
    !$omp target enter data map(to: o_inv, o_invr, o_jc, o_bond, tp, te, tcf, tconst, acc_tg, acc, acc0, cp, ch_a, ch_b, ch_s, o_rcs, o_a0s)
    o_dev = .true.
  End Subroutine alloc_dev

!--------------------------------------------------------------------
!> @brief
!> ham%Obser on the device (through obs_dev_hook).
!> @details
!> Reads G_d (device-authoritative with the device stabilisation); the host GR is copied to G_d only if the device copy of a
!> flavour is stale.  Ntau is not used (static Symm only).
!--------------------------------------------------------------------
  Subroutine gpu_obs_measure(GR, Phase, Ntau, Mc_step_weight)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(in) :: Phase
    Integer, intent(in) :: Ntau
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
    Complex (Kind=Kind(0.d0)) :: ZP, ZS, ZW
    Integer :: I, nf, s

    if (.not. o_dev) call alloc_dev()
    do nf = 1, o_NFL
       if (o_rc /= 0 .and. nf == o_rcr) cycle      ! the reconstructed flavour is made on the device below
       if (.not. g_dev_ok(nf)) then
          ! H->D: the device copy of G is stale (a host writer ran since the last device update); once, not per slice
          G_d(:,:,nf) = GR(:,:,nf)
          call gpu_h2d(o_Ndim*o_Ndim, G_d(1,1,nf))      ! explicit-shape copy (G14)
          g_dev_ok(nf) = .true.
       endif
    enddo
    ZP = Phase/Real(Phase, kind(0.D0))
    ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
    ZS = ZS*Mc_step_weight
    ZW = ZP*ZS
    ! counting rule of obs_dev_mod: every Obs_scal, the registered Obs_eq and Obs_local
    if (allocated(Obs_scal)) then
       do I = 1, size(Obs_scal,1)
          Obs_scal(I)%N = Obs_scal(I)%N + 1
          Obs_scal(I)%Ave_sign = Obs_scal(I)%Ave_sign + Real(ZS, kind(0.d0))
       enddo
    endif
    do s = 1, o_nacc
       I = o_sobs(s)
       Obs_eq(I)%N = Obs_eq(I)%N + 1
       Obs_eq(I)%Ave_sign = Obs_eq(I)%Ave_sign + Real(ZS, kind(0.d0))
    enddo
    if (allocated(o_loc_cnt)) then
       do I = 1, size(o_loc_cnt)
          if (.not. o_loc_cnt(I)) cycle
          Obs_local(I)%N = Obs_local(I)%N + 1
          Obs_local(I)%Ave_sign = Obs_local(I)%Ave_sign + Real(ZS, kind(0.d0))
       enddo
    endif
    if (Symm .or. o_rc /= 0) then     ! measure on Symm(G) (then the reconstructed flavour, as the sweep), G_d stays as it is
       if (.not. allocated(Gw)) then
          allocate(Gw(o_Ndim,o_Ndim,o_NFL))
          !$omp target enter data map(alloc: Gw)
       endif
       do nf = 1, o_NFL
          if (o_rc /= 0 .and. nf == o_rcr) cycle
          if (Symm) then
             call symm_apply(o_Ndim, G_d(1,1,nf), Gw(1,1,nf), nf)
          else
             call k_copy_c(o_Ndim*o_Ndim, G_d(1,1,nf), Gw(1,1,nf))
          endif
       enddo
       if (o_rc /= 0) call k_recon_eq(o_Ndim, Gw)
       call measure_on(o_Ndim, o_NFL, Gw, ZW)
    else
       call measure_on(o_Ndim, o_NFL, G_d, ZW)
    endif
  End Subroutine gpu_obs_measure

  !> Wick targets and correlations of the equal-time matrix Gm
  Subroutine measure_on(nd, nfl, Gm, ZW)
    Implicit none
    Integer, intent(in) :: nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)), intent(in) :: ZW
    Real (Kind=Kind(0.d0)) :: wr, wi, sq3
    Integer :: r

    sq3 = sqrt(3.d0)
    wr = real(ZW); wi = aimag(ZW)
    if (o_ntg > 0) call k_terms(nd, nfl, Gm, wr, wi)
    do r = 1, o_ncr
       ! host Predefined_Obs_eq_SpinMz_measure measures only N_SUN = 1 (it just counts otherwise)
       if (o_ck(r) == OD_SPINMZ .and. o_NSUN /= 1) cycle
       if (.not. o_l0(r)) call a0_keep(acc0, size(acc0,2), o_cs(r), n_out(o_ck(r)), .true.)
       call k_corr(o_cs(r), o_ck(r), r, o_N, o_nor(r), nfl, dble(o_NSUN), sq3, wr*o_sc(r), wi*o_sc(r), nd, Gm)
       if (.not. o_l0(r)) call a0_keep(acc0, size(acc0,2), o_cs(r), n_out(o_ck(r)), .false.)
    enddo
  End Subroutine measure_on

  !> P2.19 (G15): GR_reconstruction on the device: G(:,:,r) from G(:,:,c) (copy or particle-hole form of obs_dev_recon)
  Subroutine k_recon_eq(nd, G)
    Implicit none
    Integer, intent(in) :: nd
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(nd,nd,2)
    Integer :: i, j, r, c, mode
    Logical :: cj
    Complex (Kind=Kind(0.d0)) :: z
    r = o_rcr; c = o_rcc; mode = o_rc; cj = o_rcq
    !$omp target teams distribute parallel do collapse(2) private(z)
    do j = 1, nd
       do i = 1, nd
          if (mode == OD_RC_PH) then
             z = G(j,i,c); if (cj) z = conjg(z)
             z = - o_rcs(i)*o_rcs(j)*z
             if (i == j) z = z + (1.d0, 0.d0)
          else
             z = G(i,j,c); if (cj) z = conjg(z)
          endif
          G(i,j,r) = z
       enddo
    enddo
  End Subroutine k_recon_eq

  !> P2.19 (G15): GRT_reconstruction on the device: GT0(:,:,r), G0T(:,:,r) from flavour c
  Subroutine k_recon_tau(nd, GT0, G0T)
    Implicit none
    Integer, intent(in) :: nd
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(nd,nd,2), G0T(nd,nd,2)
    Integer :: i, j, r, c, mode
    Logical :: cj
    Complex (Kind=Kind(0.d0)) :: a, b
    r = o_rcr; c = o_rcc; mode = o_rc; cj = o_rcqt
    !$omp target teams distribute parallel do collapse(2) private(a, b)
    do j = 1, nd
       do i = 1, nd
          if (mode == OD_RC_PH) then
             a = GT0(j,i,c); b = G0T(j,i,c)
             if (cj) then
                a = conjg(a); b = conjg(b)
             endif
             G0T(i,j,r) = - o_rcs(i)*o_rcs(j)*a
             GT0(i,j,r) = - o_rcs(i)*o_rcs(j)*b
          else
             a = GT0(i,j,c); b = G0T(i,j,c)
             if (cj) then
                a = conjg(a); b = conjg(b)
             endif
             GT0(i,j,r) = a; G0T(i,j,r) = b
          endif
       enddo
    enddo
  End Subroutine k_recon_tau

  !> P2.19 (G15): background slots k .. k+n-1 of a0 saved (keep = .true.) or restored (.false.): a correlation registered without
  !> its Obs_Latt0 term leaves a0 as it was
  Subroutine a0_keep(a0, ns, k, n, keep)
    Implicit none
    Integer, intent(in) :: ns
    Complex (Kind=Kind(0.d0)), intent(inout) :: a0(o_nd2,ns)
    Integer, intent(in) :: k, n
    Logical, intent(in) :: keep
    Integer :: i, m, nr
    nr = o_nd2
    !$omp target teams distribute parallel do collapse(2)
    do m = 1, n
       do i = 1, nr
          if (keep) then
             o_a0s(i,m) = a0(i,k+m-1)
          else
             a0(i,k+m-1) = o_a0s(i,m)
          endif
       enddo
    enddo
  End Subroutine a0_keep

  !> matrix element of a Wick term: GRC(i,j,f) = delta_ij - G(j,i,f) (y = 0) or GR(i,j,f) = G(i,j,f) (y = 1)
  Complex (Kind=Kind(0.d0)) function od_elem(nd, nfl, Gm, i, j, f, y)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: nd, nfl, i, j, f, y
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    if (y == 1) then
       od_elem = Gm(i,j,f)
    else
       od_elem = - Gm(j,i,f)
       if (i == j) od_elem = od_elem + (1.d0, 0.d0)
    endif
  end function od_elem

  !> acc_tg(t) += (const_t + sum_k c_k E1_k [E2_k]) ZW in a fixed order: one thread per chunk of TCH terms (serial sum), then one
  !> thread per target sums its chunks in order (no reduction clause: the result does not depend on the scheduling)
  Subroutine k_terms(nd, nfl, Gm, wr, wi)
    Implicit none
    Integer, intent(in) :: nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Integer :: t, k, c
    Complex (Kind=Kind(0.d0)) :: s, e
    !$omp target teams distribute parallel do private(s, e, k)
    do c = 1, o_nch
       s = (0.d0, 0.d0)
       do k = ch_a(c), ch_b(c)
          e = od_elem(nd, nfl, Gm, te(1,k), te(2,k), te(3,k), te(4,k))
          if (te(8,k) >= 0) e = e*od_elem(nd, nfl, Gm, te(5,k), te(6,k), te(7,k), te(8,k))
          s = s + tcf(k)*e
       enddo
       ch_s(c) = s
    enddo
    !$omp target teams distribute parallel do private(s, c)
    do t = 1, o_ntg
       s = (0.d0, 0.d0)
       do c = cp(t), cp(t+1) - 1
          s = s + ch_s(c)
       enddo
       acc_tg(t) = acc_tg(t) + (s + tconst(t))*cmplx(wr, wi, kind(0.d0))
    enddo
  End Subroutine k_terms


#if defined(ALF_LA_ONEMKL)
  !> corr on the SYCL queue of the OpenMP offload runtime (libalfsb alfsb_corr; ported from fork/intel-batched ee682f09):
  !> device addresses by use_device_addr, the same arguments as hk_corr of alf_hipk_mod
  Subroutine sb_corr(kind_k, k, n, norb, nfl, ns, sq3, wr, wi, ld, g, jc, inv, acc_, acc0_)
    Implicit none
    Integer, intent(in) :: kind_k, k, n, norb, nfl, ld
    Real (Kind=Kind(0.d0)), intent(in) :: ns, sq3, wr, wi
    Complex (Kind=Kind(0.d0)), Target :: g(*), acc_(*), acc0_(*)
    Integer, Target :: jc(*), inv(*)
    Integer (c_int) :: rc
    Type (c_ptr) :: qh
    qh = om_get_queue()
    !$omp target data use_device_addr(g, jc, inv, acc_, acc0_)
    rc = alfsb_corr(qh, int(kind_k,c_int), int(k,c_int), int(n,c_int), int(norb,c_int), int(nfl,c_int), ns, sq3, wr, wi, &
         int(ld,c_int), c_loc(g(1)), c_loc(jc(1)), c_loc(inv(1)), c_loc(acc_(1)), c_loc(acc0_(1)))
    !$omp end target data
    if (rc /= 0) then
       write(error_unit,*) 'gpu_obs: alfsb_corr (ALFSH_OBSCORR=1) failed, rc = ', rc
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  End Subroutine sb_corr
#endif

  !> equal-time correlators of kind kind_k into acc(:,:,:,:,k..)
  Subroutine k_corr(k, kind_k, rr, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm)
    Implicit none
    Integer, intent(in) :: k, kind_k, rr, N, Norb, NFL, nd
    Real (Kind=Kind(0.d0)), intent(in) :: ns, sq3, wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,NFL)
    Integer :: m, imj, no, no2, I, J, i1, j1, nf
    Complex (Kind=Kind(0.d0)) :: s1, s2, s3, z, zi, zj, zxy, zz, a, b, zs0
    Real (Kind=Kind(0.d0)) :: ff

    ! (no complex scalar enters the target regions: nvfortran loses complex firstprivate scalars, see k_upd_geru)
    ff = 1.d0
    if (kind_k == 5 .and. o_fault) ff = 1.d0 + 1.d-3          ! negative control ALF_GPU_FAULT=obs also hits the dimer
    if (kind_k == 5) then            ! dimer of the bond table o_bond (N_FL = 1, N_SUN = 2): OpenMP kernel on every backend
       !$omp target teams distribute private(imj,no,no2,s1)
       do m = 0, N*o_nb*o_nb - 1
          imj = mod(m,N) + 1; no = mod(m/N,o_nb) + 1; no2 = m/(N*o_nb) + 1
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj)
             s1 = s1 + dimer_n2(o_bond(I,no,1), o_bond(I,no,2), o_bond(J,no2,1), o_bond(J,no2,2), nd, Gm)
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr*ff,wi*ff,kind(0.d0))
       enddo
       !$omp target teams distribute private(I,i1,j1,zs0)
       do no = 1, o_nb
          zs0 = (0.d0, 0.d0)
          !$omp parallel do private(I,i1,j1) reduction(+:zs0)
          do I = 1, N
             i1 = o_bond(I,no,1); j1 = o_bond(I,no,2)
             ! Predefined_Obs_dimer0_eq, N_FL = 1, I /= M
             zs0 = zs0 + ns*((0.5d0 - Gm(i1,i1,1))*(0.5d0 - Gm(j1,j1,1))) + (ns*ns)*((0.d0,0.d0) - Gm(j1,i1,1))*Gm(i1,j1,1)
          enddo
          !$omp end parallel do
          acc0(no,k) = acc0(no,k) + zs0*cmplx(wr*ff,wi*ff,kind(0.d0))
       enddo
       return
    endif
#if defined(ALF_LA_HIP)
    if (hk_enabled() .and. o_nd2 == Norb .and. o_idm(rr)) then
       call hk_corr(kind_k, k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, o_jc, o_inv, acc, acc0)
       return
    endif
#endif
#if defined(ALF_LA_ONEMKL)
    if (o_corr_sycl .and. o_nd2 == Norb .and. o_idm(rr)) then
       call sb_corr(kind_k, k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, o_jc, o_inv, acc, acc0)
       return
    endif
#endif
    if (kind_k == 1) then            ! Green
       !$omp target teams distribute private(imj,no,no2,s1)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             z = (0.d0, 0.d0)
             do nf = 1, NFL
                a = -Gm(j1,i1,nf); if (i1 == j1) a = a + (1.d0, 0.d0)
                z = z + a
             enddo
             s1 = s1 + z*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 2) then        ! SpinSUN (N_FL = 1)
       !$omp target teams distribute private(imj,no,no2,s1)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             a = -Gm(j1,i1,1); if (i1 == j1) a = a + (1.d0, 0.d0)
             s1 = s1 + a*Gm(i1,j1,1)*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 3) then        ! Den
       !$omp target teams distribute private(imj,no,no2,s1)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z,zi,zj,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             zi = (0.d0, 0.d0); zj = (0.d0, 0.d0); z = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - Gm(i1,i1,nf))
                zj = zj + ((1.d0, 0.d0) - Gm(j1,j1,nf))
                a = -Gm(j1,i1,nf); if (i1 == j1) a = a + (1.d0, 0.d0)
                z = z + a*Gm(i1,j1,nf)
             enddo
             s1 = s1 + (zi*ns)*(zj*ns) + z*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute private(I,i1,zi,nf,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          !$omp parallel do private(I,i1,zi,nf) reduction(+:zs0)
          do I = 1, N
             i1 = o_invr(I,no,rr); zi = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - Gm(i1,i1,nf))
             enddo
             zs0 = zs0 + zi*ns
          enddo
          !$omp end parallel do
          acc0(no,k) = acc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
       enddo
    else                             ! SpinMz (N_FL = 2, N_SUN = 1): Obs_eq(k) = SpinZ, k+1 = SpinXY, k+2 = SpinT
       !$omp target teams distribute private(imj,no,no2,s1,s2,s3)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0); s2 = (0.d0, 0.d0); s3 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,zxy,zz,a,b,zi,zj) reduction(+:s1,s2,s3)
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             a = -Gm(j1,i1,1); if (i1 == j1) a = a + (1.d0, 0.d0)      ! GRC(I1,J1,1)
             b = -Gm(j1,i1,2); if (i1 == j1) b = b + (1.d0, 0.d0)      ! GRC(I1,J1,2)
             zxy = a*Gm(i1,j1,2) + b*Gm(i1,j1,1)
             zi = ((1.d0, 0.d0) - Gm(i1,i1,2)) - ((1.d0, 0.d0) - Gm(i1,i1,1))     ! GRC(I1,I1,2) - GRC(I1,I1,1)
             zj = ((1.d0, 0.d0) - Gm(j1,j1,2)) - ((1.d0, 0.d0) - Gm(j1,j1,1))
             zz = a*Gm(i1,j1,1) + b*Gm(i1,j1,2) + zi*zj
             s1 = s1 + zz
             s2 = s2 + zxy
             s3 = s3 + (2.d0*zxy + zz)/3.d0
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,k)   = acc(imj,1,no,no2,k)   + s1*cmplx(wr,wi,kind(0.d0))
          acc(imj,1,no,no2,k+1) = acc(imj,1,no,no2,k+1) + s2*cmplx(wr,wi,kind(0.d0))
          acc(imj,1,no,no2,k+2) = acc(imj,1,no,no2,k+2) + s3*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute private(I,i1,zi,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          !$omp parallel do private(I,i1,zi) reduction(+:zs0)
          do I = 1, N
             i1 = o_invr(I,no,rr)
             zi = ((1.d0, 0.d0) - Gm(i1,i1,2)) - ((1.d0, 0.d0) - Gm(i1,i1,1))
             zs0 = zs0 + zi
          enddo
          !$omp end parallel do
          acc0(no,k)   = acc0(no,k)   + zs0*cmplx(wr,wi,kind(0.d0))
          acc0(no,k+2) = acc0(no,k+2) + zs0*cmplx(wr,wi,kind(0.d0))/sq3
       enddo
    endif
  End Subroutine k_corr


!> P2.11: Predefined_Obs_dimer_eq(i,m,j,n) for N_FL = 1, N_SUN = 2 on the device (the same expression; GRC(a,b) = delta - G(b,a))
  Complex (Kind=Kind(0.d0)) function dimer_n2(i, m, j, n, nd, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(4,4)
    Integer :: p(4), a, c
    p(1) = i; p(2) = m; p(3) = j; p(4) = n
    do a = 1, 4
       do c = 1, 4
          if (c >= a) then
             G(a,c) = - Gm(p(c),p(a),1)                 ! grc(p(a),p(c))
             if (p(a) == p(c)) G(a,c) = G(a,c) + 1.d0
          else
             G(a,c) = - Gm(p(c),p(a),1)                 ! -gr(p(c),p(a))
          endif
       enddo
    enddo
    dimer_n2 = dimer_poly(G)
  end function dimer_n2

!> The N_FL = 1, N_SUN = 2 polynomial of Predefined_Obs_dimer_eq / Predefined_Obs_dimer_tau in the 4 x 4 matrix G of the routines
  Complex (Kind=Kind(0.d0)) function dimer_poly(G)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(4,4)
    dimer_poly = (1.0 - 2.0*G(1,3)*G(3,1) + G(2,2)*(-2.0 + 4.0*G(1,3)*G(3,1)) - 2.0*G(3,3) -  &
         &  2.0*G(1,4)*G(4,1) + 4.0*G(2,2)*(G(3,3) + G(1,4)*G(4,1)) +                   &
         &  2.0*(2.0*G(1,4)*G(3,3)*G(4,1) - 4.0*G(1,4)*G(2,2)*G(3,3)*G(4,1) -           &
         &  4.0*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) +                                  &
         &  8.0*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2.0*G(2,4)*G(3,3)*G(4,2) +                &
         &  G(2,3)*(G(3,2)*(-1.0 + 8.0*G(1,4)*G(4,1)) -                                 &
         &  4.0*(G(1,4)*G(3,1) + G(3,4))*G(4,2)) -                                      &
         &  4.0*G(1,3)*((G(2,4)*G(3,2) + G(3,4) - 2.0*G(2,2)*G(3,4))*G(4,1) -           &
         &  2.0*G(2,4)*G(3,1)*G(4,2) + G(2,1)*(G(3,2) + 4.0*G(3,4)*G(4,2))) -           &
         &  4.0*(G(2,4)*G(3,2) + G(1,4)*                                                &
         &  (G(3,1) - 2.0*G(2,2)*G(3,1) + 4.0*G(2,1)*G(3,2)) + G(3,4) -                 &
         &  2.0*G(2,2)*G(3,4))*G(4,3)) - 2.0*G(4,4) +                                   &
         &  4.0*(G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 4.0*G(2,1)*G(3,2)) +                  &
         &  G(2,2)*(1.0 - 2*G(1,3)*G(3,1) - 2.0*G(3,3)) + G(3,3))*G(4,4) -              &
         &  8.0*G(1,2)*(G(2,4)*(G(4,1) - 2.0*G(3,3)*G(4,1) + 4.0*G(3,1)*G(4,3)) +       &
         &  G(2,3)*(G(3,1) + 4.0*G(3,4)*G(4,1) - 2.0*G(3,1)*G(4,4)) +                     &
         &  G(2,1)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4))))  +  &
         &  2.0*G(1,1)*(-((-1.0 + 2.0*G(3,3))*(-1.0 + 2.0*G(2,4)*G(4,2))) + 2.0*G(4,4)  + &
         &  2.0*G(2,2)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4)))+ &
         &  2.0*(4.0*(G(2,4)*G(3,2) + G(3,4))*G(4,3) - 2.0*G(3,3)*G(4,4) +                &
         &  G(2,3)*(G(3,2) + 4.0*G(3,4)*G(4,2) - 2.0*G(3,2)*G(4,4)))))/4.0
  end function dimer_poly

!> Predefined_Obs_dimer_tau(i,m,j,n) for N_FL = 1, N_SUN = 2 on the device (the G of the routine, then dimer_poly)
  Complex (Kind=Kind(0.d0)) function dimer_tau_n2(i, m, j, n, nd, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(4,4), zmi, zjn
    zmi = (0.d0, 0.d0); if (m == i) zmi = (1.d0, 0.d0)
    zjn = (0.d0, 0.d0); if (j == n) zjn = (1.d0, 0.d0)
    G(1,1) = 1.d0 - GTT(i,i,1); G(1,2) = zmi - GTT(m,i,1); G(1,3) = - G0T(j,i,1);        G(1,4) = - G0T(n,i,1)
    G(2,1) = - GTT(i,m,1);      G(2,2) = 1.d0 - GTT(m,m,1); G(2,3) = - G0T(j,m,1);        G(2,4) = - G0T(n,m,1)
    G(3,1) = - GT0(i,j,1);      G(3,2) = - GT0(m,j,1);     G(3,3) = 1.d0 - G00(j,j,1); G(3,4) = zjn - G00(n,j,1)
    G(4,1) = - GT0(i,n,1);      G(4,2) = - GT0(m,n,1);     G(4,3) = - G00(j,n,1);      G(4,4) = 1.d0 - G00(n,n,1)
    dimer_tau_n2 = dimer_poly(G)
  end function dimer_tau_n2

!> Predefined_Obs_Cotunneling(i_c, i_f, j_c, j_f) for N_FL = 1, N_SUN = 2 on the device (the same expression)
  Complex (Kind=Kind(0.d0)) function cotun_n2(ic, jf_, jc, jf, nd, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: ic, jf_, jc, jf, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(3,3)
    Integer :: i_f
    i_f = jf_                                  ! (i_c, i_f) = the bond of unit cell I, (jc, jf) the one of J
    G(1,1) = 1.d0 - GTT(i_f,i_f,1); G(1,2) = - G0T(jc,i_f,1);  G(1,3) = - G0T(jf,i_f,1)
    G(2,1) = - GTT(i_f,ic,1);       G(2,2) = - G0T(jc,ic,1);   G(2,3) = - G0T(jf,ic,1)
    G(3,1) = - GT0(i_f,jf,1);       G(3,2) = - G00(jc,jf,1);   G(3,3) = 1.d0 - G00(jf,jf,1)
    cotun_n2 = (32.0*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))  + &
         &    2.0*((-25.*G(1,3)*G(2,2) - 20.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (-48.*G(1,3)*G(2,1) - 95.*G(1,1)*G(2,3))*G(3,2)    + &
         &       (-84.*G(1,2)*G(2,1) - 21.5*G(1,1)*G(2,2))*G(3,3))  + &
         &    8.0*(2*(-4.*G(1,3)*G(2,1) - 10.*G(1,1)*G(2,3))*G(3,2) + &
         &       (-19.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))   + &
         &    2.0*(9.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (9.*G(1,3)*G(2,1) + 21.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (18.*G(1,2)*G(2,1) + 7.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    4.0*((5.*G(1,3)*G(2,2) + 4.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (40.*G(1,3)*G(2,1) + 69.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (63.*G(1,2)*G(2,1) + 10.*G(1,1)*G(2,2))*G(3,3)))/4.
  end function cotun_n2


!--------------------------------------------------------------------
!> @brief
!> Adds the device accumulators to the host Obs_* (before Pr_obs normalises them) and zeroes them.
!--------------------------------------------------------------------
  Subroutine gpu_obs_flush()
    Implicit none
    Integer :: s, t, k, n3, n4
    if (o_tdev) then
       ! D->H once per bin: Pr_obs and the bin files read the host arrays
       !$omp target update from(tacc, tacc0)
       do s = 1, o_ntacc
          k = o_tsobs(s)
          n3 = size(Obs_tau(k)%Obs_Latt,3); n4 = size(Obs_tau(k)%Obs_Latt,4)
          Obs_tau(k)%Obs_Latt = Obs_tau(k)%Obs_Latt + tacc(:,:,1:n3,1:n4,s)
          Obs_tau(k)%Obs_Latt0 = Obs_tau(k)%Obs_Latt0 + tacc0(1:size(Obs_tau(k)%Obs_Latt0),s)
       enddo
       tacc = (0.d0, 0.d0); tacc0 = (0.d0, 0.d0)
       ! H->D: zero the device accumulators again
       !$omp target update to(tacc, tacc0)
    endif
    if (.not. o_dev) return
    ! D->H once per bin: Pr_obs and the bin files read the host arrays
    !$omp target update from(acc, acc0, acc_tg)
    do s = 1, o_nacc
       k = o_sobs(s)
       ! (a dimer lives on the bond unit cell: its orbitals are the leading part of acc)
       n3 = size(Obs_eq(k)%Obs_Latt,3); n4 = size(Obs_eq(k)%Obs_Latt,4)
       Obs_eq(k)%Obs_Latt = Obs_eq(k)%Obs_Latt + acc(:,:,1:n3,1:n4,s)
       Obs_eq(k)%Obs_Latt0 = Obs_eq(k)%Obs_Latt0 + acc0(1:size(Obs_eq(k)%Obs_Latt0),s)
    enddo
    do t = 1, o_ntg
       if (tg_typ(t) == OD_T_SCAL) then
          Obs_scal(tg_a(t))%Obs_vec(tg_b(t)) = Obs_scal(tg_a(t))%Obs_vec(tg_b(t)) + acc_tg(t)
       else
          Obs_local(tg_a(t))%Obs_Latt(tg_b(t),1,tg_c(t)) = Obs_local(tg_a(t))%Obs_Latt(tg_b(t),1,tg_c(t)) + acc_tg(t)
       endif
    enddo
    acc = (0.d0, 0.d0); acc0 = (0.d0, 0.d0); acc_tg = (0.d0, 0.d0)
    ! H->D: zero the device accumulators again
    !$omp target update to(acc, acc0, acc_tg)
  End Subroutine gpu_obs_flush

!> @brief Releases the device arrays and the host tables.
  Subroutine gpu_obs_finalize()
    Implicit none
    Character (len=96) :: line
    if (n_ft > 0) then
       write(line,'(A,I0)') 'GPU Fourier transform of tau-resolved observables: device calls ', n_ft
       call info_line(trim(line))
       n_ft = 0
    endif
    Obs_FT_hook => null()
    obs_dev_hook => null()
    od_tau_dev = .false.
    call ft_free()
    if (allocated(Gw)) then
       !$omp target exit data map(delete: Gw)
       deallocate(Gw)
    endif
    if (allocated(Ts)) then
       !$omp target exit data map(delete: Ts)
       deallocate(Ts)
    endif
    if (symm_built) then
       !$omp target exit data map(delete: Asy, Bsy, Tmp)
       deallocate(Asy, Bsy, Tmp)
       symm_built = .false.
    endif
    if (o_tdev) then
       !$omp target exit data map(delete: tacc, tacc0)
       deallocate(tacc, tacc0)
       o_tdev = .false.
    endif
    if (o_dev) then
       !$omp target exit data map(delete: o_inv, o_invr, o_jc, o_bond, tp, te, tcf, tconst, acc_tg, acc, acc0, cp, ch_a, ch_b, ch_s, o_rcs, o_a0s)
       deallocate(acc, acc0, o_a0s)
       o_dev = .false.
    endif
    if (allocated(o_inv)) deallocate(o_inv)
    if (allocated(o_invr)) deallocate(o_invr)
    if (allocated(o_rcs)) deallocate(o_rcs)
    if (allocated(o_jc)) deallocate(o_jc)
    if (allocated(o_bond)) deallocate(o_bond)
    if (allocated(tp)) deallocate(tp, te, tcf, tconst, acc_tg, tg_typ, tg_a, tg_b, tg_c)
    if (allocated(cp)) deallocate(cp, ch_a, ch_b, ch_s)
    if (allocated(o_loc_cnt)) deallocate(o_loc_cnt)
    o_ok = .false.; o_active = .false.; o_tau = .false.
    o_ncr = 0; o_nacc = 0; o_ntr = 0; o_ntacc = 0; o_ntg = 0; o_nterm = 0
  End Subroutine gpu_obs_finalize

!--------------------------------------------------------------------
!> @brief
!> ham%OBSERT on the device: GT0, G0T, G00, GTT are the device-resident matrices of the tau pass (no D->H per slice).
!> @details
!> nt = 0 counts the measurement once per pass (registered Obs_tau), as the Predefined_Obs_tau_* routines.  With Symm the four
!> matrices are symmetrised into Ts first.
!--------------------------------------------------------------------
  Subroutine gpu_obs_tau_measure(nt, GT0, G0T, G00, GTT, Phase, Mc_step_weight, g00_same)
    Implicit none
    Integer, intent(in) :: nt
    ! g00_same = .true.: G00 is unchanged since the last call (no CGR2_2 in between), so its symmetrised copy Ts(:,:,:,3) is reused
    Logical, intent(in), optional :: g00_same
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(o_Ndim,o_Ndim,o_NFL), G0T(o_Ndim,o_Ndim,o_NFL), G00(o_Ndim,o_Ndim,o_NFL), GTT(o_Ndim,o_Ndim,o_NFL)
    Complex (Kind=Kind(0.d0)), intent(in) :: Phase
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
    Complex (Kind=Kind(0.d0)) :: ZP, ZS, ZW
    Integer :: s, r, nf
    Real (Kind=Kind(0.d0)) :: rs, wr, wi
    Logical :: reuse

    if (.not. o_tdev) then
       allocate(tacc(o_N,o_Nt,o_nd2,o_nd2,o_ntacc), tacc0(o_nd2,o_ntacc))
       tacc = (0.d0, 0.d0); tacc0 = (0.d0, 0.d0)
       if (.not. o_dev) call alloc_dev()
       ! one-time upload of the zeroed accumulators
       !$omp target enter data map(to: tacc, tacc0)
       o_tdev = .true.
    endif
    ZP = Phase/Real(Phase, kind(0.D0))
    ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
    ZS = ZS*Mc_step_weight
    ZW = ZP*ZS
    wr = real(ZW); wi = aimag(ZW)
    rs = Real(ZS, kind(0.d0))
    if (nt == 0) then
       do s = 1, o_ntacc
          Obs_tau(o_tsobs(s))%N = Obs_tau(o_tsobs(s))%N + 1
          Obs_tau(o_tsobs(s))%Ave_sign = Obs_tau(o_tsobs(s))%Ave_sign + rs
       enddo
    endif
    if (Symm .or. o_rc /= 0) then
       reuse = .false.
       if (present(g00_same)) reuse = g00_same
       if (.not. allocated(Ts)) then
          allocate(Ts(o_Ndim,o_Ndim,o_NFL,4))
          !$omp target enter data map(alloc: Ts)
          reuse = .false.                        ! a fresh Ts holds no symmetrised G00 yet
       endif
       do nf = 1, o_NFL
          if (o_rc /= 0 .and. nf == o_rcr) cycle
          if (Symm) then
             call symm_apply(o_Ndim, GT0(1,1,nf), Ts(1,1,nf,1), nf)
             call symm_apply(o_Ndim, G0T(1,1,nf), Ts(1,1,nf,2), nf)
             if (.not. reuse) call symm_apply(o_Ndim, G00(1,1,nf), Ts(1,1,nf,3), nf)
             call symm_apply(o_Ndim, GTT(1,1,nf), Ts(1,1,nf,4), nf)
          else
             call k_copy_c(o_Ndim*o_Ndim, GT0(1,1,nf), Ts(1,1,nf,1))
             call k_copy_c(o_Ndim*o_Ndim, G0T(1,1,nf), Ts(1,1,nf,2))
             if (.not. reuse) call k_copy_c(o_Ndim*o_Ndim, G00(1,1,nf), Ts(1,1,nf,3))
             call k_copy_c(o_Ndim*o_Ndim, GTT(1,1,nf), Ts(1,1,nf,4))
          endif
       enddo
       ! TAU_M order: Symm, then GR_reconstruction (G00, GTT) and GRT_reconstruction (GT0, G0T)
       if (o_rc /= 0) then
          if (.not. reuse) call k_recon_eq(o_Ndim, Ts(1,1,1,3))
          call k_recon_eq(o_Ndim, Ts(1,1,1,4))
          call k_recon_tau(o_Ndim, Ts(1,1,1,1), Ts(1,1,1,2))
       endif
       do r = 1, o_ntr
          if (.not. o_l0(o_ncr+r)) call a0_keep(tacc0, size(tacc0,2), o_ts(r), n_out(o_tk(r)), .true.)
          call k_tcorr(o_ts(r), o_tk(r), o_ncr + r, nt, wr*o_sc(o_ncr+r), wi*o_sc(o_ncr+r), o_N, o_nor(o_ncr + r), o_NFL, o_NSUN, o_Ndim, &
               & Ts(1,1,1,1), Ts(1,1,1,2), Ts(1,1,1,3), Ts(1,1,1,4))
          if (.not. o_l0(o_ncr+r)) call a0_keep(tacc0, size(tacc0,2), o_ts(r), n_out(o_tk(r)), .false.)
       enddo
    else
       do r = 1, o_ntr
          if (.not. o_l0(o_ncr+r)) call a0_keep(tacc0, size(tacc0,2), o_ts(r), n_out(o_tk(r)), .true.)
          call k_tcorr(o_ts(r), o_tk(r), o_ncr + r, nt, wr*o_sc(o_ncr+r), wi*o_sc(o_ncr+r), o_N, o_nor(o_ncr + r), o_NFL, o_NSUN, o_Ndim, GT0, G0T, G00, GTT)
          if (.not. o_l0(o_ncr+r)) call a0_keep(tacc0, size(tacc0,2), o_ts(r), n_out(o_tk(r)), .false.)
       enddo
    endif
  End Subroutine gpu_obs_tau_measure


  !> time-displaced correlators of kind kind_k at slice nt into tacc(:,nt+1,:,:,k..)
  Subroutine k_tcorr(k, kind_k, rr, nt, wr, wi, N, Norb, NFL, NSUN, nd, GT0, G0T, G00, GTT)
    Implicit none
    Integer, intent(in) :: k, kind_k, rr, nt, N, Norb, NFL, NSUN, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,NFL), G0T(nd,nd,NFL), G00(nd,nd,NFL), GTT(nd,nd,NFL)
    Integer :: m, imj, no, no2, I, J, i1, j1, nf, it
    Complex (Kind=Kind(0.d0)) :: s1, s2, s3, z, zi, zj, zxy, zz, zs0
    Real (Kind=Kind(0.d0)) :: ns, rn, sq3

    it = nt + 1
    ns = dble(NSUN); rn = 1.d0/dble(NFL); sq3 = sqrt(3.d0)
    if (kind_k == OD_DIMER .or. kind_k == OD_COTUN) then      ! bond kinds (N_FL = 1, N_SUN = 2): OpenMP kernel on every backend
       !$omp target teams distribute private(imj,no,no2,s1)
       do m = 0, N*o_nb*o_nb - 1
          imj = mod(m,N) + 1; no = mod(m/N,o_nb) + 1; no2 = m/(N*o_nb) + 1
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj)
             if (kind_k == OD_DIMER) then
                s1 = s1 + dimer_tau_n2(o_bond(I,no,1), o_bond(I,no,2), o_bond(J,no2,1), o_bond(J,no2,2), nd, GT0, G0T, G00, GTT)
             else
                s1 = s1 + cotun_n2(o_bond(I,no,1), o_bond(I,no,2), o_bond(J,no2,1), o_bond(J,no2,2), nd, GT0, G0T, G00, GTT)
             endif
          enddo
          !$omp end parallel do
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
       if (kind_k == OD_DIMER) then    ! Latt0: Predefined_Obs_dimer0_eq on GTT
          !$omp target teams distribute private(I,i1,j1,zs0)
          do no = 1, o_nb
             zs0 = (0.d0, 0.d0)
             !$omp parallel do private(I,i1,j1) reduction(+:zs0)
             do I = 1, N
                i1 = o_bond(I,no,1); j1 = o_bond(I,no,2)
                zs0 = zs0 + ns*((0.5d0 - GTT(i1,i1,1))*(0.5d0 - GTT(j1,j1,1))) + (ns*ns)*((0.d0,0.d0) - GTT(j1,i1,1))*GTT(i1,j1,1)
             enddo
             !$omp end parallel do
             tacc0(no,k) = tacc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
          enddo
       endif
       return
    endif
    if (kind_k == 1) then            ! Green: sum_nf GT0 / N_FL
#if defined(ALF_LA_HIP)
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1,nf,z)
#else
       !$omp target teams distribute private(imj,no,no2,s1)
#endif
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
#if !defined(ALF_LA_HIP)
          !$omp parallel do private(I,J,i1,j1,nf,z) reduction(+:s1)
#endif
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             z = (0.d0, 0.d0)
             do nf = 1, NFL
                z = z + GT0(i1,j1,nf)
             enddo
             s1 = s1 + z*rn
          enddo
#if !defined(ALF_LA_HIP)
          !$omp end parallel do
#endif
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 2) then        ! SpinSUN (N_FL = 1): - N_SUN G0T(J1,I1,1) GT0(I1,J1,1)
#if defined(ALF_LA_HIP)
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1)
#else
       !$omp target teams distribute private(imj,no,no2,s1)
#endif
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
#if !defined(ALF_LA_HIP)
          !$omp parallel do private(I,J,i1,j1) reduction(+:s1)
#endif
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             s1 = s1 - ns*G0T(j1,i1,1)*GT0(i1,j1,1)
          enddo
#if !defined(ALF_LA_HIP)
          !$omp end parallel do
#endif
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 3) then        ! Den
#if defined(ALF_LA_HIP)
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1,nf,z,zi,zj)
#else
       !$omp target teams distribute private(imj,no,no2,s1)
#endif
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
#if !defined(ALF_LA_HIP)
          !$omp parallel do private(I,J,i1,j1,nf,z,zi,zj) reduction(+:s1)
#endif
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             zi = (0.d0, 0.d0); zj = (0.d0, 0.d0); z = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf))
                zj = zj + ((1.d0, 0.d0) - G00(j1,j1,nf))
                z = z - G0T(j1,i1,nf)*GT0(i1,j1,nf)
             enddo
             s1 = s1 + (zi*ns)*(zj*ns) + z*ns
          enddo
#if !defined(ALF_LA_HIP)
          !$omp end parallel do
#endif
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute parallel do private(I,i1,zi,nf,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = o_invr(I,no,rr); zi = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf))
             enddo
             zs0 = zs0 + zi*ns
          enddo
          tacc0(no,k) = tacc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
       enddo
    else                             ! SpinMz (N_FL = 2): k = SpinZ, k+1 = SpinXY, k+2 = SpinT
#if defined(ALF_LA_HIP)
       !$omp target teams distribute parallel do private(imj,no,no2,s1,s2,s3,I,J,i1,j1,zxy,zz)
#else
       !$omp target teams distribute private(imj,no,no2,s1,s2,s3)
#endif
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0); s2 = (0.d0, 0.d0); s3 = (0.d0, 0.d0)
#if !defined(ALF_LA_HIP)
          !$omp parallel do private(I,J,i1,j1,zxy,zz) reduction(+:s1,s2,s3)
#endif
          do I = 1, N
             J = o_jc(I,imj); i1 = o_invr(I,no,rr); j1 = o_invr(J,no2,rr)
             zz  = (GTT(i1,i1,1) - GTT(i1,i1,2))*(G00(j1,j1,1) - G00(j1,j1,2)) &
                  &  - G0T(j1,i1,1)*GT0(i1,j1,1) - G0T(j1,i1,2)*GT0(i1,j1,2)
             zxy = - G0T(j1,i1,1)*GT0(i1,j1,2) - G0T(j1,i1,2)*GT0(i1,j1,1)
             s1 = s1 + zz
             s2 = s2 + zxy
             s3 = s3 + (2.d0*zxy + zz)/3.d0
          enddo
#if !defined(ALF_LA_HIP)
          !$omp end parallel do
#endif
          tacc(imj,it,no,no2,k)   = tacc(imj,it,no,no2,k)   + s1*cmplx(wr,wi,kind(0.d0))
          tacc(imj,it,no,no2,k+1) = tacc(imj,it,no,no2,k+1) + s2*cmplx(wr,wi,kind(0.d0))
          tacc(imj,it,no,no2,k+2) = tacc(imj,it,no,no2,k+2) + s3*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute parallel do private(I,i1,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = o_invr(I,no,rr)
             zs0 = zs0 + (GTT(i1,i1,2) - GTT(i1,i1,1))
          enddo
          tacc0(no,k)   = tacc0(no,k)   + zs0*cmplx(wr,wi,kind(0.d0))
          tacc0(no,k+2) = tacc0(no,k+2) + zs0*cmplx(wr,wi,kind(0.d0))/sq3
       enddo
    endif
  End Subroutine k_tcorr
!--------------------------------------------------------------------
!> @brief
!> Fourier transform of a tau-resolved lattice observable on the device (Obs_FT_hook of Print_bin_Latt).
!> @details
!> Y(nk, j) = sum_nr P(nr, nk) X(nr, j) / ns with the phase table of FT_R_to_K_C, P(nr, nk) = exp(-i k.r) (same host formula,
!> built once per lattice and kept on the device), as one ZGEMM ('T', 'N') of the ns x m matrix X = Obs_Latt(:, :, :, :).
!> Transfers per call: X H->D and Y D->H (ns m complex numbers each).  The host loop sums over nr in order; the GEMM does not,
!> so Y differs from the host transform at the rounding level (no effect on the CPU path: the hook is only set in GPU builds
!> with the device active).
!> @param[in] X observable in real space, ns x m
!> @param[inout] Y observable in k space, ns x m
!> @param[in] Latt Bravais lattice of the observable
!> @param[in] ns number of unit cells, m = Ntau Norb^2
!--------------------------------------------------------------------
  Subroutine gpu_ft_latt(X, Y, Latt, ns, m)
    Implicit none
    Integer, Intent(In) :: ns, m
    Complex (Kind=Kind(0.d0)), Intent(In)    :: X(ns, m)
    Complex (Kind=Kind(0.d0)), Intent(Inout) :: Y(ns, m)
    Type (Lattice), Intent(In) :: Latt
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    Real (Kind=Kind(0.d0)) :: XK_p(2), IR_p(2), ang, vec(8)
    Integer :: nr, nk
    Logical :: same

    vec = [Latt%a1_p, Latt%a2_p, Latt%b1_p, Latt%b2_p]
    same = allocated(ft_P)
    if (same) same = (size(ft_P,1) == ns)
    if (same) same = all(ft_vec == vec) .and. all(ft_list == Latt%list(1:ns,:)) .and. all(ft_listk == Latt%listk(1:ns,:))
    if (.not. same) then
       call ft_free()
       allocate(ft_P(ns,ns), ft_list(ns,2), ft_listk(ns,2))
       ft_vec = vec; ft_list = Latt%list(1:ns,:); ft_listk = Latt%listk(1:ns,:)
       do nk = 1, ns
          XK_p = dble(Latt%listk(nk,1))*Latt%b1_p + dble(Latt%listk(nk,2))*Latt%b2_p
          do nr = 1, ns
             IR_p = dble(Latt%list(nr,1))*Latt%a1_p + dble(Latt%list(nr,2))*Latt%a2_p
             ang = -Iscalar(XK_p, IR_p)
             ft_P(nr,nk) = cmplx(cos(ang), sin(ang), kind(0.d0))
          enddo
       enddo
       ! one-time upload of the phase table
       !$omp target enter data map(to: ft_P)
    endif
    if (allocated(ft_X)) then
       if (size(ft_X,2) /= m .or. size(ft_X,1) /= ns) then
          !$omp target exit data map(delete: ft_X, ft_Y)
          deallocate(ft_X, ft_Y)
       endif
    endif
    if (.not. allocated(ft_X)) then
       allocate(ft_X(ns,m), ft_Y(ns,m))
       !$omp target enter data map(alloc: ft_X, ft_Y)
    endif
    ft_X = X
    ! H->D of the observable, GEMM, D->H of the transform (once per observable and bin)
    !$omp target update to(ft_X)
    call la_zgemm('T', 'N', ns, m, ns, cone, ft_P, ns, ft_X, ns, czero, ft_Y, ns)
    call la_device_sync()                          ! (CUDA) the GEMM complete before the D->H
    !$omp target update from(ft_Y)
    n_ft = n_ft + 1
    Y = ft_Y/dble(ns)
  End Subroutine gpu_ft_latt

!> Releases the buffers of gpu_ft_latt.
  Subroutine ft_free()
    Implicit none
    if (allocated(ft_P)) then
       !$omp target exit data map(delete: ft_P)
       deallocate(ft_P, ft_list, ft_listk)
    endif
    if (allocated(ft_X)) then
       !$omp target exit data map(delete: ft_X, ft_Y)
       deallocate(ft_X, ft_Y)
    endif
  End Subroutine ft_free

End Module gpu_obs_mod
#endif
