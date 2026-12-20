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
!>
!> @brief
!> Where the Predefined_Obs helpers evaluate: on the host (default), or on a device through an engine that a device
!> variant of the slot measure installs (ticket luisthremer/ALF#28, option C).
!>
!> @details
!> A model's Obser / ObserT reads the Green functions only through the Predefined_Obs helpers once the model has called
!> Predefined_Obs_set_helpers_only (in Alloc_obs). Then a device variant can evaluate the same calls on device data:
!>  * OBS_HOST (default): every helper runs its host code. Nothing here is touched.
!>  * OBS_RECORD: the device variant calls ham%Obser / ham%ObserT once at set-up on dummy data. Each helper records one
!>    step of the plan instead of computing: scalar formulas as sparse Wick terms sum_k c_k E1_k E2_k (E = GRC(i,j,f) =
!>    delta_ij - G(j,i,f), GR(i,j,f) = G(i,j,f), or 1), local observables as such terms per lattice element, correlations as
!>    their predefined kind with the index tables of List and the lattice. A helper without a device form records a host
!>    step; a plan with one of them is measured on the host.
!>  * OBS_RUN: the device variant calls ham%Obser / ham%ObserT on device-resident Green functions. Each helper takes the
!>    next step of the plan and hands it to the engine (procedure pointers below) with its run-time inputs (the Green
!>    functions, ZS, ZP). The steps must come in the recorded order (a model's measurement sequence is fixed).
!> The model code itself is the same in all three modes: counting (N, Ave_sign), the weights ZP, ZS and observables of the
!> bosonic fields stay host bookkeeping. This module knows no model and no device; the engine knows no model.
!--------------------------------------------------------------------
module Predefined_Obs_device
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use Observables, only: Obser_Latt, Obser_Latt_Local
  use Lattices_v3, only: Lattice
  use iso_fortran_env, only: error_unit
  implicit none
  private
  public :: Predefined_Obs_set_helpers_only, Obs_dev_resolve_channels
  public :: Obs_dev_record_begin, Obs_dev_record_end, Obs_dev_run_begin, Obs_dev_run_end, Obs_dev_install, Obs_dev_reset
  public :: Obs_dev_scal, Obs_dev_vec, Obs_dev_term, Obs_dev_const, Obs_dev_target, Obs_dev_grc, Obs_dev_host_only
  public :: Obs_dev_corr, Obs_dev_tcorr, Obs_dev_dimer
  public :: Obs_dev_tbond, Obs_dev_wsum, Obs_dev_wcorr, Obs_dev_recon, Obs_dev_trecon
  public :: obs_dev_scal_if, obs_dev_vec_if, obs_dev_corr_if, obs_dev_tcorr_if
  public :: obs_dev_wsum_if, obs_dev_wcorr_if, obs_dev_recon_if, obs_dev_trecon_if

  !> evaluation modes
  integer, parameter, public :: OBS_HOST = 0, OBS_RECORD = 1, OBS_RUN = 2
  !> step kinds
  integer, parameter, public :: OBS_STEP_GRC = 1, OBS_STEP_SCAL = 2, OBS_STEP_VEC = 3, OBS_STEP_CORR = 4, &
       &                        OBS_STEP_TCORR = 5, OBS_STEP_DIMER = 6, OBS_STEP_HOST = 7, OBS_STEP_TBOND = 8, &
       &                        OBS_STEP_WSUM = 9, OBS_STEP_WCORR = 10, OBS_STEP_RECON = 11, OBS_STEP_TRECON = 12
  !> time-displaced bond correlations (OBS_STEP_TBOND): dimer, cotunneling
  integer, parameter, public :: OBS_TDIMER = 1, OBS_COTUN = 2
  !> correlations with weights of the bosonic fields given at run time (OBS_STEP_WCORR): site parity, Green with site signs
  integer, parameter, public :: OBS_PARITY = 1, OBS_GSIGN = 2
  !> flavour reconstruction (OBS_STEP_RECON, OBS_STEP_TRECON): G_r = op(G_c) (copy), G_r = delta - X o op(G_c)^T (particle-hole)
  integer, parameter, public :: OBS_RC_COPY = 1, OBS_RC_PH = 2
  !> correlation kinds (the predefined lattice observables)
  integer, parameter, public :: OBS_GREEN = 1, OBS_SPINSUN = 2, OBS_DEN = 3, OBS_SPINMZ = 4
  !> matrix element of a Wick term: GRC(i,j,f) = delta_ij - G(j,i,f), GR(i,j,f) = G(i,j,f), none (factor 1)
  integer, parameter, public :: OBS_GRC = 0, OBS_GR = 1, OBS_ONE = -1
  !> plans
  integer, parameter, public :: OBS_PLAN_EQ = 1, OBS_PLAN_TAU = 2

  !> A recording reference. After recording only the channel index and background flag survive.
  type, public :: obs_ref_t
     complex(kind=kind(0.d0)), pointer :: latt(:,:,:,:) => null()   !< Obser_Latt%Obs_Latt
     complex(kind=kind(0.d0)), pointer :: latt0(:) => null()        !< Obser_Latt%Obs_Latt0
     complex(kind=kind(0.d0)), pointer :: loc(:,:,:) => null()      !< Obser_Latt_local%Obs_Latt
     integer :: channel = 0  !< index within the family of the step (local, equal time or tau)
     logical :: with_latt0 = .true.                                  !< .false.: the steps write no background Obs_Latt0
  end type obs_ref_t

  !> one step of a plan
  type, public :: obs_step_t
     integer :: knd = 0, sub = 0                  !< OBS_STEP_*, correlation kind
     character(len=48) :: what = ''                !< helper (messages)
     integer :: t0 = 1, t1 = 0                     !< terms t0..t1 (SCAL; VEC through its targets)
     integer :: g0 = 1, g1 = 0                     !< targets g0..g1 (VEC)
     complex(kind=kind(0.d0)) :: c0 = (0.d0, 0.d0) !< constant of a SCAL step
     logical :: has_owner = .false.               !< scalar result explicitly addressed by destination
     integer :: nref = 0, ref(3) = 0               !< observables (obs_refs)
     integer :: i0 = 0                             !< offset in obs_ti of the index table (inv(N, norb) or bonds(N, norb, 2))
     integer :: n = 0, norb = 0, nt = 0            !< unit cells, orbitals and time slices of the observable
     integer :: nsun = 0, nfl = 0, ndim = 0
     logical :: inv_full = .false.                 !< every (I, no) has its row of List, List is one to one (CORR, TCORR)
     logical :: same_latt = .false.                !< Latt%imj is obs_imj
     real(kind=kind(0.d0)) :: scale = 1.d0         !< factor on the weight of a correlation step
     integer :: nw = 0                             !< run-time weights of a WSUM / WCORR step (entries)
     integer :: x0 = 0                             !< offset in obs_tx of the sign table of a RECON / TRECON step
     integer :: nfr = 0, nfc = 0                   !< RECON, TRECON: reconstructed and computed flavour
     logical :: conj = .false.                     !< RECON, TRECON: op = conjg
  end type obs_step_t

  integer, public, protected :: obs_mode = OBS_HOST
  logical, public, protected :: obs_helpers_only = .false.
  integer, public, protected :: obs_nstep = 0, obs_nterm = 0, obs_ntarget = 0, obs_nti = 0, obs_nref = 0
  type(obs_step_t), allocatable, public, protected :: obs_steps(:)
  integer, allocatable, public, protected :: obs_te(:,:)        !< (8, term): i1 j1 f1 y1 i2 j2 f2 y2
  complex(kind=kind(0.d0)), allocatable, public, protected :: obs_tc(:)   !< coefficient of a term
  integer, allocatable, public, protected :: obs_tg(:,:)        !< (3, target): observable, element (linear, Obs_Latt of a
                                                                !< local observable), first term
  integer, allocatable, public, protected :: obs_ti(:)          !< index tables of the steps
  real(kind=kind(0.d0)), allocatable, public, protected :: obs_tx(:)   !< sign tables X(i,j) of the reconstruction steps
  integer, public, protected :: obs_ntx = 0
  type(obs_ref_t), allocatable, public, protected :: obs_refs(:)
  integer, allocatable, public, protected :: obs_imj(:,:)       !< Latt%imj of the first correlation step
  integer, public, protected :: obs_plan_lo(2) = 1, obs_plan_hi(2) = 0
  integer :: cur = 0, cur_plan = 0

  abstract interface
     !> scalar step k on the equal-time Green function of the measurement: Z = c0 + sum_k c_k E1_k E2_k
     subroutine obs_dev_scal_if(k, slot, Z)
       integer, intent(in) :: k, slot
       complex(kind=kind(0.d0)), intent(out) :: Z
     end subroutine obs_dev_scal_if
     !> local step k: every target += ZW * (its sum of terms)
     subroutine obs_dev_vec_if(k, slot, ZW)
       integer, intent(in) :: k, slot
       complex(kind=kind(0.d0)), intent(in) :: ZW
     end subroutine obs_dev_vec_if
     !> equal-time correlation (or dimer) step k on G, weight ZW = ZP ZS
     subroutine obs_dev_corr_if(k, slot, G, nd, nfl, ZW)
       integer, intent(in) :: k, slot, nd, nfl
       complex(kind=kind(0.d0)), intent(in) :: G(nd, nd, nfl), ZW
     end subroutine obs_dev_corr_if
     !> time-displaced correlation step k at displacement nt
     subroutine obs_dev_tcorr_if(k, slot, nt, GT0, G0T, G00, GTT, nd, nfl, ZW)
       integer, intent(in) :: k, slot, nt, nd, nfl
       complex(kind=kind(0.d0)), intent(in) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl), G00(nd, nd, nfl), GTT(nd, nd, nfl), ZW
     end subroutine obs_dev_tcorr_if
     !> scalar sum step k with run-time weights w(1:nw) (bosonic fields of the slice) on the equal-time G of the
     !> measurement (the engine's, as for scalar steps): Z = sum, one number back
     subroutine obs_dev_wsum_if(k, w, nw, Z)
       integer, intent(in) :: k, nw
       real(kind=kind(0.d0)), intent(in) :: w(nw)
       complex(kind=kind(0.d0)), intent(out) :: Z
     end subroutine obs_dev_wsum_if
     !> equal-time correlation step k with run-time weights w(1:nw) on the engine's G, weight ZW = ZP ZS
     subroutine obs_dev_wcorr_if(k, slot, ZW, w, nw)
       integer, intent(in) :: k, slot, nw
       complex(kind=kind(0.d0)), intent(in) :: ZW
       real(kind=kind(0.d0)), intent(in) :: w(nw)
     end subroutine obs_dev_wcorr_if
     !> reconstruction step k: writes flavour nfr of the device array G from flavour nfc
     subroutine obs_dev_recon_if(k, G, nd, nfl)
       integer, intent(in) :: k, nd, nfl
       complex(kind=kind(0.d0)), intent(inout) :: G(nd, nd, nfl)
     end subroutine obs_dev_recon_if
     !> time-displaced reconstruction step k: flavour nfr of GT0 and G0T from flavour nfc
     subroutine obs_dev_trecon_if(k, GT0, G0T, nd, nfl)
       integer, intent(in) :: k, nd, nfl
       complex(kind=kind(0.d0)), intent(inout) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl)
     end subroutine obs_dev_trecon_if
  end interface

  procedure(obs_dev_scal_if), pointer :: dev_scal => null()
  procedure(obs_dev_vec_if), pointer :: dev_vec => null()
  procedure(obs_dev_corr_if), pointer :: dev_corr => null()
  procedure(obs_dev_tcorr_if), pointer :: dev_tcorr => null()
  procedure(obs_dev_wsum_if), pointer :: dev_wsum => null()
  procedure(obs_dev_wcorr_if), pointer :: dev_wcorr => null()
  procedure(obs_dev_recon_if), pointer :: dev_recon => null()
  procedure(obs_dev_trecon_if), pointer :: dev_trecon => null()

contains

!--------------------------------------------------------------------
!> @brief The model declares (Alloc_obs) that its Obser and ObserT read the Green functions only through the
!> Predefined_Obs helpers. Without it a device variant measures the model on the host.
!--------------------------------------------------------------------
  subroutine Predefined_Obs_set_helpers_only()
    obs_helpers_only = .true.
  end subroutine Predefined_Obs_set_helpers_only

!> @brief Installs the device engine (device variant of the slot measure).
  subroutine Obs_dev_install(scal, vec, corr, tcorr, wsum, wcorr, recon, trecon)
    procedure(obs_dev_scal_if) :: scal
    procedure(obs_dev_vec_if) :: vec
    procedure(obs_dev_corr_if) :: corr
    procedure(obs_dev_tcorr_if) :: tcorr
    procedure(obs_dev_wsum_if) :: wsum
    procedure(obs_dev_wcorr_if) :: wcorr
    procedure(obs_dev_recon_if) :: recon
    procedure(obs_dev_trecon_if) :: trecon
    dev_scal => scal; dev_vec => vec; dev_corr => corr; dev_tcorr => tcorr
    dev_wsum => wsum; dev_wcorr => wcorr; dev_recon => recon; dev_trecon => trecon
  end subroutine Obs_dev_install

!> @brief Drops the plans and the engine (end of a run, tests).
  subroutine Obs_dev_reset()
    obs_mode = OBS_HOST
    obs_nstep = 0; obs_nterm = 0; obs_ntarget = 0; obs_nti = 0; obs_nref = 0; obs_ntx = 0
    obs_plan_lo = 1; obs_plan_hi = 0; cur = 0; cur_plan = 0
    if (allocated(obs_steps)) deallocate(obs_steps)
    if (allocated(obs_te)) deallocate(obs_te, obs_tc)
    if (allocated(obs_tg)) deallocate(obs_tg)
    if (allocated(obs_ti)) deallocate(obs_ti)
    if (allocated(obs_tx)) deallocate(obs_tx)
    if (allocated(obs_refs)) deallocate(obs_refs)
    if (allocated(obs_imj)) deallocate(obs_imj)
    dev_scal => null(); dev_vec => null(); dev_corr => null(); dev_tcorr => null()
    dev_wsum => null(); dev_wcorr => null(); dev_recon => null(); dev_trecon => null()
  end subroutine Obs_dev_reset

!> @brief Starts recording plan \p p (OBS_PLAN_EQ, OBS_PLAN_TAU): the next helper calls append its steps.
  subroutine Obs_dev_record_begin(p)
    integer, intent(in) :: p
    obs_mode = OBS_RECORD
    cur_plan = p
    obs_plan_lo(p) = obs_nstep + 1
    obs_plan_hi(p) = obs_nstep
  end subroutine Obs_dev_record_begin

!> @brief Ends the recording; .true. if every step of the plan has a device form (no host step).
  logical function Obs_dev_record_end()
    integer :: k
    obs_plan_hi(cur_plan) = obs_nstep
    call close_step()
    obs_mode = OBS_HOST
    Obs_dev_record_end = .true.
    do k = obs_plan_lo(cur_plan), obs_plan_hi(cur_plan)
       if (obs_steps(k)%knd == OBS_STEP_HOST) Obs_dev_record_end = .false.
    enddo
  end function Obs_dev_record_end

!> @brief The next helper calls take the steps of plan \p p in order and run them on the device.
  subroutine Obs_dev_run_begin(p)
    integer, intent(in) :: p
    obs_mode = OBS_RUN
    cur_plan = p
    cur = obs_plan_lo(p) - 1
  end subroutine Obs_dev_run_begin

!> @brief Back to the host; stops if the measurement did not take every step of the plan.
  subroutine Obs_dev_run_end()
    obs_mode = OBS_HOST
    if (cur /= obs_plan_hi(cur_plan)) call sequence_error('fewer helper calls than recorded')
  end subroutine Obs_dev_run_end

  !> next step in RUN mode: must be of kind \p kind
  integer function next_step(knd, what)
    integer, intent(in) :: knd
    character(len=*), intent(in) :: what
    cur = cur + 1
    if (cur > obs_plan_hi(cur_plan)) call sequence_error('more helper calls than recorded ('//what//')')
    if (obs_steps(cur)%knd /= knd .or. obs_steps(cur)%what /= what) &
         & call sequence_error(trim(obs_steps(cur)%what)//' recorded, '//what//' called')
    next_step = cur
  end function next_step

  subroutine sequence_error(text)
    character(len=*), intent(in) :: text
    write(error_unit, '(A)') ' Predefined_Obs_device: the measurement does not follow its recorded plan: '//text
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine sequence_error

  !> RECORD: appends a step of kind \p kind (the terms recorded next belong to it)
  integer function new_step(knd, what)
    integer, intent(in) :: knd
    character(len=*), intent(in) :: what
    type(obs_step_t), allocatable :: tmp(:)
    call close_step()
    if (.not. allocated(obs_steps)) allocate(obs_steps(16))
    if (obs_nstep == size(obs_steps)) then
       allocate(tmp(2*obs_nstep)); tmp(1:obs_nstep) = obs_steps(1:obs_nstep); call move_alloc(tmp, obs_steps)
    endif
    obs_nstep = obs_nstep + 1
    obs_steps(obs_nstep) = obs_step_t()
    obs_steps(obs_nstep)%knd = knd
    obs_steps(obs_nstep)%what = what
    obs_steps(obs_nstep)%t0 = obs_nterm + 1; obs_steps(obs_nstep)%t1 = obs_nterm
    obs_steps(obs_nstep)%g0 = obs_ntarget + 1; obs_steps(obs_nstep)%g1 = obs_ntarget
    new_step = obs_nstep
  end function new_step

  !> the terms and targets recorded so far end the open step
  subroutine close_step()
    if (obs_nstep == 0) return
    obs_steps(obs_nstep)%t1 = obs_nterm
    obs_steps(obs_nstep)%g1 = obs_ntarget
  end subroutine close_step

!--------------------------------------------------------------------
!> @brief Equal-time Green function helper (Predefined_Obs_GRC): .true. if the helper must not form GRC (RUN: the device
!> steps read G itself). RECORD forms it (.false.), so a formula of the model that reads GRC outside the helpers changes
!> the observables with G, which the recording sees (gpu_measure_mod: G read outside the helpers).
!--------------------------------------------------------------------
  logical function Obs_dev_grc()
    integer :: k
    Obs_dev_grc = .true.
    if (obs_mode == OBS_RECORD) then
       k = new_step(OBS_STEP_GRC, 'GRC')
       Obs_dev_grc = .false.
    else
       k = next_step(OBS_STEP_GRC, 'GRC')
    endif
  end function Obs_dev_grc

!--------------------------------------------------------------------
!> @brief A helper without a device form (RECORD: a host step, so the plan is measured on the host).
!--------------------------------------------------------------------
  subroutine Obs_dev_host_only(what)
    character(len=*), intent(in) :: what
    integer :: k
    if (obs_mode == OBS_RECORD) then
       k = new_step(OBS_STEP_HOST, what)
    else
       call sequence_error(what//' has no device form, but the plan runs on the device')
    endif
  end subroutine Obs_dev_host_only

!--------------------------------------------------------------------
!> @brief Scalar helper \p what. RUN: Z from the device, returns .true. RECORD: opens the step, Z = 0, returns .false.;
!> the helper then records its terms (Obs_dev_term, Obs_dev_const).
!--------------------------------------------------------------------
  logical function Obs_dev_scal(what, Z, owner_slot)
    integer, optional, intent(in) :: owner_slot
    integer :: slot
    character(len=*), intent(in) :: what
    complex(kind=kind(0.d0)), intent(out) :: Z
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_SCAL, what)
       slot = 0
       if (present(owner_slot)) slot = owner_slot
       call dev_scal(k, slot, Z)
       Obs_dev_scal = .true.
    else
       k = new_step(OBS_STEP_SCAL, what)
       obs_steps(k)%has_owner = present(owner_slot)
       Z = (0.d0, 0.d0)
       Obs_dev_scal = .false.
    endif
  end function Obs_dev_scal

!--------------------------------------------------------------------
!> @brief Local helper \p what (elements of local observables). RUN: the device adds ZP ZS times each target's sum,
!> returns .true. RECORD: opens the step, returns .false.; the helper then records Obs_dev_target and its terms.
!--------------------------------------------------------------------
  logical function Obs_dev_vec(what, ZS, ZP, slot)
    integer, intent(in) :: slot
    character(len=*), intent(in) :: what
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_VEC, what)
       call dev_vec(k, slot, ZP*ZS)
       Obs_dev_vec = .true.
    else
       k = new_step(OBS_STEP_VEC, what)
       Obs_dev_vec = .false.
    endif
  end function Obs_dev_vec

!> @brief RECORD: the next terms belong to element (I, nt, no) of the local observable Obs.
  subroutine Obs_dev_target(Obs, I, nt, no)
    type(Obser_Latt_local), intent(in) :: Obs
    integer, intent(in) :: I, nt, no
    integer, allocatable :: t(:,:)
    integer :: r
    r = ref_of(loc=Obs%Obs_Latt)
    if (.not. allocated(obs_tg)) allocate(obs_tg(3, 64))
    if (obs_ntarget == size(obs_tg, 2)) then
       allocate(t(3, 2*obs_ntarget)); t(:, 1:obs_ntarget) = obs_tg(:, 1:obs_ntarget); call move_alloc(t, obs_tg)
    endif
    obs_ntarget = obs_ntarget + 1
    obs_tg(1, obs_ntarget) = r
    obs_tg(2, obs_ntarget) = I + size(Obs%Obs_Latt, 1)*((nt - 1) + size(Obs%Obs_Latt, 2)*(no - 1))
    obs_tg(3, obs_ntarget) = obs_nterm + 1
  end subroutine Obs_dev_target

!--------------------------------------------------------------------
!> @brief RECORD: term c E1 [E2] of the open step; E = GRC(i,j,f) (y = OBS_GRC), GR(i,j,f) (y = OBS_GR).
!--------------------------------------------------------------------
  subroutine Obs_dev_term(c, i1, j1, f1, y1, i2, j2, f2, y2)
    complex(kind=kind(0.d0)), intent(in) :: c
    integer, intent(in) :: i1, j1, f1, y1
    integer, intent(in), optional :: i2, j2, f2, y2
    integer, allocatable :: e(:,:)
    complex(kind=kind(0.d0)), allocatable :: z(:)
    if (.not. allocated(obs_te)) allocate(obs_te(8, 1024), obs_tc(1024))
    if (obs_nterm == size(obs_tc)) then
       allocate(e(8, 2*obs_nterm), z(2*obs_nterm))
       e(:, 1:obs_nterm) = obs_te(:, 1:obs_nterm); z(1:obs_nterm) = obs_tc(1:obs_nterm)
       call move_alloc(e, obs_te); call move_alloc(z, obs_tc)
    endif
    obs_nterm = obs_nterm + 1
    obs_tc(obs_nterm) = c
    obs_te(1:4, obs_nterm) = [i1, j1, f1, y1]
    obs_te(5:8, obs_nterm) = [1, 1, 1, OBS_ONE]
    if (present(y2)) obs_te(5:8, obs_nterm) = [i2, j2, f2, y2]
  end subroutine Obs_dev_term

!> @brief RECORD: adds the constant c to the open scalar step.
  subroutine Obs_dev_const(c)
    complex(kind=kind(0.d0)), intent(in) :: c
    obs_steps(obs_nstep)%c0 = obs_steps(obs_nstep)%c0 + c
  end subroutine Obs_dev_const

!--------------------------------------------------------------------
!> @brief Equal-time correlation of kind \p kind (OBS_GREEN, OBS_SPINSUN, OBS_DEN, OBS_SPINMZ: Obs, Obs2, Obs3 = SpinZ,
!> SpinXY, SpinT). RECORD: records the step; RUN: the device adds it to its accumulators.
!--------------------------------------------------------------------
  subroutine Obs_dev_corr(knd, Latt, List, N_SUN, ZS, ZP, G, Obs, Obs2, Obs3, latt0)
    integer, intent(in) :: knd, N_SUN, List(:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, G(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    type(Obser_Latt), intent(in), optional :: Obs2, Obs3
    logical, intent(in), optional :: latt0         !< .false.: the formula has no background term (Obs_Latt0 untouched)
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_CORR, corr_name(knd))
       call dev_corr(k, Obs%owner_slot, G, size(G, 1), size(G, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_CORR, corr_name(knd))
    call corr_record(k, knd, Latt, List, N_SUN, G, Obs, Obs2, Obs3)
    if (present(latt0)) call no_latt0(k, latt0)
  end subroutine Obs_dev_corr

!> @brief Time-displaced correlation of kind \p kind at displacement NT (see Obs_dev_corr).
  subroutine Obs_dev_tcorr(knd, Latt, List, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs, Obs2, Obs3, latt0, scale)
    integer, intent(in) :: knd, N_SUN, NT, List(:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    type(Obser_Latt), intent(in), optional :: Obs2, Obs3
    logical, intent(in), optional :: latt0         !< as Obs_dev_corr
    real(kind=kind(0.d0)), intent(in), optional :: scale   !< factor on the result (default 1)
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_TCORR, corr_name(knd))
       call dev_tcorr(k, Obs%owner_slot, NT, GT0, G0T, G00, GTT, size(GT0, 1), size(GT0, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_TCORR, corr_name(knd))
    call corr_record(k, knd, Latt, List, N_SUN, GT0, Obs, Obs2, Obs3)
    if (present(latt0)) call no_latt0(k, latt0)
    if (present(scale)) obs_steps(k)%scale = scale
  end subroutine Obs_dev_tcorr

  !> RECORD: the observables of step k get no background term (latt0 = .false.)
  subroutine no_latt0(k, latt0)
    integer, intent(in) :: k
    logical, intent(in) :: latt0
    integer :: j
    if (latt0) return
    do j = 1, obs_steps(k)%nref
       obs_refs(obs_steps(k)%ref(j))%with_latt0 = .false.
    enddo
  end subroutine no_latt0

!> @brief Equal-time dimer correlation over the bond table bonds(I, nb, 1:2) (Ndim indices of the two ends of bond nb of
!> unit cell I), into Obs (see Predefined_Obs_eq_Dimer_measure).
  subroutine Obs_dev_dimer(Latt, bonds, N_SUN, ZS, ZP, G, Obs)
    type(Lattice), intent(in) :: Latt
    integer, intent(in) :: bonds(:,:,:), N_SUN
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, G(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    integer :: k, I, nb, e
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_DIMER, 'dimer')
       call dev_corr(k, Obs%owner_slot, G, size(G, 1), size(G, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_DIMER, 'dimer')
    associate (s => obs_steps(k))
      s%nsun = N_SUN; s%nfl = size(G, 3); s%ndim = size(G, 1)
      s%n = size(bonds, 1); s%norb = size(bonds, 2); s%nt = 1
      s%nref = 1; s%ref(1) = ref_of(latt=Obs%Obs_Latt, latt0=Obs%Obs_Latt0)
      s%same_latt = same_lattice(Latt)
      s%i0 = obs_nti
      call grow_ti(2*s%n*s%norb)
      do e = 1, 2
         do nb = 1, s%norb
            do I = 1, s%n
               obs_nti = obs_nti + 1
               obs_ti(obs_nti) = bonds(I, nb, e)
            enddo
         enddo
      enddo
    end associate
  end subroutine Obs_dev_dimer

!> @brief Time-displaced bond correlation of kind \p knd (OBS_TDIMER, OBS_COTUN) over the bond table bonds(I, nb, 1:2), into
!> Obs (see Predefined_Obs_tau_Dimer_measure, _tau_Cotunneling_measure). latt0: the formula has a background term.
  subroutine Obs_dev_tbond(knd, Latt, bonds, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs, latt0)
    integer, intent(in) :: knd, N_SUN, NT, bonds(:,:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    logical, intent(in) :: latt0
    integer :: k, I, nb, e
    character(len=16) :: nm
    nm = 'dimer tau'
    if (knd == OBS_COTUN) nm = 'cotunneling tau'
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_TBOND, trim(nm))
       call dev_tcorr(k, Obs%owner_slot, NT, GT0, G0T, G00, GTT, size(GT0, 1), size(GT0, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_TBOND, trim(nm))
    associate (s => obs_steps(k))
      s%sub = knd; s%nsun = N_SUN; s%nfl = size(GT0, 3); s%ndim = size(GT0, 1)
      s%n = size(bonds, 1); s%norb = size(bonds, 2); s%nt = size(Obs%Obs_Latt, 2)
      s%nref = 1; s%ref(1) = ref_of(latt=Obs%Obs_Latt, latt0=Obs%Obs_Latt0)
      s%same_latt = same_lattice(Latt)
      s%i0 = obs_nti
      call grow_ti(2*s%n*s%norb)
      do e = 1, 2
         do nb = 1, s%norb
            do I = 1, s%n
               obs_nti = obs_nti + 1
               obs_ti(obs_nti) = bonds(I, nb, e)
            enddo
         enddo
      enddo
    end associate
    call no_latt0(k, latt0)
  end subroutine Obs_dev_tbond

!--------------------------------------------------------------------
!> @brief Scalar helper \p what whose formula has weights w of the bosonic fields (known at run time only): the site
!> parity sum Z = sum_i (1 - 2 GRC(i,i,1))^N_SUN w(i). G (any array of the shape of the Green function, e.g. the
!> helper's GRC) only gives the shape; the device reads its own G. RUN: returns .true. and Z from the device. RECORD: records the step,
!> returns .false. (Z = 0). HOST: returns .false.
!--------------------------------------------------------------------
  logical function Obs_dev_wsum(what, Latt, N_SUN, G, w, Z)
    character(len=*), intent(in) :: what
    type(Lattice), intent(in) :: Latt
    integer, intent(in) :: N_SUN
    complex(kind=kind(0.d0)), intent(in) :: G(:,:,:)
    real(kind=kind(0.d0)), intent(in) :: w(:)
    complex(kind=kind(0.d0)), intent(out) :: Z
    integer :: k
    Z = (0.d0, 0.d0)
    Obs_dev_wsum = .false.
    select case (obs_mode)
    case (OBS_RUN)
       k = next_step(OBS_STEP_WSUM, what)
       call check_nw(k, size(w))
       call dev_wsum(k, w, size(w), Z)
       Obs_dev_wsum = .true.
    case (OBS_RECORD)
       k = new_step(OBS_STEP_WSUM, what)
       obs_steps(k)%nsun = N_SUN; obs_steps(k)%nfl = size(G, 3); obs_steps(k)%ndim = size(G, 1)
       obs_steps(k)%n = Latt%N; obs_steps(k)%nw = size(w)
    end select
  end function Obs_dev_wsum

!--------------------------------------------------------------------
!> @brief Equal-time correlation of kind \p knd with weights w of the bosonic fields (run time), on the sites 1..Latt%N
!> (= Ndim indices) of Latt, into Obs: OBS_PARITY (w = facc(N,N), fac(N): Predefined_Obs_eq_parity_measure), OBS_GSIGN
!> (w = site signs(N): Predefined_Obs_eq_Green_sign_measure). RECORD: records; RUN: the device adds it.
!> w_ok = .false.: the helper's weight arrays are not of the size of the lattice (recorded as no weights: the plan check sends
!> the plan to the host variant). RUN: a weight count other than the recorded one stops the run.
!--------------------------------------------------------------------
  subroutine Obs_dev_wcorr(knd, Latt, N_SUN, ZS, ZP, G, w, Obs, w_ok)
    integer, intent(in) :: knd, N_SUN
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, G(:,:,:)
    real(kind=kind(0.d0)), intent(in) :: w(:)
    type(Obser_Latt), intent(in) :: Obs
    logical, intent(in), optional :: w_ok
    integer :: k
    character(len=24) :: nm
    nm = 'site parity correlation'
    if (knd == OBS_GSIGN) nm = 'Green with site signs'
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_WCORR, trim(nm))
       call check_nw(k, size(w))
       call dev_wcorr(k, Obs%owner_slot, ZP*ZS, w, size(w))
       return
    endif
    k = new_step(OBS_STEP_WCORR, trim(nm))
    associate (s => obs_steps(k))
      s%sub = knd; s%nsun = N_SUN; s%nfl = size(G, 3); s%ndim = size(G, 1)
      s%n = Latt%N; s%norb = 1; s%nt = 1; s%nw = size(w)
      if (present(w_ok)) then
         if (.not. w_ok) s%nw = -1
      endif
      s%nref = 1; s%ref(1) = ref_of(latt=Obs%Obs_Latt, latt0=Obs%Obs_Latt0)
      s%same_latt = same_lattice(Latt)
    end associate
    if (knd == OBS_GSIGN) call no_latt0(k, .false.)
  end subroutine Obs_dev_wcorr

!--------------------------------------------------------------------
!> @brief Flavour reconstruction (Calc_Fl) of an equal-time G: flavour nfr from flavour nfc, mode OBS_RC_COPY
!> (G_r(i,j) = op(G_c(i,j))) or OBS_RC_PH (G_r(i,j) = delta_ij - X(i,j) op(G_c(j,i)), X given), op = conjg if conj.
!> HOST: returns .false. (the helper computes). RECORD: records, .true. RUN: the device writes flavour nfr of G, .true.
!--------------------------------------------------------------------
  logical function Obs_dev_recon(mode, nfr, nfc, conj, G, X)
    integer, intent(in) :: mode, nfr, nfc
    logical, intent(in) :: conj
    complex(kind=kind(0.d0)), intent(inout) :: G(:,:,:)
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    integer :: k
    Obs_dev_recon = (obs_mode /= OBS_HOST)
    select case (obs_mode)
    case (OBS_RUN)
       k = next_step(OBS_STEP_RECON, 'reconstruction')
       call check_x(k, X)
       call dev_recon(k, G, size(G, 1), size(G, 3))
    case (OBS_RECORD)
       k = new_step(OBS_STEP_RECON, 'reconstruction')
       call recon_record(k, mode, nfr, nfc, conj, size(G, 1), size(G, 3), X)
    end select
  end function Obs_dev_recon

!> @brief Time-displaced reconstruction of GT0, G0T (see Obs_dev_recon; OBS_RC_PH: G0T_r(i,j) = -X(i,j) op(GT0_c(j,i)),
!> GT0_r(i,j) = -X(i,j) op(G0T_c(j,i)); X on the first size(X,1) indices).
  logical function Obs_dev_trecon(mode, nfr, nfc, conj, GT0, G0T, X)
    integer, intent(in) :: mode, nfr, nfc
    logical, intent(in) :: conj
    complex(kind=kind(0.d0)), intent(inout) :: GT0(:,:,:), G0T(:,:,:)
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    integer :: k
    Obs_dev_trecon = (obs_mode /= OBS_HOST)
    select case (obs_mode)
    case (OBS_RUN)
       k = next_step(OBS_STEP_TRECON, 'reconstruction tau')
       call check_x(k, X)
       call dev_trecon(k, GT0, G0T, size(GT0, 1), size(GT0, 3))
    case (OBS_RECORD)
       k = new_step(OBS_STEP_TRECON, 'reconstruction tau')
       call recon_record(k, mode, nfr, nfc, conj, size(GT0, 1), size(GT0, 3), X)
    end select
  end function Obs_dev_trecon

  !> RUN: the field weights of step k must be as many as recorded (the device tables are sized from the plan)
  subroutine check_nw(k, nw)
    integer, intent(in) :: k, nw
    character(len=96) :: msg
    if (nw /= obs_steps(k)%nw) then
       write(msg, '(A,I0,A,I0)') ': field weights ', nw, ', recorded ', obs_steps(k)%nw
       call sequence_error(trim(obs_steps(k)%what)//trim(msg))
    endif
  end subroutine check_nw

  !> RUN: the sign table X of reconstruction step k must be the one recorded with the plan (the device keeps that copy;
!> X must be constant over the run). A difference stops the run.
  subroutine check_x(k, X)
    integer, intent(in) :: k
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    integer :: m
    associate (s => obs_steps(k))
      if (present(X) .neqv. (s%sub == OBS_RC_PH)) then
         call sequence_error(trim(s%what)//': sign table given / not given unlike the recorded plan')
      endif
      if (.not. present(X)) return
      m = size(X)
      if (size(X, 1) /= s%n .or. m /= s%n*s%n) then
         call sequence_error(trim(s%what)//': sign table of another size than the recorded one')
      endif
      if (any(reshape(X, [m]) /= obs_tx(s%x0+1:s%x0+m))) then
         call sequence_error(trim(s%what)//': sign table X changed since the plan was recorded (it must be constant)')
      endif
    end associate
  end subroutine check_x

  subroutine recon_record(k, mode, nfr, nfc, conj, nd, nfl, X)
    integer, intent(in) :: k, mode, nfr, nfc, nd, nfl
    logical, intent(in) :: conj
    real(kind=kind(0.d0)), intent(in), optional :: X(:,:)
    real(kind=kind(0.d0)), allocatable :: t(:)
    integer :: m
    associate (s => obs_steps(k))
      s%sub = mode; s%nfr = nfr; s%nfc = nfc; s%conj = conj; s%ndim = nd; s%nfl = nfl
      s%n = 0; s%x0 = obs_ntx
      if (present(X)) then
         s%n = size(X, 1)
         m = size(X)
         if (.not. allocated(obs_tx)) allocate(obs_tx(max(1024, m)))
         if (obs_ntx + m > size(obs_tx)) then
            allocate(t(2*(obs_ntx + m))); t(1:obs_ntx) = obs_tx(1:obs_ntx); call move_alloc(t, obs_tx)
         endif
         obs_tx(obs_ntx+1:obs_ntx+m) = reshape(X, [m])
         obs_ntx = obs_ntx + m
      endif
    end associate
  end subroutine recon_record

  character(len=16) function corr_name(knd)
    integer, intent(in) :: knd
    select case (knd)
    case (OBS_GREEN);   corr_name = 'Green'
    case (OBS_SPINSUN); corr_name = 'SpinSUN'
    case (OBS_DEN);     corr_name = 'Den'
    case default;       corr_name = 'SpinMz'
    end select
  end function corr_name

  !> the step data of a correlation: kind, observables, inv(I, no) = the row I1 of List with List(I1,:) = (I, no)
  subroutine corr_record(k, knd, Latt, List, N_SUN, G, Obs, Obs2, Obs3)
    integer, intent(in) :: k, knd, N_SUN, List(:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: G(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    type(Obser_Latt), intent(in), optional :: Obs2, Obs3
    integer :: I1, n, norb, i
    associate (s => obs_steps(k))
      s%sub = knd; s%nsun = N_SUN; s%nfl = size(G, 3); s%ndim = size(G, 1)
      n = size(Obs%Obs_Latt, 1); norb = size(Obs%Obs_Latt, 3)
      s%n = n; s%norb = norb; s%nt = size(Obs%Obs_Latt, 2)
      s%nref = 1; s%ref(1) = ref_of(latt=Obs%Obs_Latt, latt0=Obs%Obs_Latt0)
      if (present(Obs2)) then
         s%nref = 3
         s%ref(2) = ref_of(latt=Obs2%Obs_Latt, latt0=Obs2%Obs_Latt0)
         s%ref(3) = ref_of(latt=Obs3%Obs_Latt, latt0=Obs3%Obs_Latt0)
      endif
      s%same_latt = same_lattice(Latt)
      s%i0 = obs_nti
      call grow_ti(n*norb)
      obs_ti(obs_nti+1:obs_nti+n*norb) = 0
      s%inv_full = (Latt%N == n)
      do I1 = 1, size(List, 1)
         if (List(I1, 1) <= 0) cycle
         if (List(I1, 1) > n .or. List(I1, 2) < 1 .or. List(I1, 2) > norb) then
            s%inv_full = .false.; cycle
         endif
         i = obs_nti + List(I1, 1) + n*(List(I1, 2) - 1)
         if (obs_ti(i) /= 0) s%inv_full = .false.        ! two rows of List on one (I, no)
         obs_ti(i) = I1
      enddo
      if (any(obs_ti(obs_nti+1:obs_nti+n*norb) == 0)) s%inv_full = .false.
      obs_nti = obs_nti + n*norb
    end associate
  end subroutine corr_record

  !> .true. if Latt%imj is the one of the first correlation step (stored then)
  logical function same_lattice(Latt)
    type(Lattice), intent(in) :: Latt
    if (.not. allocated(obs_imj)) then
       allocate(obs_imj(size(Latt%imj, 1), size(Latt%imj, 2)))
       obs_imj = Latt%imj
    endif
    same_lattice = .false.
    if (size(obs_imj, 1) /= size(Latt%imj, 1) .or. size(obs_imj, 2) /= size(Latt%imj, 2)) return
    same_lattice = all(obs_imj == Latt%imj)
  end function same_lattice

  subroutine grow_ti(n)
    integer, intent(in) :: n
    integer, allocatable :: t(:)
    if (.not. allocated(obs_ti)) allocate(obs_ti(max(1024, n)))
    if (obs_nti + n > size(obs_ti)) then
       allocate(t(2*(obs_nti + n))); t(1:obs_nti) = obs_ti(1:obs_nti); call move_alloc(t, obs_ti)
    endif
  end subroutine grow_ti

  !> @brief Convert probe addresses to channel numbers before releasing the probe.
  !> @details Array identity distinguishes repeated names and repeated references.
  !> The step determines the family used during flush.
  subroutine Obs_dev_resolve_channels(probe)
    use Observables, only: observable_set
    type(observable_set), intent(in) :: probe
    integer :: r, i
    do r = 1, obs_nref
       associate(ref => obs_refs(r))
         if (associated(ref%loc)) then
            do i = 1, size(probe%local)
               if (associated(ref%loc, probe%local(i)%Obs_Latt)) ref%channel = i
            enddo
         else
            if (allocated(probe%eq)) then
               do i = 1, size(probe%eq)
                  if (associated(ref%latt, probe%eq(i)%Obs_Latt)) ref%channel = i
               enddo
            endif
            if (allocated(probe%tau)) then
               do i = 1, size(probe%tau)
                  if (associated(ref%latt, probe%tau(i)%Obs_Latt)) ref%channel = i
               enddo
            endif
         endif
         if (ref%channel == 0) then
            write(error_unit,*) 'Unresolved channel in the device measurement plan'
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
         endif
         nullify(ref%latt, ref%latt0, ref%loc)
       end associate
    enddo
  end subroutine Obs_dev_resolve_channels

  !> index of the observable with these host arrays in obs_refs (added if new)
  integer function ref_of(latt, latt0, loc)
    complex(kind=kind(0.d0)), pointer, intent(in), optional :: latt(:,:,:,:), latt0(:), loc(:,:,:)
    type(obs_ref_t), allocatable :: t(:)
    integer :: r
    do r = 1, obs_nref
       if (present(latt)) then
          if (associated(obs_refs(r)%latt, latt)) then
             ref_of = r; return
          endif
       else
          if (associated(obs_refs(r)%loc, loc)) then
             ref_of = r; return
          endif
       endif
    enddo
    if (.not. allocated(obs_refs)) allocate(obs_refs(16))
    if (obs_nref == size(obs_refs)) then
       allocate(t(2*obs_nref)); t(1:obs_nref) = obs_refs(1:obs_nref); call move_alloc(t, obs_refs)
    endif
    obs_nref = obs_nref + 1
    obs_refs(obs_nref) = obs_ref_t()
    if (present(latt)) then
       obs_refs(obs_nref)%latt => latt
       obs_refs(obs_nref)%latt0 => latt0
    else
       obs_refs(obs_nref)%loc => loc
    endif
    ref_of = obs_nref
  end function ref_of

end module Predefined_Obs_device
