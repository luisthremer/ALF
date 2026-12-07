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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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
!>    step; a plan with one of them is measured on the host. A time-displaced scalar (Obs_dev_tscal, in ObserT) records
!>    its predefined kind and its tables as terms.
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
  public :: Predefined_Obs_set_helpers_only, Predefined_Obs_host_formula
  public :: Obs_dev_record_begin, Obs_dev_record_end, Obs_dev_run_begin, Obs_dev_run_end, Obs_dev_install, Obs_dev_reset
  public :: Obs_dev_scal, Obs_dev_vec, Obs_dev_term, Obs_dev_const, Obs_dev_target, Obs_dev_grc, Obs_dev_host_only
  public :: Obs_dev_corr, Obs_dev_tcorr, Obs_dev_dimer, Obs_dev_tscal, Obs_dev_step_size
  public :: obs_dev_scal_if, obs_dev_vec_if, obs_dev_corr_if, obs_dev_tcorr_if, obs_dev_tscal_if

  !> evaluation modes
  integer, parameter, public :: OBS_HOST = 0, OBS_RECORD = 1, OBS_RUN = 2
  !> step kinds
  integer, parameter, public :: OBS_STEP_GRC = 1, OBS_STEP_SCAL = 2, OBS_STEP_VEC = 3, OBS_STEP_CORR = 4, &
       &                        OBS_STEP_TCORR = 5, OBS_STEP_DIMER = 6, OBS_STEP_HOST = 7, OBS_STEP_TSCAL = 8
  !> time-displaced scalar kinds: the heat current correlation (Heat_current_mod)
  integer, parameter, public :: OBS_TSCAL_HEAT = 1
  !> correlation kinds (the predefined lattice observables)
  integer, parameter, public :: OBS_GREEN = 1, OBS_SPINSUN = 2, OBS_DEN = 3, OBS_SPINMZ = 4
  !> matrix element of a Wick term: GRC(i,j,f) = delta_ij - G(j,i,f), GR(i,j,f) = G(i,j,f), none (factor 1)
  integer, parameter, public :: OBS_GRC = 0, OBS_GR = 1, OBS_ONE = -1
  !> plans
  integer, parameter, public :: OBS_PLAN_EQ = 1, OBS_PLAN_TAU = 2

  !> an observable written by device steps (the host arrays, for the flush of the device accumulators)
  type, public :: obs_ref_t
     complex(kind=kind(0.d0)), pointer :: latt(:,:,:,:) => null()   !< Obser_Latt%Obs_Latt
     complex(kind=kind(0.d0)), pointer :: latt0(:) => null()        !< Obser_Latt%Obs_Latt0
     complex(kind=kind(0.d0)), pointer :: loc(:,:,:) => null()      !< Obser_Latt_local%Obs_Latt
  end type obs_ref_t

  !> one step of a plan
  type, public :: obs_step_t
     integer :: knd = 0, sub = 0                  !< OBS_STEP_*, correlation kind
     character(len=48) :: what = ''                !< helper (messages)
     integer :: t0 = 1, t1 = 0                     !< terms t0..t1 (SCAL; VEC through its targets)
     integer :: g0 = 1, g1 = 0                     !< targets g0..g1 (VEC)
     complex(kind=kind(0.d0)) :: c0 = (0.d0, 0.d0) !< constant of a SCAL step
     integer :: nref = 0, ref(3) = 0               !< observables (obs_refs)
     integer :: i0 = 0                             !< offset in obs_ti of the index table (inv(N, norb) or bonds(N, norb, 2))
     integer :: n = 0, norb = 0, nt = 0            !< unit cells, orbitals and time slices of the observable
     integer :: nsun = 0, nfl = 0, ndim = 0
     logical :: inv_full = .false.                 !< every (I, no) has its row of List, List is one to one (CORR, TCORR)
     logical :: same_latt = .false.                !< Latt%imj is obs_imj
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
  type(obs_ref_t), allocatable, public, protected :: obs_refs(:)
  integer, allocatable, public, protected :: obs_imj(:,:)       !< Latt%imj of the first correlation step
  integer, public, protected :: obs_plan_lo(2) = 1, obs_plan_hi(2) = 0
  integer :: cur = 0, cur_plan = 0

  abstract interface
     !> scalar step k on the equal-time Green function of the measurement: Z = c0 + sum_k c_k E1_k E2_k
     subroutine obs_dev_scal_if(k, Z)
       integer, intent(in) :: k
       complex(kind=kind(0.d0)), intent(out) :: Z
     end subroutine obs_dev_scal_if
     !> local step k: every target += ZW * (its sum of terms)
     subroutine obs_dev_vec_if(k, ZW)
       integer, intent(in) :: k
       complex(kind=kind(0.d0)), intent(in) :: ZW
     end subroutine obs_dev_vec_if
     !> equal-time correlation (or dimer) step k on G, weight ZW = ZP ZS
     subroutine obs_dev_corr_if(k, G, nd, nfl, ZW)
       integer, intent(in) :: k, nd, nfl
       complex(kind=kind(0.d0)), intent(in) :: G(nd, nd, nfl), ZW
     end subroutine obs_dev_corr_if
     !> time-displaced correlation step k at displacement nt
     subroutine obs_dev_tcorr_if(k, nt, GT0, G0T, G00, GTT, nd, nfl, ZW)
       integer, intent(in) :: k, nt, nd, nfl
       complex(kind=kind(0.d0)), intent(in) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl), G00(nd, nd, nfl), GTT(nd, nd, nfl), ZW
     end subroutine obs_dev_tcorr_if
     !> time-displaced scalar step k (kind obs_steps(k)%sub): Z from the four Green functions of one displacement
     subroutine obs_dev_tscal_if(k, GT0, G0T, G00, GTT, nd, nfl, Z)
       integer, intent(in) :: k, nd, nfl
       complex(kind=kind(0.d0)), intent(in) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl), G00(nd, nd, nfl), GTT(nd, nd, nfl)
       complex(kind=kind(0.d0)), intent(out) :: Z
     end subroutine obs_dev_tscal_if
  end interface

  procedure(obs_dev_scal_if), pointer :: dev_scal => null()
  procedure(obs_dev_vec_if), pointer :: dev_vec => null()
  procedure(obs_dev_corr_if), pointer :: dev_corr => null()
  procedure(obs_dev_tcorr_if), pointer :: dev_tcorr => null()
  procedure(obs_dev_tscal_if), pointer :: dev_tscal => null()

contains

!--------------------------------------------------------------------
!> @brief The model declares (Alloc_obs) that its Obser and ObserT read the Green functions only through the
!> Predefined_Obs helpers. Without it a device variant measures the model on the host.
!--------------------------------------------------------------------
  subroutine Predefined_Obs_set_helpers_only()
    obs_helpers_only = .true.
  end subroutine Predefined_Obs_set_helpers_only

!--------------------------------------------------------------------
!> @brief Named synchronisation point of a model: the formula \p what that follows reads the Green functions on the host
!> (it has no general helper). A plan with one is measured on the host, \p what is the reason given.
!--------------------------------------------------------------------
  subroutine Predefined_Obs_host_formula(what)
    character(len=*), intent(in) :: what
    if (obs_mode == OBS_RECORD) call Obs_dev_host_only(what)
  end subroutine Predefined_Obs_host_formula

!> @brief Installs the device engine (device variant of the slot measure). Without \p tscal a plan with a
!> time-displaced scalar step must not run on the device.
  subroutine Obs_dev_install(scal, vec, corr, tcorr, tscal)
    procedure(obs_dev_scal_if) :: scal
    procedure(obs_dev_vec_if) :: vec
    procedure(obs_dev_corr_if) :: corr
    procedure(obs_dev_tcorr_if) :: tcorr
    procedure(obs_dev_tscal_if), optional :: tscal
    dev_scal => scal; dev_vec => vec; dev_corr => corr; dev_tcorr => tcorr
    dev_tscal => null()
    if (present(tscal)) dev_tscal => tscal
  end subroutine Obs_dev_install

!> @brief Drops the plans and the engine (end of a run, tests).
  subroutine Obs_dev_reset()
    obs_mode = OBS_HOST
    obs_nstep = 0; obs_nterm = 0; obs_ntarget = 0; obs_nti = 0; obs_nref = 0
    obs_plan_lo = 1; obs_plan_hi = 0; cur = 0; cur_plan = 0
    if (allocated(obs_steps)) deallocate(obs_steps)
    if (allocated(obs_te)) deallocate(obs_te, obs_tc)
    if (allocated(obs_tg)) deallocate(obs_tg)
    if (allocated(obs_ti)) deallocate(obs_ti)
    if (allocated(obs_refs)) deallocate(obs_refs)
    if (allocated(obs_imj)) deallocate(obs_imj)
    dev_scal => null(); dev_vec => null(); dev_corr => null(); dev_tcorr => null(); dev_tscal => null()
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
!> @brief Equal-time Green function helper (Predefined_Obs_GRC): .true. if the helper must not form GRC (RECORD, RUN:
!> the device steps read G itself).
!--------------------------------------------------------------------
  logical function Obs_dev_grc()
    integer :: k
    Obs_dev_grc = .true.
    if (obs_mode == OBS_RECORD) then
       k = new_step(OBS_STEP_GRC, 'GRC')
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
  logical function Obs_dev_scal(what, Z)
    character(len=*), intent(in) :: what
    complex(kind=kind(0.d0)), intent(out) :: Z
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_SCAL, what)
       call dev_scal(k, Z)
       Obs_dev_scal = .true.
    else
       k = new_step(OBS_STEP_SCAL, what)
       Z = (0.d0, 0.d0)
       Obs_dev_scal = .false.
    endif
  end function Obs_dev_scal

!--------------------------------------------------------------------
!> @brief Local helper \p what (elements of local observables). RUN: the device adds ZP ZS times each target's sum,
!> returns .true. RECORD: opens the step, returns .false.; the helper then records Obs_dev_target and its terms.
!--------------------------------------------------------------------
  logical function Obs_dev_vec(what, ZS, ZP)
    character(len=*), intent(in) :: what
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_VEC, what)
       call dev_vec(k, ZP*ZS)
       Obs_dev_vec = .true.
    else
       k = new_step(OBS_STEP_VEC, what)
       Obs_dev_vec = .false.
    endif
  end function Obs_dev_vec

!--------------------------------------------------------------------
!> @brief Time-displaced scalar helper \p what of kind \p knd (OBS_TSCAL_*), called in ObserT. RUN: Z from the device,
!> returns .true. RECORD: opens the step, Z = 0, returns .false.; the helper then records its tables as terms
!> (Obs_dev_term) and their sizes (Obs_dev_step_size).
!--------------------------------------------------------------------
  logical function Obs_dev_tscal(knd, what, GT0, G0T, G00, GTT, Z)
    integer, intent(in) :: knd
    character(len=*), intent(in) :: what
    complex(kind=kind(0.d0)), intent(in), contiguous :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    complex(kind=kind(0.d0)), intent(out) :: Z
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_TSCAL, what)
       if (.not. associated(dev_tscal)) call sequence_error(what//' has no device engine')
       call dev_tscal(k, GT0, G0T, G00, GTT, size(GT0, 1), size(GT0, 3), Z)
       Obs_dev_tscal = .true.
    else
       k = new_step(OBS_STEP_TSCAL, what)
       obs_steps(k)%sub = knd; obs_steps(k)%nfl = size(GT0, 3); obs_steps(k)%ndim = size(GT0, 1)
       Z = (0.d0, 0.d0)
       Obs_dev_tscal = .false.
    endif
  end function Obs_dev_tscal

!> @brief RECORD: the terms of the open step are two tables, the first \p n terms and the next \p norb terms.
  subroutine Obs_dev_step_size(n, norb)
    integer, intent(in) :: n, norb
    obs_steps(obs_nstep)%n = n; obs_steps(obs_nstep)%norb = norb
  end subroutine Obs_dev_step_size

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
  subroutine Obs_dev_corr(knd, Latt, List, N_SUN, ZS, ZP, G, Obs, Obs2, Obs3)
    integer, intent(in) :: knd, N_SUN, List(:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, G(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    type(Obser_Latt), intent(in), optional :: Obs2, Obs3
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_CORR, corr_name(knd))
       call dev_corr(k, G, size(G, 1), size(G, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_CORR, corr_name(knd))
    call corr_record(k, knd, Latt, List, N_SUN, G, Obs, Obs2, Obs3)
  end subroutine Obs_dev_corr

!> @brief Time-displaced correlation of kind \p kind at displacement NT (see Obs_dev_corr).
  subroutine Obs_dev_tcorr(knd, Latt, List, N_SUN, NT, ZS, ZP, GT0, G0T, G00, GTT, Obs, Obs2, Obs3)
    integer, intent(in) :: knd, N_SUN, NT, List(:,:)
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP, GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
    type(Obser_Latt), intent(in) :: Obs
    type(Obser_Latt), intent(in), optional :: Obs2, Obs3
    integer :: k
    if (obs_mode == OBS_RUN) then
       k = next_step(OBS_STEP_TCORR, corr_name(knd))
       call dev_tcorr(k, NT, GT0, G0T, G00, GTT, size(GT0, 1), size(GT0, 3), ZP*ZS)
       return
    endif
    k = new_step(OBS_STEP_TCORR, corr_name(knd))
    call corr_record(k, knd, Latt, List, N_SUN, GT0, Obs, Obs2, Obs3)
  end subroutine Obs_dev_tcorr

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
       call dev_corr(k, G, size(G, 1), size(G, 3), ZP*ZS)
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
