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
!> Stabilisation dispatcher and slot: picks the stabilisation scheme of the acceleration file (stab_scheme) and a
!> variant of it, and runs the stabilisation step of the sweep with the precision guard.
!>
!> @details
!> Step, scheme, variant (README.md of this folder): the step is "stabilise at a stabilisation slice" (Stabilise);
!> a scheme is the numerical method of that step (one sub-folder each, today householder_qr); a variant is one
!> implementation of a scheme (today: host). Every scheme offers itself with Stab_scheme_add (the UDV storage layouts
!> it supports, values of UDV_LAYOUT in udv_state_mod) and its variants with Stab_variant_add, from its
!> <Scheme>_declare_settings in Setup_accel. Stab_declare declares stab_scheme to the acceleration settings; Stab_pick
!> (after Accel_check) fills the slot and stops the run if the chosen scheme does not support the storage layout of
!> this build (configure.sh STAB argument, compile time), so that the two can never disagree (spec #2, story 49).
!> A slot call is one indirect call (Stab_begin, Stab_step). The precision guard (Control_PrecisionG_vals: abort above
!> Unstable_threshold; Control_Print warns above 1e-3) and the phase are applied here, after every variant, so that no
!> scheme can skip them.
!> Variants can also offer one call for a resident group, with the same guard and phase logic.
!> Its arguments are Prog types (qmc_walker_t,
!> UDV_State), so the slot lives here and not in Libraries/accelerate/slots.
!--------------------------------------------------------------------
module stabilisation_mod
  Use qmc_walker_mod, only: qmc_walker_t
  Use UDV_State_mod, only: UDV_LAYOUT
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, ham, Op_V, reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use Control, only: Control_PrecisionG_vals, Control_PrecisionP
  Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, Accel_get_str, VK_VENDOR
  Use accel_coverage_mod, only: Coverage_picked
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none
  private

  public :: g_check_t, stab_begin_if, stab_step_if
  public :: Stab_group_add, Stab_resident_begin, Stabilise_resident, Stabilise_finish
  public :: Stab_resident_tau_reset, Stab_resident_tau_wrap
  public :: Stab_scheme_add, Stab_variant_add, Stab_declare, Stab_pick, Stab_begin, Stab_step, Stabilise
  public :: Stabilise_parallel

  !> Recomputed G against the wrapped G of one flavour, as Control_PrecisionG_vals judges it: max and sum of
  !> |G_new - G_wrapped|, and the number of NaN or Inf entries of G_new and G_wrapped (0 = none).
  type :: g_check_t
     Real (Kind=Kind(0.d0)) :: xmax = 0.d0, xsum = 0.d0
     Integer :: n_bad_new = 0, n_bad_old = 0
  end type g_check_t

  abstract interface
     !> Start of a sweep: resets the propagation that the sweep builds (dir = +1: udvr, upward; dir = -1: udvl, downward).
     subroutine stab_begin_if(walker, dir)
       import :: qmc_walker_t
       Type (qmc_walker_t), intent(inout) :: walker
       Integer, intent(in) :: dir
     end subroutine stab_begin_if
     !> Stabilisation slice Stab_nt(nst): propagates the sweep's UDV state over the last interval (dir = +1: udvr from
     !> Stab_nt(nst-1); dir = -1: udvl from Stab_nt(nst+1)), swaps it with the storage udvst(nst,:) and recomputes G of
     !> every computed flavour from udvr, udvl. nst = 0 with dir = -1 ends the downward sweep (udvl down to slice 0,
     !> udvr and udvst(NSTM,:) reset). Writes the determinant phase of each computed flavour nf to
     !> walker%Phase_array(nf) and the comparison of the new G with the incoming (wrapped) one to chk(nf); G stays where
     !> the variant keeps it.
     subroutine stab_step_if(walker, nst, dir, chk)
       import :: qmc_walker_t, g_check_t
       Type (qmc_walker_t), intent(inout) :: walker
       Integer, intent(in) :: nst, dir
       Type (g_check_t), intent(inout) :: chk(:)
     end subroutine stab_step_if
     subroutine group_begin_if(group, first, dir)
       import :: qmc_walker_t
       Type(qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, dir
     end subroutine group_begin_if
     subroutine group_step_if(group, first, nst, dir)
       import :: qmc_walker_t
       Type(qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, nst, dir
     end subroutine group_step_if
     subroutine group_tau_reset_if(group, first)
       import :: qmc_walker_t
       Type(qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first
     end subroutine
     subroutine group_tau_wrap_if(group, first, ntau, ntau1)
       import :: qmc_walker_t
       Type(qmc_walker_t), intent(inout) :: group(:)
       Integer, intent(in) :: first, ntau, ntau1
     end subroutine
  end interface

  !> The slot: the chosen variant of the chosen scheme (null until Stab_pick).
  procedure(stab_begin_if), pointer, protected :: Stab_begin => null()
  procedure(stab_step_if),  pointer, protected :: Stab_step  => null()
  procedure(group_begin_if), pointer, protected :: Stab_resident_begin => null()
  procedure(group_step_if), pointer, protected :: Stabilise_resident => null()
  procedure(group_tau_reset_if), pointer, protected :: Stab_resident_tau_reset => null()
  procedure(group_tau_wrap_if), pointer, protected :: Stab_resident_tau_wrap => null()

  Integer, parameter :: NLEN = 32, LLEN = 128
  ! schemes: name, status, supported storage layouts (blank-separated UDV_LAYOUT values)
  Integer :: n_sch = 0
  Character (len=NLEN), allocatable :: sch_name(:)
  Character (len=LLEN), allocatable :: sch_layouts(:)
  Integer, allocatable :: sch_status(:)
  ! variants of the schemes
  type :: variant_t
     Character (len=NLEN) :: scheme = '', name = ''
     Logical :: on_device = .false.
     Integer :: kind = 0          ! VK_* of accel_config_mod as offered, 0: derived from on_device
     procedure(stab_begin_if), pointer, nopass :: begin => null()
     procedure(stab_step_if),  pointer, nopass :: step  => null()
     procedure(group_begin_if), pointer, nopass :: group_begin => null()
     procedure(group_step_if), pointer, nopass :: group_step => null()
     procedure(group_tau_reset_if), pointer, nopass :: tau_reset => null()
     procedure(group_tau_wrap_if), pointer, nopass :: tau_wrap => null()
  end type variant_t
  Integer :: n_var = 0
  Type (variant_t), allocatable :: var(:)

contains

  !> @brief Offers scheme \p name (status ACCEL_STABLE or ACCEL_EXPERIMENTAL) for the storage layouts \p layouts
  !> (blank-separated values of UDV_LAYOUT: default, STAB1, STAB2, STAB3, LOG).
  subroutine Stab_scheme_add(name, status, layouts)
    Character (len=*), intent(in) :: name, layouts
    Integer, intent(in) :: status
    If (find_scheme(name) > 0) call fail('stabilisation scheme '//name//' is registered twice')
    If (.not. allocated(sch_name)) allocate(sch_name(8), sch_layouts(8), sch_status(8))
    If (n_sch == size(sch_name)) then
       sch_name = [sch_name, sch_name]
       sch_layouts = [sch_layouts, sch_layouts]
       sch_status = [sch_status, sch_status]
    Endif
    n_sch = n_sch + 1
    sch_name(n_sch) = name
    sch_status(n_sch) = status
    sch_layouts(n_sch) = layouts
  end subroutine Stab_scheme_add

  !> @brief Offers variant \p name of \p scheme with its procedures \p begin and \p step; \p on_device = .true. if it
  !> works on device-resident walker data. The variant's status is that of its scheme until a slot key for the variant
  !> exists (ticket #25). \p kind: VK_VENDOR for a variant that needs a vendor library (accel_config_mod).
  subroutine Stab_variant_add(scheme, name, begin, step, on_device, kind)
    Character (len=*), intent(in) :: scheme, name
    procedure(stab_begin_if) :: begin
    procedure(stab_step_if) :: step
    Logical, intent(in) :: on_device
    Integer, intent(in), optional :: kind
    If (find_scheme(scheme) == 0) call fail('variant '//name//' of the unknown stabilisation scheme '//scheme)
    If (find_variant(scheme, name) > 0) call fail('variant '//name//' of slot stab_scheme is registered twice')
    If (.not. allocated(var)) allocate(var(8))
    If (n_var == size(var)) var = [var, var]
    n_var = n_var + 1
    var(n_var)%scheme = scheme
    var(n_var)%name = name
    var(n_var)%on_device = on_device
    var(n_var)%kind = 0
    If (present(kind)) var(n_var)%kind = kind
    var(n_var)%begin => begin
    var(n_var)%step => step
  end subroutine Stab_variant_add

  !> @brief Offer grouped execution on an existing variant.
  !> @details The same variant owns the right factor for the tau pass.
  !> Picking a variant without grouped operations clears these pointers.
  subroutine Stab_group_add(scheme, name, begin, step, tau_reset, tau_wrap)
    Character (len=*), intent(in) :: scheme, name
    procedure(group_begin_if) :: begin
    procedure(group_step_if) :: step
    procedure(group_tau_reset_if), optional :: tau_reset
    procedure(group_tau_wrap_if), optional :: tau_wrap
    Integer :: k
    k = find_variant(scheme, name)
    If (k == 0) call fail('unknown grouped stabilisation variant '//name)
    var(k)%group_begin => begin
    var(k)%group_step => step
    If (present(tau_reset) .neqv. present(tau_wrap)) call fail('incomplete grouped tau stabilisation')
    If (present(tau_reset)) then
       var(k)%tau_reset => tau_reset
       var(k)%tau_wrap => tau_wrap
    endif
  end subroutine Stab_group_add

  !> @brief Declares stab_scheme with every offered scheme to the acceleration settings (before Accel_check). Default:
  !> the first scheme that supports the storage layout of this build.
  subroutine Stab_declare()
    Integer :: i, d
    If (n_sch == 0) call fail('no stabilisation scheme offered')
    d = 1
    Do i = n_sch, 1, -1
       If (supports(i)) d = i
    Enddo
    call Accel_declare_slot('stab_scheme', trim(sch_name(d)))
    Do i = 1, n_sch
       call Accel_declare_variant('stab_scheme', trim(sch_name(i)), sch_status(i), scheme_on_device(i), &
            & host_also=scheme_on_device(i) .and. scheme_on_host(i), &
            & kind=scheme_kind(i))
    Enddo
  end subroutine Stab_declare

  !> .true. if scheme i has a variant that works on device-resident data (the one Stab_pick takes by default).
  logical function scheme_on_device(i)
    Integer, intent(in) :: i
    Integer :: k
    scheme_on_device = .false.
    Do k = 1, n_var
       If (trim(var(k)%scheme) == trim(sch_name(i)) .and. var(k)%on_device) scheme_on_device = .true.
    Enddo
  end function scheme_on_device

  !> The kind declared for scheme i: VK_VENDOR if all its device variants are vendor ones, else 0 (derived: a generic
  !> device variant is the default, a vendor one beside it is an optional replacement).
  integer function scheme_kind(i)
    Integer, intent(in) :: i
    Integer :: k
    scheme_kind = 0
    Do k = 1, n_var
       If (trim(var(k)%scheme) /= trim(sch_name(i)) .or. .not. var(k)%on_device) cycle
       If (var(k)%kind /= VK_VENDOR) then
          scheme_kind = 0
          return
       endif
       scheme_kind = VK_VENDOR
    Enddo
  end function scheme_kind

  !> .true. if scheme i has a variant that works on host data.
  logical function scheme_on_host(i)
    Integer, intent(in) :: i
    Integer :: k
    scheme_on_host = .false.
    Do k = 1, n_var
       If (trim(var(k)%scheme) == trim(sch_name(i)) .and. .not. var(k)%on_device) scheme_on_host = .true.
    Enddo
  end function scheme_on_host

  !> @brief Fills the slot with \p variant of \p scheme if given (tests), else with stab_scheme of the acceleration file
  !> and its default variant: the first one offered that works on the device, else the first one. Stops if the scheme
  !> does not support the storage layout of this build.
  subroutine Stab_pick(scheme, variant)
    Character (len=*), intent(in), optional :: scheme, variant
    Character (len=NLEN) :: s
    Integer :: i, k
    If (present(scheme)) then
       s = scheme
    else
       s = Accel_get_str('stab_scheme')
    endif
    i = find_scheme(s)
    If (i == 0) call fail('stab_scheme = '//trim(s)//' is not a scheme of this build')
    If (.not. supports(i)) call fail('stab_scheme = '//trim(s)//' does not support the stabilisation storage of this '// &
         & 'build (configure.sh STAB argument: '//UDV_LAYOUT//'); '//trim(s)//' supports: '//trim(sch_layouts(i))// &
         & '. Rebuild with one of them or choose another stab_scheme.')
    k = 0
    If (present(variant)) then
       k = find_variant(s, variant)
    else
       Do i = n_var, 1, -1
          If (var(i)%scheme == s) k = i
       Enddo
       Do i = n_var, 1, -1
          If (var(i)%scheme == s .and. var(i)%on_device) k = i
       Enddo
    endif
    If (k == 0) call fail('stab_scheme = '//trim(s)//' has no such variant in this build')
    Stab_begin => var(k)%begin
    Stab_step => var(k)%step
    Stab_resident_begin => var(k)%group_begin
    Stabilise_resident => var(k)%group_step
    Stab_resident_tau_reset => var(k)%tau_reset
    Stab_resident_tau_wrap => var(k)%tau_wrap
    call Coverage_picked('stab_scheme', trim(s)//'/'//trim(var(k)%name), var(k)%on_device, var(k)%kind, present(variant))
  end subroutine Stab_pick

  !> @brief Recompute independent walkers concurrently, then check them in sweep order.
  !> @details Each step uses the fields, UDV states, CGR scratch and check values
  !> of one walker. Keep precision reporting and phase reconstruction outside
  !> the worker region. Sweep_parallel_setup admits only the host variant.
  subroutine Stabilise_parallel(group, nst, dir, workers)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: nst, dir, workers
    Type(g_check_t) :: chk(N_FL,size(group))
    Integer :: iw

    !$omp parallel do default(none) shared(group,nst,dir,chk,Stab_step) num_threads(workers) schedule(runtime)
    Do iw = 1, size(group)
       group(iw)%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
       call Stab_step(group(iw), nst, dir, chk(:,iw))
    Enddo
    !$omp end parallel do
    Do iw = 1, size(group)
       call Stabilise_finish(group(iw), chk(:,iw))
    Enddo
  end subroutine Stabilise_parallel

  !> @brief The stabilisation step at slice Stab_nt(nst) (see stab_step_if) with the precision guard and the phase:
  !> the new G of every computed flavour is judged against the wrapped one (Control_PrecisionG_vals), the field part of
  !> the phase is added (Op_phase), and the walker's phase is recomputed and compared with the tracked one
  !> (Control_PrecisionP).
  subroutine Stabilise(walker, nst, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t) :: chk(N_FL)

    walker%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
    call Stab_step(walker, nst, dir, chk)
    call Stabilise_finish(walker, chk)
  end subroutine Stabilise

  !> @brief Check one owner's Green functions and finish the determinant phases.
  !> @details The grouped variant also keeps the fields and total phase current
  !> on the host. Model-specific reconstruction and accounting stay here.
  subroutine Stabilise_finish(walker, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Type (g_check_t), intent(in) :: chk(:)
    Integer :: nf, nf_eff
    Complex (Kind=Kind(0.d0)) :: Z
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       call Control_PrecisionG_vals(walker%report%stats, chk(nf)%xmax, chk(nf)%xsum, chk(nf)%n_bad_new, chk(nf)%n_bad_old, Ndim)
       call Op_phase(walker%Phase_array(nf), Op_V, walker%sigma, nf)
    Enddo
    If (reconstruction_needed) call ham%weight_reconstruction(walker%sigma, walker%Phase_array)
    Z = product(walker%Phase_array)
    Z = Z**N_SUN
    call Control_PrecisionP(walker%report%stats, Z, walker%Phase)
    walker%Phase = Z
  end subroutine Stabilise_finish

  Integer function find_scheme(name)
    Character (len=*), intent(in) :: name
    Do find_scheme = 1, n_sch
       If (sch_name(find_scheme) == name) return
    Enddo
    find_scheme = 0
  end function find_scheme

  Integer function find_variant(scheme, name)
    Character (len=*), intent(in) :: scheme, name
    Do find_variant = 1, n_var
       If (var(find_variant)%scheme == scheme .and. var(find_variant)%name == name) return
    Enddo
    find_variant = 0
  end function find_variant

  !> .true. if scheme i supports the storage layout of this build
  Logical function supports(i)
    Integer, intent(in) :: i
    supports = index(' '//trim(sch_layouts(i))//' ', ' '//UDV_LAYOUT//' ') > 0
  end function supports

  subroutine fail(msg)
    Character (len=*), intent(in) :: msg
    write(error_unit,'(A)') ' Error: '//msg
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine fail

end module stabilisation_mod
