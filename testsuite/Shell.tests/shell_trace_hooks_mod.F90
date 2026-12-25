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
!> @brief Hooks of the traced main program (luisthremer/ALF#516): they plant a wrong variant and turn the trace of the
!> sweep shell on.
!>
!> @details CMakeLists.txt inserts the three calls into a copy of Prog/main.F90: before and after QMC_init and before
!> QMC_finalize. The last one writes the route of the run in numbers (slot_counts.txt), from counters that do not depend on
!> the trace. The word after the program name is off (the same program without the trace, for a comparison of these numbers)
!> or selects a fault:
!>  * planted-kind    slot measure gets a variant of kind vendor, which the acceleration file then chooses
!>  * planted-picked  slot measure gets a second host variant; the acceleration file chooses host, but the dispatcher is
!>                    pointed at the planted one behind the back of the registry
!>  * planted-operation  a slot module offers an operation that the trace does not know: the run must stop
!>  * planted-stab    the same for stab_scheme with a variant of kind vendor
!> The planted variants call the host variants, so the run itself is right and only the trace can tell.
!--------------------------------------------------------------------
module shell_trace_hooks_mod
  Use shell_trace_mod, only: Shell_trace_open, Shell_trace_require
  Use shell_trace_ops_mod, only: Operations_check_known, Operations_remember, Operations_compare
  Use device_path_mod, only: Slot_timer_counts
  Use slot_measure_mod, only: Measure_add, Measure_pick, Measure_workspace
  Use measure_mod, only: Measure_eq_host, Measure_tau_host
  Use stabilisation_mod, only: g_check_t, stab_begin_if, stab_step_if, Stab_variant_add, Stab_pick, Stab_begin, Stab_step
  Use qmc_walker_mod, only: qmc_walker_t
  Use field_state_mod, only: field_view_t
  Use comm_mod, only: comm_world_rank
  Use accel_config_mod, only: ACCEL_STABLE, VK_VENDOR
  Implicit none
  private
  public :: Hook_before_init, Hook_after_init, Hook_at_end

  procedure(stab_begin_if), pointer :: real_begin => null()
  procedure(stab_step_if), pointer :: real_step => null()

contains

  Function fault() result(word)
    Character (len=32) :: word
    word = ''
    If (command_argument_count() > 0) Call get_command_argument(1, word)
  end Function fault

  Subroutine Hook_before_init()
    Select case (fault())
    Case ('planted-kind')
       Call Measure_add('planted', planted_eq, planted_tau, ACCEL_STABLE, .false., takes_group=.true., kind=VK_VENDOR)
    Case ('planted-picked')
       Call Measure_add('planted', planted_eq, planted_tau, ACCEL_STABLE, .false., takes_group=.true.)
    End select
  end Subroutine Hook_before_init

  Subroutine Hook_after_init()
    Character (len=32) :: file
    Select case (fault())
    Case ('planted-picked')
       Call Measure_pick('planted')
    Case ('planted-stab')
       real_begin => Stab_begin
       real_step => Stab_step
       Call Stab_variant_add('householder_qr', 'planted', planted_begin, planted_step, .false., kind=VK_VENDOR)
       Call Stab_pick('householder_qr', 'planted')
    End select
    If (fault() == 'off') return
    Call Operations_check_known()
    If (fault() == 'planted-operation') Call Shell_trace_require('slot_measure_mod', 'Measure_planted')
    Call Operations_remember()
    file = per_process('shell_trace')
    Call Shell_trace_open(trim(file))
    Call Operations_compare()
  end Subroutine Hook_after_init

  Subroutine Hook_at_end(walkers)
    Type (qmc_walker_t), intent(in) :: walkers(:)
    Character (len=32) :: file
    Integer :: u, iw
    file = per_process('slot_counts')
    Open (newunit=u, file=trim(file), status='replace', action='write')
    Call Slot_timer_counts(u)
    ! slot measure counts its calls per walker in every run
    Do iw = 1, size(walkers)
       Write(u,'(A,I0,2(A,I0))') 'walker ', iw, ' measure equal time ', walkers(iw)%report%equal_count, ' displaced ', &
            & walkers(iw)%report%tau_count
    Enddo
    Close(u)
  end Subroutine Hook_at_end

  !> One file per process: the name alone for the first one.
  Function per_process(name) result(file)
    Character (len=*), intent(in) :: name
    Character (len=32) :: file
    file = name//'.txt'
    If (comm_world_rank() > 0) Write(file,'(2A,I0,A)') name, '_', comm_world_rank(), '.txt'
  end Function per_process

  Subroutine planted_begin(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    Call real_begin(walker, dir)
  end Subroutine planted_begin

  Subroutine planted_step(walker, nst, dir, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t), intent(inout) :: chk(:)
    Call real_step(walker, nst, dir, chk)
  end Subroutine planted_step

  Subroutine planted_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex(kind=kind(0.d0)), intent(in) :: phase(nw)
    Real(kind=kind(0.d0)), intent(in) :: weight
    Call Measure_eq_host(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
  end Subroutine planted_eq

  Subroutine planted_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex(kind=kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                     GTT(n, n, nfl, nw)
    Complex(kind=kind(0.d0)), intent(in) :: phase(nw)
    Real(kind=kind(0.d0)), intent(in) :: weight
    Call Measure_tau_host(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
  end Subroutine planted_tau

end module shell_trace_hooks_mod
