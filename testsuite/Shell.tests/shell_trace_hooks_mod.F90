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
!> @details CMakeLists.txt inserts the two calls into a copy of Prog/main.F90, before and after QMC_init. The word after
!> the program name selects a fault:
!>  * planted-kind    slot measure gets a variant of kind vendor, which the acceleration file then chooses
!>  * planted-picked  slot measure gets a second host variant; the acceleration file chooses host, but the dispatcher is
!>                    pointed at the planted one behind the back of the registry
!>  * planted-stab    the same for stab_scheme with a variant of kind vendor
!> The planted variants call the host variants, so the run itself is right and only the trace can tell.
!--------------------------------------------------------------------
module shell_trace_hooks_mod
  Use shell_trace_mod, only: Shell_trace_open
  Use slot_measure_mod, only: Measure_add, Measure_pick, Measure_workspace
  Use measure_mod, only: Measure_eq_host, Measure_tau_host
  Use stabilisation_mod, only: g_check_t, stab_begin_if, stab_step_if, Stab_variant_add, Stab_pick, Stab_begin, Stab_step
  Use qmc_walker_mod, only: qmc_walker_t
  Use field_state_mod, only: field_view_t
  Use comm_mod, only: comm_world_rank
  Use accel_config_mod, only: ACCEL_STABLE, VK_VENDOR
  Implicit none
  private
  public :: Hook_before_init, Hook_after_init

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
    ! one file per process
    file = 'shell_trace.txt'
    If (comm_world_rank() > 0) Write(file,'(A,I0,A)') 'shell_trace_', comm_world_rank(), '.txt'
    Call Shell_trace_open(trim(file))
  end Subroutine Hook_after_init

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
