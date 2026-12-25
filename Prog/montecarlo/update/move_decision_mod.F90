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

!> @brief The Metropolis decision of a move on the host, for every kind of move: weight, replay and comparison.
!> @details The rules are those of vertex_rules_mod. The caller draws, moves its fields and phase, and writes the trace.
Module move_decision_mod
  Use iso_fortran_env, only: int64
  Use walker_report_mod, only: walker_report_t
  Use replay_mod, only: replay_mode, Replay_decision
  Use vertex_rules_mod, only: Rule_weight, Rule_decide
  Implicit none
  Private
  Public :: Decide_move, Move_weight, Decide_exchange, Decide_part

  Integer, parameter :: dp = kind(0.d0)

Contains

  !> @brief Weight of a move from its ratio, the phase before it, and the ratios of the bare action and of the proposal.
  Real (dp) Function Move_weight(phase, ratio, s0_ratio, t0_ratio)
    Complex (dp), intent(in) :: phase, ratio
    Real (dp), intent(in) :: s0_ratio, t0_ratio
    Call Rule_weight(s0_ratio, t0_ratio, real(phase,dp), aimag(phase), real(ratio,dp), aimag(ratio), Move_weight)
  End Function Move_weight

  !> @brief Whether a move is accepted.
  !> @param[in] kind       kind of the move in a replay file
  !> @param[in] position   position of the stream after the draw
  !> @param[inout] draw    the uniform number; a replay puts its own there
  Subroutine Decide_move(report, kind, position, phase, ratio, s0_ratio, t0_ratio, draw, weight, accept)
    Type (walker_report_t), intent(inout) :: report
    Integer, intent(in) :: kind
    Integer (int64), intent(in) :: position
    Complex (dp), intent(in) :: phase, ratio
    Real (dp), intent(in) :: s0_ratio, t0_ratio
    Real (dp), intent(inout) :: draw
    Real (dp), intent(out) :: weight
    Logical, intent(out) :: accept
    weight = Move_weight(phase, ratio, s0_ratio, t0_ratio)
    If (replay_mode /= 0) Call Replay_decision(report, kind, weight, draw, position)
    Call Rule_decide(weight, draw, accept)
  End Subroutine Decide_move

  !> @brief One vertex of a move of several vertices that is decided as a whole at its end: always taken.
  Subroutine Decide_part(report, kind, position, draw, weight, accept)
    Type (walker_report_t), intent(inout) :: report
    Integer, intent(in) :: kind
    Integer (int64), intent(in) :: position
    Real (dp), intent(inout) :: draw
    Real (dp), intent(out) :: weight
    Logical, intent(out) :: accept
    weight = 1.5d0
    If (replay_mode /= 0) Call Replay_decision(report, kind, weight, draw, position)
    Call Rule_decide(weight, draw, accept)
  End Subroutine Decide_part

  !> @brief Whether two parameter sets exchange their fields.
  !> @details Every set samples |Re W|, so the weight is the product of the two ratios |Re W(new) / Re W(old)|. The ratio of
  !> the moduli, |W(new) / W(old)|, would be another ensemble as soon as the weights are complex.
  !> @param[in] ratio, ratio_p   |Re W(new) / Re W(old)| of both sets, each as prefactor (1) and logarithm (2)
  Subroutine Decide_exchange(report, kind, position, ratio, ratio_p, draw, weight, accept)
    Type (walker_report_t), intent(inout) :: report
    Integer, intent(in) :: kind
    Integer (int64), intent(in) :: position
    Real (dp), intent(in) :: ratio(2), ratio_p(2)
    Real (dp), intent(inout) :: draw
    Real (dp), intent(out) :: weight
    Logical, intent(out) :: accept
    weight = ratio(1)*ratio_p(1)*exp(ratio_p(2)+ratio(2))
    If (replay_mode /= 0) Call Replay_decision(report, kind, weight, draw, position)
    Call Rule_decide(weight, draw, accept)
  End Subroutine Decide_exchange

End Module move_decision_mod
