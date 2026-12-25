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

Module weight_phase_mod

  !--------------------------------------------------------------------
  !> @brief The phase of the weight that belongs to a recomputed Green function, and the precision bookkeeping of it.
  !> @details Assemble_phase holds the rule: determinant phase of each computed flavour, times the phase of the fields,
  !> then the flavours that follow by symmetry, then the product of all flavours to the power N_SUN. Finish_phase is the
  !> end of a stabilisation step: it judges the new Green function against the propagated one, applies the rule and
  !> compares the phase with the tracked one. Both take plain data of one walker and stand below qmc_walker_mod, so that
  !> the global moves and the continuous updates can call them too (luisthremer/ALF#465).
  !--------------------------------------------------------------------

  Use model_turn_mod, only: Model_enter, Model_leave
  Use Fields_mod, only: Fields
  Use walker_report_mod, only: control_stats_t
  Use Hamiltonian_main, only: Ndim, N_FL_eff, N_SUN, Calc_Fl_map, ham, Op_V, reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use Control, only: Control_PrecisionG_vals, Control_PrecisionP, Control_Is_Finite, Control_Fail_Phase
  Use vertex_rules_mod, only: Rule_phase
  Use runtime_error_mod, only: Is_finite

  Implicit none
  private

  public :: g_check_t, Assemble_phase, Finish_phase, Advance_phase, Check_phase, Predicted_phase

  !> Recomputed G against the propagated G of one flavour, as Control_PrecisionG_vals judges it: max and sum of
  !> |G_new - G_propagated|, and the number of NaN or Inf entries of G_new and G_propagated (0 = none).
  type :: g_check_t
     Real (Kind=Kind(0.d0)) :: xmax = 0.d0, xsum = 0.d0
     Integer :: n_bad_new = 0, n_bad_old = 0
  end type g_check_t

  contains

    !> @brief Total phase of the weight from the determinant phases of the computed flavours.
    !> @param sigma        fields of the walker
    !> @param phase_array  in: determinant phase of every computed flavour, 1 for the others; out: phase of every flavour
    !> @param phase        total phase
    Subroutine Assemble_phase(sigma, phase_array, phase)
      Type (Fields), intent(in) :: sigma
      Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(:)
      Complex (Kind=Kind(0.d0)), intent(out) :: phase
      Integer :: nf, nf_eff

      Do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         Call Op_phase(phase_array(nf), Op_V, sigma, nf)
      Enddo
      Call Model_enter()
      If (reconstruction_needed) Call ham%weight_reconstruction(sigma, phase_array)
      Call Model_leave()
      phase = product(phase_array)
      phase = phase**N_SUN
    end Subroutine Assemble_phase

    !> @brief End of a stabilisation step of one walker: precision guard of G, phase, precision of the phase.
    !> @param chk    deviation of every computed flavour
    !> @param phase  in: phase tracked by the updates; out: phase of the recomputed Green function
    Subroutine Finish_phase(sigma, stats, chk, phase_array, phase)
      Type (Fields), intent(in) :: sigma
      Type (control_stats_t), intent(inout) :: stats
      Type (g_check_t), intent(in) :: chk(:)
      Complex (Kind=Kind(0.d0)), intent(inout) :: phase_array(:), phase
      Complex (Kind=Kind(0.d0)) :: z
      Integer :: nf, nf_eff

      Do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         Call Control_PrecisionG_vals(stats, chk(nf)%xmax, chk(nf)%xsum, chk(nf)%n_bad_new, chk(nf)%n_bad_old, Ndim)
      Enddo
      Call Assemble_phase(sigma, phase_array, z)
      Call Control_PrecisionP(stats, z, phase)
      phase = z
    end Subroutine Finish_phase

!> The phase after an accepted move of weight ratio Ratiotot.
      Subroutine Advance_phase(Phase, Ratiotot)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Ratiotot
        Real (Kind=Kind(0.d0)) :: ph_re, ph_im
        ph_re = real(Phase, kind=Kind(0.d0))
        ph_im = aimag(Phase)
        call Rule_phase(real(Ratiotot, kind=Kind(0.d0)), aimag(Ratiotot), ph_re, ph_im)
        Phase = cmplx(ph_re, ph_im, kind=Kind(0.d0))
        call Check_phase(Phase, Ratiotot)
      End Subroutine Advance_phase

!> Stops the run if the phase of an accepted move lost its modulus 1.
      Subroutine Check_phase(Phase, Ratiotot)
        Implicit none
        Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase, Ratiotot
        Real    (Kind=Kind(0.d0)) :: ph_mod2
        Logical :: no_phase
        Character (Len=140) :: cause
        ph_mod2 = real(Phase, kind=Kind(0.d0))**2 + aimag(Phase)**2
        ! NaN and Inf by the bits: with -ffast-math or -Mfprelaxed a comparison with NaN may go either way
        no_phase = .not. Control_Is_Finite(ph_mod2)
        if (.not. no_phase) no_phase = ph_mod2 < 0.5d0 .or. ph_mod2 > 2.d0
        if (no_phase) then
           write(cause,'(A,2ES12.3E3)') &
                & "The acceptance ratio left the range in which the phase update is defined (issue #526):", Ratiotot
           call Control_Fail_Phase(Phase, trim(cause))
        endif
      End Subroutine Check_phase

!--------------------------------------------------------------------
!> @brief
!> The phase Z that a collective move predicts from the old phase and the weight ratio, for the precision check of the
!> phase (HMC, global MALA, global moves). .false. if the ratio has no phase: the move is then left out of the check.
!>
!> @details
!> Ratiotot = Ratio(1)*exp(Ratio(2)) under- or overflows for a move far from acceptance (luisthremer/ALF#526). The phase
!> then comes from the factors without the magnitude, Ratio(1)/|Ratio(1)| * exp(i Im Ratio(2)). Ratio(2) is a sum of
!> logarithms of moduli and real in every shipped model, but weight_reconstruction of a model works on complex numbers.
!> A subnormal Ratiotot has too few digits for a phase and counts as an underflow.
!> @param[in] Phase_old  Complex. Phase of the configuration before the move.
!> @param[in] Ratiotot   Complex. Ratio of the weights as returned by Compute_Ratio_Global.
!> @param[in] Ratio      Complex, Dimension(2). Its factors, from the same call.
!> @param[out] Z         Complex. The predicted phase. Phase_old if there is none.
!--------------------------------------------------------------------
      Logical Function Predicted_phase(Phase_old, Ratiotot, Ratio, Z)
        Implicit none
        Complex (Kind=Kind(0.d0)), Intent(in)  :: Phase_old, Ratiotot, Ratio(2)
        Complex (Kind=Kind(0.d0)), Intent(out) :: Z
        Real    (Kind=Kind(0.d0)), parameter   :: smallest = tiny(1.d0)

        Z = Phase_old
        Predicted_phase = .true.
        ! Nested: a comparison with NaN must not be evaluated (floating-point traps).
        if (Is_finite(real(Ratiotot,kind(0.d0))) .and. Is_finite(aimag(Ratiotot))) then
           if (ABS(Ratiotot) >= smallest) then
              Z = Phase_old * Ratiotot/ABS(Ratiotot)
              return
           endif
        endif
        Predicted_phase = .false.
        if (.not. (Is_finite(real(Ratio(1),kind(0.d0))) .and. Is_finite(aimag(Ratio(1))) .and. Is_finite(aimag(Ratio(2))))) return
        if (ABS(Ratio(1)) < smallest) return
        Z = Phase_old * (Ratio(1)/ABS(Ratio(1))) * cmplx(cos(aimag(Ratio(2))), sin(aimag(Ratio(2))), kind(0.d0))
        Predicted_phase = .true.
      end Function Predicted_phase

end Module weight_phase_mod
