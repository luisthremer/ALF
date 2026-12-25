  !> @brief The Metropolis step Upgrade2 for one walker with plain arguments, for tests that walk through vertices themselves.
  !> @details Include it behind CONTAINS. mode: 'Final' or 'Intermediate' (one field of a longer move, prev is updated).
  Subroutine Upgrade_one(lanes, G, n_op, nt, phase, hs_new, prev, s0, t0, toggle, mode, explicit_g)
    Use field_state_mod, only: field_view_t
    Use visit_mod, only: proposal_t
    Use upgrade_mod, only: Upgrade2
    Use Hamiltonian_main, only: Ndim, N_FL
    Type(field_view_t), intent(in) :: lanes(:)
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(Ndim,Ndim,N_FL), phase, prev
    Integer, intent(in) :: n_op, nt
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new
    Real (Kind=Kind(0.d0)), intent(in) :: s0, t0
    Logical, intent(inout) :: toggle
    Character (len=*), intent(in) :: mode
    Logical, intent(in), optional :: explicit_g
    Type(proposal_t) :: prop
    Complex (Kind=Kind(0.d0)) :: ph(1)
    Logical :: expl

    If (mode /= 'Final' .and. mode /= 'Intermediate') Error stop 'Upgrade_one: unknown mode'
    expl = .true.
    If (present(explicit_g)) expl = explicit_g
    Call prop%alloc(1)
    prop%hs_new = hs_new
    prop%prev = prev
    prop%s0 = s0
    prop%t0 = t0
    ph = phase
    Call Upgrade2(lanes, G, 1, n_op, nt, ph, prop, final=(mode == 'Final'), explicit_g=expl)
    phase = ph(1)
    prev = prop%prev(1)
    toggle = prop%accept(1)
  End Subroutine Upgrade_one
