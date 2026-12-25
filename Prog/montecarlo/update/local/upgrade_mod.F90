!  Copyright (C) 2016 - 2022 The ALF project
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
!> The local update of one vertex: Upgrade2 is the Metropolis step (the algorithm, written once); the hardware side
!> (ratio, accept, the wraps of a vertex) goes through the slot local_update (acceleration key Sequential_scheme).
!> This module also holds the host variant "standard" of that slot (Upgrade_*_host: Upgrade2's former ratio and rank-r
!> update code).
!> @details
!> Upgrade2: ratio = Local_ratio, the weight of the mode (Final / Intermediate), one random number, the replay hook,
!> the decision, the phase, Local_accept. Every variant of the slot (standard, delayed, submatrix, later the device
!> ones) shares this control flow; a variant only computes the ratio and applies the accepted update.
!> Walker groups (luisthremer/ALF#327): Upgrade_group is the same Metropolis step for a walker group (mode Final, one
!> Local_ratio and one Local_accept call with nw = size of the group); a group of one goes through Upgrade2. The host
!> variant standard takes a group: per walker it runs the routines of the single walker (Op_Wrapup / Op_Wrapdo, Std_ratio,
!> Std_accept) with that walker's fields and its own Delta.
!> The rules themselves (total ratio, weight, decision, new phase) are not written here: they are the procedures of
!> vertex_rules_mod, from the one rule file Libraries/common/vertex_rules.inc (ADR 0018, luisthremer/ALF#498).
!--------------------------------------------------------------------
module upgrade_mod
  Use linalg_mod, only: la_zgemm, la_zgemv, la_zgeru, la_zscal, la_zcopy, la_zlaset
   use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
   use accelerate_mod, only: Local_ratio, Local_accept, Local_gstore_host
   implicit none
   private
   public :: Upgrade2, Upgrade_group
   public :: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, Upgrade_flush_host

   contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This routine updates the field associated to the operator N_op on time
!> slice NT to the value ns_new.
!> @details
!> @param [inout] Gr(Ndim,Ndim,N_FL)
!> Complex
!> \verbatim
!>  Green function.  In the move is accepted, then the Green function will be updated
!> \endverbatim
!> @param [in] N_op
!> Integer
!> \verbatim
!>  Operator number
!> \endverbatim
!> @param [in] Nt
!> Integer
!> \verbatim
!>  Time slice
!> \endverbatim
!> @param [in] Op_dim
!> Integer
!> \verbatim
!>  Number of non-zero eigenvalues of the Operator OP_V(N_op,Nt)
!> \endverbatim
!> @param [in] HS_new
!> Real
!> \verbatim
!>  HS_new contains the new field for nsigma%f(n_op,nt)
!> \endverbatim
!> @param [in] Mode
!>  Character (Len=64)
!> \verbatim
!>  If  Mode=Intermediate  then the routine cumulates the fermion weight ratio in the variable
!>                         Prev_Ratiotot and updates the green function.
!>  If  Mode=Final         then the routine carries out the move and updates the Green function if accepted
!> \endverbatim
!> @param [inout] Prev_Ratiotot
!>  Complex
!> \verbatim
!>  Prev_Ratiotot = Prev_Ratiotot*Ratiotot.  Ratiotot corresponds to the ratio of the fermion weights.
!> \endverbatim
!> @param [in] S0_ratio,  T0_proposal_ratio
!>  Real
!> \verbatim
!>  If the mode is set to final then Weight = S0_Ratio*T0_proposal_ratio*Abs(Real(Ratiotot))
!> \endverbatim
!>  *  S0_ratio corresponds to ratio of the bosonic part of the action \f$ \frac{e^{-S_0(C')}}{e^{-S_0(C)}} \f$
!>  *  T0_proposal_ratio corresponds to the proposal probability ratio
!>   \f$ \frac{T_0 ( C'\rightarrow C)}{T_0 (C\rightarrow C')} \f$
!> @param [inout] toggle
!>  Logical
!> \verbatim
!>  Returns true if the move is accepted
!> \endverbatim
!> @param [inout] Phase
!>  Complex
!> \verbatim
!>  If mode=final and the move is accepted then phase is updated.
!> \endverbatim
!>  *  The phase is defeined as  \f$ e^{i \phi'}  = \frac{W(C')}{| W(C')|} \f$  where \f$ W(C') \f$ is the full fermion weight
!>  *  The weight reads \f$ W(C)  =   \left[ \left( \prod_{n,\tau}  \exp \left[ g(n,\tau) \alpha(n,\tau) \phi(\sigma(n,\tau)) \right] \right) \det(M(C))\right]^{N_{SUN}} \prod_{n,\tau }\gamma(\sigma(n,\tau)) \f$
!> @param [in] explicit_g
!>  Logical, optional (default .true.)
!> \verbatim
!>  .false. only in the sequential vertex loop: the variant of the slot may keep the update pending (delayed,
!>  submatrix). .true.: G stays the explicit Green function (global tau moves, MALA vertices, tests).
!> \endverbatim
!--------------------------------------------------------------------

      Subroutine Upgrade2(lanes, GR,N_op,NT,PHASE,Hs_new, Prev_Ratiotot, S0_ratio, T0_proposal_ratio, toggle,  mode, explicit_g)
        Use field_state_mod, only: field_view_t, Fields_views_valid
!--------------------------------------------------------------------

        Use Hamiltonian_main, only: Ndim, N_FL
        Use Control, only: Control_upgrade, Control_upgrade_eff
        Use files_mod, only: str_to_upper
        use iso_fortran_env, only: error_unit
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_LOCAL, MOVE_GLOBAL_TAU
#endif
        Use replay_mod, only: replay_mode, Replay_decision, REPLAY_LOCAL
        Use vertex_rules_mod, only: Rule_decide
        Implicit none

        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: GR(Ndim,Ndim, N_FL)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Prev_Ratiotot
        Integer                  , INTENT(IN)    :: N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Hs_new
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio, T0_proposal_ratio
        Character (Len=64)       , INTENT(IN)    :: Mode
        Logical                  , INTENT(INOUT) :: toggle
        Logical, optional        , INTENT(IN)    :: explicit_g

        Complex (Kind=Kind(0.d0)) :: Ratiotot, hs(1), prev(1), ratio(1)
        Real    (Kind=Kind(0.d0)) :: Weight, ranf_val
        Logical :: expl, acc(1)

        If (.not.Fields_views_valid(lanes,1,.true.)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        If (.not.associated(lanes(1)%report)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        toggle = .false.
        expl = .true.
        if (present(explicit_g)) expl = explicit_g
        hs(1) = Hs_new

        ! Compute the ratio (the variant of the slot; a walker group of one)
        ! ratio(1) = W(C')/W(C) * Prev_Ratiotot (the product with Prev_Ratiotot inside the variant: KNOWN_ISSUES T22-1)
        prev(1) = Prev_Ratiotot
        Call Local_ratio(lanes, GR, Ndim, N_FL, 1, N_op, NT, hs, prev, ratio, expl)
        Ratiotot = ratio(1)

        If (str_to_upper(mode) == "FINAL") Then
           ranf_val = lanes(1)%rng%uniform()
           Call Final_decide(lanes(1)%report,lanes(1)%rng%position(),Phase, Ratiotot, S0_ratio, T0_proposal_ratio, ranf_val, Weight, toggle)
        elseif (str_to_upper(mode) == "INTERMEDIATE") Then
           Weight = 1.5D0
           Prev_Ratiotot = Ratiotot
           ranf_val = lanes(1)%rng%uniform()
           if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_LOCAL,Weight,ranf_val,lanes(1)%rng%position())
           call Rule_decide(Weight, ranf_val, toggle)
        else
           Write(error_unit,*) 'Error in upgrade2'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif

        ! The decision consumes this proposal even on rejection.
        acc(1) = toggle
        Call Local_accept(lanes, GR, Ndim, N_FL, 1, N_op, NT, hs, acc, expl)

#ifdef ALF_TRACE_UPDATES
        ! With an explicit G the mode Final closes a global tau move (see explicit_g above), otherwise it is a sequential vertex.
        If ( str_to_upper(mode) == "FINAL" )  Call Trace_update_write(lanes(1)%report, merge(MOVE_GLOBAL_TAU, MOVE_LOCAL, expl), &
             & nt, n_op, Ratiotot, Weight, ranf_val, toggle, Phase)
#endif
        If ( str_to_upper(mode) == "FINAL" )  then
           Call Control_upgrade(lanes(1)%report%stats,toggle)
           Call Control_upgrade_eff(lanes(1)%report%stats,toggle)
        endif

      End Subroutine Upgrade2

!--------------------------------------------------------------------
!> @brief
!> The Metropolis step of Upgrade2 (mode Final) for a walker group: the proposal nsigma(N_op,NT) -> Hs_new(w) of
!> every walker w of the group, with one Local_ratio and one Local_accept call for the group.
!> @details
!> Per walker the arithmetic and the decision are those of Upgrade2: Weight = S0_ratio * T0_proposal_ratio *
!> |Re(Phase Ratio) / Re(Phase)|, accepted if Weight > ranf_val(w), then the phase and the accounting. The random
!> numbers ranf_val(w) come from the caller, drawn from each walker's own stream (the vertex loop of Wrapgr_group
!> draws them where Upgrade2 draws its own: Local_ratio draws none). G may keep the update pending (explicit_g =
!> .false.). Each lane supplies the fields of the walker being updated.
!> @param [inout] G(Ndim,Ndim,N_FL,nw)  Green functions of the group
!> @param [inout] Phase(nw)  updated for the walkers that accept
!> @param [in] Hs_new(nw), S0_ratio(nw), T0_proposal_ratio(nw), decision(nw)  per walker, as the arguments of Upgrade2
!> @param [out] toggle(nw)  .true. where the move was accepted
!--------------------------------------------------------------------
      Subroutine Upgrade_group(lanes, G, nw, N_op, NT, Phase, Hs_new, S0_ratio, T0_proposal_ratio, decision, toggle)
        Use Random_Wrap, only: legacy_draw_t
        Use field_state_mod, only: field_view_t, Fields_views_valid
        Use Hamiltonian_main, only: Ndim, N_FL
        Use Control, only: Control_upgrade, Control_upgrade_eff
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_LOCAL
#endif
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer                  , INTENT(IN)    :: nw, N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: G(Ndim,Ndim,N_FL,nw)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase(nw)
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Hs_new(nw)
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio(nw), T0_proposal_ratio(nw)
        Type(legacy_draw_t), intent(in) :: decision(nw)
        Logical                  , INTENT(OUT)   :: toggle(nw)

        Complex (Kind=Kind(0.d0)) :: prev(nw), ratio(nw)
        Real    (Kind=Kind(0.d0)) :: Weight(nw), draw(nw)
        Integer :: w

        If (.not.Fields_views_valid(lanes,nw,.true.)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Do w=1,nw
           If (.not.associated(lanes(w)%report)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           If (.not.lanes(w)%rng%next(decision(w))) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Enddo
        prev = cmplx(1.d0, 0.d0, kind(0.d0))
        Call Local_ratio(lanes, G, Ndim, N_FL, nw, N_op, NT, Hs_new, prev, ratio, .false.)
        Do w = 1, nw
           Call lanes(w)%rng%consume(decision(w),draw(w))
           Call Final_decide(lanes(w)%report,decision(w)%offset(),Phase(w), ratio(w), S0_ratio(w), T0_proposal_ratio(w), draw(w), Weight(w), toggle(w))
           If (associated(lanes(w)%updates)) lanes(w)%updates%decision_phase=Phase(w)
        Enddo
        Call Local_accept(lanes, G, Ndim, N_FL, nw, N_op, NT, Hs_new, toggle, .false.)
        Do w = 1, nw
#ifdef ALF_TRACE_UPDATES
           Call Trace_update_write(lanes(w)%report, MOVE_LOCAL, nt, n_op, ratio(w), Weight(w), draw(w), toggle(w), Phase(w))
#endif
           Call Control_upgrade(lanes(w)%report%stats,toggle(w))
           Call Control_upgrade_eff(lanes(w)%report%stats,toggle(w))
        Enddo
      End Subroutine Upgrade_group

!> The decision of Upgrade2 (mode Final) for one walker, by the shared rules: the weight, the comparison with the
!> random number, the phase of an accepted move.
!> Guard: |R|**2 of an accepted ratio R overflows for |R| above about 1e154; production flags then give the phase (0,0)
!> (luisthremer/ALF#526). The run stops here, since nothing after this would notice a finite wrong phase. A phase that is
!> not finite is left to Control_PrecisionP, which stops the run at the next stabilisation. Every valid phase has modulus 1.
      Subroutine Final_decide(report, position, Phase, Ratiotot, S0_ratio, T0_proposal_ratio, ranf_val, Weight, toggle)
        Use iso_fortran_env, only: int64
        Use walker_report_mod, only: walker_report_t
        Use replay_mod, only: replay_mode, Replay_decision, REPLAY_LOCAL
        Use vertex_rules_mod, only: Rule_weight, Rule_decide, Rule_phase
        Use Control, only: Control_Is_Finite, Control_Fail_Phase
        Use iso_fortran_env, only: error_unit
        Implicit none
        Type(walker_report_t), intent(inout) :: report
        Integer(int64), intent(in) :: position
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Ratiotot
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio, T0_proposal_ratio
        Real    (Kind=Kind(0.d0)), INTENT(IN) :: ranf_val
        Real    (Kind=Kind(0.d0)) :: comparison, ph_re, ph_im, rt_re, rt_im
        Real    (Kind=Kind(0.d0)), INTENT(OUT)   :: Weight
        Logical                  , INTENT(OUT)   :: toggle
        ph_re = real(Phase, kind=Kind(0.d0))
        ph_im = aimag(Phase)
        rt_re = real(Ratiotot, kind=Kind(0.d0))
        rt_im = aimag(Ratiotot)
        call Rule_weight(S0_ratio, T0_proposal_ratio, ph_re, ph_im, rt_re, rt_im, Weight)
        ! Force only the comparison. The trace retains the actual uniform.
        comparison = ranf_val
        if (replay_mode /= 0) call Replay_decision(report, REPLAY_LOCAL, Weight, comparison, position)
        call Rule_decide(Weight, comparison, toggle)
        if (toggle) then
           call Rule_phase(rt_re, rt_im, ph_re, ph_im)
           Phase = cmplx(ph_re, ph_im, kind=Kind(0.d0))
           if (ph_re*ph_re + ph_im*ph_im < 0.5d0) then
              ! -ffast-math may turn the comparison round for a NaN: test the bits
              if (Control_Is_Finite(ph_re) .and. Control_Is_Finite(ph_im)) then
                 write(error_unit,'(A,2ES12.3E3)') &
                      & " The acceptance ratio left the range in which the phase update is defined (issue #526): ", Ratiotot
                 call Control_Fail_Phase(Phase)
              endif
           endif
        endif
      End Subroutine Final_decide

!--------------------------------------------------------------------
!> @brief
!> Host variant "standard" of the slot local_update, operation wrap: Op_Wrapup (dir = +1) / Op_Wrapdo (dir = -1)
!> with N_Type wkind of vertex n_op at slice nt, every computed flavour, walker w with field(w) (the wrap reads no
!> other walker data, so a group needs nothing lent).
!--------------------------------------------------------------------
      Subroutine Upgrade_wrap_host(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
      Use field_state_mod, only: field_view_t
        Use Hamiltonian_main, only: N_FL_eff, Calc_Fl_map, Op_V
        Use Operator_mod, only: Op_Wrapup, Op_Wrapdo
        Implicit none
      Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
        Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
        Complex (Kind=Kind(0.d0)), intent(in) :: field(nw)
        Logical, intent(in) :: explicit_g
        Integer :: nf, nf_eff, w
        do w = 1, nw
           do nf_eff = 1, N_FL_eff
              nf = Calc_Fl_map(nf_eff)
              if (dir > 0) then
                 Call Op_Wrapup(G(:,:,nf,w), Op_V(n_op,nf), field(w), n, wkind, nt)
              else
                 Call Op_Wrapdo(G(:,:,nf,w), Op_V(n_op,nf), field(w), n, wkind, nt)
              endif
           enddo
        enddo
      end Subroutine Upgrade_wrap_host

!--------------------------------------------------------------------
!> @brief
!> Host variant "standard", operation ratio: the fermion weight ratio of the proposal nsigma%f(n_op,nt) -> hs_new(1)
!> from the r x r block G(P,P) (r = N_non_zero) of every computed flavour, N_SUN power and Gama ratio included, times
!> prev(1) (in Std_ratio, next to the Gama factor, as in the former Upgrade2: same bits under -ffast-math). Keeps Delta = exp(Z1 E) - 1 for Upgrade_accept_host.
!> A walker group (nw > 1): the same per walker w, with lane w's fields and Delta kept per walker.
!--------------------------------------------------------------------
      Subroutine Upgrade_ratio_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Use field_state_mod, only: field_view_t, Fields_views_valid
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw, n_op, nt
        Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
        Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
        Complex (Kind=Kind(0.d0)), intent(out) :: ratio(nw)
        Logical, intent(in) :: explicit_g
        Integer :: w
        If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        do w = 1, nw
           if (.not.associated(lanes(w)%updates)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           associate (work => lanes(w)%updates)
              call Std_ratio(work, lanes(w)%sigma, G(:,:,:,w), n_op, nt, hs_new(w), prev(w), ratio(w))
              work%vertex = n_op
              work%slice = nt
              work%proposed = hs_new(w)
              work%valid = .true.
           end associate
        enddo
      end Subroutine Upgrade_ratio_host

!> Upgrade2's former ratio code on one walker's G (GR(Ndim,Ndim,N_FL)).
      Subroutine Std_ratio(work, nsigma, GR, n_op, nt, Hs_new, Prev_Ratiotot, Ratiotot)
        Use field_state_mod, only: local_update_t
        Use Fields_mod, only: Fields
        Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Op_V, Calc_Fl_map, reconstruction_needed
        Use Fields_mod, only: Field_Phi, Field_Gama
        Use MyMats, only: Det
        Use vertex_rules_mod, only: Rule_flavour_factor, Rule_ratio_product, Rule_ratio_power_host, Rule_ratio_field
        Implicit none
        Type(local_update_t), intent(inout) :: work
        Type(Fields), intent(in) :: nsigma
        Complex (Kind=Kind(0.d0)), INTENT(IN)  :: GR(Ndim,Ndim, N_FL)
        Integer                  , INTENT(IN)  :: N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(IN)  :: Hs_new, Prev_Ratiotot
        Complex (Kind=Kind(0.d0)), INTENT(OUT) :: Ratiotot

        Complex (Kind=Kind(0.d0)) :: Ratio_fl(N_FL), Z1
        Integer ::  i, m, nf, nf_eff, Op_dim, op_dim_nf, t_new
        Complex (Kind=Kind(0.d0)) :: Z, D_Mat, myexp, s1, s2, g_loc
        Real    (Kind=Kind(0.d0)) :: fl_re, fl_im, rt_re, rt_im


        op_dim=Op_V(n_op,Calc_FL_map(1))%N_non_zero
        Do nf_eff = 2,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           if (op_dim<Op_V(n_op,nf)%N_non_zero) op_dim=Op_V(n_op,nf)%N_non_zero
        Enddo

        if (op_dim > 0) then
           if (allocated(work%std_Mat)) then
              if (size(work%std_Mat,1) /= op_dim) deallocate(work%std_Mat)
           endif
           if (.not. allocated(work%std_Mat)) Allocate ( work%std_Mat(Op_dim,Op_Dim) )
           if (allocated(work%std_Delta)) then
              if (size(work%std_Delta,1) < op_dim .or. size(work%std_Delta,2) < N_FL_eff) deallocate(work%std_Delta)
           endif
           if (.not. allocated(work%std_Delta)) Allocate ( work%std_Delta(Op_dim,N_FL_eff) )
        endif

        ! Compute the ratio
        nf = 1
        t_new = Op_V(n_op,nf)%Type   ! the type of the proposed field: Phi and Gama of Hs_new without a Fields object
        Do nf_eff = 1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           g_loc = Op_V(n_op,nf)%g
           if (op_v(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
           Z1 = g_loc * ( Field_Phi(t_new,Hs_new) -  nsigma%Phi(n_op,nt) )
           op_dim_nf = Op_V(n_op,nf)%N_non_zero
           Do m = 1,op_dim_nf
              myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
              Z = myexp - 1.d0
              work%std_Delta(m,nf_eff) = Z
              do i = 1,op_dim_nf
                 work%std_Mat(i,m) = - Z * GR( Op_V(n_op,nf)%P(i), Op_V(n_op,nf)%P(m),nf )
              Enddo
              work%std_Mat(m,m) = myexp + work%std_Mat(m,m)
           Enddo
           If (op_dim_nf == 0 ) then
              D_mat = 1.0d0
           elseIf (op_dim_nf == 1 ) then
              D_mat = work%std_Mat(1,1)
           elseif (op_dim_nf == 2 ) then
              s1 = work%std_Mat(1,1)*work%std_Mat(2,2)
              s2 = work%std_Mat(2,1)*work%std_Mat(1,2)
              If (Abs(s1) > Abs(s2)) then
                D_mat = s1*(1.D0 - s2/s1)
              else
                D_mat = s2*(s1/s2 - 1.D0)
              Endif
           else
              D_mat = Det(work%std_Mat,op_dim_nf)
           endif
           Z = exp( Z1*Op_V(n_op,nf)%alpha )
           call Rule_flavour_factor(real(D_Mat,kind(0.d0)), aimag(D_Mat), real(Z,kind(0.d0)), aimag(Z), fl_re, fl_im)
           Ratio_fl(nf) = cmplx(fl_re, fl_im, kind(0.d0))
        Enddo

        !call reconstruct weight subroutine to fill the non-calculated blocks
        if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Ratio_fl)

        rt_re = 1.d0
        rt_im = 0.d0
        Do nf = 1,N_FL
           call Rule_ratio_product(real(Ratio_fl(nf),kind(0.d0)), aimag(Ratio_fl(nf)), rt_re, rt_im)
        Enddo
        call Rule_ratio_power_host(N_SUN, rt_re, rt_im)
        call Rule_ratio_field(Field_Gama(t_new,Hs_new), nsigma%Gama(n_op,nt), &
             & real(Prev_Ratiotot,kind(0.d0)), aimag(Prev_Ratiotot), rt_re, rt_im)
        Ratiotot = cmplx(rt_re, rt_im, kind(0.d0))

      end Subroutine Std_ratio

!--------------------------------------------------------------------
!> @brief
!> Host variant "standard", operation accept: the rank-r update G <- G - (G(:,P) X)(Tri^T R) of every computed
!> flavour with the Delta of the last Upgrade_ratio_host (Upgrade2's recursion for x_v, y_v), then the field
!> nsigma%f(n_op,nt) = hs_new(1). A walker group (nw > 1): for every walker w with acc(w), with its Delta and field.
!--------------------------------------------------------------------
      Subroutine Upgrade_accept_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Use field_state_mod, only: field_view_t, Fields_views_valid
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw, n_op, nt
        Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
        Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw)
        Logical, intent(in) :: acc(nw), explicit_g
        Integer :: w
        If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        do w = 1, nw
           if (.not.associated(lanes(w)%updates)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           associate (work => lanes(w)%updates)
              if (.not.work%valid .or. work%vertex /= n_op .or. work%slice /= nt .or. work%proposed /= hs_new(w)) &
                   & call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           end associate
        enddo
        do w = 1, nw
           associate (work => lanes(w)%updates)
              work%valid = .false.
              if (acc(w)) call Std_accept(work, lanes(w)%sigma, G(:,:,:,w), n_op, nt, hs_new(w))
           end associate
        enddo
      end Subroutine Upgrade_accept_host

!> Upgrade2's former accept code on one walker's G (GR(Ndim,Ndim,N_FL)).
      Subroutine Std_accept(work, nsigma, GR, n_op, nt, Hs_new)
        Use field_state_mod, only: local_update_t
        Use Fields_mod, only: Fields
        Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Op_V, Calc_Fl_map
        Implicit none
        Type(local_update_t), intent(inout) :: work
        Type(Fields), intent(inout) :: nsigma
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: GR(Ndim,Ndim, N_FL)
        Integer                  , INTENT(IN)    :: N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Hs_new

        Integer ::  i, k, m, nf, nf_eff, Op_dim, op_dim_nf
        Complex (Kind=Kind(0.d0)) :: Z, alpha, beta
        Complex (Kind=Kind(0.D0)), Dimension(:, :), Allocatable :: Zarr, grarr
        Complex (Kind=Kind(0.D0)), Dimension(:), Allocatable :: sxv, syu


        op_dim=Op_V(n_op,Calc_FL_map(1))%N_non_zero
        Do nf_eff = 2,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           if (op_dim<Op_V(n_op,nf)%N_non_zero) op_dim=Op_V(n_op,nf)%N_non_zero
        Enddo
        if (op_dim > 0) then
           if (allocated(work%std_u)) then
              if (size(work%std_u,1) /= Ndim .or. size(work%std_u,2) /= Op_dim) deallocate ( work%std_u, work%std_v, work%std_y_v, work%std_xp_v, work%std_x_v )
           endif
           if (.not. allocated(work%std_u)) then
              Allocate ( work%std_u(Ndim,Op_dim), work%std_v(Ndim,Op_dim) )
              Allocate ( work%std_y_v(Ndim,Op_dim), work%std_xp_v(Ndim,Op_dim), work%std_x_v(Ndim,Op_dim) )
           endif
        endif

        if (op_dim > 0) then
        associate (u => work%std_u, v => work%std_v, y_v => work%std_y_v, xp_v => work%std_xp_v, x_v => work%std_x_v)
        Do nf_eff = 1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           ! Setup u(i,k), v(k,i)
           op_dim_nf = Op_V(n_op,nf)%N_non_zero
           if (op_dim_nf > 0) then
             beta = 0.D0
             call la_zlaset('N', Ndim, op_dim_nf, beta, beta, u, size(u, 1))
             call la_zlaset('N', Ndim, op_dim_nf, beta, beta, v, size(v, 1))
             do k = 1,op_dim_nf
                 u( Op_V(n_op,nf)%P(k), k) = work%std_Delta(k,nf_eff)
                 do i = 1,Ndim
                     v(i,k) = - GR( Op_V(n_op,nf)%P(k), i, nf )
                 enddo
                 v(Op_V(n_op,nf)%P(k), k)  = 1.d0 - GR( Op_V(n_op,nf)%P(k),  Op_V(n_op,nf)%P(k), nf)
             enddo

             call la_zlaset('N', Ndim, op_dim_nf, beta, beta, x_v, size(x_v, 1))
             call la_zlaset('N', Ndim, op_dim_nf, beta, beta, y_v, size(y_v, 1))
             i = Op_V(n_op,nf)%P(1)
             x_v(i, 1) = u(i, 1)/(1.d0 + v(i,1)*u(i,1) )
             call la_zcopy(Ndim, v(:, 1), 1, y_v(:, 1), 1)
             do k = 2,op_dim_nf
                 call la_zcopy(Ndim, u(:, k), 1, x_v(:, k), 1)
                 call la_zcopy(Ndim, v(:, k), 1, y_v(:, k), 1)
                 Z = 1.d0 + u( Op_V(n_op,nf)%P(k), k)*v(Op_V(n_op,nf)%P(k),k)
                 alpha = -1.D0
                 Allocate(syu(k), sxv(k))
                 call la_zgemv('T', NDim, k-1, alpha, y_v, Ndim, u(:,k), 1, beta , syu, 1)
                 call la_zgemv('T', NDim, k-1, alpha, x_v, Ndim, v(:,k), 1, beta , sxv, 1)
                 alpha = 1.D0
                 call la_zgemv('N', NDim, k-1, alpha, x_v, Ndim, syu, 1, alpha, x_v(:,k), 1)
                 call la_zgemv('N', NDim, k-1, alpha, y_v, Ndim, sxv, 1, alpha, y_v(:,k), 1)
                 do m = 1,k-1
                     Z = Z - syu(m)*sxv(m)
                 enddo
                 Z = 1.D0/Z
                 call la_zscal(Ndim, Z, x_v(:,k), 1)
                 Deallocate(syu, sxv)
             enddo
             IF (size(Op_V(n_op,nf)%P, 1) == 1) THEN
                 CALL la_zcopy(Ndim, gr(1, Op_V(n_op,nf)%P(1), nf), 1, xp_v, 1)
                 Z = -x_v(Op_V(n_op,nf)%P(1), 1)
                 CALL la_zgeru(Ndim, Ndim, Z, xp_v, 1, y_v, 1, gr(:,:,nf), Ndim)
             ELSE
                 Allocate (zarr(op_dim_nf, op_dim_nf), grarr(NDim, op_dim_nf))
                 Zarr = x_v(Op_V(n_op,nf)%P(1:op_dim_nf), :)
                 grarr = gr(:, Op_V(n_op,nf)%P(1:op_dim_nf), nf)
                 beta  = 0.d0
                 alpha = 1.D0
                 CALL la_zgemm('N', 'N', NDim, op_dim_nf, op_dim_nf, alpha, grarr, Ndim, Zarr, op_dim_nf, beta, xp_v, Ndim)
                 Deallocate(Zarr, grarr)
                 beta  = cmplx ( 1.0d0, 0.0d0, kind(0.D0))
                 alpha = -1.D0
                 CALL la_zgemm('N','T',Ndim,Ndim,op_dim_nf,alpha,xp_v, Ndim, y_v, Ndim,beta,gr(:,:,nf), Ndim)
             ENDIF
           endif
        enddo
        end associate
        endif

        ! Flip the spin
        nsigma%f(n_op,nt) = Hs_new

      end Subroutine Std_accept

!--------------------------------------------------------------------
!> @brief
!> Host variant "standard", operation flush: nothing is ever pending (LOCAL_G_SAVE / LOCAL_G_RESTORE keep and put back G).
!--------------------------------------------------------------------
      Subroutine Upgrade_flush_host(lanes, G, n, nfl, nw, point)
        Use field_state_mod, only: field_view_t
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw, point
        Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
        call Local_gstore_host(lanes, G, n, nfl, nw, point)
      end Subroutine Upgrade_flush_host

end module upgrade_mod
