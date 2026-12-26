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
!> Upgrade2: ratio = Local_ratio, one random number per walker, the replay hook, the decision, the phase, Local_accept, for
!> a group of nw >= 1 walkers. Every variant of the slot (standard, delayed, submatrix, the device ones) shares this
!> control flow; a variant only computes the ratio and applies the accepted update. The host variant standard runs per
!> walker the routines Op_Wrapup / Op_Wrapdo, Std_ratio and Std_accept with that walker's fields and its own Delta.
!> The rules themselves (total ratio, weight, decision, new phase) are not written here: they are the procedures of
!> vertex_rules_mod, from the one rule file Libraries/common/vertex_rules.inc (ADR 0018, luisthremer/ALF#498).
!--------------------------------------------------------------------
module upgrade_mod
  Use model_turn_mod, only: Model_enter, Model_leave
  Use linalg_mod, only: la_zgemm, la_zgemv, la_zgeru, la_zscal, la_zcopy, la_zlaset
   use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
   use accelerate_mod, only: Local_ratio, Local_accept, Local_gstore_host
   implicit none
   private
   public :: Upgrade2, Commit_slice
   public :: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, Upgrade_flush_host
   public :: Upgrade_force_host, Upgrade_store_host, Upgrade_recall_host, Ratio_assemble
   public :: Accept_pivoted, SMALL_PIVOT
   Real (Kind=Kind(0.d0)), parameter :: SMALL_PIVOT = 1.d-6   ! below it the recursion loses more than about six digits

   contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> The Metropolis step of one vertex for a group of nw >= 1 walkers: the field n_op on slice nt goes to prop%hs_new(w).
!> @details
!> Walkers that are not active (the proposal was dropped before the decision) keep field and G, draw nothing and count as
!> an effective rejection. Neighbouring active walkers share one call of the slot (Upgrade_run), so a walker does the
!> same work whatever its neighbours do.
!> @param [inout] G(Ndim,Ndim,N_FL,nw)  Green functions, updated for the walkers that accept
!> @param [inout] Phase(nw)  final = .true.: updated for the walkers that accept,
!>   \f$ e^{i \phi'}  = \frac{W(C')}{| W(C')|} \f$  where \f$ W(C') \f$ is the full fermion weight,
!>   \f$ W(C)  =   \left[ \left( \prod_{n,\tau}  \exp \left[ g(n,\tau) \alpha(n,\tau) \phi(\sigma(n,\tau)) \right] \right) \det(M(C))\right]^{N_{SUN}} \prod_{n,\tau }\gamma(\sigma(n,\tau)) \f$
!> @param [inout] prop  in: hs_new, active, prev (running ratio of a move of several fields, 1 for a single flip), s0
!>   (ratio of the bosonic part of the action \f$ \frac{e^{-S_0(C')}}{e^{-S_0(C)}} \f$) and t0 (ratio of the proposal
!>   probabilities \f$ \frac{T_0 ( C'\rightarrow C)}{T_0 (C\rightarrow C')} \f$). Out: ratio, weight, draw, accept
!> @param [in] final
!>  .true.: the move is decided here, with weight s0 t0 |Re(Phase ratio)/Re(Phase)|. .false.: one field of a longer move, taken
!>  in any case; prev becomes the running ratio, the caller decides later. One number is drawn all the same.
!> @param [in] explicit_g
!>  .false. only for the sequential vertices: the variant of the slot may keep the update pending (delayed, submatrix).
!>  .true.: G stays the explicit Green function (global tau moves, MALA vertices).
!--------------------------------------------------------------------
      Subroutine Upgrade2(lanes, G, nw, n_op, nt, Phase, prop, final, explicit_g)
        Use field_state_mod, only: field_view_t, Fields_views_valid
        Use visit_mod, only: proposal_t
        Use Hamiltonian_main, only: Ndim, N_FL
        Use Control, only: Control_upgrade_eff
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer                  , INTENT(IN)    :: nw, n_op, nt
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: G(Ndim,Ndim,N_FL,nw)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase(nw)
        Type(proposal_t)         , INTENT(INOUT) :: prop
        Logical                  , INTENT(IN)    :: final, explicit_g
        Integer :: w, first, last

        If (.not. Fields_views_valid(lanes, nw, .true.)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Do w = 1, nw
           If (.not. associated(lanes(w)%report)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Enddo
        first = 1
        Do while (first <= nw)
           If (.not. prop%active(first)) then
              prop%accept(first) = .false.
              Call Control_upgrade_eff(lanes(first)%report%stats, prop%accept(first))
              first = first + 1
              cycle
           Endif
           last = first
           Do while (last < nw)
              If (.not. prop%active(last+1)) exit
              last = last + 1
           Enddo
           Call Upgrade_run(lanes(first:last), G(1,1,1,first), last-first+1, n_op, nt, Phase(first:last), &
                & prop%hs_new(first:last), prop%prev(first:last), prop%s0(first:last), prop%t0(first:last), &
                & prop%ratio(first:last), prop%weight(first:last), prop%draw(first:last), prop%accept(first:last), final, explicit_g)
           first = last + 1
        Enddo
      End Subroutine Upgrade2

!> The step of Upgrade2 for nw walkers that all made a proposal: one ratio call, the decisions, one accept call. A
!> decision draws from the walker's own stream after the ratio, which draws nothing.
      Subroutine Upgrade_run(lanes, G, nw, n_op, nt, Phase, hs_new, prev, s0, t0, ratio, weight, draw, accept, final, explicit_g)
        Use field_state_mod, only: field_view_t
        Use Hamiltonian_main, only: Ndim, N_FL
        Use Control, only: Control_upgrade, Control_upgrade_eff
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_LOCAL, MOVE_GLOBAL_TAU
#endif
        Use replay_mod, only: REPLAY_LOCAL
        Use move_decision_mod, only: Decide_part
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer                  , INTENT(IN)    :: nw, n_op, nt
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: G(Ndim,Ndim,N_FL,nw), Phase(nw), prev(nw)
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: hs_new(nw)
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: s0(nw), t0(nw)
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: ratio(nw)
        Real    (Kind=Kind(0.d0)), INTENT(INOUT) :: weight(nw), draw(nw)
        Logical                  , INTENT(INOUT) :: accept(nw)
        Logical                  , INTENT(IN)    :: final, explicit_g
        Integer :: w

        ! ratio(w) = W(C')/W(C) * prev(w) (the product with prev inside the variant: KNOWN_ISSUES T22-1)
        Call Local_ratio(lanes, G, Ndim, N_FL, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
        Do w = 1, nw
           draw(w) = lanes(w)%rng%uniform()
           If (final) then
              Call Final_decide(lanes(w)%report, lanes(w)%rng%position(), Phase(w), ratio(w), s0(w), t0(w), draw(w), weight(w), accept(w))
              If (associated(lanes(w)%updates)) lanes(w)%updates%decision_phase = Phase(w)
           Else
              prev(w) = ratio(w)
              Call Decide_part(lanes(w)%report, REPLAY_LOCAL, lanes(w)%rng%position(), draw(w), weight(w), accept(w))
           Endif
        Enddo
        ! The decision consumes this proposal even on rejection.
        Call Local_accept(lanes, G, Ndim, N_FL, nw, n_op, nt, hs_new, accept, explicit_g)
        If (.not. final) return
        Do w = 1, nw
#ifdef ALF_TRACE_UPDATES
           ! With an explicit G a final decision closes a global tau move (see explicit_g above), otherwise it is a sequential vertex.
           Call Trace_update_write(lanes(w)%report, merge(MOVE_GLOBAL_TAU, MOVE_LOCAL, explicit_g), &
                & nt, n_op, ratio(w), weight(w), draw(w), accept(w), Phase(w))
#endif
           Call Control_upgrade(lanes(w)%report%stats, accept(w))
           Call Control_upgrade_eff(lanes(w)%report%stats, accept(w))
        Enddo
      End Subroutine Upgrade_run

!> The final decision of Upgrade2 for one walker, by the shared rules: the weight, the comparison with the
!> random number, the phase of an accepted move.
!> Guard: |R|**2 of an accepted ratio R overflows for |R| above about 1e154, and the new phase is (0,0), NaN or Inf, depending
!> on compiler and flags (luisthremer/ALF#526). Every valid phase has modulus 1, so the run stops if the modulus is lost.
      Subroutine Final_decide(report, position, Phase, Ratiotot, S0_ratio, T0_proposal_ratio, ranf_val, Weight, toggle)
        Use iso_fortran_env, only: int64
        Use walker_report_mod, only: walker_report_t
        Use replay_mod, only: REPLAY_LOCAL
        Use move_decision_mod, only: Decide_move
        Use weight_phase_mod, only: Advance_phase
        Implicit none
        Type(walker_report_t), intent(inout) :: report
        Integer(int64), intent(in) :: position
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Ratiotot
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio, T0_proposal_ratio
        Real    (Kind=Kind(0.d0)), INTENT(IN) :: ranf_val
        Real    (Kind=Kind(0.d0)) :: comparison
        Real    (Kind=Kind(0.d0)), INTENT(OUT)   :: Weight
        Logical                  , INTENT(OUT)   :: toggle
        ! A replay forces only the comparison. The trace retains the actual uniform.
        comparison = ranf_val
        call Decide_move(report, REPLAY_LOCAL, position, Phase, Ratiotot, S0_ratio, T0_proposal_ratio, comparison, Weight, toggle)
        if (toggle) then
           call Advance_phase(Phase, Ratiotot)
        endif
      End Subroutine Final_decide

!> @brief Books the decisions that a variant of the slot made for all visits of slice nt (operation block): the accepted
!> fields, the phase, the trace and the counters, visit by visit as Upgrade2 does.
!> @param [in] vert(:)  vertex of each visit
!> @param [in] s        the proposals with the decisions
      Subroutine Commit_slice(lanes, nw, nt, vert, s, Phase)
        Use field_state_mod, only: field_view_t
        Use visit_mod, only: slice_proposal_t
        Use weight_phase_mod, only: Check_phase
        Use Control, only: Control_upgrade, Control_upgrade_eff
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_LOCAL
#endif
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: nw, nt, vert(:)
        Type(slice_proposal_t), intent(in) :: s
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase(nw)
        Integer :: v, w

        !$omp parallel do private(v) schedule(static) if(nw > 1)
        Do w = 1, nw
           Do v = 1, size(vert)
              If (.not. s%active(w,v)) then
                 Call Control_upgrade_eff(lanes(w)%report%stats, .false.)
                 cycle
              Endif
              If (s%accept(w,v)) then
                 lanes(w)%sigma%f(vert(v),nt) = s%hs_new(w,v)
                 Phase(w) = s%phase(w,v)
                 Call Check_phase(Phase(w), s%ratio(w,v))
              Endif
#ifdef ALF_TRACE_UPDATES
              Call Trace_update_write(lanes(w)%report, MOVE_LOCAL, nt, vert(v), s%ratio(w,v), s%weight(w,v), s%draw(w,v), &
                   & s%accept(w,v), Phase(w))
#endif
              Call Control_upgrade(lanes(w)%report%stats, s%accept(w,v))
              Call Control_upgrade_eff(lanes(w)%report%stats, s%accept(w,v))
           Enddo
        Enddo
        !$omp end parallel do
        Do w = 1, nw
           If (associated(lanes(w)%updates)) lanes(w)%updates%decision_phase = Phase(w)
        Enddo
      End Subroutine Commit_slice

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
        Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Op_V, Calc_Fl_map
        Use Fields_mod, only: Field_Phi
        Use MyMats, only: Det
        Use vertex_rules_mod, only: Rule_flavour_factor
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
        Real    (Kind=Kind(0.d0)) :: fl_re, fl_im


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

        call Ratio_assemble(nsigma, n_op, nt, Hs_new, Prev_Ratiotot, Ratio_fl, Ratiotot)

      end Subroutine Std_ratio

      !> @brief The ratio of a visit from the factors of the computed flavours: reconstruction, SU(N), bare action of the
      !> field, ratio of the moves before. The same rule for every variant of the local update.
      Subroutine Ratio_assemble(nsigma, n_op, nt, Hs_new, Prev_Ratiotot, Ratio_fl, Ratiotot)
        Use Fields_mod, only: Fields, Field_Gama
        Use Hamiltonian_main, only: ham, N_FL, N_SUN, Op_V, reconstruction_needed
        Use vertex_rules_mod, only: Rule_ratio_product, Rule_ratio_power_host, Rule_ratio_field
        Implicit none
        Type(Fields), intent(in) :: nsigma
        Integer                  , INTENT(IN)  :: N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(IN)  :: Hs_new, Prev_Ratiotot
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Ratio_fl(:)
        Complex (Kind=Kind(0.d0)), INTENT(OUT) :: Ratiotot
        Integer :: nf, t_new
        Real    (Kind=Kind(0.d0)) :: rt_re, rt_im

        !call reconstruct weight subroutine to fill the non-calculated blocks
        Call Model_enter()
        if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Ratio_fl)
        Call Model_leave()

        t_new = Op_V(n_op,1)%Type
        rt_re = 1.d0
        rt_im = 0.d0
        Do nf = 1,N_FL
           call Rule_ratio_product(real(Ratio_fl(nf),kind(0.d0)), aimag(Ratio_fl(nf)), rt_re, rt_im)
        Enddo
        call Rule_ratio_power_host(N_SUN, rt_re, rt_im)
        call Rule_ratio_field(Field_Gama(t_new,Hs_new), nsigma%Gama(n_op,nt), &
             & real(Prev_Ratiotot,kind(0.d0)), aimag(Prev_Ratiotot), rt_re, rt_im)
        Ratiotot = cmplx(rt_re, rt_im, kind(0.d0))
      end Subroutine Ratio_assemble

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
        Real    (Kind=Kind(0.d0)) :: pivot   ! smallest denominator of the recursion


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
             pivot = abs(1.d0 + v(i,1)*u(i,1))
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
                 pivot = min(pivot, abs(Z))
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
                 If (pivot < SMALL_PIVOT) then
                    call Accept_pivoted(op_dim_nf, grarr(Op_V(n_op,nf)%P(1:op_dim_nf), :), work%std_Delta(1:op_dim_nf,nf_eff), Zarr)
                    y_v(:, 1:op_dim_nf) = v(:, 1:op_dim_nf)
                 Endif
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
!> X = Delta M^{-1} with M = 1 + (1 - G(P,P)) Delta by elimination with pivoting (#269), for
!> G' = G - G(:,P) X (1 - G)(P,:).
!> @details
!> The recursion of Std_accept and Accept_xtri divides by the leading pivots of M in turn. An accepted move has a finite
!> det M, but one pivot can vanish, with NaN or lost digits in G'. Both routines take X from here if a pivot is below
!> SMALL_PIVOT, else their numbers stay as they are.
!--------------------------------------------------------------------
      Subroutine Accept_pivoted(r, gb, Delta, X)
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Use linalg_mod, only: la_zgetrf, la_zgetrs
        Implicit none
        Integer, intent(in) :: r
        Complex (Kind=Kind(0.d0)), intent(in) :: gb(r,r), Delta(r)
        Complex (Kind=Kind(0.d0)), intent(out) :: X(r,r)
        Complex (Kind=Kind(0.d0)) :: M(r,r)
        Integer :: ipiv(r), info, i, k
        X = cmplx(0.d0, 0.d0, kind(0.d0))
        do k = 1, r
           M(:,k) = - gb(:,k)*Delta(k)
           M(k,k) = M(k,k) + 1.d0 + Delta(k)
           X(k,k) = 1.d0
        enddo
        call la_zgetrf(r, r, M, r, ipiv, info)
        if (info /= 0) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)   ! det M = 0 is never accepted
        call la_zgetrs('N', r, r, M, r, ipiv, X, r, info)
        do i = 1, r
           X(i,:) = Delta(i)*X(i,:)
        enddo
      end Subroutine Accept_pivoted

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

!--------------------------------------------------------------------
!> @brief
!> Host variant of the operations force, store and recall (see slot_local_update_mod): the copy is updates%gr_st of the first lane.
!--------------------------------------------------------------------
      Subroutine Upgrade_force_host(lanes, G, n, nfl, nw, n_op, Z)
        Use field_state_mod, only: field_view_t
        Use stack_rebuild_mod, only: Vertex_overlap
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw, n_op
        Complex (Kind=Kind(0.d0)), intent(in) :: G(n, n, nfl, nw)
        Complex (Kind=Kind(0.d0)), intent(out) :: Z(nfl,nw)
        Integer :: w
        do w = 1, nw
           call Vertex_overlap(G(:,:,:,w), n_op, Z(:,w))
        enddo
      end Subroutine Upgrade_force_host

      Subroutine Upgrade_store_host(lanes, G, n, nfl, nw, GS)
        Use field_state_mod, only: field_view_t
        Use iso_fortran_env, only: error_unit
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw
        Complex (Kind=Kind(0.d0)), intent(in) :: G(n, n, nfl, nw)
        Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(out) :: GS(:,:,:,:)
        Integer :: status
        Character(len=256) :: message

        If (.not.associated(lanes(1)%updates)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        If (allocated(lanes(1)%updates%gr_st)) then
           If (size(lanes(1)%updates%gr_st,4) /= nw) Deallocate(lanes(1)%updates%gr_st)
        Endif
        If (.not.allocated(lanes(1)%updates%gr_st)) then
           ! Not through an associate name: amdflang 23.0.0git refuses it (KNOWN_ISSUES AF2).
           Allocate(lanes(1)%updates%gr_st(n,n,nfl,nw), stat=status, errmsg=message)
           If (status /= 0) then
              Write(error_unit,'(A)') trim(message)
              Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           Endif
        Endif
        lanes(1)%updates%gr_st(:,:,:,:) = G
        GS => lanes(1)%updates%gr_st
      end Subroutine Upgrade_store_host

      Subroutine Upgrade_recall_host(lanes, G, n, nfl, nw, which)
        Use field_state_mod, only: field_view_t
        Implicit none
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: n, nfl, nw
        Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
        Logical, intent(in) :: which(nw)
        Integer :: w
        If (size(lanes(1)%updates%gr_st,4) /= nw) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        Do w = 1, nw
           If (which(w)) G(:,:,:,w) = lanes(1)%updates%gr_st(:,:,:,w)
        Enddo
      end Subroutine Upgrade_recall_host

end module upgrade_mod
