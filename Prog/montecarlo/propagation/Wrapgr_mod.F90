!  Copyright (C) 2016 - 2026 The ALF project
! 
!  This file is part of the ALF project.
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
!> Handles global updates on a single time slice
!
!--------------------------------------------------------------------

Module Wrapgr_mod


  Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V
  Use MyMats, only: Compare
  Use Control, only: Control_upgrade, Control_upgrade_eff, Control_MALA_sequential, &
       &             Control_MALA_Global_tau
  Use replay_mod, only: replay_mode, Replay_decision, REPLAY_MALA_SEQ, REPLAY_MALA_GTAU
#ifdef ALF_TRACE_UPDATES
  Use Trace_updates_mod, only: Trace_update_write, MOVE_MALA_SEQ, MOVE_MALA_GTAU
#endif
  Use accelerate_mod, only: Propagate_slice, Local_wrap, Local_flush, Local_pass, LOCAL_FLUSH_NOW, LOCAL_SLICE_BEGIN, &
       &                    LOCAL_SLICE_END, LOCAL_SWEEP_END, LOCAL_SLICE_ENTER, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT
  use upgrade_mod, only: Upgrade2, Upgrade_group
  use accel_coverage_mod, only: Coverage_untraced
  use Langevin_HMC_mod, only: Calculate_Force
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC

  Implicit none

  private :: Wrapgr_pass, Save_mala_green

  INTERFACE wrapgr_sort
    MODULE PROCEDURE  wrapgr_sort_value, wrapgr_sort_langevin
  END INTERFACE
  
  !> Wrapgr_Random_update skips a global tau proposal with T0_Proposal_ratio <= TAU_MOVE_T0_MIN.  The value of ALF master
  !> ("Zero = 10D-8", i.e. 1e-7); it was Eps_small (1e-10) from 1e8333e3 to ticket #107 (KNOWN_ISSUES M8).
  Real (Kind=Kind(0.d0)), parameter, private :: TAU_MOVE_T0_MIN = 1.d-7
  
Contains

  !> @brief Save the supplied walker's G for a sequential or global-tau MALA proposal.
  !> @details Allocate once on first use. Do not rely on assignment to allocate
  !> a component reached through the field view (KNOWN_ISSUES T346-1).
  Subroutine Save_mala_green(lane, G)
    Use field_state_mod, only: field_view_t
    Use iso_fortran_env, only: error_unit
    Type(field_view_t), intent(in) :: lane
    Complex(Kind=Kind(0.d0)), intent(in) :: G(Ndim,Ndim,N_FL)
    Integer :: status
    Character(len=256) :: message

    If (.not.associated(lane%updates)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Associate (work => lane%updates)
       If (.not.allocated(work%gr_st)) then
          ! Not through work: amdflang 23.0.0git refuses it (KNOWN_ISSUES AF2).
          Allocate(lane%updates%gr_st(Ndim,Ndim,N_FL), stat=status, errmsg=message)
          If (status /= 0) then
             Write(error_unit,'(A)') trim(message)
             Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          Endif
       Endif
       work%gr_st(:,:,:) = G
    End associate
  End Subroutine Save_mala_green

  !> Whether Wrapgr_Random_update attempts a global tau proposal with this T0_Proposal_ratio.
  Logical function Wrapgr_tau_move_attempted(T0_Proposal_ratio)
    Real (Kind=Kind(0.d0)), intent(in) :: T0_Proposal_ratio
    Wrapgr_tau_move_attempted = T0_Proposal_ratio > TAU_MOVE_T0_MIN
  end function Wrapgr_tau_move_attempted

  SUBROUTINE WRAPGRUP(lanes, GR,NTAU,PHASE,Propose_S0,Nt_sequential_start, Nt_sequential_end, N_Global_tau, &
             &        Sequential_MALA, Delta_t_MALA_sequential, Max_Force_MALA_sequential, &
             &        N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau)
    Use field_state_mod, only: field_view_t
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> Given the green function matrix GR at time NTAU   at m = 0, the routine   propagates 
!> it to time  NTAU + 1 and carries  out an update of the fields at time NTAU+1
!> NTAU: [0:LTROT-1]
!
!--------------------------------------------------------------------
    Implicit none
    
    ! Arguments
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) ::  PHASE
    INTEGER, INTENT(IN) :: NTAU
    LOGICAL, INTENT(IN) :: Propose_S0, Sequential_MALA
    INTEGER, INTENT(IN) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA
    Real    (kind=Kind(0.d0)), intent(in) :: Delta_t_MALA_sequential, Delta_t_MALA_global_tau
    real    (kind=kind(0.d0)), intent(in) :: Max_Force_MALA_sequential, Max_Force_MALA_global_tau

    !Local 
    Integer :: nf, nf_eff, N_Type, NTAU1,n, m
    Complex (Kind=Kind(0.d0)) :: Prev_Ratiotot, HS_Field(1), HS_New
    Complex (Kind=Kind(0.d0)) :: force_old, force_new, phase_st, nsigma_st
    Real    (Kind=Kind(0.d0)) :: T0_proposal,  T0_Proposal_ratio,  S0_ratio
    real    (kind=kind(0.d0)) :: force_0_old, force_0_new, weight, ranf_val
    real    (kind=kind(0.d0)) :: delta_t_running_old, Xmax, Delta_t_running_new
    Character (Len=64)        :: Mode
    Logical                   :: Acc, toggle1, L_MALA, pass_done
    Complex (Kind=Kind(0.d0)) :: Phase1(1)

    ! Only used for MALA fields, where they are set before use.
    phase_st  = cmplx(1.d0,0.d0,kind(0.d0))
    nsigma_st = cmplx(0.d0,0.d0,kind(0.d0))

    ! Wrap up, upgrade ntau1.  with B^{1}(tau1): the hopping through the slot (a walker group of one)
    NTAU1 = NTAU + 1
    call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
    Call Propagate_slice(GR, Ndim, N_FL, 1, ntau1, +1)
    ! G is at m = 0; the sequential range starts at m = Nt_sequential_start - 1 (KNOWN_ISSUES.md, H5)
    if (Nt_sequential_end >= Nt_sequential_start) Call Wrapgr_PlaceGR(lanes, GR, 0, Nt_sequential_start-1, ntau1)
    call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_BEGIN)
    ! Only a pass with S0 proposals or sequential MALA can need the specialised loop below.
    Phase1(1) = PHASE
    call Wrapgr_pass(lanes, GR, 1, ntau1, Nt_sequential_start, Nt_sequential_end, +1, Phase1, Propose_S0, Sequential_MALA, pass_done)
    PHASE = Phase1(1)
    Do n = Nt_sequential_start,Nt_sequential_end
       if (pass_done) exit
       ! A MALA vertex needs the explicit G (explicit_g of the slot: no pending update)
       L_MALA = Sequential_MALA .and. Op_V(n,1)%type == 3
       HS_Field(1) =  lanes(1)%sigma%f(n,ntau1)
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau1, HS_Field, 1, +1, L_MALA)
       nf = 1
       T0_proposal       = 1.5D0
       T0_Proposal_ratio = 1.D0
       if (L_MALA) then
          nsigma_st = lanes(1)%sigma%f(n,ntau1)
          phase_st = Phase
          Call Save_mala_green(lanes(1), GR)
          Call Local_wrap(lanes, lanes(1)%updates%Gr_st, Ndim, N_FL, 1, n, ntau1, HS_Field, 2, +1, .true.)
          force_old = calculate_force(lanes(1)%sigma, n,ntau1,lanes(1)%updates%Gr_st)
          Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_old,n, ntau1)
          Call Coverage_untraced('sequential_MALA', 521)
          call Control_MALA_sequential(lanes(1)%report%stats, force_old, force_0_old)
          Xmax = abs(dble(force_old))
          if (abs(force_0_old) > Xmax) Xmax = abs(force_0_old)
          delta_t_running_old = Delta_t_MALA_sequential
          if (Xmax > Max_Force_MALA_sequential) delta_t_running_old = Max_Force_MALA_sequential*Delta_t_MALA_sequential/Xmax
          HS_New =  lanes(1)%sigma%f(n,ntau1)  -  ( force_0_old +  &
              &  real( Phase*force_old,kind(0.d0)) / Real(Phase,kind(0.d0)) ) * delta_t_running_old + &
              &  sqrt( 2.d0 * delta_t_running_old) * lanes(1)%rng%gaussian()
       else
          Hs_New =   lanes(1)%sigma%flip(n,ntau1,lanes(1)%rng)
       Endif
       S0_ratio          = ham%S0(lanes(1)%sigma, n,ntau1, Hs_New )
       if ( Propose_S0 .and.   Op_V(n,1)%type == 1)   then
          T0_proposal       = 1.d0 - 1.d0/(1.d0+S0_ratio)
          T0_Proposal_ratio = 1.d0/S0_ratio
       Endif
       If ( T0_proposal > lanes(1)%rng%uniform() ) Then
          !Write(6,*) 'Hi', n, Op_V(n,nf)%type, T0_Proposal_ratio, S0_ratio
          if (L_MALA) then
             mode = "Intermediate"
          else
             mode = "Final"
          endif
          Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
          Call Upgrade2(lanes, GR,n,ntau1,PHASE,HS_new, Prev_Ratiotot, S0_ratio,T0_Proposal_ratio, Acc, mode, L_MALA )
       else
          toggle1 = .false.
          Call Control_upgrade_eff(lanes(1)%report%stats, toggle1)
       Endif
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau1, HS_Field, 2, +1, L_MALA)

       if (L_MALA) then
          phase = Phase * Prev_Ratiotot/sqrt(Prev_Ratiotot*conjg(Prev_Ratiotot))
          Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_new,n,ntau1)
          force_new = calculate_force(lanes(1)%sigma, n,ntau1,GR)
          call Control_MALA_sequential(lanes(1)%report%stats, force_new, force_0_new)
          Xmax = abs(dble(force_new))
          if (abs(force_0_new) > Xmax) Xmax = abs(force_0_new)
          Delta_t_running_new = Delta_t_MALA_sequential
          if (Xmax > Max_Force_MALA_sequential) Delta_t_running_new = Max_Force_MALA_sequential*Delta_t_MALA_sequential/Xmax

          t0_Proposal_ratio = sqrt(delta_t_running_old/Delta_t_running_new) * exp(-0.25d0/Delta_t_running_new * (Abs(nsigma_st - hs_new + &
            & Delta_t_running_new*(force_0_new +  real( Phase*force_new,kind(0.d0)) / Real(Phase,kind(0.d0))) )**2) + 0.25d0/delta_t_running_old * ( &
            & Abs(hs_new - nsigma_st + delta_t_running_old*(force_0_old + real( phase_st*force_old,kind(0.d0)) / Real(phase_st,kind(0.d0)))  )**2 ) )

          weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase_st * Prev_Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )

          ranf_val = lanes(1)%rng%uniform()
          if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_MALA_SEQ, weight, ranf_val,lanes(1)%rng%position())
          if (weight > ranf_val) then
             acc = .true.
          else
             acc = .false.
             lanes(1)%sigma%f(n,ntau1) = nsigma_st
             Gr = lanes(1)%updates%Gr_st
             phase = phase_st
          endif
#ifdef ALF_TRACE_UPDATES
          Call Trace_update_write(lanes(1)%report, MOVE_MALA_SEQ, ntau1, n, Prev_Ratiotot, weight, ranf_val, acc, phase)
#endif

          Call Control_upgrade(lanes(1)%report%stats, acc)
          Call Control_upgrade_eff(lanes(1)%report%stats, acc)

       endif
    Enddo
    ! G is the full Green function for the Global_tau moves and on return
    call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_END)

    if (Nt_sequential_end >= Nt_sequential_start) then 
      m         = Nt_sequential_end
    else
      m = 0 
    endif
    If ( N_Global_tau > 0 ) then
       !if ( Nt_sequential_start >  Nt_sequential_end ) m = Nt_sequential_start
       Call Wrapgr_Random_update(lanes, GR,m,ntau1, PHASE, N_Global_tau )
    Endif
    If ( N_Global_tau_MALA > 0 ) then
       !if ( Nt_sequential_start >  Nt_sequential_end ) m = Nt_sequential_start
       Call Wrapgr_Langevin_update(lanes, GR,m,ntau1, PHASE, N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau )
    Endif
    ! G leaves at m = Size(OP_V,1), also when no global tau move is done (KNOWN_ISSUES.md, H5)
    Call Wrapgr_PlaceGR(lanes, GR,m, Size(OP_V,1), ntau1)

  END SUBROUTINE WRAPGRUP


!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Whether Wrapgr_group can do the slice of a walker group with these settings; if not, \p reason says why in a few
!> words (for the info file) and the sweep keeps its loop over the walkers (WRAPGRUP / WRAPGRDO per walker).
!> @details
!> Wrapgr_group is the plain vertex loop: every vertex of the slice in the sequential range, single flips of a
!> discrete field, no proposal according to S0, no MALA vertex, no global tau move. The vertices must be diagonal
!> with a field of type 1 or 2: the class the group form is tested for (a property of Op_V, as for
!> Sequential_scheme = auto).
!--------------------------------------------------------------------
  Logical function Wrapgr_group_supported(Propose_S0, Nt_sequential_start, Nt_sequential_end, N_Global_tau, &
       &                                  Sequential_MALA, N_Global_tau_MALA, reason)
    Implicit none
    LOGICAL, INTENT(IN) :: Propose_S0, Sequential_MALA
    INTEGER, INTENT(IN) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA
    Character (len=*), INTENT(OUT) :: reason
    Integer :: n, nf_eff, nf

    reason = ''
    If (Propose_S0) then
       reason = 'Propose_S0'
    elseif (Sequential_MALA) then
       reason = 'sequential MALA'
    elseif (N_Global_tau > 0 .or. N_Global_tau_MALA > 0) then
       reason = 'global tau moves'
    elseif (Nt_sequential_start /= 1 .or. Nt_sequential_end /= Size(Op_V,1)) then
       reason = 'the sequential range is not every vertex of a slice'
    else
       Do n = 1, Size(Op_V,1)
          Do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             If (.not. Op_V(n,nf)%diag .or. (Op_V(n,nf)%type /= 1 .and. Op_V(n,nf)%type /= 2)) &
                  & reason = 'a vertex that is not diagonal with a discrete field (type 1 or 2)'
          Enddo
       Enddo
    endif
    Wrapgr_group_supported = (len_trim(reason) == 0)
  end function Wrapgr_group_supported

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> One time slice of a walker group in one go: the hopping and the vertex loop of WRAPGRUP (dir = +1: from slice NTAU
!> to NTAU + 1, updating the fields of slice NTAU + 1) or of WRAPGRDO (dir = -1: updating the fields of slice NTAU,
!> then to NTAU - 1), with every slot called once for the group (nw = size of the group).
!> @details
!> The caller checks Wrapgr_group_supported. The vertex loop encloses the
!> walker loop. Each view supplies the walker's fields and generator.
!> Between the two Local_wrap calls, each walker proposes a flip, evaluates
!> ham%S0 and draws the proposal uniform, as in WRAPGRUP and WRAPGRDO.
!> At width one, Upgrade2 draws the acceptance uniform after Local_ratio.
!> At larger widths, each walker prepares its draw before Upgrade_group
!> calls Local_ratio, consumes each ticket and calls Local_accept once.
!> Local_ratio draws nothing, so both orders use the same stream positions.
!> @param [inout] GR(Ndim,Ndim,N_FL,nw)  Green functions of the group on slice NTAU (m = 0 for dir = +1, m = N_op for -1)
!> @param [inout] PHASE(nw)  phases of the group
!--------------------------------------------------------------------
  SUBROUTINE Wrapgr_group(lanes, GR, nw, NTAU, PHASE, dir)
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    INTEGER, INTENT(IN) :: nw, NTAU, dir
    COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) :: GR(Ndim,Ndim,N_FL,nw)
    COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) :: PHASE(nw)

    Integer :: nt
    Logical :: pass_done

    If (.not. Fields_views_valid(lanes, nw, need_rng=.true.)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    If (dir == +1) then
       ! Wrap up, upgrade ntau1 with B^{1}(tau1); the vertices in the order 1 .. N_op
       nt = NTAU + 1
       call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SLICE_ENTER)
       Call Propagate_slice(GR, Ndim, N_FL, nw, nt, +1)
    else
       ! Upgrade ntau, the vertices in the order N_op .. 1, then wrap down
       nt = NTAU
       call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SLICE_ENTER)
    endif
    call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SLICE_BEGIN)
    call Wrapgr_pass(lanes, GR, nw, nt, 1, Size(Op_V,1), dir, PHASE, .false., .false., pass_done)
    If (dir == +1) then
       call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SLICE_END)
    else
       ! NTAU = 1 ends a sweep (up sweep NTAU = 0..Ltrot-1, down sweep Ltrot..1)
       if (NTAU == 1) then
          call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SWEEP_END)
       else
          call Local_flush(lanes, GR, Ndim, N_FL, nw, LOCAL_SLICE_END)
       endif
       Call Propagate_slice(GR, Ndim, N_FL, nw, nt, -1)
    endif

  END SUBROUTINE Wrapgr_group

  !> @brief Run the slot pass or the plain sequential vertex loop, for one walker or a group.
  !> @details The scalar callers position G around partial ranges and global moves. Only they
  !> handle proposals according to S0 and sequential MALA when the slot leaves the pass to ALF.
  Subroutine Wrapgr_pass(lanes, GR, nw, nt, lo, hi, dir, PHASE, Propose_S0, Sequential_MALA, pass_done)
    Use Random_Wrap, only: legacy_draw_t
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: nw, nt, lo, hi, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,nw), PHASE(nw)
    Logical, intent(in) :: Propose_S0, Sequential_MALA
    Logical, intent(out) :: pass_done
    Integer :: n, n_first, n_last, w
    Complex (Kind=Kind(0.d0)) :: HS_Field(nw), HS_New(nw), prev
    Real (Kind=Kind(0.d0)) :: S0_ratio(nw), T0_Proposal_ratio(nw), T0_draw
    Type(legacy_draw_t) :: decision(nw)
    Logical :: Acc(nw)
    Character (Len=64), parameter :: mode = "Final"

    Call Local_pass(lanes, GR, Ndim, N_FL, nw, nt, lo, hi, dir, PHASE, Propose_S0, pass_done)
    If (pass_done .or. Propose_S0 .or. Sequential_MALA) return
    n_first = merge(lo, hi, dir == +1)
    n_last = merge(hi, lo, dir == +1)
    T0_Proposal_ratio = 1.D0
    Do n = n_first, n_last, dir
       Do w = 1, nw
          HS_Field(w) = lanes(w)%sigma%f(n, nt)
       Enddo
       If (dir == +1) then
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, nt, HS_Field, 1, +1, .false.)
       else
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, nt, HS_Field, 2, -1, .false.)
       endif
       ! The proposal of every walker, from its own fields and random numbers. T0_proposal = 1.5 (no Propose_S0):
       ! the proposal is always made, its random number is drawn and not used, as in WRAPGRUP / WRAPGRDO.
       Do w = 1, nw
          HS_New(w)   = lanes(w)%sigma%flip(n, nt, lanes(w)%rng)
          S0_ratio(w) = ham%S0(lanes(w)%sigma, n, nt, HS_New(w))
          T0_draw     = lanes(w)%rng%uniform()
          If (nw > 1) Call lanes(w)%rng%prepare(decision(w))
       Enddo
       If (nw == 1) then
          prev = cmplx(1.d0, 0.d0, kind(0.d0))
          Call Upgrade2(lanes, GR(:,:,:,1), n, nt, PHASE(1), HS_New(1), prev, S0_ratio(1), T0_Proposal_ratio(1), Acc(1), mode, .false.)
       else
          Call Upgrade_group(lanes, GR, nw, n, nt, PHASE, HS_New, S0_ratio, T0_Proposal_ratio, decision, Acc)
       endif
       If (dir == +1) then
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, nt, HS_Field, 2, +1, .false.)
       else
          ! The spin has changed after the upgrade!
          Do w = 1, nw
             HS_Field(w) = lanes(w)%sigma%f(n, nt)
          Enddo
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, nt, HS_Field, 1, -1, .false.)
       endif
    Enddo
    pass_done = .true.
  End Subroutine Wrapgr_pass


!--------------------------------------------------------------------    
  SUBROUTINE WRAPGRDO(lanes, GR,NTAU,PHASE,Propose_S0,Nt_sequential_start, Nt_sequential_end, N_Global_tau, &
             &        Sequential_MALA, Delta_t_MALA_sequential, Max_Force_MALA_sequential, &
             &        N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau)
    Use field_state_mod, only: field_view_t
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> Given the green function matrix GR at time NTAU   at m = size(OP_V,1), the routine   carries out an 
!> update of the fields at time NTAU and  propagates  it to time NTAU-1
!> NTAU: [LTROT:1]
!
!--------------------------------------------------------------------    
    Implicit None
    
    ! Given GREEN at time NTAU => GREEN at time NTAU - 1,
    ! Upgrade NTAU  [LTROT:1]
    
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) :: PHASE
    Integer, INTENT(IN) :: NTAU
    LOGICAL, INTENT(IN) :: Propose_S0, Sequential_MALA
    INTEGER, INTENT(IN) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA
    real    (kind=kind(0.d0)), intent(in) :: Delta_t_MALA_sequential, Delta_t_MALA_global_tau
    real    (kind=kind(0.d0)), intent(in) :: Max_Force_MALA_sequential, Max_Force_MALA_global_tau
    
    ! Local
    Integer :: nf, nf_eff, N_Type, n, m, m1
    Complex (Kind=Kind(0.d0)) :: Prev_Ratiotot, HS_Field(1), HS_New
    Complex (Kind=Kind(0.d0)) :: force_old, force_new, phase_st, nsigma_st
    Real    (Kind=Kind(0.d0)) :: T0_proposal,  T0_Proposal_ratio,  S0_ratio
    real    (kind=kind(0.d0)) :: force_0_old, force_0_new, weight, ranf_val
    real    (kind=kind(0.d0)) :: delta_t_running_old, Xmax, Delta_t_running_new
    Character (Len=64)        :: Mode
    Logical                   :: Acc, toggle1, L_MALA, pass_done
    Complex (Kind=Kind(0.d0)) :: Phase1(1)

    ! Only used for MALA fields, where they are set before use.
    phase_st  = cmplx(1.d0,0.d0,kind(0.d0))
    nsigma_st = cmplx(0.d0,0.d0,kind(0.d0))

    call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_ENTER)
    m         = Size(OP_V,1)
    If ( N_Global_tau > 0 ) then 
       !Write(6,*) 'Call Ran_up ', m,ntau
       Call Wrapgr_Random_update(lanes, GR,m,ntau, PHASE, N_Global_tau )
    Endif

    If ( N_Global_tau_MALA > 0 ) then
       !Write(6,*) 'Call Ran_up ', m,ntau
       Call Wrapgr_Langevin_update(lanes, GR,m,ntau, PHASE, N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau )
    Endif

    !HERE
    If (Nt_sequential_end >=  Nt_sequential_start) then 
       m1 = Nt_sequential_end
    else
       m1 = 0
    endif
    Call Wrapgr_PlaceGR(lanes, GR,m, m1, ntau)

    call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_BEGIN)
    Phase1(1) = PHASE
    call Wrapgr_pass(lanes, GR, 1, ntau, Nt_sequential_start, Nt_sequential_end, -1, Phase1, Propose_S0, Sequential_MALA, pass_done)
    PHASE = Phase1(1)
    Do n =  Nt_sequential_end, Nt_sequential_start, -1
       if (pass_done) exit
       ! A MALA vertex needs the explicit G (explicit_g of the slot: no pending update)
       L_MALA = Sequential_MALA .and. Op_V(n,1)%type == 3
       if (L_MALA) then
          call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_FLUSH_NOW)
          nsigma_st = lanes(1)%sigma%f(n,ntau)
          phase_st = phase
          force_old = calculate_force(lanes(1)%sigma, n,ntau,Gr)
       endif
       HS_Field(1) = lanes(1)%sigma%f(n,ntau)
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, -1, L_MALA)
       !Write(6,*) 'Upgrade : ', ntau,n 
       nf = 1
       T0_proposal       = 1.5D0
       T0_Proposal_ratio = 1.D0
       if (L_MALA)  then
          Call Save_mala_green(lanes(1), GR)
          Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_old, n,ntau)
          Call Coverage_untraced('sequential_MALA', 521)
          call Control_MALA_sequential(lanes(1)%report%stats, force_old, force_0_old)
          Xmax = abs(dble(force_old))
          if (abs(force_0_old) > Xmax) Xmax = abs(force_0_old)
          delta_t_running_old = Delta_t_MALA_sequential
          if (Xmax > Max_Force_MALA_sequential) delta_t_running_old = Max_Force_MALA_sequential*Delta_t_MALA_sequential/Xmax
          HS_New =  lanes(1)%sigma%f(n,ntau)  -  ( force_0_old +  &
            &  real( Phase*force_old,kind(0.d0)) / Real(Phase,kind(0.d0)) ) * delta_t_running_old + &
            &  sqrt( 2.d0 * delta_t_running_old) * lanes(1)%rng%gaussian()
       else
          HS_new            = lanes(1)%sigma%flip(n,ntau,lanes(1)%rng)
       endif
       S0_ratio          = ham%S0(lanes(1)%sigma, n,ntau,HS_new)
       if ( Propose_S0 .and.   Op_V(n,1)%type == 1)   then
           T0_proposal       = 1.d0 - 1.d0/(1.d0+S0_ratio)
           T0_Proposal_ratio = 1.d0/S0_ratio
       Endif
       If ( T0_proposal > lanes(1)%rng%uniform() ) Then
          Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
          if (L_MALA) then
             mode = "Intermediate"
             Call Upgrade2(lanes, GR,n,ntau,PHASE,HS_new, Prev_Ratiotot, S0_ratio,T0_Proposal_ratio, Acc, mode )
             phase = Phase * Prev_Ratiotot/sqrt(Prev_Ratiotot*conjg(Prev_Ratiotot))

             Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)

             Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_new,n,ntau)
             force_new = calculate_force(lanes(1)%sigma, n,ntau,GR)
             call Control_MALA_sequential(lanes(1)%report%stats, force_new, force_0_new)
             Xmax = abs(dble(force_new))
             if (abs(force_0_new) > Xmax) Xmax = abs(force_0_new)
             Delta_t_running_new = Delta_t_MALA_sequential
             if (Xmax > Max_Force_MALA_sequential) Delta_t_running_new = Max_Force_MALA_sequential*Delta_t_MALA_sequential/Xmax

             t0_Proposal_ratio = sqrt(delta_t_running_old/Delta_t_running_new) * exp(-0.25d0/Delta_t_running_new * (Abs(nsigma_st - hs_new + &
                 & Delta_t_running_new*(force_0_new +  real( Phase*force_new,kind(0.d0)) / Real(Phase,kind(0.d0))) )**2) + 0.25d0/delta_t_running_old *(  &
                 & Abs(hs_new - nsigma_st + delta_t_running_old*(force_0_old + real( phase_st*force_old,kind(0.d0)) / Real(phase_st,kind(0.d0)))  )**2 ) )

             weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase_st * Prev_Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )

             ranf_val = lanes(1)%rng%uniform()
             if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_MALA_SEQ, weight, ranf_val,lanes(1)%rng%position())
             if (weight > ranf_val) then
                acc = .true.
                Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, -1, .true.)
             else
                acc = .false.
                lanes(1)%sigma%f(n,ntau) = nsigma_st
                Gr = lanes(1)%updates%Gr_st
                phase = phase_st
             endif
#ifdef ALF_TRACE_UPDATES
             Call Trace_update_write(lanes(1)%report, MOVE_MALA_SEQ, ntau, n, Prev_Ratiotot, weight, ranf_val, acc, phase)
#endif

             Call Control_upgrade(lanes(1)%report%stats, acc)
             Call Control_upgrade_eff(lanes(1)%report%stats, acc)

          else
             mode = "Final"
             Call Upgrade2(lanes, GR,n,ntau,PHASE,HS_new, Prev_Ratiotot, S0_ratio,T0_Proposal_ratio, Acc, mode, .false. )
          endif
       else
          toggle1 = .false.
          Call Control_upgrade_eff(lanes(1)%report%stats, toggle1)
       Endif
     
       !Call Upgrade(GR,n,ntau,PHASE,Op_V(n,1)%N_non_zero) 
       ! The spin has changed after the upgrade!
       HS_Field(1) = lanes(1)%sigma%f(n,ntau)
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, -1, L_MALA)
    enddo
    ! G is the full Green function before the hopping propagation and on return.
    ! NTAU = 1 ends a sweep (up sweep NTAU = 0..Ltrot-1, down sweep Ltrot..1)
    if (NTAU == 1) then
       call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SWEEP_END)
    else
       call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_SLICE_END)
    endif
    ! G is at m = Nt_sequential_start - 1; the hopping propagation needs m = 0 (KNOWN_ISSUES.md, H5)
    if (Nt_sequential_end >= Nt_sequential_start) Call Wrapgr_PlaceGR(lanes, GR, Nt_sequential_start-1, 0, ntau)
    Call Propagate_slice(GR, Ndim, N_FL, 1, ntau, -1)    ! the hopping through the slot (a walker group of one)

  end SUBROUTINE WRAPGRDO
  

!--------------------------------------------------------------------
  Subroutine  Wrapgr_PlaceGR(lanes, GR,m,m1,ntau)
    Use field_state_mod, only: field_view_t
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> The Green function on a given time slice reads
!> G(tau) = (  1 + B(tau) B(tau-1,0)  B(beta,tau))^(-1) with B(tau) =   U_n e^(d_n) U_n^(dag) .... U_1 e^(V_1) U_1^(dag)  e^(-dtau H_t)
!> On input you have 
!> G(tau,m)  = [ 1 + U_m e^(d_m) U_m^(dag) U_m^(dag) ... U_1 e^(V_1) U_1^(dag) e^(-dtau H_t) B(tau-1,0) 
!>                   B(Beta,tau)  U_n e^(d_n) U_n^(dag) ...U_(m+1) e^(d_(m+1)) U_(m+1)^(dag) U_(m+1) ] 
!> On output you have 
!> G(tau,  m1 )  
!> 
!> Note that m,m1 in [0,n]
!--------------------------------------------------------------------
    
    Implicit none

    !Arguments
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Integer, INTENT(IN) :: m,m1, ntau

    !Local 
    Integer :: n
    Complex (Kind=Kind(0.d0)) :: HS_Field(1)

    If (m == m1)  then 
       return
    elseif  ( m1 > m  ) then
       !Write(6,*) "Wrapup from ",  m + 1, "to",  m1, " on tau=",  ntau
       Do n = m+1,m1
          HS_Field(1) = lanes(1)%sigma%f(n,ntau)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, +1, .true.)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
       Enddo
    elseif  (m1 < m ) then
       !Write(6,*) "Wrapdo from ",  m, "to",  m1 + 1 
       Do n =  m, m1+1 ,-1 
          HS_Field(1) = lanes(1)%sigma%f(n,ntau)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, -1, .true.)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, -1, .true.)
       enddo
    endif
    
  end Subroutine Wrapgr_PlaceGR



!--------------------------------------------------------------------
  Subroutine  Wrapgr_Random_update(lanes,  GR,m,ntau, PHASE, N_Global_tau )
    Use field_state_mod, only: field_view_t
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> On input: 
!> GR(tau,m) as defined in  Global_tau_mod_PlaceGR and the direction of updating scheme
!> direction=u --> You are visiting the time slices from tau = 1  to tau =Ltrot
!> direction=d --> You are visiting the time slices from tau = Ltrot   to tau = 1
!> 
!> The routine calls  
!> Global_move_tau(T0_Proposal_ratio, Flip_list, Flip_length,ntau,m,direction)
!> in the Hamiltonian module and then carries out the update  
!> 
!> On output
!> 
!> Flip_length==1  
!>        Green function is on  GR(tau,Flip_list(1) +1 )  if direction = u 
!>        Green function is on  GR(tau,Flip_list(1) -1 )  if direction = d
!>        This is valid if the move has or has not been accepted. 
!>
!> Flip_length > 1 
!>        Let m_min = min(Flip_list), m_max = max(Flip_list)
!>        direction = u -->  On output Green on m_max is accepted. Green is on m_min if not accepted. 
!>        direction = d -->  On output Green on m_min if accepted. Green is on m_max if not accepted.
!--------------------------------------------------------------------
        
    Implicit none

    ! Arguments 
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Integer,           INTENT(INOUT) :: m
    Integer,           INTENT(IN)    :: ntau, N_Global_tau 
    Complex  (Kind=Kind(0.d0)), INTENT(INOUT) :: PHASE
    


    ! Space for local variables
    Integer                   :: n, Flip_length, nf, nf_eff, N_Type, ng_c, Flip_count
    Real    (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio
    COMPLEX (Kind=Kind(0.d0)) :: Prev_Ratiotot, HS_Field(1), HS_New 
    Logical                   :: Acc
    Character (Len=64)        :: Mode
    Integer,      allocatable :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Flip_value(:), Flip_value_st(:)

    Allocate ( Flip_list(Size(Op_V,1)), Flip_value(Size(Op_V,1)), Flip_value_st(Size(Op_V,1)) )

    Call Coverage_untraced('global_tau_moves', 521)
    Do ng_c = 1,N_Global_tau
       ! New configuration
       Call ham%Global_move_tau(lanes(1)%sigma, lanes(1)%rng, T0_Proposal_ratio, S0_ratio,  Flip_list, Flip_length,Flip_value,ntau )
       !Write(6,*)  "Calling global move",  m, Flip_list(1), nsigma(Flip_list(1),ntau),Flip_value(1)
       If ( Wrapgr_tau_move_attempted(T0_Proposal_ratio) )  Then
          ! Order the list
          Call wrapgr_sort(Flip_length,Flip_list,Flip_value)
          If ( Flip_length > 1 ) then
             Do Flip_count = 1, Flip_length-1 
                Flip_value_st(Flip_count)  = lanes(1)%sigma%f( Flip_list(Flip_count), ntau  )
             Enddo
          endif
          Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
          !Write(6,*) "-----", Flip_length
          do Flip_count = 1,Flip_length
             n = Flip_list(Flip_count)
             !Write(6,*)  "PlaceGR",  m, n-1,ntau
             Call Wrapgr_PlaceGR(lanes, GR,m, n-1, ntau)
             !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
             If ( Flip_count == 1 .and. Flip_length > 1 ) call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_G_SAVE)
             HS_Field(1) = lanes(1)%sigma%f(n,ntau)
             Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, +1, .true.)
             nf = 1
             If (Flip_count <  Flip_length)  then 
                mode = "Intermediate"
                HS_new = Flip_value(Flip_count)
                Call Upgrade2(lanes, GR,n,ntau,PHASE, HS_new , &
                     &        Prev_Ratiotot, S0_ratio, T0_Proposal_ratio, Acc, mode ) 
                Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
             else
                !Write(6,*)  "Call Up mode final", n,ntau
                mode = "Final"
                HS_new = Flip_value(Flip_count)
                Call Upgrade2(lanes, GR,n,ntau,PHASE,HS_new, &
                     &        Prev_Ratiotot, S0_ratio, T0_Proposal_ratio, Acc, mode ) 
                !Write(6,*)  "Back from up mode final", n,ntau
                !Write(6,*)  "Acceptance", Acc
                Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
             endif
             m = n
          enddo
          If (Acc .and. Flip_length > 1) then
             call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_G_COMMIT)
          Elseif (Flip_length > 1) then
             m = Flip_list(1) - 1
             Do Flip_count = 1, Flip_length-1 
                lanes(1)%sigma%f( Flip_list(Flip_count), ntau  ) = Flip_value_st(Flip_count)
             Enddo
             call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_G_RESTORE)   ! G back, after the fields (a device variant syncs them with G)
          Endif
          !If (Acc) Call Hamiltonian_Print(Ntau)
       endif
    Enddo
    
    Deallocate ( Flip_list, Flip_value, Flip_value_st )
    

  end Subroutine Wrapgr_Random_update


!--------------------------------------------------------------------
  Subroutine  Wrapgr_Langevin_update(lanes,  GR,m,ntau, PHASE, N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force )
    Use field_state_mod, only: field_view_t
!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> On input:
!> GR(tau,m) as defined in  Global_tau_mod_PlaceGR and the direction of updating scheme
!> direction=u --> You are visiting the time slices from tau = 1  to tau =Ltrot
!> direction=d --> You are visiting the time slices from tau = Ltrot   to tau = 1
!>
!> The routine calls
!> Global_MALA_move_tau(Flip_list, Flip_length,ntau)
!> in the Hamiltonian module and then carries out the update
!>
!> On output
!>
!> Flip_length==1
!>        Green function is on  GR(tau,Flip_list(1) +1 )  if direction = u
!>        Green function is on  GR(tau,Flip_list(1) -1 )  if direction = d
!>        This is valid if the move has or has not been accepted.
!>
!> Flip_length > 1
!>        Let m_min = min(Flip_list), m_max = max(Flip_list)
!>        direction = u -->  On output Green on m_max is accepted. Green is on m_min if not accepted.
!>        direction = d -->  On output Green on m_min if accepted. Green is on m_max if not accepted.
!--------------------------------------------------------------------
        
    Implicit none

    ! Arguments
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Integer,           INTENT(INOUT) :: m
    Integer,           INTENT(IN)    :: ntau, N_Global_tau_MALA
    Complex  (Kind=Kind(0.d0)), INTENT(INOUT) :: PHASE
    Real    (kind=Kind(0.d0)), intent(in) :: Delta_t_MALA_global_tau
    real    (kind=kind(0.d0)), intent(in) :: Max_Force
    


    ! Space for local variables
    Integer                   :: n, Flip_length, nf, nf_eff, N_Type, ng_c, Flip_count
    Real    (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio, force_0
    COMPLEX (Kind=Kind(0.d0)) :: Prev_Ratiotot, HS_Field(1), HS_New, Phase_st
    Logical                   :: Acc
    Character (Len=64)        :: Mode
    Integer,      allocatable :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Flip_value(:), Flip_value_st(:), forces_old(:), forces_new(:)
    Real    (Kind=Kind(0.d0)) :: weight, ranf_val
    real    (kind=kind(0.d0)), allocatable :: Forces_0_old(:), Forces_0_new(:)
    Real    (Kind=Kind(0.d0)) :: X, Xmax, delta_t_running_old, Delta_t_running_new

    Allocate ( Flip_list(Size(Op_V,1)), Flip_value(Size(Op_V,1)), Flip_value_st(Size(Op_V,1)) )
    Allocate ( Forces_old(Size(Op_V,1)), Forces_new(Size(Op_V,1)), Forces_0_old(Size(Op_V,1)), Forces_0_new(Size(Op_V,1)))

    Call Coverage_untraced('global_tau_MALA', 521)
    Do ng_c = 1,N_Global_tau_MALA
       Phase_st = Phase
       ! New configuration
       Call ham%Global_MALA_move_tau(lanes(1)%sigma, Flip_list, Flip_length,ntau )
       !Write(6,*)  "Calling global move",  m, Flip_list(1), nsigma(Flip_list(1),ntau)
       ! Order the list
       Call wrapgr_sort(Flip_length,Flip_list)
       Do Flip_count = 1, Flip_length
          Flip_value_st(Flip_count)  = lanes(1)%sigma%f( Flip_list(Flip_count), ntau  )
       Enddo
       !Write(6,*) "-----", Flip_length
       !Calculate forces with current nsigma
       Xmax = 0.d0
       do Flip_count = 1,Flip_length
          n = Flip_list(Flip_count)
          !Write(6,*)  "PlaceGR",  m, n-1,ntau
          Call Wrapgr_PlaceGR(lanes, GR,m, n, ntau)
          !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
          If ( Flip_count == 1 ) Call Save_mala_green(lanes(1), GR)
          forces_old(Flip_count)   = calculate_force(lanes(1)%sigma, n,ntau,GR)
          call ham%Ham_Langevin_HMC_S0_single (lanes(1)%sigma, force_0,n,ntau)
          forces_0_old(Flip_count) = force_0
          X = abs(dble(forces_old(Flip_count)))
          if (X > Xmax) Xmax = X
          X = abs(force_0)
          if (X > Xmax) Xmax = X
          m = n
       enddo
       delta_t_running_old = Delta_t_MALA_global_tau
       If (Xmax > Max_Force) delta_t_running_old = Max_Force*Delta_t_MALA_global_tau/Xmax

       call Control_MALA_Global_tau(lanes(1)%report%stats, Forces_old, forces_0_old, flip_length)

       do Flip_count = 1,Flip_length
          n = Flip_list(Flip_count)
          flip_value(Flip_count) = lanes(1)%sigma%f(n,ntau) - ( forces_0_old(flip_count) +  &
            &  real( Phase*forces_old(flip_count),kind(0.d0)) / Real(Phase,kind(0.d0)) ) * delta_t_running_old + &
            &  sqrt( 2.d0 * delta_t_running_old) * lanes(1)%rng%gaussian()
       enddo

       !Update Greens function
       S0_ratio = 1.d0
       Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
       do Flip_count = 1,Flip_length
          n = Flip_list(Flip_count)
          !Write(6,*)  "PlaceGR",  m, n-1,ntau
          Call Wrapgr_PlaceGR(lanes, GR,m, n-1, ntau)
          !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
          HS_Field(1) = lanes(1)%sigma%f(n,ntau)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, +1, .true.)
          nf = 1
          mode = "Intermediate"
          HS_new = Flip_value(Flip_count)
          S0_ratio = S0_ratio * ham%S0(lanes(1)%sigma, n,ntau,hs_new)
          Call Upgrade2(lanes, GR,n,ntau,PHASE, HS_new , &
                &        Prev_Ratiotot, S0_ratio, T0_Proposal_ratio, Acc, mode )
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
           m = n
        enddo
        phase = Phase * Prev_Ratiotot/sqrt(Prev_Ratiotot*conjg(Prev_Ratiotot))

       !Calculate forces with new nsigma
       Xmax = 0.d0
       do Flip_count = 1, Flip_length
          n = Flip_list(Flip_count)
          !Write(6,*)  "PlaceGR",  m, n-1,ntau
          Call Wrapgr_PlaceGR(lanes, GR,m, n, ntau)
          !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
          forces_new(Flip_count)   = calculate_force(lanes(1)%sigma, n,ntau,GR)
          call ham%Ham_Langevin_HMC_S0_single (lanes(1)%sigma, force_0,n,ntau)
          forces_0_new(Flip_count) = force_0
          X = abs(dble(forces_new(Flip_count)))
          if (X > Xmax) Xmax = X
          X = abs(force_0)
          if (X > Xmax) Xmax = X
          m = n
       enddo
       Delta_t_running_new = Delta_t_MALA_global_tau
       If (Xmax > Max_Force) Delta_t_running_new = Max_Force*Delta_t_MALA_global_tau/Xmax

       call Control_MALA_Global_tau(lanes(1)%report%stats, Forces_new, forces_0_new, flip_length)

       t0_proposal_ratio = 1.d0
       do Flip_count = 1, Flip_length
          n = Flip_list(Flip_count)
          t0_Proposal_ratio = t0_proposal_ratio * sqrt(delta_t_running_old/Delta_t_running_new) * exp(-0.25d0/Delta_t_running_new *  &
              & (Abs(Flip_value_st(Flip_count) - Flip_value(Flip_count) + Delta_t_running_new*(forces_0_new(Flip_count) + &
              & real( Phase*forces_new(Flip_count),kind(0.d0))    / Real(Phase,kind(0.d0)))     )**2 ) + 0.25d0/delta_t_running_old * &
              & (Abs(Flip_value(Flip_count) - Flip_value_st(Flip_count) + delta_t_running_old*(forces_0_old(Flip_count) + &
              & real( phase_st*forces_old(Flip_count),kind(0.d0)) / Real(phase_st,kind(0.d0)))  )**2 ) )
       enddo
      
       weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase_st * Prev_Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )

       ranf_val = lanes(1)%rng%uniform()
       if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_MALA_GTAU, weight, ranf_val,lanes(1)%rng%position())
       if (weight > ranf_val) then
          acc = .true.
       else
          acc = .false.
          Gr = lanes(1)%updates%Gr_st
          phase = phase_st
          m = Flip_list(1)
          Do Flip_count = 1, Flip_length
             lanes(1)%sigma%f( Flip_list(Flip_count), ntau  ) = Flip_value_st(Flip_count)
          Enddo
       endif
#ifdef ALF_TRACE_UPDATES
       Call Trace_update_write(lanes(1)%report, MOVE_MALA_GTAU, ntau, 0, Prev_Ratiotot, weight, ranf_val, acc, phase)
#endif

       Call Control_upgrade(lanes(1)%report%stats, acc)
       Call Control_upgrade_eff(lanes(1)%report%stats, acc)

    Enddo
    
    Deallocate ( Flip_list, Flip_value, Flip_value_st )
    

  end Subroutine Wrapgr_Langevin_update

!----------------------------------------------------------------------------
  subroutine Wrapgr_sort_value(Flip_length,Flip_list,Flip_value)

    ! Arguments
    Integer, INTENT(IN) :: Flip_length
    Integer, INTENT(INOUT), allocatable :: Flip_list(:)
    Complex   (Kind=Kind(0.d0)), INTENT(INOUT), allocatable :: Flip_value(:)
    
    ! Local
    integer :: swaps            ! number of swaps made in one pass
    integer :: nc               ! loop variable
    integer :: temp             ! temporary holder for making swap
    Complex (Kind=Kind(0.d0))      :: X

    
    if ( Flip_length == 1 ) return 
    
    !Write(6,*) 'Before sort'
    !DO nc = 1,Flip_length
    !   Write(6,*) Flip_list(nc),  Flip_value(nc)
    !Enddo

    do 
       swaps      = 0           ! Initially, we've made no swaps
       do nc = 1, (Flip_length - 1)
          if ( Flip_list(nc)  >  Flip_list(nc+1) ) then
             temp              = Flip_list(nc  ) 
             Flip_list(nc)     = Flip_list(nc+1) 
             Flip_list(nc+1)   = temp
             X                   = Flip_value(nc   ) 
             Flip_value(nc)    = Flip_value(nc+1 ) 
             Flip_value(nc+1)  = X
             swaps             = swaps + 1
          end if
       end do
       if ( swaps == 0 ) exit ! do count swaps
    end do
    
    !Write(6,*) 'After sort'
    !DO nc = 1,Flip_length
    !   Write(6,*) Flip_list(nc),  Flip_value(nc)
    !Enddo
    
  end subroutine Wrapgr_sort_value

!----------------------------------------------------------------------------
  subroutine Wrapgr_sort_langevin(Flip_length,Flip_list)

    ! Arguments
    Integer, INTENT(INOUT) :: Flip_length
    Integer, INTENT(INOUT), allocatable :: Flip_list(:)
    
    ! Local
    integer :: swaps            ! number of swaps made in one pass
    integer :: nc               ! loop variable
    integer :: temp             ! temporary holder for making swap
    integer :: length

    !Check if all fields are continuous and remove non-continuous fields from flip_list
    length = 0
    do nc = 1, Flip_length
       if (Op_V(flip_list(nc),1)%type == 3) then
          length = length + 1
          flip_list(length) = flip_list(nc)
       endif
    enddo
    flip_length = length
    
    if ( Flip_length == 1 ) return
    
    !Write(6,*) 'Before sort'
    !DO nc = 1,Flip_length
    !   Write(6,*) Flip_list(nc)
    !Enddo

    do
       swaps      = 0           ! Initially, we've made no swaps
       do nc = 1, (Flip_length - 1)
          if ( Flip_list(nc)  >  Flip_list(nc+1) ) then
             temp              = Flip_list(nc  )
             Flip_list(nc)     = Flip_list(nc+1)
             Flip_list(nc+1)   = temp
             swaps             = swaps + 1
          end if
       end do
       if ( swaps == 0 ) exit ! do count swaps
    end do
    
    !Write(6,*) 'After sort'
    !DO nc = 1,Flip_length
    !   Write(6,*) Flip_list(nc)
    !Enddo
    
  end subroutine Wrapgr_sort_langevin
  
!----------------------------------------------------------------------------
  

end Module Wrapgr_mod
