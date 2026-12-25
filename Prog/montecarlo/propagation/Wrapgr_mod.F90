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


  Use Hamiltonian_main, only: ham, Ndim, N_FL, Op_V
  Use Control, only: Control_upgrade, Control_upgrade_eff, Control_MALA_sequential, &
       &             Control_MALA_Global_tau
  Use replay_mod, only: replay_mode, Replay_decision, REPLAY_MALA_SEQ, REPLAY_MALA_GTAU
#ifdef ALF_TRACE_UPDATES
  Use Trace_updates_mod, only: Trace_update_write, MOVE_MALA_SEQ, MOVE_MALA_GTAU
#endif
  Use accelerate_mod, only: Local_wrap, Local_flush, LOCAL_FLUSH_NOW, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT
  Use visit_mod, only: proposal_t
  use upgrade_mod, only: Upgrade2
  use accel_coverage_mod, only: Coverage_untraced
  use Langevin_HMC_mod, only: Calculate_Force
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC

  Implicit none

  private :: Save_mala_green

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

  !--------------------------------------------------------------------
  !> @brief
  !> The visit of a sequential MALA vertex (continuous field) n on slice nt, for one walker: wrap, Langevin proposal from
  !> the force, update, Metropolis decision with the forces of both ends, wrap.
  !> @details
  !> The move needs the explicit G. dir = +1 and -1 take the force at another place: on the way up from a copy of G wrapped by
  !> the vertex, on the way down before the vertex is taken out.
  !> Max_Force bounds the step: Delta_t is scaled down for a larger force.
  !--------------------------------------------------------------------
  Subroutine Wrapgr_MALA_visit(lanes, GR, n, nt, dir, Phase, Delta_t_MALA, Max_Force)
    Use field_state_mod, only: field_view_t
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Integer, intent(in) :: n, nt, dir
    COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
    Real    (Kind=Kind(0.d0)), intent(in) :: Delta_t_MALA, Max_Force

    Complex (Kind=Kind(0.d0)) :: HS_Field(1), HS_New, Phase1(1)
    Complex (Kind=Kind(0.d0)) :: force_old, force_new, phase_st, nsigma_st, Prev_Ratiotot
    Real    (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio, T0_draw
    real    (kind=kind(0.d0)) :: force_0_old, force_0_new, weight, ranf_val
    real    (kind=kind(0.d0)) :: delta_t_running_old, Xmax, Delta_t_running_new
    Logical :: Acc
    Type(proposal_t) :: prop

    Call Coverage_untraced('sequential_MALA', 521)
    Call prop%alloc(1)
    nsigma_st = lanes(1)%sigma%f(n,nt)
    phase_st = Phase
    HS_Field(1) = nsigma_st
    if (dir == 1) then
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, nt, HS_Field, 1, +1, .true.)
       Call Save_mala_green(lanes(1), GR)
       Call Local_wrap(lanes, lanes(1)%updates%Gr_st, Ndim, N_FL, 1, n, nt, HS_Field, 2, +1, .true.)
       force_old = calculate_force(lanes(1)%sigma, n,nt,lanes(1)%updates%Gr_st)
    else
       call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_FLUSH_NOW)
       force_old = calculate_force(lanes(1)%sigma, n,nt,GR)
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, nt, HS_Field, 2, -1, .true.)
       Call Save_mala_green(lanes(1), GR)
    endif
    Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_old,n, nt)
    call Control_MALA_sequential(lanes(1)%report%stats, force_old, force_0_old)
    Xmax = abs(dble(force_old))
    if (abs(force_0_old) > Xmax) Xmax = abs(force_0_old)
    delta_t_running_old = Delta_t_MALA
    if (Xmax > Max_Force) delta_t_running_old = Max_Force*Delta_t_MALA/Xmax
    HS_New =  lanes(1)%sigma%f(n,nt)  -  ( force_0_old +  &
         &  real( Phase*force_old,kind(0.d0)) / Real(Phase,kind(0.d0)) ) * delta_t_running_old + &
         &  sqrt( 2.d0 * delta_t_running_old) * lanes(1)%rng%gaussian()
    S0_ratio = ham%S0(lanes(1)%sigma, n,nt, Hs_New )
    T0_draw = lanes(1)%rng%uniform()     ! the number of the proposal, as for every vertex; this proposal is always made

    prop%hs_new(1) = HS_New
    prop%s0(1) = S0_ratio
    prop%t0(1) = 1.d0
    Phase1(1) = Phase
    Call Upgrade2(lanes, GR, 1, n, nt, Phase1, prop, final=.false., explicit_g=.true.)
    Phase = Phase1(1)      ! unchanged; see the note at the same place in Wrapgr_Langevin_update
    Prev_Ratiotot = prop%prev(1)
    Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, nt, HS_Field, 2, +1, .true.)

    phase = Phase * Prev_Ratiotot/sqrt(Prev_Ratiotot*conjg(Prev_Ratiotot))
    Call ham%Ham_Langevin_HMC_S0_single(lanes(1)%sigma,  force_0_new,n,nt)
    force_new = calculate_force(lanes(1)%sigma, n,nt,GR)
    call Control_MALA_sequential(lanes(1)%report%stats, force_new, force_0_new)
    Xmax = abs(dble(force_new))
    if (abs(force_0_new) > Xmax) Xmax = abs(force_0_new)
    Delta_t_running_new = Delta_t_MALA
    if (Xmax > Max_Force) Delta_t_running_new = Max_Force*Delta_t_MALA/Xmax

    t0_Proposal_ratio = sqrt(delta_t_running_old/Delta_t_running_new) * exp(-0.25d0/Delta_t_running_new * (Abs(nsigma_st - hs_new + &
         & Delta_t_running_new*(force_0_new +  real( Phase*force_new,kind(0.d0)) / Real(Phase,kind(0.d0))) )**2) + 0.25d0/delta_t_running_old * ( &
         & Abs(hs_new - nsigma_st + delta_t_running_old*(force_0_old + real( phase_st*force_old,kind(0.d0)) / Real(phase_st,kind(0.d0)))  )**2 ) )

    weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase_st * Prev_Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )

    ranf_val = lanes(1)%rng%uniform()
    if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_MALA_SEQ, weight, ranf_val,lanes(1)%rng%position())
    if (weight > ranf_val) then
       acc = .true.
       if (dir == -1) Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, nt, HS_Field, 2, -1, .true.)
    else
       acc = .false.
       lanes(1)%sigma%f(n,nt) = nsigma_st
       Gr = lanes(1)%updates%Gr_st
       phase = phase_st
    endif
#ifdef ALF_TRACE_UPDATES
    Call Trace_update_write(lanes(1)%report, MOVE_MALA_SEQ, nt, n, Prev_Ratiotot, weight, ranf_val, acc, phase)
#endif

    Call Control_upgrade(lanes(1)%report%stats, acc)
    Call Control_upgrade_eff(lanes(1)%report%stats, acc)

    if (dir == -1) then
       ! The field has changed after the update
       HS_Field(1) = lanes(1)%sigma%f(n,nt)
       Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, nt, HS_Field, 1, -1, .true.)
    endif
  End Subroutine Wrapgr_MALA_visit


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
!> Note that m,m1 in [0,n]. Every walker of lanes goes from m to m1, each with its own fields.
!--------------------------------------------------------------------
    
    Implicit none

    !Arguments
    Type(field_view_t), intent(in) :: lanes(:)
    COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
    Integer, INTENT(IN) :: m,m1, ntau

    !Local 
    Integer :: n, w, nw
    Complex (Kind=Kind(0.d0)) :: HS_Field(size(lanes))

    If (m == m1) return
    nw = size(lanes)
    if  ( m1 > m  ) then
       Do n = m+1,m1
          Call Take_fields()
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, ntau, HS_Field, 1, +1, .true.)
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, ntau, HS_Field, 2, +1, .true.)
       Enddo
    else
       Do n =  m, m1+1 ,-1 
          Call Take_fields()
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, ntau, HS_Field, 2, -1, .true.)
          Call Local_wrap(lanes, GR, Ndim, N_FL, nw, n, ntau, HS_Field, 1, -1, .true.)
       enddo
    endif

  contains
    Subroutine Take_fields()
      Do w = 1, nw
         HS_Field(w) = lanes(w)%sigma%f(n,ntau)
      Enddo
    End Subroutine Take_fields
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
    Integer                   :: n, Flip_length, ng_c, Flip_count
    Real    (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio
    COMPLEX (Kind=Kind(0.d0)) :: HS_Field(1)
    Logical                   :: Acc
    Integer,      allocatable :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Flip_value(:), Flip_value_st(:)
    Type(proposal_t)          :: prop
    Complex (Kind=Kind(0.d0)) :: Phase1(1)

    Call prop%alloc(1)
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
          prop%prev(1) = cmplx(1.d0,0.d0,kind(0.d0))
          prop%s0(1) = S0_ratio
          prop%t0(1) = T0_Proposal_ratio
          Phase1(1) = PHASE
          !Write(6,*) "-----", Flip_length
          do Flip_count = 1,Flip_length
             n = Flip_list(Flip_count)
             !Write(6,*)  "PlaceGR",  m, n-1,ntau
             Call Wrapgr_PlaceGR(lanes, GR,m, n-1, ntau)
             !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
             If ( Flip_count == 1 .and. Flip_length > 1 ) call Local_flush(lanes, GR, Ndim, N_FL, 1, LOCAL_G_SAVE)
             HS_Field(1) = lanes(1)%sigma%f(n,ntau)
             Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, +1, .true.)
             ! the last field of the list decides the whole move
             prop%hs_new(1) = Flip_value(Flip_count)
             Call Upgrade2(lanes, GR, 1, n, ntau, Phase1, prop, final=(Flip_count == Flip_length), explicit_g=.true.)
             Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
             m = n
          enddo
          Acc = prop%accept(1)
          PHASE = Phase1(1)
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
    Integer                   :: n, Flip_length, ng_c, Flip_count
    Real    (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio, force_0
    COMPLEX (Kind=Kind(0.d0)) :: Prev_Ratiotot, HS_Field(1), Phase_st, Phase1(1)
    Logical                   :: Acc
    Type(proposal_t)          :: prop
    Integer,      allocatable :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Flip_value(:), Flip_value_st(:), forces_old(:), forces_new(:)
    Real    (Kind=Kind(0.d0)) :: weight, ranf_val
    real    (kind=kind(0.d0)), allocatable :: Forces_0_old(:), Forces_0_new(:)
    Real    (Kind=Kind(0.d0)) :: X, Xmax, delta_t_running_old, Delta_t_running_new

    Call prop%alloc(1)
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
       prop%prev(1) = cmplx(1.d0,0.d0,kind(0.d0))
       Phase1(1) = Phase
       do Flip_count = 1,Flip_length
          n = Flip_list(Flip_count)
          !Write(6,*)  "PlaceGR",  m, n-1,ntau
          Call Wrapgr_PlaceGR(lanes, GR,m, n-1, ntau)
          !Write(6,*)  "Back from PlaceGR",  m, n-1,ntau
          HS_Field(1) = lanes(1)%sigma%f(n,ntau)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 1, +1, .true.)
          prop%hs_new(1) = Flip_value(Flip_count)
          S0_ratio = S0_ratio * ham%S0(lanes(1)%sigma, n,ntau,prop%hs_new(1))
          Call Upgrade2(lanes, GR, 1, n, ntau, Phase1, prop, final=.false., explicit_g=.true.)
          Call Local_wrap(lanes, GR, Ndim, N_FL, 1, n, ntau, HS_Field, 2, +1, .true.)
           m = n
        enddo
        ! Unchanged by a step that is not final. Taken from the call all the same: if the compiler knows that Phase is still
        ! Phase_st, it shares their products and the last bits of a production build change.
        Phase = Phase1(1)
        Prev_Ratiotot = prop%prev(1)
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
