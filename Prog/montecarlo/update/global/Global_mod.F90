!  Copyright (C) 2016 - 2022 The ALF project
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
!> Handles global updates (the tempering exchange is in tempering_mod)
!
!--------------------------------------------------------------------

Module Global_mod
  Use linalg_mod, only: la_zgemm, la_zgetrf

      Use runtime_error_mod, only: Terminate_on_error, ERROR_GLOBAL_UPDATES, Is_finite
      Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Ltrot, Op_V, &
           &                      Projector, WF_L, WF_R, reconstruction_needed, LOG_T0_REJECTED
      Use MyMats, only: DET_C_PHASE, DET_C_LU
      Use field_state_mod, only: field_view_t
      Use slot_forces_mod, only: stack_t, Stack_det, Stack_rebuild
      Use weight_phase_mod, only: Assemble_phase
      Use Control, only: Control_upgrade_Glob, Control_PrecisionP_Glob
      Use accel_coverage_mod, only: Coverage_untraced
      Use Fields_mod, only: Fields
      Use walker_report_mod, only: walker_report_t
      Use Random_Wrap, only: legacy_rng_t
      Use replay_mod, only: REPLAY_GLOBAL
      Use move_decision_mod, only: Decide_move
#ifdef ALF_TRACE_UPDATES
      Use Trace_updates_mod, only: Trace_update_write, MOVE_GLOBAL
#endif
      use iso_fortran_env, only: output_unit, error_unit

      Implicit none


    Contains


!--------------------------------------------------------------------
!> @author
!> The ALF Project contributors
!>
!> @brief
!> Carries out N_global global updates as defeined in the Global_move routine of the Hamiltonian module
!>
!> @details
!> On entry and on exit the left storage is full, the Green function is on time slice 0 and the phase is set.
!> The same holds on exit but with updated quantities.
!>
!> @param[inout] Phase  Complex
!> \verbatim
!>  Is updated upon acceptance
!> \endverbatim
!> @param[inout] udvl, udvr Class(UDV_State)
!> \verbatim
!>  On entry udvl contains the last udv decomposition such that G=(1 + VL*DL*UL^{dag})^{-1}
!>  udvr  is used as working space
!> \endverbatim
!> @param[inout] GR Complex
!> \verbatim
!>  Green function. Is updated upon acceptance.
!> \endverbatim
!> @param[inout] udvst Class(UDV_State)
!> \verbatim
!>  Storage. Is updated with left propagation upon acceptance
!> \endverbatim
!> @param[in] Stab_nt Integer
!> \verbatim
!>  List of time slices for stabilization.
!> \endverbatim
!> @param[in] N_Global Integer
!> \verbatim
!>  Number of global moves that will be caried out
!> \endverbatim
!>
!--------------------------------------------------------------------
      Subroutine Global_Updates(lane, stack, Phase, GR, N_Global)
        Implicit none

        Type(field_view_t), intent(in) :: lane
        Type(stack_t), intent(inout) :: stack
        COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, INTENT(IN) :: N_Global

        Integer :: N, NC
        Real    (Kind=Kind(0.d0)) :: log_T0_Proposal_ratio, Weight, ranf_val, size_clust
        Complex (Kind=Kind(0.d0)) :: Z, Ratiotot, Phase_old, Phase_new, Ratio(2)
        Complex (Kind=Kind(0.d0)), allocatable :: Phase_Det_new(:), Phase_Det_old(:)
        Real    (Kind=Kind(0.d0)), allocatable :: Det_vec_old(:,:), Det_vec_new(:,:)
        Type   (Fields)   :: nsigma_old
        Complex (Kind=Kind(0.d0)) :: Phase_array(N_Fl)
        Logical :: TOGGLE

        Call Coverage_untraced('global_moves', 465)
        Associate (nsigma => lane%sigma, rng => lane%rng, report => lane%report)
        Call nsigma_old%make_like(nsigma)
        Allocate ( Det_vec_old(NDIM,N_FL_eff), Det_vec_new(NDIM,N_FL_eff) )
        Allocate ( Phase_Det_new(N_FL_eff), Phase_Det_old(N_FL_eff) )

        ! The left stack is that of the present fields: weight of the old configuration
        Call Stack_det(lane, stack, .false., Phase_det_old, Det_Vec_old)
        Call Det_phase(nsigma, Phase_det_old, Phase_old)

        !> Store old configuration
        nsigma_old%f = nsigma%f
        TOGGLE = .false.
        NC = 0
        Do n = 1,N_Global
           !> Draw a new spin configuration. This is provided by the user in the Hamiltonian module
           !> Note that nsigma is a variable in the module Hamiltonian
           Call ham%Global_move_log_T0(nsigma, rng, log_T0_Proposal_ratio,nsigma_old,size_clust)
           if (log_T0_Proposal_ratio > LOG_T0_REJECTED) then
              NC = NC + 1
              !> Compute the new Green function
              Call Stack_det(lane, stack, .true., Phase_det_new, Det_Vec_new)
              Call Det_phase(nsigma, Phase_det_new, Phase_new)

              Ratiotot = Compute_Ratio_Global(nsigma, Phase_Det_old, Phase_Det_new, &
                   &                          Det_vec_old, Det_vec_new, nsigma_old, log_T0_Proposal_ratio, Ratio)
              if (Predicted_phase(Phase_old, Ratiotot, Ratio, Z)) Call Control_PrecisionP_Glob(report%stats, Z,Phase_new)

              ranf_val = rng%uniform()
              call Decide_move(report, REPLAY_GLOBAL, rng%position(), Phase_old, Ratiotot, 1.d0, 1.d0, ranf_val, Weight, TOGGLE)
              if ( TOGGLE )  Then
                 Phase_old     = Phase_new
                 Phase_det_old = Phase_det_new
                 nsigma_old%f    = nsigma%f
                 Det_vec_old     = Det_vec_new
              else
                 nsigma%f = nsigma_old%f
              endif
#ifdef ALF_TRACE_UPDATES
              Call Trace_update_write(report, MOVE_GLOBAL, 0, 0, Ratiotot, Weight, ranf_val, TOGGLE, Phase_old)
#endif
              Call Control_upgrade_Glob(report%stats, TOGGLE,size_clust)
           else
              nsigma%f = nsigma_old%f
           endif
        Enddo

        If (NC > 0 ) then
           ! after an accepted last move the left stack is that of the fields already
           Call Stack_rebuild(lane, stack, GR, TOGGLE, Phase_array)
           Call Assemble_phase(nsigma, Phase_array, Phase)
        endif

        call nsigma_old%clear
        End associate

      End Subroutine Global_Updates

      !> @brief The phase of a configuration from the phases of its determinants.
      Subroutine Det_phase(sigma, phase_det, phase)
        Type(Fields), intent(in) :: sigma
        Complex (Kind=Kind(0.d0)), intent(in) :: phase_det(:)
        Complex (Kind=Kind(0.d0)), intent(out) :: phase
        Complex (Kind=Kind(0.d0)) :: phase_array(N_FL)
        Integer :: nf_eff
        phase_array = cmplx(1.d0,0.d0,kind=kind(0.d0))
        Do nf_eff = 1,N_Fl_eff
           phase_array(Calc_Fl_map(nf_eff)) = phase_det(nf_eff)
        Enddo
        Call Assemble_phase(sigma, phase_array, phase)
      End Subroutine Det_phase


!--------------------------------------------------------------------
!> @author
!> The ALF Project contributors
!>
!> @brief
!> This fucntion computes ratio of weights for global moves
!>
!> @details
!> \verbatim
!>  Ratio_Global = T0(nsigma--> nsigma_old) W(nsigma)/T0(nsigma_old--> nsigma) W(nsigma_old) =
!>                 T0_Proposal_ratio   W(nsigma)/  W(nsigma_old)
!>  On entry the old and new fermion determinants read: Phase_det*e^{ \sum_{n=1}^{ndim} Det_vec(n) }
!>  as obtained from the Compute_Fermion_det routine.
!>  On exit Ratio_Global = Ratio(1)*exp(Ratio(2))
!> \endverbatim
!>
!> @param[in]  Phase_det_new  Complex, Dimension(N_FL)
!> @param[in]  Phase_det_old  Complex, Dimension(N_FL)
!> @param[in]  Det_vec_new  Real, Dimension(:,N_FL)
!> @param[in]  Det_vec_old  Real, Dimension(:,N_FL)
!> @param[in]  log_T0_proposal_ratio   Real
!> \verbatim
!>  log_T0_proposal_ratio = log(T0_Proposal_ratio) for numerical stability
!> \endverbatim
!> @param[in]  nsigma_old Type(Fields)
!> \verbatim
!>  Old configuration. The argument nsigma holds the walker's proposed configuration.
!> \endverbatim
!--------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) Function Compute_Ratio_Global(nsigma, Phase_Det_old, Phase_Det_new, &
           &                    Det_vec_old, Det_vec_new, nsigma_old, log_T0_Proposal_ratio,Ratio)
        Use Fields_mod, only: Fields


        Implicit none

        ! Arguments
        Type(Fields), intent(in) :: nsigma
        Complex (Kind=Kind(0.d0)), allocatable, INTENT(IN) :: Phase_Det_old(:), Phase_Det_new(:)
        REAL    (Kind=Kind(0.d0)), allocatable, INTENT(IN) :: Det_vec_old(:,:), Det_vec_new(:,:)
        Real    (Kind=Kind(0.d0)),    INTENT(IN)  :: log_T0_proposal_ratio
        Type    (Fields),             INTENT(IN)  :: nsigma_old
        Complex (Kind=Kind(0.d0)),    INTENT(out) :: Ratio(2)

        ! Local
        Integer  :: Nf, i, nt, nf_eff
        Complex (Kind=Kind(0.d0)) :: Z, Ratio_1_array(N_FL), Ratio_2_array(N_FL), g_loc
        Real    (Kind=Kind(0.d0)) :: X, log_delta

        Ratio = cmplx(0.d0,0.d0,kind(0.d0))
        Ratio_2_array = 0.d0
        !X = 1.d0
        Do nf_eff = 1,N_Fl_eff
           nf=Calc_Fl_map(nf_eff)
           DO I = 1,Ndim
              !X= X*real(Det_vec_new(I,nf),kind(0.d0)) / Real(Det_vec_old(I,nf),kind(0.d0) )
              Ratio_2_array(nf) = Ratio_2_array(nf) +  Det_vec_new(I,nf_eff) - Det_vec_old(I,nf_eff)
           enddo
           !Z = Z**N_SUN
           Ratio_2_array(nf) = real(N_SUN,kind(0.d0))*Ratio_2_array(nf)
        enddo
        !Z = cmplx(X,0.d0,kind(0.d0))
        Ratio_1_array = cmplx(1.d0,0.d0,kind(0.d0))
        Do nf_eff = 1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           !Z = Z*Phase_Det_new(nf)/Phase_Det_old(nf)
           Ratio_1_array(nf) = Ratio_1_array(nf) *  Phase_Det_new(nf_eff)/Phase_Det_old(nf_eff)
           !Z = Z**N_SUN
           Ratio_1_array(nf) = Ratio_1_array(nf)**N_SUN
        enddo

        Ratio(1)=1.d0
        Do I = 1,Size(Op_V,1)
           X = 0.d0
           Do nt = 1,Ltrot
              !Z = Z * cmplx( Gaml(nsigma(i,nt),2)/Gaml(nsigma_old(i,nt),2),0.d0,kind(0.d0) )
              Ratio(1) = Ratio(1) * cmplx( nsigma%Gama(i,nt)/nsigma_old%Gama(i,nt),0.d0,kind(0.d0) ) !You could put this in Ratio_2
              !X = X + nsigma%Phi(i,nt) - nsigma_old%Phi(i,nt)
              Do nf_eff = 1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 Z =  nsigma%Phi(i,nt) - nsigma_old%Phi(i,nt)
                 g_loc = Op_V(i,nf)%g
                 if ( Op_V(i,nf)%get_g_t_alloc()) g_loc = Op_V(i,nf)%g_t(nt)
                 !Z = Z * exp(cmplx( X*Real(N_SUN,Kind(0.d0)), 0.d0,kind(0.d0)) * Op_V(i,nf)%g * Op_V(i,nf)%alpha )
                 Ratio_1_array(nf) = Ratio_1_array(nf) * exp(Z*cmplx( Real(N_SUN,Kind(0.d0)), 0.d0,kind(0.d0)) * g_loc * Op_V(i,nf)%alpha )
              Enddo
           Enddo
        Enddo
        if (reconstruction_needed) then
            call ham%weight_reconstruction(nsigma, Ratio_1_array)
            call ham%weight_reconstruction(nsigma, Ratio_2_array)
        endif
        Ratio(1)=Ratio(1)*product(Ratio_1_array)
        !Z =  Z * cmplx( ham%Delta_S0_global(Nsigma_old),0.d0,kind(0.d0) )
        !Z =  Z * cmplx( T0_Proposal_ratio, 0.d0,kind(0.d0))
        Ratio(2) = sum(Ratio_2_array)
        log_delta = ham%Get_Delta_S0_global(nsigma, Nsigma_old)
        if (log_T0_Proposal_ratio == LOG_T0_REJECTED) then
           ! This if-statement catches 'old' global moves with T0_Proposal_ratio <= 0 like due to double overflow.
           ! In practice, this should never happen once the new Global_move_log_T0 subroutine is overwriten
           ! within the model specific Hamiltonian module by the use, following earlier warnings.
           Ratio(1) = 0.d0
           Ratio(2) = 0.d0
           Compute_Ratio_Global = cmplx(0.d0,0.d0,kind(0.d0))
           return
        end if
        Ratio(2) = Ratio(2) + log_delta + log_T0_Proposal_ratio

        Compute_Ratio_Global = Ratio(1)*exp(Ratio(2))


      end Function Compute_Ratio_Global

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

!--------------------------------------------------------------------
!> @author
!>
!> @brief
!> Computes the fermion determinant from scratch or from the storage.
!>
!> @details
!> \verbatim
!> Finite temperature: If the storage is full then computes 
!>                     det( 1 +  VL*DL*UL^{dag} )= Phase_det*e^{ \sum_{n=1}^{ndim} Det_vec(n)}
!>                     Note that  Udvl%U = UL, Udvl%D = DL and  Udvl%V = VL^{dag}
!>                     If storage is empty one first computes  Udvl and in doing so fills up the storage.
!> Zero temperature:   If storage is full then computes  det \Psi_L U(\theta_tot,0) \Psi_R  =  Phase_det*e^{ \sum_{n=1}^{N_part} Det_vec(n) }
!>                     For the projective code the required scales which one can throw away for the Green function are in udvst.
!>                     If the storage is not full, then things will be computed from scratch and intermediate results will be stored in udvst.
!> \endverbatim
!>
!> @param[inout] udvl, udvr Class(UDV_State)
!> \verbatim
!>  If storage=Full  : On entry and exit udvl contains the last udv decomposition such that G=(1 + VL*DL*UL^{dag})^{-1}
!>  If storage=Empty : On exit udv1 will contain the last udv decomposition such that G=(1 + VL*DL*UL^{dag})^{-1}
!> \endverbatim
!> @param[out] Phase_det  Complex, Dimension(N_FL)
!> \verbatim
!>  The phase, per flavor
!> \endverbatim
!> @param[out] Det_vec  Real, Dimension(:,N_FL)
!> @param[in] Stab_nt  Integer, Dimension(:)
!> \verbatim
!>  List of time slices for stabilization.
!> \endverbatim
!> @param[in] Storage Character
!> \verbatim
!>  storage = "Full".  Compute the fermion det  with the use of the storage.
!>  storage = "Empty". Compute the fermion det from scratch and  in doing so, fill the storage.
!> \endverbatim
!>
!--------------------------------------------------------------------
      Subroutine Stack_det_host(lane, stack, rebuild, Phase_det, Det_Vec)
        Use UDV_Wrap_mod, only: UDV_WRAP
        Use UDV_State_mod, only: UDV_State
        Use stack_rebuild_mod, only: Rebuild_left
        Implicit none

        Type(field_view_t), intent(in) :: lane
        Type(stack_t), intent(inout) :: stack
        Logical, intent(in) :: rebuild
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase_det(:)
        REAL    (Kind=Kind(0.d0)), intent(inout) :: Det_Vec(:,:)

        Integer ::  N_size, NCON, I,  J, N_part, info, NSTM, N, nf, nst, nt, nt1, nf_eff
        Integer, allocatable :: ipiv(:)
        COMPLEX (Kind=Kind(0.d0)) :: alpha,beta, Z, Z1
        TYPE(UDV_State) :: udvlocal
        COMPLEX (Kind=Kind(0.d0)), Dimension(:,:), Allocatable ::  TP!, U, V
        COMPLEX (Kind=Kind(0.d0)), Dimension(:), Allocatable :: D

        !! TODO adapt to flavor symmetry

        associate (udvl => stack%udvl, udvst => stack%udvst)
        if(udvl(1)%side .ne. "L" .and. udvl(1)%side .ne. "l" ) then
           write(error_unit,*) "Stack_det_host: calling wrong decompose"
           CALL Terminate_on_error(ERROR_GLOBAL_UPDATES,__FILE__,__LINE__)
        endif

        NSTM = Size(udvst, 1)
        If (rebuild) Call Rebuild_left(lane, stack)

        if (Projector) then
           N_part=udvst(1,1)%N_part
           N_size=udvl(1)%ndim
           Det_vec = 0.d0
           Allocate (TP(N_part,N_part), ipiv(N_part))
           do nf_eff=1,N_FL_eff
              nf=Calc_Fl_map(nf_eff)
              N_part=udvst(1,nf_eff)%N_part
              do i=1,NSTM-1
                 do n=1,N_part
#if !defined(STABLOG)
                    Det_Vec(n,nf_eff)=Det_Vec(n,nf_eff)+log(dble(udvst(i,nf_eff)%D(n)))
#else
                    Det_Vec(n,nf_eff)=Det_Vec(n,nf_eff)+udvst(i,nf_eff)%L(n)
#endif
                 enddo
              enddo
              do n=1,N_part
#if !defined(STABLOG)
                 Det_Vec(n,nf_eff)=Det_Vec(n,nf_eff)+log(dble(udvl(nf_eff)%D(n)))
#else
                 Det_Vec(n,nf_eff)=Det_Vec(n,nf_eff)+udvl(nf_eff)%L(n)
#endif
              enddo
              alpha=1.d0
              beta=0.d0
              CALL la_zgemm('C','N',N_part,N_part,N_size,alpha,udvl(nf_eff)%U,N_size,WF_R(nf)%P,N_size,beta,TP,N_part)
              ! ZGETRF computes an LU factorization of a general M-by-N matrix A
              ! using partial pivoting with row interchanges.
              call la_zgetrf(N_part, N_part, TP, N_part, ipiv, info)
              Z=1.d0
              Do J=1,N_part
                 if (ipiv(J).ne.J) then
                    Z = -Z
                 endif
                 Z =  Z * TP(J,J)
              enddo
              Phase_det(nf_eff) = Z/abs(Z)
              Det_vec(1,nf_eff) = Det_vec(1,nf_eff)+log(abs(Z))
           enddo
           Deallocate(TP,ipiv)
           return
        endif

        !    N_size = SIZE(DL,1)
        N_size = udvl(1)%ndim
        NCON  = 0
        alpha = cmplx(1.d0,0.d0,kind(0.d0))
        beta  = cmplx(0.d0,0.d0,kind(0.d0))
        Allocate (TP(N_Size,N_Size),D(N_size))
        CALL udvlocal%alloc(N_size)
        Do nf_eff = 1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           TP = udvl(nf_eff)%U !udvl stores U^dag instead of U !CT(udvl%U)
#if !defined(STABLOG)
#if !defined(STAB3)
           DO J = 1,N_size
              TP(:,J) = TP(:,J) +  udvl(nf_eff)%V(:,J)*udvl(nf_eff)%D(J)
           ENDDO
#else
           DO J = 1,N_size
              if ( dble(udvl(nf_eff)%D(J)) <= 1.d0 ) then
                 TP(:,J) = TP(:,J) +  udvl(nf_eff)%V(:,J)*udvl(nf_eff)%D(J)
              else
                 TP(:,J) = TP(:,J)/udvl(nf_eff)%D(J) +  udvl(nf_eff)%V(:,J)
              endif
           ENDDO
#endif
#else
           DO J = 1,N_size
              if ( udvl(nf_eff)%L(J) <= 0.d0 ) then
                 TP(:,J) = TP(:,J) +  udvl(nf_eff)%V(:,J)*cmplx(exp(udvl(nf_eff)%L(J)),0.d0,kind(0.d0))
              else
                 TP(:,J) = TP(:,J)*cmplx(exp(-udvl(nf_eff)%L(J)),0.d0,kind(0.d0)) +  udvl(nf_eff)%V(:,J)
              endif
           ENDDO
#endif

           !Call  UDV_WRAP_Pivot(TP,udvlocal%U, D, udvlocal%V, NCON,N_size,N_Size)
           Call  UDV_WRAP(TP,udvlocal%U, D, udvlocal%V, NCON )
           ! |det V| = |det TP| = 1: underflow-safe products for large N (KNOWN_ISSUES.md)
           Z  = DET_C_PHASE(udvlocal%V, N_size) ! Det destroys its argument
           !         Call MMULT(TP, udvl%U, udvlocal%U)
           CALL la_zgemm('C', 'N', N_size, N_size, N_size, alpha, udvl(nf_eff)%U, N_size, udvlocal%U, N_size, beta, TP, N_size)
           Z1 = DET_C_PHASE(TP, N_size)
           Phase_det(nf_eff)   = Z*Z1/ABS(Z*Z1)
#if !defined(STABLOG)
#if !defined(STAB3)
           Det_vec(:,nf_eff) = log(real(D(:)))
           Det_vec(1,nf_eff) = log(real(D(1))) + log(ABS(Z*Z1))
#else
           Det_vec(1,nf_eff) = log(real(D(1))*ABS(Z*Z1))
           if (dble(udvl(nf_eff)%D(1)) > 1.d0) Det_vec(1,nf_eff)=Det_Vec(1,nf_eff)+log(dble(udvl(nf_eff)%D(1)))
           Do J=2,Ndim
              if (dble(udvl(nf_eff)%D(J))<=1.d0) then
                 Det_vec(J,nf_eff) = log(real(D(J)))
              else
                 Det_vec(J,nf_eff) = log(real(D(J)))+log(dble(udvl(nf_eff)%D(J)))
              endif
           enddo
#endif
#else
           Det_vec(:,nf_eff) = log(real(D(:)))
           Det_vec(1,nf_eff) = log(real(D(1))*ABS(Z*Z1))
           if (udvl(nf_eff)%L(1) > 0.d0) Det_vec(1,nf_eff)=Det_Vec(1,nf_eff)+udvl(nf_eff)%L(1)
           Do J=2,Ndim
              if (udvl(nf_eff)%L(J)<=0.d0) then
                 Det_vec(J,nf_eff) = log(real(D(J)))
              else
                 Det_vec(J,nf_eff) = log(real(D(J)))+udvl(nf_eff)%L(J)
              endif
           enddo
#endif
        Enddo
        Deallocate (TP)
        CALL udvlocal%dealloc
        end associate

      end subroutine Stack_det_host



end Module Global_mod
