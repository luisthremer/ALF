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
!> This module  handles calculation of imagimary time displaced Green functions and  
!> measures through the slot measure (ham%ObserT of the model),  so as to compute the 
!> defined  time dispalced correlations functions. This modules is for the finite temperature code.
!> 
!
!--------------------------------------------------------------------
     Module Tau_m_mod
       Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Op_V
       Use Operator_mod, only: Op_mmultL, Op_mmultR
       Use Control, only: Control_Precision_tau_vals
       Use MyMats, only: COMPARE
       Use Hop_mod, only: Hop_mod_mmthR, Hop_mod_mmthl_m1
       Use accelerate_mod, only: Measure_tau
       Use accel_config_mod, only: ACCEL_STABLE
       Use time_displaced_mod, only: Tau_workspace, tau_check_t, Tau_step_add, Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end
       Use UDV_State_mod, only: UDV_State
       Use Langevin_HMC_mod, only: Langevin_HMC_type
       use wrapur_mod, only: WRAPUR
       use cgr2_2_mod, only: CGR2_2
       Use files_mod, only: str_to_upper
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
       Use iso_fortran_env, only: error_unit

       Contains

         !> @brief Offers the host variant of the slot time_displaced (called by Setup_accel; tests call it, then Tau_step_pick('host')).
         SUBROUTINE Tau_m_declare_settings
           Call Tau_step_add('host', Tau_m_begin_host, Tau_m_slice_host, Tau_m_stab_host, Tau_m_end_host, ACCEL_STABLE, .false.)
         END SUBROUTINE Tau_m_declare_settings

!--------------------------------------------------------------------
!> @brief
!> Time-displaced pass of the finite-temperature code: G00, GT0, GTT, G0T on every slice, measured through the slot
!> measure (ham%ObserT of the model), stabilised with CGR2_2 at the stabilisation points.
!> @details
!> The control flow exists once, here; the slot time_displaced computes (host variant below, device variant gpu_tau_mod).
!> NWRAP is not used (Stab_nt holds the stabilisation points).
!--------------------------------------------------------------------
         SUBROUTINE TAU_M(work, Langevin_HMC, device, measure, lanes, udvst, GR, PHASE, NSTM, NWRAP, STAB_NT, LOBS_ST, LOBS_EN, cache_only)
           Use field_state_mod, only: field_view_t
           
           Use slot_measure_mod, only: Measure_workspace
           Use device_memory_mod, only: Device_workspace
           Implicit none
           Type(Device_workspace), intent(inout) :: device
           Type(Langevin_HMC_type), intent(inout) :: Langevin_HMC
           Type(Measure_workspace), intent(inout) :: measure
           Type(Tau_workspace), target, intent(inout) :: work
     
           Type(field_view_t), intent(in) :: lanes(:)
           Integer, Intent(In) :: NSTM, NWRAP
           CLASS(UDV_State), Dimension(:,:), ALLOCATABLE, INTENT(IN) :: udvst
           Complex (Kind=Kind(0.d0)), Intent(in) :: GR(NDIM,NDIM,N_FL),  Phase
           Integer, Intent(In) :: STAB_NT(0:NSTM)         
           Integer, Intent(In) :: LOBS_ST, LOBS_EN
           Logical, optional, intent(in) :: cache_only
           Logical :: collect

           ! Local: the four Green functions are the arrays of the chosen variant
           Complex (Kind=Kind(0.d0)), Dimension(:,:,:), Pointer, Contiguous :: GT0, G0T, G00, GTT
           Type (tau_check_t) :: chk(4, N_FL)
           Integer  ::  nf, nf_eff, k, NT, NT1, NST
           Real (Kind=Kind(0.d0))  ::  Mc_step_Weight
           Logical  ::  with_eq, forces

           ! A restart reconstructs only the original wrap sequence, without collecting another bin.
           collect = .true.
           If (present(cache_only)) collect = .not. cache_only
           Mc_step_Weight  = 1.d0
           !needed for integration weight in Langevin, dt is taken care of by acceptance ratio for HMC
           if ( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" ) Mc_step_weight = Langevin_HMC%get_Delta_t_running()
           forces = str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" &
                & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC"

           !Tau = 0
           measure%g00_same=.false.
           CALL Tau_step_begin(work, device, GR, GT0, G0T, G00, GTT)
           NT = 0
           ! slot measure (Symm, reconstruction, ham%OBSERT): G00 and GTT on slice 0
           If (collect) CALL Measure_tau(measure, lanes, GT0, G0T, G00, GTT, Ndim, N_FL, 1, [PHASE], NT, NT, 0, Mc_step_Weight, .false.)

           NST = 1
           DO NT = 0,LTROT - 1
              ! Now wrapup:
              NT1 = NT + 1
              ! Langevin/HMC propagate GTT with the forces
              CALL Tau_step_slice(work, device, lanes(1)%sigma, NT1, .not. forces)
              If (forces) Call Langevin_HMC%Wrap_Forces(lanes(1)%sigma, GTT,NT1)
              ! slot measure: time displaced (GTT on slice NT1, G00 on slice 0), with Langevin/HMC also equal time on GTT
              with_eq = forces .and. NT1.ge.LOBS_ST .and. NT1.le.LOBS_EN
              If (collect) CALL Measure_tau(measure, lanes, GT0, G0T, G00, GTT, Ndim, N_FL, 1, [PHASE], NT1, NT1, 0, Mc_step_weight, with_eq)
              
              IF ( Stab_nt(NST) == NT1 ) THEN
                 measure%g00_same=.false.
                 CALL Tau_step_stab(work, device, lanes(1)%sigma, GR, udvst, NST, Stab_nt(NST-1), NT1, chk)
                 DO nf_eff = 1,N_FL_eff
                    nf=Calc_Fl_map(nf_eff)
                    Do k = 1, 4
                       If (collect) Call Control_Precision_tau_vals(lanes(1)%report%stats, chk(k,nf)%xmax, chk(k,nf)%xmean)
                    Enddo
                 Enddo
                 NST = NST + 1
              Endif
           ENDDO

           CALL Tau_step_end(work, device)
           measure%g00_same=.false.
         END SUBROUTINE TAU_M

!--------------------------------------------------------------------
!> @brief Host variant, begin: G00 = GT0 = GTT = G, G0T = -(1 - G) of the computed flavours; fresh right state udvr.
!--------------------------------------------------------------------
         SUBROUTINE Tau_m_begin_host(work, device, GR, GT0, G0T, G00, GTT)
           Use device_memory_mod, only: Device_workspace
           Implicit none
           Type(Device_workspace), intent(inout) :: device
           Type(Tau_workspace), target, intent(inout) :: work
           Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
           Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(out) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
           Complex (Kind=Kind(0.d0))  ::  Z
           Integer  ::  I, J, nf, nf_eff

           Call work%reset(Ndim,N_FL,N_FL_eff,.false.)
           Do nf_eff = 1, N_FL_eff
              nf=Calc_Fl_map(nf_eff)
              DO J = 1,Ndim 
                 DO I = 1,Ndim
                    Z = cmplx(0.d0, 0.d0, kind(0.D0))
                    if (I == J ) Z = cmplx(1.d0,0.d0,kind(0.d0))
                    work%G00(I,J,nf) = GR(I,J,nf)
                    work%GT0(I,J,nf) = GR(I,J,nf)
                    work%GTT(I,J,nf) = GR(I,J,nf)
                    work%G0T(I,J,nf) = -(Z - GR(I,J,nf))
                 ENDDO
              ENDDO
           Enddo
           Do nf_eff = 1,N_FL_eff
              Call work%right(nf_eff)%reset('r')
           Enddo
           GT0 => work%GT0
           G0T => work%G0T
           G00 => work%G00
           GTT => work%GTT
         END SUBROUTINE Tau_m_begin_host

!> @brief Host variant, one slice: PROPR(GT0), PROPRM1(G0T) and, if gtt, PROPRM1 + PROPR of GTT.
         SUBROUTINE Tau_m_slice_host(work, device, nsigma, nt1, gtt)
           Use device_memory_mod, only: Device_workspace
           Use Fields_mod, only: Fields
           Implicit none
           Type(Device_workspace), intent(inout) :: device
           Type(Tau_workspace), target, intent(inout) :: work
           Type(Fields), intent(in) :: nsigma
           Integer, intent(in) :: nt1
           Logical, intent(in) :: gtt
           Call work%require_active()
           CALL PROPR   (nsigma, work%GT0,NT1)
           CALL PROPRM1 (nsigma, work%G0T,NT1)
           If (gtt) then
              CALL PROPRM1 (nsigma, work%GTT,NT1)
              CALL PROPR   (nsigma, work%GTT,NT1)
           endif
         END SUBROUTINE Tau_m_slice_host

!--------------------------------------------------------------------
!> @brief Host variant, stabilisation point: WRAPUR(ntst, nt1, work%right), CGR2_2 per computed flavour, COMPARE of the four pairs.
!--------------------------------------------------------------------
         SUBROUTINE Tau_m_stab_host(work, device, nsigma, GR, udvst, nst, ntst, nt1, chk)
           Use device_memory_mod, only: Device_workspace
           Use Fields_mod, only: Fields
           Implicit none
           Type(Device_workspace), intent(inout) :: device
           Type(Tau_workspace), target, intent(inout) :: work
           Type(Fields), intent(in) :: nsigma
           Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
           Class (UDV_State), intent(in) :: udvst(:,:)
           Integer, intent(in) :: nst, ntst, nt1
           Type (tau_check_t), intent(out) :: chk(:,:)
           Integer :: nf, nf_eff

           Call work%require_active()
           CALL WRAPUR(nsigma, NTST, NT1, work%right)
           DO nf_eff = 1,N_FL_eff
              nf=Calc_Fl_map(nf_eff)
              work%temp(:,:) = work%GTT(:,:,nf)
              work%HLP5(:,:) = work%GT0(:,:,nf)
              work%HLP6(:,:) = work%G0T(:,:,nf)
              Call CGR2_2(work%GT0(:,:,nf), work%G00(:,:,nf), work%GTT(:,:,nf), work%G0T(:,:,nf), &
                   & work%right(nf_eff), udvst(NST, nf_eff), NDIM)
              Call COMPARE(GR(:,:,nf), work%G00(:,:,nf), chk(1,nf)%xmax, chk(1,nf)%xmean)
              Call COMPARE(work%temp      , work%GTT(:,:,nf), chk(2,nf)%xmax, chk(2,nf)%xmean)
              Call COMPARE(work%HLP5      , work%GT0(:,:,nf), chk(3,nf)%xmax, chk(3,nf)%xmean)
              Call COMPARE(work%HLP6      , work%G0T(:,:,nf), chk(4,nf)%xmax, chk(4,nf)%xmean)
           Enddo
         END SUBROUTINE Tau_m_stab_host

!> @brief Host variant, end of the pass: invalidates the borrowed matrices.
         SUBROUTINE Tau_m_end_host(work, device)
           Use device_memory_mod, only: Device_workspace
           Implicit none
           Type(Device_workspace), intent(inout) :: device
           Type(Tau_workspace), target, intent(inout) :: work
           Call work%complete()
         END SUBROUTINE Tau_m_end_host

!--------------------------------------------------------------------

         SUBROUTINE PROPR(nsigma, AIN,NT)
           Use Fields_mod, only: Fields

           ! Ain =       B(NT-1, NT1) 
           ! Aout= Ain = B(NT  , NT1)

           Implicit none
           Type(Fields), intent(in) :: nsigma
           Complex (Kind=Kind(0.D0)), intent(INOUT) :: Ain(Ndim,Ndim,N_FL)
           Integer, INTENT(IN) :: NT

           !Locals
           Integer :: nf,nf_eff,n 

           Do nf_eff = 1,N_FL_eff
              nf=Calc_Fl_map(nf_eff)
              Call Hop_mod_mmthr(Ain(:,:,nf),nf,nt)
              Do n = 1,Size(Op_V,1)
!                  X = Phi(nsigma(n,nt),Op_V(n,nf)%type)
                 Call Op_mmultR(Ain(:,:,nf),Op_V(n,nf),nsigma%f(n,nt),'n',nt)
              ENDDO
           Enddo

         end SUBROUTINE PROPR

!--------------------------------------------------------------------

         SUBROUTINE PROPRM1(nsigma, AIN,NT)
           Use Fields_mod, only: Fields

           !Ain = B^{-1}(NT-1, NT1) 
           !Aout= B^{-1}(NT  , NT1)

           Implicit none

           !Arguments 
           Type(Fields), intent(in) :: nsigma
           Complex (Kind=Kind(0.D0)), intent(Inout) ::  AIN(Ndim, Ndim, N_FL) 
           Integer :: NT

           ! Locals 
           Integer :: nf,nf_eff, n 
           Integer, parameter :: sign = -1

           do nf_eff = 1,N_FL_eff
              nf=Calc_Fl_map(nf_eff)
              !Call MMULT(HLP4,Ain(:,:,nf),Exp_T_M1(:,:,nf) )
              Call Hop_mod_mmthl_m1(Ain(:,:,nf),nf,nt)
              Do n =1,Size(Op_V,1)
                 Call Op_mmultL(Ain(:,:,nf),Op_V(n,nf),nsigma%f(n,nt),'n',nt,sign)
              Enddo
           enddo

         END SUBROUTINE PROPRM1

       end Module Tau_m_mod
