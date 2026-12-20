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
!> This module handles calculation of imaginary-time-displaced Green functions and  
!> measures through the slot measure (ham%ObserT of the model), so as to compute  user
!> defined time-displaced correlations functions. This module is for the projector code.
!--------------------------------------------------------------------

     Module Tau_p_mod
       Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Thtrot
       Use Control, only: Control_Precision_tau
       Use accelerate_mod, only: Measure_eq, Measure_tau
       Use UDV_State_mod, only: UDV_State
       Use Langevin_HMC_mod, only: Langevin_HMC_type
       Use time_displaced_mod, only: Tau_workspace
       Use tau_m_mod, only: PropR, PropRm1
       use cgr1_mod, only: cgrp, CGR_workspace
       Use MyMats, only: MMULT
       Use files_mod, only: str_to_upper
       use wrapur_mod, only: WRAPUR
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
       Use iso_fortran_env, only: error_unit

     Contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief      This routine computes the time displaced  zero termperature Green functions and call  obserT. 
!> On input:   a) GR,  the equal time Green function,  as  well as udvl, udvr are on time slice 
!>                nt_in= stab_nt(nst)   with   stab_nt(NST) <= THTROT+1  and  stab_nt( NST +1 )  > THTROT+1.
!>             b) The storage, udvst, is full with left propagations from  Ltrot to    stab_nt( NST +1 ).                    
!> On_input    a) GR,  the equal time Green function,  as  well as udvl, udvr are on time slice 
!>                nt_in = = Stab_nt(NST_IN)  with nt_in <= THTROT+1.
!>             b) The storage is full with left propagations for all n's with stab_nt(n) > nt_in.
!>             c) udvl and udvr are on time slice nt_in  such that  a call to CGR with udvl and udvr will
!>                produce Gr.
!>
!> On_output   a) The time displaced Green functions have been computed and measurements carried out.
!>             b) If Langevin then 1)  nt_in = 0, 2) forces are computed  3)  time displaced and equal time
!>                observables are  measured.      
!--------------------------------------------------------------------

       SUBROUTINE Tau_p(work, Langevin_HMC, solver, measure, lanes, udvl, udvr, udvst, GR, PHASE, NSTM, STAB_NT, NST_IN, LOBS_ST, LOBS_EN, cache_only)
         Use field_state_mod, only: field_view_t

         Use slot_measure_mod, only: Measure_workspace
         Implicit none
         Type(Langevin_HMC_type), intent(inout) :: Langevin_HMC
         Type(Measure_workspace), intent(inout) :: measure
         Type(CGR_workspace), intent(inout) :: solver

        ! Storage is full with U^{<} (left)  propagations.


         Type(Tau_workspace), intent(inout) :: work
         Type(field_view_t), intent(in) :: lanes(:)
        Integer, Intent(In) :: NSTM, NST_IN
        CLASS(UDV_State), Dimension(:), ALLOCATABLE, INTENT(IN) :: udvl, udvr
        CLASS(UDV_State), Dimension(:,:), ALLOCATABLE, INTENT(IN) :: udvst
        Complex (Kind=Kind(0.d0)), Intent(in) :: GR(NDIM,NDIM,N_FL),  Phase
        Integer, Intent(In) :: STAB_NT(0:NSTM)
        Integer, Intent(In) :: LOBS_ST, LOBS_EN
        Logical, optional, intent(in) :: cache_only
        Logical :: collect
        
!       Local.
        Complex (Kind=Kind(0.d0)) :: DETZ

        Integer :: LQ , I, NF, nf_eff, NT1, NT_ST, NT, NTAU, NTAU1, NCHECK
        Real (Kind=Kind(0.d0)) :: Mc_step_weight
        Logical :: with_eq
        
        LQ = ndim

        ! A restart reconstructs only the original wrap sequence, without collecting another bin.
        collect = .true.
        If (present(cache_only)) collect = .not. cache_only
        Mc_step_weight = 1.d0
        if ( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" ) Mc_step_weight =  Langevin_HMC%get_Delta_t_running()

        
        Call work%reset(Ndim,N_FL,N_FL_eff,.true.)
        Do nf_eff=1,N_FL_eff
           Call work%right(nf_eff)%assign(udvr(nf_eff))
        enddo

        work%GTT = GR ! On time slice Stab_nt(NST_IN)
        NT_ST = NST_IN
        do NT = Stab_nt(NT_ST)+1, Thtrot + 1
           If  ( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" &
              & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC" ) then            
              Call Langevin_HMC%Wrap_Forces(lanes(1)%sigma, work%GTT,NT)
           else
              CALL PROPRM1 (lanes(1)%sigma, work%GTT,NT)
              CALL PROPR   (lanes(1)%sigma, work%GTT,NT)
           endif
           If (( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN"  &
              & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC" ) &
              .and. NT .ge. LOBS_ST .and. NT .le. LOBS_EN ) then
              If (collect) CALL Measure_eq(measure, lanes, work%GTT, Ndim, N_FL, 1, [PHASE], NT, Mc_step_weight)   ! slot measure
           endif
           IF ( NT .EQ. STAB_NT(NT_ST+1) ) THEN
              Call Wrapur(lanes(1)%sigma, STAB_NT(NT_ST), STAB_NT(NT_ST+1), work%right)
              do nf_eff=1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 CALL CGRP(DetZ, work%GRUP(:,:,nf), work%right(nf_eff), udvst(nt_st + 1,nf_eff), solver)
              enddo
              Do nf_eff = 1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 If (collect) Call Control_Precision_tau(lanes(1)%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
              enddo
              work%GTT = work%GRUP
              NT_ST = NT_ST+1
           endif
        enddo

        work%GRUPB = work%GTT
        do nf_eff=1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           do I=1,Ndim
              work%GRUPB(I,I,nf)=work%GRUPB(I,I,nf)-1.d0
           enddo
        enddo

        work%G00 = work%GTT
        !work%GTT = work%GTT
        work%GT0 = work%GTT
        work%G0T = work%GRUPB
        NTAU   = 0
        ! slot measure (Symm, reconstruction, ham%OBSERT): G00 and GTT on slice Thtrot+1
        If (collect) CALL Measure_tau(measure, lanes, work%GT0, work%G0T, work%G00, work%GTT, Ndim, N_FL, 1, [PHASE], NTAU, Thtrot + 1, Thtrot + 1, Mc_step_Weight, &
             &           .false.)
        NCHECK = 0
        DO NT = THTROT+1, Ltrot-THTROT
           ! UR is on time slice NT
           NTAU = NT - THTROT -1
           IF ( NT .EQ. STAB_NT(NT_ST+1) .and. NTAU /= 0) THEN
              Call Wrapur(lanes(1)%sigma, STAB_NT(NT_ST), STAB_NT(NT_ST+1), work%right)
              do nf_eff=1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 CALL CGRP(DetZ, work%GRUP(:,:,nf), work%right(nf_eff), udvst(nt_st + 1,nf_eff), solver)
              enddo
              NT_ST = NT_ST+1
              Do nf_eff = 1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 If (collect) Call Control_Precision_tau(lanes(1)%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
              enddo
              NCHECK = NCHECK + 1
              work%GTT = work%GRUP

              work%GRUPB = -work%GRUP
              do nf_eff=1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 do I=1,Ndim
                    work%GRUPB(I,I,nf)=work%GRUPB(I,I,nf)+1.d0
                 enddo
              enddo
              do nf_eff=1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 CALL MMULT(work%TEMP,work%GRUP(:,:,nf),work%GT0(:,:,nf))
                 work%GT0(:,:,nf) = work%TEMP
                 CALL MMULT(work%TEMP,work%G0T(:,:,nf),work%GRUPB(:,:,nf))
                 work%G0T(:,:,nf) = work%TEMP
              enddo
           ENDIF
           NT1 = NT + 1
           CALL PROPR  (lanes(1)%sigma, work%GT0,NT1)
           CALL PROPRM1(lanes(1)%sigma, work%G0T,NT1)
           If  ( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" &
            & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC") then
              Call Langevin_HMC%Wrap_Forces(lanes(1)%sigma, work%GTT,NT1)
           else
              CALL PROPRM1 (lanes(1)%sigma, work%GTT,NT1)
              CALL PROPR   (lanes(1)%sigma, work%GTT,NT1)
           endif

           NTAU1 = NTAU + 1
           ! slot measure: time displaced (GTT on slice NT1, G00 on slice Thtrot+1), with Langevin/HMC also equal time
           with_eq = ( str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" &
                & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC" )&
                &.and. NT1 .ge. LOBS_ST .and. NT1 .le. LOBS_EN
           If (collect) Call Measure_tau(measure, lanes, work%GT0, work%G0T, work%G00, work%GTT, Ndim, N_FL, 1, [PHASE], NTAU1, NT1, Thtrot + 1, Mc_step_weight, &
                &           with_eq)

        ENDDO

        ! Fallback: if no Stab_nt point lay strictly inside (Thtrot+1, Ltrot-Thtrot),
        ! NCHECK is still 0 and no tau-precision comparison has been made.  In that
        ! case we propagate work%GTT forward to the next stabilisation point Stab_nt(NT_ST+1)
        ! and perform the standard Wrapur + CGRP check there.
        ! For Langevin/HMC the tail loop below already performs this check, so the
        ! fallback is restricted to the standard sequential update path.
        ! Note: after the measurement loop's last iteration, work%GTT has already been
        ! propagated to time slice Ltrot-Thtrot+1, so the propagation here starts at
        ! Ltrot-Thtrot+2.
        If ( NCHECK == 0 .and. &
             & str_to_upper(Langevin_HMC%get_Update_scheme()) /= "LANGEVIN" .and. &
             & str_to_upper(Langevin_HMC%get_Update_scheme()) /= "HMC" ) Then
           do NT = Ltrot-Thtrot+2, Stab_nt(NT_ST+1)
              CALL PROPRM1 (lanes(1)%sigma, work%GTT, NT)
              CALL PROPR   (lanes(1)%sigma, work%GTT, NT)
           enddo
           Call Wrapur(lanes(1)%sigma, STAB_NT(NT_ST), STAB_NT(NT_ST+1), work%right)
           do nf_eff = 1, N_FL_eff
              nf = Calc_Fl_map(nf_eff)
              CALL CGRP(DetZ, work%GRUP(:,:,nf), work%right(nf_eff), udvst(NT_ST+1, nf_eff), solver)
           enddo
           NT_ST = NT_ST + 1
           Do nf_eff = 1, N_FL_eff
              nf = Calc_Fl_map(nf_eff)
              If (collect) Call Control_Precision_tau(lanes(1)%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
           Enddo
        Endif

        If (str_to_upper(Langevin_HMC%get_Update_scheme()) == "LANGEVIN" &
           & .or. str_to_upper(Langevin_HMC%get_Update_scheme()) == "HMC") then   ! Finish calculating the forces
           DO NT = Ltrot-THTROT + 1, Ltrot - 1
              ! UR is on time slice NT
              IF ( NT .EQ. STAB_NT(NT_ST+1) ) THEN
                 Call Wrapur(lanes(1)%sigma, STAB_NT(NT_ST), STAB_NT(NT_ST+1), work%right)
                 do nf_eff=1,N_FL_eff
                    nf=Calc_Fl_map(nf_eff)
                    CALL CGRP(DetZ, work%GRUP(:,:,nf), work%right(nf_eff), udvst(nt_st + 1,nf_eff), solver)
                 enddo
                 NT_ST = NT_ST+1
                 Do nf_eff = 1,N_FL_eff
                    nf=Calc_Fl_map(nf_eff)
                    If (collect) Call Control_Precision_tau(lanes(1)%report%stats, work%GTT(:,:,nf), work%GRUP(:,:,nf), Ndim)
                 enddo
                 work%GTT = work%GRUP
              ENDIF
              NT1 = NT + 1
              !TODO reconstruction required?
              Call Langevin_HMC%Wrap_Forces(lanes(1)%sigma, work%GTT,NT1)
              If (collect .and. NT1 .ge. LOBS_ST .and. NT1 .le. LOBS_EN) &
                   & CALL Measure_eq(measure, lanes, work%GTT, Ndim, N_FL, 1, [PHASE], NT1, Mc_step_weight)   ! slot measure
           Enddo
        endif
        
        Call work%complete()
      END SUBROUTINE Tau_p
      
    End Module Tau_p_mod
