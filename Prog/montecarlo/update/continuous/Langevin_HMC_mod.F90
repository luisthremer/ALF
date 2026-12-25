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
!     along with ALF.  If not, usee http://www.gnu.org/licenses/.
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


! TODO ATTENTION: this module still has to be updated for flavor symmetries!!!


      Module Langevin_HMC_mod
        
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
        Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Ltrot, Op_V, &
             &                      Projector, WF_L, WF_R, Group_Comm, reconstruction_needed
        Use UDV_State_mod, only: UDV_State
        Use Control, only: Control_Langevin, Control_MALA_Global, Control_PrecisionG, Control_PrecisionP, &
             &             Control_PrecisionP_HMC, Control_PrecisionP_MALA, Control_Upgrade_HMC, &
             &             Control_Upgrade_MALA
        Use accelerate_mod, only: Propagate_slice, Measure_eq
        Use Operator_mod, only: Op_phase, Op_Wrapup
        use wrapur_mod, only: WRAPUR
        use wrapul_mod, only: WRAPUL
        Use device_memory_mod, only: Device_workspace
        Use cgr1_mod, only: CGR, CGR_workspace
        Use iso_fortran_env, only: output_unit, error_unit
        Use comm_mod, only: comm_world_rank, comm_world_size, comm_send, comm_recv
        Use slot_forces_mod, only: Forces_pass, Forces_reset, Forces_on_device_now, Forces_add
        Use accel_config_mod, only: ACCEL_STABLE
        Use accel_coverage_mod, only: Coverage_untraced

        
        Implicit none

        Private
        
        ! Where a continuation takes its step from (#373): the walker's record, or Langevin_time_steps.
        Logical, save :: history_wanted = .true., history_output = .true.
        Real (Kind=Kind(0.d0)), allocatable, save :: selected_step

        Public :: Langevin_history_select, Langevin_cache_layout
        Public :: Langevin_HMC_type, Langevin_HMC_Reset_storage, calculate_Force, &
             &         Langevin_HMC_cache_pack, Langevin_declare_settings, &
             &         Forces_pass_host, Forces_reset_host
        
        enum, bind(c)
           enumerator :: Scheme_none = 0       !  No global moves
           enumerator :: Scheme_Langevin = 1   !  Global moves with Langevin 
           enumerator :: Scheme_HMC =  2       !  Global moves with HMC
           enumerator :: Scheme_MALA = 3       !  Global moves with MALA
        end enum
        Type Langevin_HMC_type
           private
           Integer                                 :: scheme = Scheme_none
           Character (Len=64)                      :: Update_scheme = "None"
           ! When true, cached fermionic forces and determinants describe the current nsigma.
           Logical                                 :: L_Forces = .false.
           Complex (Kind=Kind(0.d0)), allocatable  :: cached_field(:,:)
           Complex (Kind=Kind(0.d0))               :: force_phase  ! phase for the first HMC half step
           Real    (Kind=Kind(0.d0))               :: Delta_t_running, Delta_t_Langevin_HMC, Max_Force
           Integer                                 :: Leapfrog_Steps
           Real    (Kind=Kind(0.d0)), allocatable  :: Det_vec_old(:,:)
           Complex (Kind=Kind(0.d0)), allocatable  :: Phase_Det_old(:)
           Complex (Kind=Kind(0.d0)), allocatable  :: Forces  (:,:)
           
           Real    (Kind=Kind(0.d0)), allocatable  :: Forces_0(:,:)
         CONTAINS
           procedure  ::    make        => Langevin_HMC_setup
           procedure  ::    clean       => Langevin_HMC_clear
           procedure  ::    Wrap_Forces => Wrapgrup_Forces
           procedure  ::    Update      => Langevin_HMC_update
           procedure  ::    restart_candidate    => Langevin_restart_candidate
           procedure  ::    rebuild_determinant  => Langevin_rebuild_determinant
           procedure  ::    remember             => Langevin_remember
           procedure  ::    invalidate           => Langevin_invalidate
           procedure  ::    matches              => Langevin_matches
           procedure  ::    get_Update_scheme    => Langevin_HMC_get_Update_scheme
           procedure  ::    get_Delta_t_running  => Langevin_HMC_get_Delta_t_running
           procedure  ::    calc_Forces          => Langevin_HMC_Forces
        end type Langevin_HMC_type


           
      Contains

!--------------------------------------------------------------------
!> @brief Length and identity of the restart cache of a version 2 checkpoint (#373), known from the
!> parameters before the Langevin objects exist. It is Langevin_HMC_cache_pack's layout and, for
!> Langevin, the adaptive step as the last value.
!--------------------------------------------------------------------
      Subroutine Langevin_cache_layout(n_op, ntime, ndim, n_fl, langevin, hmc, mala, length, id)
        Integer, intent(in) :: n_op, ntime, ndim, n_fl
        Logical, intent(in) :: langevin, hmc, mala
        Integer, intent(out) :: length
        Character(:), allocatable, intent(out) :: id
        Character(128) :: text
        Integer :: forces, determinant

        length = 0
        If (.not.(langevin .or. hmc)) return
        forces = 1+2*n_op*ntime
        determinant = ndim*n_fl+2*n_fl
        length = forces
        If (hmc .and. .not. langevin) length = length+determinant
        If (mala) length = length+forces+determinant
        If (langevin) length = length+1
        Write(text,'(3a,l1,4(a,i0),a,l1)') 'ALF-cache/1 main=', trim(merge('langevin','hmc     ',langevin)), &
             & ' mala=', mala, ' nop=', n_op, ' nt=', ntime, ' ndim=', ndim, ' nfl=', n_fl, ' step=', langevin
        id = trim(text)
      End Subroutine Langevin_cache_layout

!--------------------------------------------------------------------
!> @brief Select the world-wide history exchanges at setup and cleanup. Mixed parameter sets
!> skip both. The step of this walker's record, if given, takes precedence over the history.
!--------------------------------------------------------------------
      Subroutine Langevin_history_select(read_history, step, write_history)
        Logical, intent(in) :: read_history
        Real (Kind=Kind(0.d0)), intent(in), optional :: step
        Logical, intent(in), optional :: write_history

        history_wanted = read_history
        history_output = .true.
        If (present(write_history)) history_output = write_history
        If (allocated(selected_step)) Deallocate(selected_step)
        If (present(step)) selected_step = step
      End Subroutine Langevin_history_select

!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!>   Computes the  forces as well as, on demand,  observables.  
!>   On input:  a)  GR is on the first time slice and  the storage is full with left propagations.
!>              b)  Udvl is on time slice 0.
!>   On output.
!>              a)  Forces (only for field type 3 (i.e. continuous fieds)  are computed   and stored in Forces(:,:)
!>              
!> 
!--------------------------------------------------------------------
        
      SUBROUTINE  Langevin_HMC_Forces(this, lanes,  Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN,Calc_Obser_eq)
        Use field_state_mod, only: field_view_t
        Use slot_measure_mod, only: Measure_workspace
        Implicit none
        Type(Measure_workspace), intent(inout) :: measure
        Type(Device_workspace), intent(inout) :: device
        Type(CGR_workspace), intent(inout) :: solver
        
        Type(field_view_t), intent(in) :: lanes(:)
        class (Langevin_HMC_type) :: this
        CLASS(UDV_State), intent(inout), allocatable, dimension(:  ) :: udvl, udvr
        CLASS(UDV_State), intent(in), allocatable, dimension(:,:)    :: udvst
        Complex (Kind=Kind(0.d0)), intent(inout)                     :: Phase
        Complex (Kind=Kind(0.d0)), intent(inout), allocatable, dimension(:,:)   :: Test
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, intent(in),  dimension(:), allocatable :: Stab_nt
        Integer, intent(in) :: LOBS_ST, LOBS_EN
        Logical, intent(in) :: Calc_Obser_eq

        ! slot langevin_forces (slot_forces_mod): host variant Forces_pass_host, device variant in gpu_langevin_mod
        Call Forces_pass(lanes, this%Forces, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, &
             &           Calc_Obser_eq, this%Delta_t_running)

      end SUBROUTINE Langevin_HMC_Forces

!--------------------------------------------------------------------
!> @brief
!>   Host variant of the slot langevin_forces (Forces_pass): the forces pass of Langevin_HMC_Forces on the host data.
!>   Forces(:,t) of the continuous fields, Delta_t_running = weight of the equal-time measurements.
!--------------------------------------------------------------------
      SUBROUTINE  Forces_pass_host(lanes, Forces, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, &
           &                       Calc_Obser_eq, Delta_t_running)
        Use field_state_mod, only: field_view_t
        Use slot_measure_mod, only: Measure_workspace
        Implicit none
        Type(Measure_workspace), intent(inout) :: measure
        Type(Device_workspace), intent(inout) :: device
        Type(CGR_workspace), intent(inout) :: solver
        
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout)                     :: Forces(:,:)
        CLASS(UDV_State), intent(inout), allocatable, dimension(:  ) :: udvl, udvr
        CLASS(UDV_State), intent(in), allocatable, dimension(:,:)    :: udvst
        Complex (Kind=Kind(0.d0)), intent(inout)                     :: Phase
        Complex (Kind=Kind(0.d0)), intent(inout), allocatable, dimension(:,:)   :: Test
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, intent(in),  dimension(:), allocatable :: Stab_nt
        Integer, intent(in) :: LOBS_ST, LOBS_EN
        Logical, intent(in) :: Calc_Obser_eq
        Real (Kind=Kind(0.d0)), intent(in) :: Delta_t_running
        

        !Local
        Integer :: NSTM, nf, nf_eff, NST, NTAU, nt1, Ntau1, NVAR
        Complex (Kind=Kind(0.d0)) :: Z, Z1, Phase_array(N_FL)
        
        NSTM = Size(Stab_nt,1) - 1 
        !Do  n = 0,NSTM
        !   Write(6,*)  n, Stab_nt(n)
        !Enddo
        
        Forces = cmplx(0.d0,0.d0,Kind(0.d0))
        do nf_eff = 1,N_FL_eff
           if (Projector) then
              CALL udvr(nf_eff)%reset('r',WF_R(nf_eff)%P)
           else
              CALL udvr(nf_eff)%reset('r')
           endif
        Enddo
        NST = 1
        ! Check: how does wrap_forces work for forces that are zero?
        DO NTAU = 0, LTROT-1
           NTAU1 = NTAU + 1
           
           Call  wrap_forces_slice(lanes(1)%sigma, Forces, Gr, ntau1)
           
           If (NTAU1 == Stab_nt(NST) ) then 
              NT1 = Stab_nt(NST-1)
              CALL WRAPUR(lanes(1)%sigma, NT1, NTAU1, udvr)
              Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
              Do nf_eff = 1, N_FL_eff
                 nf=Calc_FL_map(nf_eff)
                 ! Read from storage left propagation from LTROT to  NTAU1
                 udvl(nf_eff) = udvst(NST, nf_eff)
                 NVAR = 1
                 IF (NTAU1 .GT. LTROT/2) NVAR = 2
                 TEST(:,:) = GR(:,:,nf)
                 CALL CGR(Z1, NVAR, GR(:,:,nf), UDVR(nf_eff), UDVL(nf_eff), solver)
                 Call Control_PrecisionG(lanes(1)%report%stats, GR(:,:,nf),Test,Ndim)
                 call Op_phase(Z1,OP_V,lanes(1)%sigma,nf)
                 Phase_array(nf)=Z1
              ENDDO
              if (reconstruction_needed) call ham%weight_reconstruction(lanes(1)%sigma, Phase_array)
              Z=product(Phase_array)
              Z=Z**N_SUN 
              Call Control_PrecisionP(lanes(1)%report%stats, Z,Phase)
              Phase = Z
              NST = NST + 1
           ENDIF
           
           IF (NTAU1 .GE. LOBS_ST .AND. NTAU1 .LE. LOBS_EN .and. Calc_Obser_eq ) THEN
              ! slot measure (Symm, reconstruction, ham%Obser), a walker group of one
              CALL Measure_eq(measure, lanes, GR, Ndim, N_FL, 1, [PHASE], Ntau1, Delta_t_running)
           endif
        enddo

      end SUBROUTINE Forces_pass_host

!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!>   In :  Gr is on time slice NT
!>   Out:  Gr is on time slice NT1=NT+1  and the forces on time slice NT1 are computed.
!>         and stored in Forces(:,NT1)
!>   
!--------------------------------------------------------------------

      Subroutine  Wrapgrup_Forces(this, nsigma, Gr, NT1)
        Use Fields_mod, only: Fields
        Implicit none
        Type(Fields), intent(in) :: nsigma
        class (Langevin_HMC_type) :: this
        Complex (Kind=Kind(0.d0)), intent(inout), dimension(:,:,:) :: Gr
        Integer, intent(in)                                        :: nt1
        Call wrap_forces_slice(nsigma, this%Forces, Gr, NT1)
      end Subroutine Wrapgrup_Forces

!> @brief Wrapgrup_Forces on the forces array \p Forces (host forces pass, Tau_m, Tau_p).
      Subroutine  wrap_forces_slice(nsigma, Forces, Gr, NT1)
        Use Fields_mod, only: Fields
        
        Implicit none
        
        Type(Fields), intent(in) :: nsigma
        Complex (Kind=Kind(0.d0)), intent(inout), dimension(:,:)   :: Forces
        Complex (Kind=Kind(0.d0)), intent(inout), dimension(:,:,:) :: Gr
        Integer, intent(in)                                        :: nt1

        
        !Local
        Complex (Kind=Kind(0.d0)) :: Z(N_FL), Z1, g_loc
        Integer ::  nf, I, J, n, N_type, nf_eff
        Complex  (Kind=Kind(0.d0)) :: spin

        Call Propagate_slice(GR, Ndim, N_FL, 1, nt1, +1)    ! the hopping through the slot (a walker group of one)
        Do n = 1, size(OP_V,1) 
           Forces(n,nt1)  = cmplx(0.d0,0.d0,Kind(0.d0))
           Do nf_eff = 1, N_FL_eff
              nf=Calc_FL_map(nf_eff)
              spin = nsigma%f(n,nt1) ! Phi(nsigma(n,ntau1),Op_V(n,nf)%type)
              N_type = 1
              Call Op_Wrapup(Gr(:,:,nf),Op_V(n,nf),spin,Ndim,N_Type,nt1)
              N_type =  2
              Call Op_Wrapup(Gr(:,:,nf),Op_V(n,nf),spin,Ndim,N_Type,nt1)
           enddo
           !CHECK: Are we sure that only Forces representing continuous fields are finite?
           !CHECK: Is it good enough if the forces on discrete fields are zero such as they do not get updated during HMC?
           if (OP_V(n,1)%type == 3 ) then
              Z = cmplx(0.d0,0.d0,Kind(0.d0))
              Do nf_eff = 1, N_Fl_eff
                 nf=Calc_FL_map(nf_eff)
                 do I = 1,size(OP_V(n,nf)%P,1)
                    do J = 1,size(OP_V(n,nf)%P,1)
                       Z1 =  cmplx(0.d0,0.d0,Kind(0.d0))
                       if ( I == J ) Z1 = cmplx(1.d0,0.d0,Kind(0.d0))
                       Z(nf)  = Z(nf) +    Op_V(n,nf)%O(I,J) * ( Z1 - Gr(Op_V(n,nf)%P(J),Op_V(n,nf)%P(I), nf) )
                    Enddo
                 Enddo
                 ! We now include alpha here, so far, alpha was not included explicitly and supposed to be part of Forces0
                 Z(nf)  = Z(nf) + Op_V(n,nf)%alpha
              Enddo
              if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Z)
              Do nf = 1, N_Fl
                 g_loc = Op_V(n,nf)%g
                 if (Op_V(n,nf)%get_g_t_alloc() ) g_loc = Op_V(n,nf)%g_t(nt1)
                 Forces(n,nt1) =  Forces(n,nt1)  - &
                      &    g_loc * Z(nf) *  cmplx(real(N_SUN,Kind(0.d0)), 0.d0, Kind(0.d0))
              Enddo
           endif
        enddo
        
      end Subroutine wrap_forces_slice

!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!>   This routine is called after a  Langevin or HMC step.  On exit, the storage is full  with 
!>   ledt propagationsm,  the Green function is on time slice 0, and  both  
!>   udvl, udvr are on time slice 0. 
!--------------------------------------------------------------------
      Subroutine Langevin_HMC_Reset_storage(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
        Use Fields_mod, only: Fields
        Implicit none
        Type(Device_workspace), intent(inout) :: device
        Type(CGR_workspace), intent(inout) :: solver
        Type(Fields), intent(in) :: nsigma
        CLASS(UDV_State), intent(inout), allocatable, dimension(:  ) :: udvl, udvr
        CLASS(UDV_State), intent(inout), allocatable, dimension(:,:) :: udvst
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, intent(in),  dimension(:), allocatable :: Stab_nt
        ! slot langevin_forces (slot_forces_mod): host variant Forces_reset_host, device variant in gpu_langevin_mod
        Call Forces_reset(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
      end Subroutine Langevin_HMC_Reset_storage

!--------------------------------------------------------------------
!> @brief
!>   Host variant of the slot langevin_forces (Forces_reset): the storage reset of Langevin_HMC_Reset_storage on the host.
!--------------------------------------------------------------------
      Subroutine Forces_reset_host(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
        Use Fields_mod, only: Fields

        Implicit none
        Type(Device_workspace), intent(inout) :: device
        Type(CGR_workspace), intent(inout) :: solver
        
        Type(Fields), intent(in) :: nsigma
        CLASS(UDV_State), intent(inout), allocatable, dimension(:  ) :: udvl, udvr
        CLASS(UDV_State), intent(inout), allocatable, dimension(:,:) :: udvst
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, intent(in),  dimension(:), allocatable :: Stab_nt
                  
        ! Local
        Integer :: NSTM, nf,  nt, nt1,  NST, NVAR, nf_eff
        Complex (Kind=Kind(0.d0)) :: Z, Phase_array(N_FL)

        
        NSTM = Size(Stab_nt,1) - 1 
        Do nf_eff = 1,N_FL_eff
           nf=Calc_FL_map(nf_eff)
           if (Projector) then
              CALL udvl(nf_eff)%reset('l',WF_L(nf)%P)
              CALL udvst(NSTM, nf_eff)%reset('l',WF_L(nf)%P)
           else
              CALL udvl(nf_eff)%reset('l')
              CALL udvst(NSTM, nf_eff)%reset('l')
           endif
        ENDDO


        DO NST = NSTM-1,1,-1
           NT1 = Stab_nt(NST+1)
           NT  = Stab_nt(NST  )
           !Write(6,*)'Hi', NT1,NT, NST
           CALL WRAPUL(nsigma, NT1, NT, UDVL)
           Do nf_eff = 1,N_FL_eff
              UDVST(NST, nf_eff) = UDVL(nf_eff)
           ENDDO
        ENDDO
        NT1 = stab_nt(1)
        CALL WRAPUL(nsigma, NT1, 0, UDVL)
        
        do nf_eff = 1,N_FL_eff
           nf=Calc_FL_map(nf_eff)
           if (Projector) then
              CALL udvr(nf_eff)%reset('r',WF_R(nf)%P)
           else
              CALL udvr(nf_eff)%reset('r')
           endif
        ENDDO
        
        NVAR = 1
        Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
        do nf_eff = 1,N_Fl_eff
           nf=Calc_FL_map(nf_eff)
           CALL CGR(Z, NVAR, GR(:,:,nf), UDVR(nf_eff), UDVL(nf_eff), solver)
           call Op_phase(Z,OP_V,Nsigma,nf)
           Phase_array(nf)=Z
        Enddo
        if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Phase_array)
        Phase=product(Phase_array)
        Phase=Phase**N_SUN

      end Subroutine Forces_reset_host

!> @brief Host variant of the slot langevin_forces: the walker data are on the host.
      Logical function Forces_host_on_device(device)
        Type(Device_workspace), intent(in) :: device
        Forces_host_on_device = .false.
      end function Forces_host_on_device

!--------------------------------------------------------------------
!> @brief
!>   Offers the host variant of the slot langevin_forces (Setup_accel, before Forces_declare).
!--------------------------------------------------------------------
      Subroutine Langevin_declare_settings()
        Call Forces_add('host', Forces_pass_host, Forces_reset_host, Forces_host_on_device, ACCEL_STABLE, .false.)
      end Subroutine Langevin_declare_settings

!--------------------------------------------------------------------
!> @brief
!>   Restart cache (KNOWN_ISSUES L4). The forces and determinants stored by the Ltau = 1 measurement
!>   (Tau_m / Tau_p wrap the forces) differ in the last bits from a fresh computation, so a restart that
!>   recomputes them is not byte-identical to an uninterrupted run. Pack writes, for the Langevin_HMC and the
!>   Metropolis_Langevin object that hold forces, [valid flag (1 + Ltau, 0 if not valid), forces (re,im), Det_vec_old, Phase_Det_old (re,im)]
!>   (zeros if not valid, so that the output is deterministic) into cache. On restart the driver reconstructs
!>   this block from the current model before accepting it. No numeric payload from the file is trusted.
!--------------------------------------------------------------------
      Subroutine Langevin_HMC_cache_pack(Langevin_HMC, Metropolis_Langevin, field, cache, cache_ok, ltau)
        Implicit none
        Type(Langevin_HMC_type), intent(in) :: Langevin_HMC, Metropolis_Langevin
        Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
        Real (Kind=Kind(0.d0)), allocatable, intent(inout) :: cache(:)
        Logical, intent(in) :: cache_ok   ! no update after the measurement has changed the configuration
        Integer, intent(in) :: ltau
        Integer :: n
        if (allocated(cache)) deallocate(cache)
        n = total_length(Langevin_HMC, Metropolis_Langevin)
        if (n == 0) return
        allocate(cache(n))
        n = 0
        call pack_one(Langevin_HMC)
        call pack_one(Metropolis_Langevin)
      contains
        subroutine pack_one(obj)
          Type (Langevin_HMC_type), intent(in) :: obj
          Integer :: m
          Logical :: valid
          if (.not. allocated(obj%Forces)) return
          valid = cache_ok .and. obj%matches(field)
          m = size(obj%Forces)
          cache(n+1:n+1+2*m) = 0.d0
          if (valid) then
             cache(n+1) = 1.d0 + ltau
             cache(n+2    :n+1+m  ) = real (reshape(obj%Forces,[m]),Kind(0.d0))
             cache(n+2+m  :n+1+2*m) = aimag(reshape(obj%Forces,[m]))
          endif
          n = n + 1 + 2*m
          if (allocated(obj%Det_vec_old)) then
             m = size(obj%Det_vec_old)
             cache(n+1:n+m+2*size(obj%Phase_Det_old)) = 0.d0
             if (valid) then
                cache(n+1:n+m) = reshape(obj%Det_vec_old,[m])
                cache(n+m+1:n+m+size(obj%Phase_Det_old)) = real(obj%Phase_Det_old,Kind(0.d0))
                cache(n+m+size(obj%Phase_Det_old)+1:n+m+2*size(obj%Phase_Det_old)) = aimag(obj%Phase_Det_old)
             endif
             n = n + m + 2*size(obj%Phase_Det_old)
          endif
        end subroutine pack_one
      end Subroutine Langevin_HMC_cache_pack

      !> @brief Check the shape, Ltau and finite entries of a pure Langevin or HMC checkpoint.
      !> @details Mixed updates never write valid entries. The old format has no parameter identity.
      Logical Function Langevin_restart_candidate(this, cache, ltau)
        Class(Langevin_HMC_type), intent(in) :: this
        Real(Kind=Kind(0.d0)), intent(in) :: cache(:)
        Integer, intent(in) :: ltau

        Langevin_restart_candidate = .false.
        If (this%scheme /= Scheme_HMC .and. this%scheme /= Scheme_Langevin) return
        If (this%scheme == Scheme_Langevin .and. ltau == 0) return
        If (size(cache) /= cache_length(this)) return
        If (.not. all(Is_finite(cache))) return
        Langevin_restart_candidate = cache(1) == 1.d0 + ltau
      End Function Langevin_restart_candidate

      !> @brief Rebuild the HMC determinant for the retained fields, using the same storage as a proposal.
      Subroutine Langevin_rebuild_determinant(this, nsigma, device, udvl, udvst, Stab_nt)
        Use Fields_mod, only: Fields
        Use Global_mod, only: Compute_Fermion_Det
        Class(Langevin_HMC_type), intent(inout) :: this
        Type(Fields), intent(in) :: nsigma
        Type(Device_workspace), intent(in) :: device
        Class(UDV_State), allocatable, intent(inout) :: udvl(:), udvst(:,:)
        Integer, allocatable, intent(in) :: Stab_nt(:)
        Character(len=64) :: storage

        If (this%scheme /= Scheme_HMC) return
        storage = "Full"
        If (Forces_on_device_now(device)) storage = "Empty"
        Call Compute_Fermion_Det(nsigma, this%Phase_Det_old, this%Det_vec_old, udvl, udvst, Stab_nt, storage)
      End Subroutine Langevin_rebuild_determinant

      ! Only Langevin/HMC runs have a cache (a MALA-only run, where just Metropolis_Langevin exists, writes none)
      Integer function total_length(Langevin_HMC, Metropolis_Langevin)
        Type(Langevin_HMC_type), intent(in) :: Langevin_HMC, Metropolis_Langevin
        total_length = 0
        if (.not. allocated(Langevin_HMC%Forces)) return
        total_length = cache_length(Langevin_HMC) + cache_length(Metropolis_Langevin)
      end function total_length

      Integer function cache_length(obj)
        Type (Langevin_HMC_type), intent(in) :: obj
        cache_length = 0
        if (.not. allocated(obj%Forces)) return
        cache_length = 1 + 2*size(obj%Forces)
        if (allocated(obj%Det_vec_old)) cache_length = cache_length + size(obj%Det_vec_old) + 2*size(obj%Phase_Det_old)
      end function cache_length

      
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> Handles a  Langevin sweep.
!>   On input: a) GR is on the first time slice and  the storage is full with
!>                left propagations.   Udvr  and Udvl are on time slice 1.
!>             b) If L_Forces = .T. (.F.) Fermion_Forces  are (not)  provided      
!>                If L_Forces = .F. (.T.) equal time measurements are (not)  carried  out. 
!>   On output: The  field configuration is  updated.  GR, Udvr,  Udvl and Udvst are as on input but with the
!>              updated configuration.  
!> 
!--------------------------------------------------------------------

      SUBROUTINE  Langevin_HMC_update(this, lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, LTAU)
        Use field_state_mod, only: field_view_t
        use Global_mod, only: Compute_Fermion_Det, Compute_Ratio_Global, Predicted_phase
        use Fields_mod, only: Fields
        use replay_mod, only: replay_mode, Replay_decision, REPLAY_HMC
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_HMC, MOVE_MALA_GLOBAL
#endif

        Use slot_measure_mod, only: Measure_workspace
        Implicit none
        Type(Measure_workspace), intent(inout) :: measure
        Type(Device_workspace), intent(inout) :: device
        Type(CGR_workspace), intent(inout) :: solver
        
        Type(field_view_t), intent(in) :: lanes(:)
        class (Langevin_HMC_type) :: this
        CLASS(UDV_State), intent(inout), allocatable, dimension(:  ) :: udvl, udvr
        CLASS(UDV_State), intent(inout), allocatable, dimension(:,:) :: udvst
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase
        Complex (Kind=Kind(0.d0)), intent(inout), allocatable, dimension(:,:)   :: Test
        COMPLEX (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
        Integer, intent(in),  dimension(:), allocatable :: Stab_nt
        Integer, intent(in) :: LOBS_ST, LOBS_EN, LTAU

        !Local
        Integer                   :: N_op, n, nt, n1, n2, i, j, t_leap, nf, nf_eff
        Real    (Kind=Kind(0.d0)) :: X, Xmax,E_kin_old, E_kin_new,log_T0_Proposal_ratio, weight, cluster_size, ranf_val
        Real    (Kind=Kind(0.d0)) :: delta_t_running_old, delta_t_running_new
        Logical                   :: Calc_Obser_eq, toggle
        Real    (Kind=Kind(0.d0)), allocatable :: Det_vec_old(:,:), Det_vec_new(:,:)
        Complex (Kind=Kind(0.d0)), allocatable :: Phase_Det_new(:), Phase_Det_old(:)
        Real    (Kind=Kind(0.d0)), allocatable :: p_tilde(:,:)
        Type    (Fields)           :: nsigma_old
        Character (Len=64)         :: storage
        Complex (Kind=Kind(0.d0))  :: Ratio(2), Phase_old, Ratiotot,Phase_new, Z
        Complex (Kind=Kind(0.d0)), allocatable  :: Forces_old  (:,:)
        Real    (Kind=Kind(0.d0)), allocatable  :: Forces_0_old(:,:)
        Integer,      allocatable :: Flip_list(:,:)
        Complex (Kind=Kind(0.d0))  :: Phase_array(N_FL)

        Call Coverage_untraced(trim(this%Update_scheme), 465)
        If (.not. this%matches(lanes(1)%sigma%f)) Call this%invalidate()
        select case (this%scheme)
        case(Scheme_Langevin)
           Calc_Obser_eq = .True.
           If (LTAU == 1)   Calc_Obser_eq = .false.
           If ( .not. this%L_Forces) &
                &  Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
                &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
           
           Call Control_Langevin   (lanes(1)%report%stats,  this%Forces,Group_Comm )
           
           Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
           ! check: should this be going over all the operators?
           N_op = size(lanes(1)%sigma%f,1)
           !  Determine running time step
           Xmax = 0.d0
           do n = 1,N_op
              do nt = 1,Ltrot
                 X = abs(Real(this%Forces  (n,nt), Kind(0.d0)))
                 if (X > Xmax) Xmax = X
                 X = abs(Real(this%Forces_0(n,nt), Kind(0.d0)))
                 if (X > Xmax) Xmax = X
              enddo
           enddo
           this%Delta_t_running = this%Delta_t_Langevin_HMC 
           If ( Xmax >  this%Max_Force ) this%Delta_t_running = this%Max_Force &
                &                              * this%Delta_t_Langevin_HMC / Xmax
           
           ! check: I think this already ensures only continuous fields are updated
           do n = 1,N_op
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1,Ltrot
                    lanes(1)%sigma%f(n,nt)   = lanes(1)%sigma%f(n,nt)  -  ( this%Forces_0(n,nt) +  &
                         &  real( Phase*this%Forces(n,nt),kind(0.d0)) / Real(Phase,kind(0.d0)) ) * this%Delta_t_running + &
                         &  sqrt( 2.d0 * this%Delta_t_running) * lanes(1)%rng%gaussian()
                 enddo
              endif
           enddo
           Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
           this%L_Forces = .False. 
        case(Scheme_HMC) !("HMC")
           !Calc det[phi] if not stored (used after Leapfrog for acceptance/rejectance step)
           storage = "Full"
           ! device variant of the slot: the storage lives on the device, the host copies are stale.  "Empty" rebuilds the
           ! host storage from nsigma by the host WRAPUL (Compute_Fermion_Det) and so needs nothing from the device.
           If (Forces_on_device_now(device)) storage = "Empty"
           Allocate ( Phase_Det_new(N_FL), Det_vec_new(NDIM,N_FL) )
           Allocate ( Phase_Det_old(N_FL), Det_vec_old(NDIM,N_FL) )
           ! Compute_Fermion_Det fills only N_FL_eff columns; the rest goes into the restart cache
           Det_vec_new = 0.d0; Phase_Det_new = (0.d0,0.d0); Det_vec_old = 0.d0; Phase_Det_old = (0.d0,0.d0)
           If ( .not. this%L_Forces) then
             Call Compute_Fermion_Det(lanes(1)%sigma, Phase_det_old,Det_Vec_old, udvl, udvst, Stab_nt, storage)
           else
             Det_vec_old = this%Det_vec_old
             Phase_det_old = this%Phase_det_old
           endif

           !store old phi
           n1 = size(lanes(1)%sigma%f,1)
           n2 = size(lanes(1)%sigma%f,2)
           Call nsigma_old%make_like(lanes(1)%sigma)
           nsigma_old%f = lanes(1)%sigma%f
           Phase_old = Phase

           !Calc Forces phi (del H / del phi) (Calc_Obser_eq always false everywhere)
           Calc_Obser_eq=.False.
           If ( .not. this%L_Forces) then
              Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
              &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
           else
              ! Phase_old remains the pre-pass value for the acceptance ratio and rollback.
              Phase = this%force_phase
           endif
           !Draw p and store E_kin_old
           allocate(p_tilde(n1,n2))
           E_kin_old=0.0d0
           Do j=1,n2
              do i=1,n1
                 p_tilde(i,j)=lanes(1)%rng%gaussian()
                 E_kin_old=E_kin_old + 0.5*p_tilde(i,j)**2
              enddo
           enddo
           
           !Apply B to Forces from phi
           Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
           this%Forces_0 = this%Forces_0 + real( Phase*this%Forces,kind(0.d0)) / Real(Phase,kind(0.d0))
           call ham%Apply_B_HMC(lanes(1)%sigma, this%Forces_0 ,.false.)
           
           !Do half step update of p
           p_tilde=p_tilde - 0.5*this%Delta_t_Langevin_HMC*this%Forces_0
! #define HMC_invertibility
#ifdef HMC_invertibility
           write(1000,*) lanes(1)%sigma%f
#endif

           !Start Leapfrog loop (Leapfrog_steps)
           Do t_leap=1,this%Leapfrog_Steps
               ! update phi by delta t
               this%Forces_0 = p_tilde
               call ham%Apply_B_HMC(lanes(1)%sigma, this%Forces_0 ,.True.)
               lanes(1)%sigma%f=lanes(1)%sigma%f + this%Delta_t_Langevin_HMC*this%Forces_0
#ifdef HMC_invertibility
               write(1000+t_leap,*) lanes(1)%sigma%f
#endif

               ! reset storage
               Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
               ! if last step
               X=1.0d0
               if (t_leap == this%Leapfrog_Steps) then
                  ! calc det[phi']
                  Call Compute_Fermion_Det(lanes(1)%sigma, Phase_det_new,Det_Vec_new, udvl, udvst, Stab_nt, storage)
                  ! LATER (optimization idea): save Phase, GR, udvr, udvl (move calc det out of the loop)
                  ! reduce delta t by 1/2
                  X=0.5d0
               endif
               ! calc forces (Calc_Obser_eq false)
               Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
                                  &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
               !Apply B to Forces from phi
               Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
               this%Forces_0 = this%Forces_0 + real( Phase*this%Forces,kind(0.d0)) / Real(Phase,kind(0.d0))
               call ham%Apply_B_HMC(lanes(1)%sigma, this%Forces_0 ,.false.)

               ! update p by delta t UNLESS last step, then delta t / 2
               p_tilde=p_tilde - X*this%Delta_t_Langevin_HMC*this%Forces_0
           enddo

#ifdef HMC_invertibility
           p_tilde=-p_tilde
           !Do half step update of p
           p_tilde=p_tilde - 0.5*this%Delta_t_Langevin_HMC*this%Forces_0
           write(2000+this%Leapfrog_Steps,*) lanes(1)%sigma%f

           !Start Leapfrog loop (Leapfrog_steps)
           Do t_leap=1,this%Leapfrog_Steps
               ! update phi by delta t
               this%Forces_0 = p_tilde
               call ham%Apply_B_HMC(lanes(1)%sigma, this%Forces_0 ,.True.)
               lanes(1)%sigma%f=lanes(1)%sigma%f + this%Delta_t_Langevin_HMC*this%Forces_0
               write(2000+this%Leapfrog_Steps-t_leap,*) lanes(1)%sigma%f

               ! reset storage
               Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
               ! if last step
               X=1.0d0
               if (t_leap == this%Leapfrog_Steps) then
                  ! calc det[phi']
                  Call Compute_Fermion_Det(lanes(1)%sigma, Phase_det_new,Det_Vec_new, udvl, udvst, Stab_nt, storage)
                  ! LATER (optimization idea): save Phase, GR, udvr, udvl (move calc det out of the loop)
                  ! reduce delta t by 1/2
                  X=0.5d0
               endif
               ! calc forces (Calc_Obser_eq false)
               Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
                                  &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
               !Apply B to Forces from phi
               Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
               this%Forces_0 = this%Forces_0 + real( Phase*this%Forces,kind(0.d0)) / Real(Phase,kind(0.d0))
               call ham%Apply_B_HMC(lanes(1)%sigma, this%Forces_0 ,.false.)

               ! update p by delta t UNLESS last step, then delta t / 2
               p_tilde=p_tilde - X*this%Delta_t_Langevin_HMC*this%Forces_0
           enddo
#endif
           !(LATER (optimization idea) restore Phase, GR, udvr, udvl if calc det moved here)
           !calc ratio
           E_kin_new=0.0d0
           Do j=1,n2
              do i=1,n1
                 E_kin_new=E_kin_new + 0.5*p_tilde(i,j)**2
              enddo
           enddo
           log_T0_Proposal_ratio= - E_kin_new + E_kin_old 
           Ratiotot = Compute_Ratio_Global(lanes(1)%sigma, Phase_Det_old, Phase_Det_new, &
                &                          Det_vec_old, Det_vec_new, nsigma_old, log_T0_Proposal_ratio, Ratio)
           Weight = abs(  real( Phase_old * Ratiotot, kind=Kind(0.d0))/real(Phase_old,kind=Kind(0.d0)) )

           Phase_array=1.0d0
           Do nf_eff = 1,N_Fl_eff
              nf=Calc_Fl_map(nf_eff)
              Phase_array(nf) = Phase_det_new(nf_eff)
              Call Op_phase(Phase_array(nf),OP_V,lanes(1)%sigma,nf)
           Enddo
           if (reconstruction_needed) call ham%weight_reconstruction(lanes(1)%sigma, Phase_array)
           Phase_new=product(Phase_array)
           Phase_new=Phase_new**N_SUN

           TOGGLE = .false.
           ranf_val = lanes(1)%rng%uniform()
           if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_HMC, Weight, ranf_val,lanes(1)%rng%position())
           if ( Weight > ranf_val )  Then
              TOGGLE = .true.
              ! store det[phi']
              this%Det_vec_old   = Det_vec_new
              this%Phase_Det_old = Phase_det_new
              Phase = Phase_new
           else
              ! store det[phi]
              this%Det_vec_old   = Det_vec_old
              this%Phase_Det_old = Phase_det_old
              ! restore phi
              lanes(1)%sigma%f = nsigma_old%f
              Phase = Phase_old
           endif
#ifdef ALF_TRACE_UPDATES
           Call Trace_update_write(lanes(1)%report, MOVE_HMC, 0, 0, Ratiotot, Weight, ranf_val, TOGGLE, Phase)
#endif

           ! The last leapfrog force may describe a rejected configuration.
           ! The caller refreshes it before any subsequent trajectory.
           Call this%invalidate()
           ! Keep track of the HMC acceptance rate and precision
           if (Predicted_phase(Phase_old, Ratiotot, Ratio, Z)) Call Control_PrecisionP_HMC(lanes(1)%report%stats, Z,Phase_new)
           cluster_size=dble(size(lanes(1)%sigma%f))
           Call Control_upgrade_HMC(lanes(1)%report%stats, TOGGLE)


           ! reset storage
           Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
           !if accepted 
           ! LATER (optimization idea) restore Phase, GR, udvr, udvl and don't reset storage

           Deallocate ( Phase_Det_new, Det_vec_new, Phase_Det_old, Det_vec_old )

        case(Scheme_MALA) !("MALA")

           n1 = size(lanes(1)%sigma%f,1)
           n2 = size(lanes(1)%sigma%f,2)
           Call nsigma_old%make_like(lanes(1)%sigma)
           nsigma_old%f = lanes(1)%sigma%f
           Phase_old    = Phase

           Allocate ( Phase_Det_new(N_FL), Det_vec_new(NDIM,N_FL))
           Allocate ( Phase_Det_old(N_FL), Det_vec_old(NDIM,N_FL))
           Det_vec_new = 0.d0; Phase_Det_new = (0.d0,0.d0); Det_vec_old = 0.d0; Phase_Det_old = (0.d0,0.d0)
           Allocate ( Forces_old(n1,n2)  , Forces_0_old(n1,n2) )
           Allocate ( Flip_list(Size(lanes(1)%sigma%f,1),size(lanes(1)%sigma%f,2)) )

           storage = "Full"
           ! device variant of the slot: host udvl/udvst are stale, rebuild them on the host (see the HMC branch)
           If (Forces_on_device_now(device)) storage = "Empty"
           If ( .not. this%L_Forces) then
             Call Compute_Fermion_Det(lanes(1)%sigma, Phase_det_old,Det_Vec_old, udvl, udvst, Stab_nt, storage)
           else
             Det_vec_old = this%Det_vec_old
             Phase_det_old = this%Phase_det_old
           endif

           Calc_Obser_eq = .false.
           If ( .not. this%L_Forces) then
              Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
              &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
           endif
           Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
           forces_old   = this%Forces
           forces_0_old = this%Forces_0
           
           call ham%Global_MALA_move(lanes(1)%sigma, lanes(1)%rng, Flip_list)

           call Control_MALA_Global(lanes(1)%report%stats, forces_old, forces_0_old, flip_list)

           Xmax = 0.d0
           do n = 1,n1
              do nt = 1,n2
                 if ( flip_list(n,nt) == 1 ) then
                    X = abs(Real(this%Forces  (n,nt), Kind(0.d0)))
                    if (X > Xmax) Xmax = X
                    X = abs(Real(this%Forces_0(n,nt), Kind(0.d0)))
                    if (X > Xmax) Xmax = X
                 endif
              enddo
           enddo
           Delta_t_running_old = this%Delta_t_Langevin_HMC
           If (Xmax > this%Max_Force) Delta_t_running_old = this%Max_Force*this%Delta_t_Langevin_HMC/Xmax

           do n = 1, n1
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1, n2
                    if ( flip_list(n,nt) == 1 ) then
                       lanes(1)%sigma%f(n,nt)   = lanes(1)%sigma%f(n,nt)  -  ( this%Forces_0(n,nt) +  &
                            &  real( Phase*this%Forces(n,nt),kind(0.d0)) / Real(Phase,kind(0.d0)) ) * Delta_t_running_old + &
                            &  sqrt( 2.d0 * Delta_t_running_old) * lanes(1)%rng%gaussian()
                    endif
                 enddo
              endif
           enddo

           Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
           Call Compute_Fermion_Det(lanes(1)%sigma, Phase_det_new,Det_Vec_new, udvl, udvst, Stab_nt, storage)
           Call this%calc_Forces(lanes, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst,&
                   &  LOBS_ST, LOBS_EN, Calc_Obser_eq )
           Call ham%Ham_Langevin_HMC_S0(lanes(1)%sigma,  this%Forces_0)
           call Control_MALA_Global(lanes(1)%report%stats, this%forces, this%forces_0, flip_list)

           Xmax = 0.d0
           do n = 1,n1
              do nt = 1,n2
                 if ( flip_list(n,nt) == 1 ) then
                    X = abs(Real(this%Forces  (n,nt), Kind(0.d0)))
                    if (X > Xmax) Xmax = X
                    X = abs(Real(this%Forces_0(n,nt), Kind(0.d0)))
                    if (X > Xmax) Xmax = X
                 endif
              enddo
           enddo
           Delta_t_running_new = this%Delta_t_Langevin_HMC
           If (Xmax > this%Max_Force) Delta_t_running_new = this%Max_Force*this%Delta_t_Langevin_HMC/Xmax

           
           log_T0_Proposal_ratio = 0.d0
           do n = 1, n1
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1, n2
                    if ( flip_list(n,nt) == 1 ) then
                       log_T0_Proposal_ratio = log_t0_proposal_ratio  +  & 
                         &  0.5d0 * log(Delta_t_running_old/Delta_t_running_new)  &
                         & -0.25d0/Delta_t_running_new * (Abs(nsigma_old%f(n,nt) - lanes(1)%sigma%f(n,nt) + &
                         & Delta_t_running_new*(this%forces_0(n,nt) +  real( Phase*this%forces(n,nt),kind(0.d0)) &
                         &   / Real(Phase,kind(0.d0))) )**2 )  & 
                         & + 0.25d0/Delta_t_running_old * ( &
                         & Abs(lanes(1)%sigma%f(n,nt) - nsigma_old%f(n,nt) + Delta_t_running_old*(forces_0_old(n,nt) + &
                         & real( phase_old*forces_old(n,nt),kind(0.d0)) / Real(phase_old,kind(0.d0)))  )**2 ) 
                    endif
                 enddo
              endif
           enddo 
           

           Ratiotot = Compute_Ratio_Global(lanes(1)%sigma, Phase_Det_old, Phase_Det_new, &
                &                          Det_vec_old, Det_vec_new, nsigma_old, log_T0_Proposal_ratio, Ratio)
           Weight = abs(  real( Phase_old * Ratiotot, kind=Kind(0.d0))/real(Phase_old,kind=Kind(0.d0)) )


           TOGGLE = .false.
           ranf_val = lanes(1)%rng%uniform()
           if (replay_mode /= 0) call Replay_decision(lanes(1)%report,REPLAY_HMC, Weight, ranf_val,lanes(1)%rng%position())
           if ( Weight > ranf_val )  Then
              TOGGLE = .true.
              this%Det_vec_old   = Det_vec_new
              this%Phase_Det_old = Phase_det_new
           else
              this%Det_vec_old   = Det_vec_old
              this%Phase_Det_old = Phase_det_old
              lanes(1)%sigma%f = nsigma_old%f
              this%Forces   = forces_old
              this%Forces_0 = forces_0_old
           endif
#ifdef ALF_TRACE_UPDATES
           Call Trace_update_write(lanes(1)%report, MOVE_MALA_GLOBAL, 0, 0, Ratiotot, Weight, ranf_val, TOGGLE, &
                & merge(Phase, Phase_old, TOGGLE))
#endif

           if (Predicted_phase(Phase_old, Ratiotot, Ratio, Z)) Call Control_PrecisionP_MALA(lanes(1)%report%stats, Z,Phase)
           Call Control_upgrade_MALA(lanes(1)%report%stats, TOGGLE)

           Call Langevin_HMC_Reset_storage(solver, device, lanes(1)%sigma, Phase, GR, udvr, udvl, Stab_nt, udvst)

           deallocate ( Phase_Det_new, Det_vec_new )
           deallocate ( Phase_Det_old, Det_vec_old )
           deallocate ( Forces_old   , Forces_0_old)
           deallocate ( Flip_list )

        case default
           WRITE(error_unit,*) 'Unknown Global_update_scheme ', trim(this%Update_scheme) 
           WRITE(error_unit,*) 'Global_update_scheme is Langevin or HMC'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        end select
           
      end SUBROUTINE Langevin_HMC_update
     
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!>       Allocates space for Forces 
!>       Checks that all fields are of tpye 3
!>       Sets default running time step 
!--------------------------------------------------------------------

      
      SUBROUTINE  Langevin_HMC_setup(this, nsigma, Langevin,HMC, MALA, Delta_t_Langevin_HMC, Max_Force, Leapfrog_steps )
        Use Fields_mod, only: Fields

        Implicit none

        
        Type(Fields), intent(in) :: nsigma
        Integer :: Nr,Nt, I

        class (Langevin_HMC_type) :: this

        Logical                  , Intent(in)   :: Langevin, HMC, MALA
        Integer                  , Intent(in)   :: Leapfrog_steps
        Real    (Kind=Kind(0.d0)), Intent(in)   :: Delta_t_Langevin_HMC, Max_Force

        !Local
        Integer ::  IERR
        Logical ::  lexist
        Real (Kind=Kind(0.d0)) :: X
        INTEGER                :: ISIZE, IRANK
        ISIZE = comm_world_size()
        IRANK = comm_world_rank()
        

        If (Langevin) then 
           !  Check that all  fields are of type 3
           Nr = size(nsigma%f,1)
           Nt = size(nsigma%f,2)
           Do i = 1, Nr
              if ( nsigma%t(i) /= 3 ) then
                 WRITE(error_unit,*) 'For the Langevin runs, all fields have to be of type 3'
                 CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
              endif
           enddo
           Allocate ( this%Forces(Nr,Nt),  this%Forces_0(Nr,Nt) )
           this%Update_scheme        =  "Langevin"
           this%scheme               =  Scheme_Langevin
           this%Delta_t_Langevin_HMC =  Delta_t_Langevin_HMC
           this%Max_Force            =  Max_Force
           this%L_Forces             = .False.

           lexist = .false.
           If (history_wanted) Inquire(file="Langevin_time_steps",exist=lexist)
           if (lexist) then
              IF (IRANK == 0) THEN
                 OPEN(UNIT=10,FILE="Langevin_time_steps",STATUS='OLD',ACTION='READ',IOSTAT=IERR)
                 If (IERR /= 0) then
                    Write(error_unit,*) 'Cannot open Langevin_time_steps'
                    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
                 Endif
                 Call Read_step(10, this%Delta_t_running)
                 DO I = 1,ISIZE-1
                    Call Read_step(10, X)
                    CALL comm_send(X, I, I+1024)
                 ENDDO
                 Close(10)
              ELSE
                 CALL comm_recv(X, 0, IRANK + 1024)
                 this%Delta_t_running = X
              ENDIF
           else
              this%Delta_t_running      =  Delta_t_Langevin_HMC
           endif
           If (allocated(selected_step)) this%Delta_t_running = selected_step
        elseif (HMC) then
           !  Check that all  fields are of type 3
           !  Check: Shouldn't have to be all type 3 --should be able to update discrete sequentially
           Nr = size(nsigma%f,1)
           Nt = size(nsigma%f,2)
           Do i = 1, Nr
              if ( nsigma%t(i) /= 3 ) then
                 WRITE(error_unit,*) 'For the current HMC runs, all fields have to be of type 3'
                 CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
              endif
           enddo
           Allocate ( this%Forces(Nr,Nt),  this%Forces_0(Nr,Nt) )
           Allocate ( this%Det_vec_old(NDIM,N_FL), this%Phase_Det_old(N_FL) )
           this%Det_vec_old = 0.d0; this%Phase_Det_old = (0.d0,0.d0)
           this%Update_scheme        =  "HMC"
           this%scheme               =  Scheme_HMC
           this%Delta_t_Langevin_HMC =  Delta_t_Langevin_HMC
           this%Max_Force            =  Max_Force
           this%L_Forces             = .False.
           this%Leapfrog_Steps       =  Leapfrog_steps
           this%Delta_t_running      =  1.0d0
         !   WRITE(error_unit,*) 'HMC  step is not yet implemented'
         !   CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        elseif (MALA) then
           Nr = size(nsigma%f,1)
           Nt = size(nsigma%f,2)
           Do i = 1, Nr
              if ( nsigma%t(i) /= 3 ) then
                 write(output_unit,*)
                 WRITE(output_unit,*) 'Warning:    Not all fields are of type 3.'
                 WRITE(output_unit,*) 'Fields that are not of type 3 will not be updated in MALA updates.'
                 write(output_unit,*)
                 exit
              endif
           enddo
           Allocate ( this%Forces(Nr,Nt),  this%Forces_0(Nr,Nt) )
           Allocate ( this%Det_vec_old(NDIM,N_FL), this%Phase_Det_old(N_FL) )
           this%Det_vec_old = 0.d0; this%Phase_Det_old = (0.d0,0.d0)
           this%Update_scheme        =  "MALA"
           this%scheme               =  Scheme_MALA
           this%Delta_t_Langevin_HMC =  Delta_t_Langevin_HMC
           this%Max_Force            =  Max_Force
           this%L_Forces             = .False.
           this%Delta_t_running      =  1.0d0
        else
           this%Update_scheme        =  "None"
        endif
        
      Contains
        Subroutine Read_step(unit, step)
          Integer, intent(in) :: unit
          Real(Kind=Kind(0.d0)), intent(out) :: step
          Integer :: stat

          step = 0.d0
          Read(unit,*,iostat=stat) step
          If (stat == 0) then
             If (Is_finite(step)) then
                If (step > 0.d0) return
             Endif
          Endif
          Write(error_unit,*) 'Langevin_time_steps needs one finite positive step per rank'
          Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        End Subroutine Read_step
      end SUBROUTINE Langevin_HMC_setup

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!>       Deallocates space for forces  and prints out running time step
!--------------------------------------------------------------------

      SUBROUTINE  Langevin_HMC_clear(this) 

        Implicit none

        class (Langevin_HMC_type) :: this

        !Local
        Integer :: IERR

        Real (Kind=Kind(0.d0)) :: X
        INTEGER                :: I
        INTEGER                :: ISIZE, IRANK
        ISIZE = comm_world_size()
        IRANK = comm_world_rank()

        select case (this%scheme) !(trim(this%Update_scheme))
        case(Scheme_Langevin) !("Langevin")
           If (history_output) then
              IF (IRANK .ne. 0) THEN
                 CALL comm_send(this%Delta_t_running, 0, Irank + 1024)
              ELSE
                 OPEN(UNIT=10,FILE="Langevin_time_steps",STATUS='Unknown',IOSTAT=IERR)
                 Write(10,*) this%Delta_t_running
                 Do I = 1, Isize-1
                    CALL comm_recv(X, I, I + 1024)
                    Write(10,*) X
                 enddo
                 Close(10)
              ENDIF
           Endif
           Deallocate ( this%Forces, this%Forces_0 )
        case(Scheme_HMC) !("HMC")
           Deallocate ( this%Forces, this%Forces_0 )
           Deallocate ( this%Det_vec_old, this%Phase_Det_old )
         !   WRITE(error_unit,*) 'HMC  step is not yet implemented'
         !   CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        case(Scheme_MALA)
           Deallocate ( this%Forces, this%Forces_0 )
           Deallocate ( this%Det_vec_old, this%Phase_Det_old )
        case default
        end select
        If (allocated(this%cached_field)) deallocate(this%cached_field)
        Call this%invalidate()
        this%scheme = Scheme_none
        this%Update_scheme = "None"
      end SUBROUTINE Langevin_HMC_clear

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Bind the joint force and determinant cache to the retained configuration.
!> @details The model and integrator are fixed for the lifetime of this instance.
      Subroutine Langevin_remember(this, field, phase)
        Class(Langevin_HMC_type), intent(inout) :: this
        Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:), phase
        this%force_phase = phase
        If (.not. allocated(this%cached_field)) allocate(this%cached_field(size(field,1),size(field,2)))
        this%cached_field(:,:) = field
        this%L_Forces = .true.
      End Subroutine Langevin_remember

!> @brief Drop both forces and determinants before an incompatible change.
      Subroutine Langevin_invalidate(this)
        Class(Langevin_HMC_type), intent(inout) :: this
        this%L_Forces = .false.
      End Subroutine Langevin_invalidate

!> @brief Reject stale data even after an out-of-band edit of a field.
      Logical Function Langevin_matches(this, field)
        Class(Langevin_HMC_type), intent(in) :: this
        Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
        Langevin_matches = .false.
        If (.not. this%L_Forces) return
        If (any(shape(this%cached_field) /= shape(field))) return
        Langevin_matches = all(this%cached_field == field)
      End Function Langevin_matches

!> @brief
!>       Returns Update_scheme
!--------------------------------------------------------------------
      function Langevin_HMC_get_Update_scheme(this)
        Implicit none
        
        class (Langevin_HMC_type) :: this
        
        Character (Len=64) :: Langevin_HMC_get_Update_scheme
        
        Langevin_HMC_get_Update_scheme =  this%Update_scheme
        
      end function Langevin_HMC_get_Update_scheme

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!>       Returns Delta_t_running
!--------------------------------------------------------------------
      function Langevin_HMC_get_Delta_t_running(this)
        Implicit none
        
        class (Langevin_HMC_type) :: this
        Real(Kind=Kind(0.d0)) :: Langevin_HMC_get_Delta_t_running
        Langevin_HMC_get_Delta_t_running = this%Delta_t_running
      end function Langevin_HMC_get_Delta_t_running

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!>       Returns Force for a given operator n and time slice ntau
!--------------------------------------------------------------------
      function calculate_Force(nsigma, n,ntau,gr)
        Use Fields_mod, only: Fields
        Implicit none
        
        Type(Fields), intent(in) :: nsigma
        complex(Kind=Kind(0.d0)) :: calculate_Force
        integer, intent(in) :: n, ntau
        Complex (Kind=Kind(0.d0)), intent(in), dimension(:,:,:) :: Gr

        integer :: nf_eff, nf, i, j
        Complex (Kind=Kind(0.d0)) :: Z(N_FL), Z1, g_loc, force

        force = cmplx(0.d0, 0.d0, kind(0.d0))
        If (Op_V(n,1)%type == 3) then
           Z = cmplx(0.d0,0.d0,Kind(0.d0))
           Do nf_eff = 1, N_Fl_eff
              nf=Calc_FL_map(nf_eff)
              do I = 1,size(OP_V(n,nf)%P,1)
                 do J = 1,size(OP_V(n,nf)%P,1)
                    Z1 =  cmplx(0.d0,0.d0,Kind(0.d0))
                    if ( I == J ) Z1 = cmplx(1.d0,0.d0,Kind(0.d0))
                    Z(nf)  = Z(nf) +  Op_V(n,nf)%O(I,J) * ( Z1 - Gr(Op_V(n,nf)%P(J),Op_V(n,nf)%P(I), nf) )
                 Enddo
              Enddo
              Z(nf)  = Z(nf) + Op_V(n,nf)%alpha
           Enddo
           if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Z)
           Do nf = 1, N_Fl
              g_loc = Op_V(n,nf)%g
              if (Op_V(n,nf)%get_g_t_alloc() ) g_loc = Op_V(n,nf)%g_t(ntau)
              force =  force - g_loc * Z(nf) * cmplx(real(N_SUN,Kind(0.d0)), 0.d0, Kind(0.d0))
           Enddo
        endif
      
        calculate_Force = force

      end function calculate_Force

    end Module Langevin_HMC_mod
