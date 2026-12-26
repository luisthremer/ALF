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
        
        Use model_turn_mod, only: Model_enter, Model_leave
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
        Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Ltrot, Op_V, &
             &                      Projector, WF_L, WF_R, Group_Comm, reconstruction_needed
        Use Control, only: Control_Langevin, Control_MALA_Global, Control_PrecisionG, Control_PrecisionP, &
             &             Control_PrecisionP_HMC, Control_PrecisionP_MALA, Control_Upgrade_HMC, &
             &             Control_Upgrade_MALA
        Use accelerate_mod, only: Measure_eq, Local_force
        Use field_state_mod, only: field_view_t
        Use slot_measure_mod, only: Measure_workspace
        Use weight_phase_mod, only: g_check_t, Assemble_phase, Finish_phase, Predicted_phase
        Use stack_rebuild_mod, only: Stack_rebuild_host, Stack_start_host, Stack_refresh_host, Force_slice_host
        Use Global_mod, only: Stack_det_host
        Use iso_fortran_env, only: output_unit, error_unit
        Use comm_mod, only: comm_world_rank, comm_world_size, comm_send, comm_recv
        Use fs_mod, only: Write_file, Rename_path, Remove_path
        Use slot_forces_mod, only: stack_t, Stack_rebuild, Stack_start, Stack_refresh, Stack_det, Force_slice, Forces_add
        Use accel_config_mod, only: ACCEL_STABLE
        Use accel_coverage_mod, only: Coverage_untraced

        
        Implicit none

        Private
        
        ! Where a continuation takes its step from (#373): the walker's record, or Langevin_time_steps.
        Logical, save :: history_wanted = .true., history_output = .true.
        Real (Kind=Kind(0.d0)), allocatable, save :: selected_step

        Public :: Langevin_history_select, Langevin_step_select, Langevin_cache_layout
        Public :: Langevin_HMC_type, langevin_ref_t, Langevin_HMC_update, Langevin_HMC_Forces, Wrapgrup_Forces, &
             &         Langevin_HMC_Reset_storage, &
             &         calculate_Force, &
             &         Langevin_HMC_cache_pack, Langevin_declare_settings
        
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
           procedure  ::    restart_candidate    => Langevin_restart_candidate
           procedure  ::    rebuild_determinant  => Langevin_rebuild_determinant
           procedure  ::    remember             => Langevin_remember
           procedure  ::    invalidate           => Langevin_invalidate
           procedure  ::    matches              => Langevin_matches
           procedure  ::    get_Update_scheme    => Langevin_HMC_get_Update_scheme
           procedure  ::    get_Delta_t_running  => Langevin_HMC_get_Delta_t_running
        end type Langevin_HMC_type

        !> The solver of one walker of a group. The walkers own the solvers.
        Type langevin_ref_t
           Type (Langevin_HMC_type), pointer :: p => null()
        end type langevin_ref_t


           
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
!> skip both.
!--------------------------------------------------------------------
      Subroutine Langevin_history_select(read_history, write_history)
        Logical, intent(in) :: read_history
        Logical, intent(in), optional :: write_history

        history_wanted = read_history
        history_output = .true.
        If (present(write_history)) history_output = write_history
      End Subroutine Langevin_history_select

!> @brief The step of the walker that is set up next, from its own record; without it the history or the parameter counts.
      Subroutine Langevin_step_select(step)
        Real (Kind=Kind(0.d0)), intent(in), optional :: step
        If (allocated(selected_step)) Deallocate(selected_step)
        If (present(step)) selected_step = step
      End Subroutine Langevin_step_select

!--------------------------------------------------------------------
!> @brief
!> Forces of every field of a walker group from a pass from slice 0 up to Ltrot, with the equal-time measurement of the
!> slices LOBS_ST..LOBS_EN if Calc_Obser_eq.
!> @details
!> On entry the left storage is full and G is on slice 0. On exit G is on slice Ltrot; the storage is not changed.
!> Phase follows G at every stabilisation slice. this, lanes, Phase, stack and the last index of GR: one entry per walker,
!> neighbours in their group.
!--------------------------------------------------------------------
      SUBROUTINE  Langevin_HMC_Forces(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, Calc_Obser_eq)
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure
        Integer, intent(in) :: LOBS_ST, LOBS_EN
        Logical, intent(in) :: Calc_Obser_eq

        Integer :: nst, nt, w
        Complex (Kind=Kind(0.d0)) :: Phase_array(N_FL,size(lanes))
        Type(g_check_t) :: chk(N_FL,size(lanes))

        Do w = 1, size(lanes)
           this(w)%p%Forces = cmplx(0.d0,0.d0,Kind(0.d0))
        Enddo
        Call Stack_start(lanes, stack)
        nst = 1
        DO nt = 1, LTROT
           Call Wrapgrup_Forces(this, lanes, GR, nt)
           If (nt == stack(1)%stab_nt(nst)) then
              Call Stack_refresh(lanes, stack, nst, GR, Ndim, N_FL, size(lanes), Phase_array, chk)
              Do w = 1, size(lanes)
                 Call Finish_phase(lanes(w)%sigma, lanes(w)%report%stats, chk(:,w), Phase_array(:,w), Phase(w))
              Enddo
              nst = nst + 1
           ENDIF
           IF (nt >= LOBS_ST .AND. nt <= LOBS_EN .and. Calc_Obser_eq) &
                & CALL Measure_eq(measure, lanes, GR, Ndim, N_FL, size(lanes), Phase, nt, &
                &                [(this(w)%p%Delta_t_running, w=1,size(lanes))])
        enddo
      end SUBROUTINE Langevin_HMC_Forces

!--------------------------------------------------------------------
!> @brief
!> G of every walker from slice nt-1 to slice nt, and the forces of the fields of slice nt on the way.
!--------------------------------------------------------------------
      Subroutine  Wrapgrup_Forces(this, lanes, Gr, nt)
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Gr(Ndim,Ndim,N_FL,size(lanes))
        Integer, intent(in) :: nt
        Complex (Kind=Kind(0.d0)) :: Z(N_FL,size(Op_V,1),size(lanes))
        Integer :: n, w

        Call Force_slice(lanes, Gr, Ndim, N_FL, size(lanes), nt, size(Op_V,1), Z)
        Do w = 1, size(lanes)
           Do n = 1, size(Op_V,1)
              this(w)%p%Forces(n,nt) = Force_combine(lanes(w)%sigma, n, nt, Z(:,n,w))
           Enddo
        Enddo
      end Subroutine Wrapgrup_Forces

!--------------------------------------------------------------------
!> @brief
!> Force of the field n at slice nt from Z(nf) = sum_ij O_ij (delta_ij - G_ji) of the computed flavours: alpha term,
!> reconstruction of the other flavours, coupling and N_SUN. Zero for a field that is not continuous.
!--------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) function Force_combine(nsigma, n, nt, Z)
        Use Fields_mod, only: Fields
        Type(Fields), intent(in) :: nsigma
        Integer, intent(in) :: n, nt
        Complex (Kind=Kind(0.d0)), intent(inout) :: Z(:)
        Complex (Kind=Kind(0.d0)) :: g_loc
        Integer :: nf, nf_eff

        Force_combine = cmplx(0.d0,0.d0,Kind(0.d0))
        If (Op_V(n,1)%type /= 3) return
        Do nf_eff = 1, N_Fl_eff
           nf = Calc_FL_map(nf_eff)
           Z(nf) = Z(nf) + Op_V(n,nf)%alpha
        Enddo
        Call Model_enter()
        if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Z)
        Call Model_leave()
        Do nf = 1, N_Fl
           g_loc = Op_V(n,nf)%g
           if (Op_V(n,nf)%get_g_t_alloc() ) g_loc = Op_V(n,nf)%g_t(nt)
           Force_combine = Force_combine - g_loc * Z(nf) * cmplx(real(N_SUN,Kind(0.d0)), 0.d0, Kind(0.d0))
        Enddo
      end function Force_combine

!--------------------------------------------------------------------
!> @brief
!> Stack, G at slice 0 and phase of every walker from its fields.
!--------------------------------------------------------------------
      Subroutine Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)
        Type(field_view_t), intent(in) :: lanes(:)
        Type(stack_t), intent(inout) :: stack(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Complex (Kind=Kind(0.d0)) :: Phase_array(N_FL,size(lanes))
        Integer :: w
        Call Stack_rebuild(lanes, stack, GR, Ndim, N_FL, size(lanes), .false., Phase_array)
        Do w = 1, size(lanes)
           Call Assemble_phase(lanes(w)%sigma, Phase_array(:,w), Phase(w))
        Enddo
      end Subroutine Langevin_HMC_Reset_storage

!--------------------------------------------------------------------
!> @brief
!>   Offers the host variant of the slot langevin_forces (Setup_accel, before Forces_declare).
!--------------------------------------------------------------------
      Subroutine Langevin_declare_settings()
        Call Forces_add('host', Stack_rebuild_host, Stack_start_host, Stack_refresh_host, Stack_det_host, Force_slice_host, ACCEL_STABLE, .false.)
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
      Subroutine Langevin_rebuild_determinant(this, lanes, stack)
        Class(Langevin_HMC_type), intent(inout) :: this
        Type(field_view_t), intent(in) :: lanes(1)
        Type(stack_t), intent(inout) :: stack(1)
        Real    (Kind=Kind(0.d0)), allocatable :: det_vec(:,:,:)
        Complex (Kind=Kind(0.d0)), allocatable :: phase_det(:,:)

        If (this%scheme /= Scheme_HMC) return
        Allocate (det_vec(Ndim,N_FL,1), phase_det(N_FL,1))
        det_vec(:,:,1) = this%Det_vec_old
        phase_det(:,1) = this%Phase_Det_old
        Call Stack_det(lanes, stack, .false., phase_det, det_vec)
        this%Det_vec_old = det_vec(:,:,1)
        this%Phase_Det_old = phase_det(:,1)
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
!> Handles a  Langevin sweep, an HMC trajectory or a global MALA move of every walker of a group.
!>   On input: a) GR is on the first time slice and  the storage is full with
!>                left propagations.   Udvr  and Udvl are on time slice 1.
!>             b) If L_Forces = .T. (.F.) Fermion_Forces  are (not)  provided      
!>                If L_Forces = .F. (.T.) equal time measurements are (not)  carried  out. 
!>   On output: The  field configuration is  updated.  GR, Udvr,  Udvl and Udvst are as on input but with the
!>              updated configuration.  
!> @details
!> The walkers move in step: the stack, the forces, the determinants and the measurements are those of the group. Every
!> walker keeps its own fields, momenta, random numbers, time step and decision, so its results do not depend on the group.
!--------------------------------------------------------------------

      SUBROUTINE  Langevin_HMC_update(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, LTAU)
        Implicit none

        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure
        Integer, intent(in) :: LOBS_ST, LOBS_EN, LTAU
        Integer :: w

        Call Coverage_untraced(trim(this(1)%p%Update_scheme), 465)
        Do w = 1, size(lanes)
           If (.not. this(w)%p%matches(lanes(w)%sigma%f)) Call this(w)%p%invalidate()
        Enddo
        select case (this(1)%p%scheme)
        case(Scheme_Langevin)
           Call Langevin_step(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, LTAU /= 1)
        case(Scheme_HMC) !("HMC")
           Call HMC_step(this, lanes, Phase, GR, stack, measure)
        case(Scheme_MALA) !("MALA")
           Call MALA_step(this, lanes, Phase, GR, stack, measure)
        case default
           WRITE(error_unit,*) 'Unknown Global_update_scheme ', trim(this(1)%p%Update_scheme) 
           WRITE(error_unit,*) 'Global_update_scheme is Langevin or HMC'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        end select
      end SUBROUTINE Langevin_HMC_update

!--------------------------------------------------------------------
!> @brief
!> Forces of the walkers whose stored ones do not belong to their fields; with det_vec and phase_det the determinants of
!> these walkers before the pass. The other walkers are not touched.
!--------------------------------------------------------------------
      Subroutine Missing_forces(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, Calc_Obser_eq, phase_det, det_vec)
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure
        Integer, intent(in) :: LOBS_ST, LOBS_EN
        Logical, intent(in) :: Calc_Obser_eq
        Complex (Kind=Kind(0.d0)), optional, intent(inout) :: phase_det(:,:)
        Real    (Kind=Kind(0.d0)), optional, intent(inout) :: det_vec(:,:,:)
        Integer :: a, b

        a = 1
        Do while (a <= size(lanes))
           If (this(a)%p%L_Forces) then
              a = a+1
              cycle
           Endif
           b = a
           Do while (b < size(lanes))
              If (this(b+1)%p%L_Forces) exit
              b = b+1
           Enddo
           If (present(det_vec)) Call Stack_det(lanes(a:b), stack(a:b), .false., phase_det(:,a:b), det_vec(:,:,a:b))
           Call Langevin_HMC_Forces(this(a:b), lanes(a:b), Phase(a:b), GR(:,:,:,a:b), stack(a:b), measure, &
                &                   LOBS_ST, LOBS_EN, Calc_Obser_eq)
           a = b+1
        Enddo
      end Subroutine Missing_forces

!> @brief The forces of the bosonic action, in Forces_0.
      Subroutine Bosonic_forces(this, lane)
        Type (Langevin_HMC_type), intent(inout) :: this
        Type(field_view_t), intent(in) :: lane
        Call Model_enter()
        Call ham%Ham_Langevin_HMC_S0(lane%sigma,  this%Forces_0)
        Call Model_leave()
      end Subroutine Bosonic_forces

!--------------------------------------------------------------------
!> @brief One step of the Langevin equation with an adaptive time step for every walker.
!--------------------------------------------------------------------
      Subroutine Langevin_step(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, Calc_Obser_eq)
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure
        Integer, intent(in) :: LOBS_ST, LOBS_EN
        Logical, intent(in) :: Calc_Obser_eq
        Integer :: N_op, n, nt, w
        Real (Kind=Kind(0.d0)) :: X, Xmax

        Call Missing_forces(this, lanes, Phase, GR, stack, measure, LOBS_ST, LOBS_EN, Calc_Obser_eq)
        Do w = 1, size(lanes)
           Call Control_Langevin   (lanes(w)%report%stats,  this(w)%p%Forces,Group_Comm )
           Call Bosonic_forces(this(w)%p, lanes(w))
           ! check: should this be going over all the operators?
           N_op = size(lanes(w)%sigma%f,1)
           !  Determine running time step
           Xmax = 0.d0
           do n = 1,N_op
              do nt = 1,Ltrot
                 X = abs(Real(this(w)%p%Forces  (n,nt), Kind(0.d0)))
                 if (X > Xmax) Xmax = X
                 X = abs(Real(this(w)%p%Forces_0(n,nt), Kind(0.d0)))
                 if (X > Xmax) Xmax = X
              enddo
           enddo
           this(w)%p%Delta_t_running = this(w)%p%Delta_t_Langevin_HMC 
           If ( Xmax >  this(w)%p%Max_Force ) this(w)%p%Delta_t_running = this(w)%p%Max_Force &
                &                              * this(w)%p%Delta_t_Langevin_HMC / Xmax
           
           ! check: I think this already ensures only continuous fields are updated
           do n = 1,N_op
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1,Ltrot
                    lanes(w)%sigma%f(n,nt)   = lanes(w)%sigma%f(n,nt)  -  ( this(w)%p%Forces_0(n,nt) +  &
                         &  real( Phase(w)*this(w)%p%Forces(n,nt),kind(0.d0)) / Real(Phase(w),kind(0.d0)) ) * this(w)%p%Delta_t_running + &
                         &  sqrt( 2.d0 * this(w)%p%Delta_t_running) * lanes(w)%rng%gaussian()
                 enddo
              endif
           enddo
           this(w)%p%L_Forces = .False. 
        Enddo
        Call Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)
      end Subroutine Langevin_step

!--------------------------------------------------------------------
!> @brief One HMC trajectory of every walker.
!--------------------------------------------------------------------
      Subroutine HMC_step(this, lanes, Phase, GR, stack, measure)
        use Global_mod, only: Compute_Ratio_Global, Det_phase
        use Fields_mod, only: Fields
        use replay_mod, only: REPLAY_HMC
        use move_decision_mod, only: Decide_move
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_HMC
#endif
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure

        Integer                   :: n1, n2, i, j, w, nw
        Real    (Kind=Kind(0.d0)) :: E_kin_old(size(lanes)), E_kin_new, log_T0_Proposal_ratio, weight, ranf_val
        Logical                   :: toggle
        Real    (Kind=Kind(0.d0)), allocatable :: Det_vec_old(:,:,:), Det_vec_new(:,:,:), p_tilde(:,:,:)
        Complex (Kind=Kind(0.d0)), allocatable :: Phase_Det_new(:,:), Phase_Det_old(:,:)
        Type    (Fields), allocatable :: nsigma_old(:)
        Complex (Kind=Kind(0.d0))  :: Ratio(2), Phase_old(size(lanes)), Ratiotot, Phase_new, Z

        nw = size(lanes)
        n1 = size(lanes(1)%sigma%f,1)
        n2 = size(lanes(1)%sigma%f,2)
        Allocate ( Phase_Det_new(N_FL,nw), Det_vec_new(NDIM,N_FL,nw) )
        Allocate ( Phase_Det_old(N_FL,nw), Det_vec_old(NDIM,N_FL,nw) )
        Allocate ( nsigma_old(nw), p_tilde(n1,n2,nw) )
        ! Stack_det fills only N_FL_eff columns; the rest goes into the restart cache
        Det_vec_new = 0.d0; Phase_Det_new = (0.d0,0.d0); Det_vec_old = 0.d0; Phase_Det_old = (0.d0,0.d0)
        ! Phase_old remains the pre-pass value for the acceptance ratio and rollback.
        Phase_old = Phase
        Do w = 1, nw
           Call nsigma_old(w)%make_like(lanes(w)%sigma)
           nsigma_old(w)%f = lanes(w)%sigma%f
           If (.not. this(w)%p%L_Forces) cycle
           Det_vec_old(:,:,w) = this(w)%p%Det_vec_old
           Phase_det_old(:,w) = this(w)%p%Phase_det_old
           Phase(w) = this(w)%p%force_phase
        Enddo
        ! det[phi] and forces (del H / del phi) if not stored
        Call Missing_forces(this, lanes, Phase, GR, stack, measure, 0, 0, .false., Phase_Det_old, Det_vec_old)

        !Draw p and store E_kin_old, then a half step of p
        Do w = 1, nw
           E_kin_old(w)=0.0d0
           Do j=1,n2
              do i=1,n1
                 p_tilde(i,j,w)=lanes(w)%rng%gaussian()
                 E_kin_old(w)=E_kin_old(w) + 0.5*p_tilde(i,j,w)**2
              enddo
           enddo
           Call Total_forces(w)
           p_tilde(:,:,w)=p_tilde(:,:,w) - 0.5*this(w)%p%Delta_t_Langevin_HMC*this(w)%p%Forces_0
        Enddo
! #define HMC_invertibility
#ifdef HMC_invertibility
        write(1000,*) lanes(1)%sigma%f
        Call Leapfrog(1000, 1)
        Do w = 1, nw
           p_tilde(:,:,w)=-p_tilde(:,:,w)
           !Do half step update of p
           p_tilde(:,:,w)=p_tilde(:,:,w) - 0.5*this(w)%p%Delta_t_Langevin_HMC*this(w)%p%Forces_0
        Enddo
        write(2000+this(1)%p%Leapfrog_Steps,*) lanes(1)%sigma%f
        Call Leapfrog(2000+this(1)%p%Leapfrog_Steps, -1)
#else
        Call Leapfrog(0, 0)
#endif

        Do w = 1, nw
           !calc ratio
           E_kin_new=0.0d0
           Do j=1,n2
              do i=1,n1
                 E_kin_new=E_kin_new + 0.5*p_tilde(i,j,w)**2
              enddo
           enddo
           log_T0_Proposal_ratio= - E_kin_new + E_kin_old(w)
           Ratiotot = Compute_Ratio_Global(lanes(w)%sigma, Phase_Det_old(:,w), Phase_Det_new(:,w), &
                &                          Det_vec_old(:,:,w), Det_vec_new(:,:,w), nsigma_old(w), log_T0_Proposal_ratio, Ratio)
           Call Det_phase(lanes(w)%sigma, Phase_det_new(:,w), Phase_new)

           ranf_val = lanes(w)%rng%uniform()
           call Decide_move(lanes(w)%report, REPLAY_HMC, lanes(w)%rng%position(), Phase_old(w), Ratiotot, 1.d0, 1.d0, &
                & ranf_val, Weight, TOGGLE)
           if ( TOGGLE )  Then
              ! store det[phi']
              this(w)%p%Det_vec_old   = Det_vec_new(:,:,w)
              this(w)%p%Phase_Det_old = Phase_det_new(:,w)
              Phase(w) = Phase_new
           else
              ! store det[phi]
              this(w)%p%Det_vec_old   = Det_vec_old(:,:,w)
              this(w)%p%Phase_Det_old = Phase_det_old(:,w)
              ! restore phi
              lanes(w)%sigma%f = nsigma_old(w)%f
              Phase(w) = Phase_old(w)
           endif
#ifdef ALF_TRACE_UPDATES
           Call Trace_update_write(lanes(w)%report, MOVE_HMC, 0, 0, Ratiotot, Weight, ranf_val, TOGGLE, Phase(w))
#endif

           ! The last leapfrog force may describe a rejected configuration.
           ! The caller refreshes it before any subsequent trajectory.
           Call this(w)%p%invalidate()
           ! Keep track of the HMC acceptance rate and precision
           if (Predicted_phase(Phase_old(w), Ratiotot, Ratio, Z)) Call Control_PrecisionP_HMC(lanes(w)%report%stats, Z,Phase_new)
           Call Control_upgrade_HMC(lanes(w)%report%stats, TOGGLE)
        Enddo

        ! LATER (optimization idea): of the accepted walkers the storage before the last force pass could be kept
        Call Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)

      Contains

        !> B applied to the sum of all forces of walker v, in Forces_0.
        Subroutine Total_forces(v)
          Integer, intent(in) :: v
          Call Bosonic_forces(this(v)%p, lanes(v))
          this(v)%p%Forces_0 = this(v)%p%Forces_0 + real( Phase(v)*this(v)%p%Forces,kind(0.d0)) / Real(Phase(v),kind(0.d0))
          Call Model_enter()
          call ham%Apply_B_HMC(lanes(v)%sigma, this(v)%p%Forces_0 ,.false.)
          Call Model_leave()
        End Subroutine Total_forces

        !> Leapfrog_steps steps, the last one with half a step of p. unit, step: the files of HMC_invertibility.
        Subroutine Leapfrog(unit, step)
          Integer, intent(in) :: unit, step
          Integer :: t_leap, v
          Real (Kind=Kind(0.d0)) :: X
          Do t_leap=1,this(1)%p%Leapfrog_Steps
             ! update phi by delta t
             Do v = 1, nw
                this(v)%p%Forces_0 = p_tilde(:,:,v)
                Call Model_enter()
                call ham%Apply_B_HMC(lanes(v)%sigma, this(v)%p%Forces_0 ,.True.)
                Call Model_leave()
                lanes(v)%sigma%f=lanes(v)%sigma%f + this(v)%p%Delta_t_Langevin_HMC*this(v)%p%Forces_0
             Enddo
#ifdef HMC_invertibility
             write(unit+step*t_leap,*) lanes(1)%sigma%f
#endif
             Call Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)
             X=1.0d0
             if (t_leap == this(1)%p%Leapfrog_Steps) then
                ! calc det[phi']
                Call Stack_det(lanes, stack, .false., Phase_det_new, Det_Vec_new)
                ! reduce delta t by 1/2
                X=0.5d0
             endif
             Call Langevin_HMC_Forces(this, lanes, Phase, GR, stack, measure, 0, 0, .false.)
             ! update p by delta t UNLESS last step, then delta t / 2
             Do v = 1, nw
                Call Total_forces(v)
                p_tilde(:,:,v)=p_tilde(:,:,v) - X*this(v)%p%Delta_t_Langevin_HMC*this(v)%p%Forces_0
             Enddo
          enddo
        End Subroutine Leapfrog
      end Subroutine HMC_step

!--------------------------------------------------------------------
!> @brief One global MALA move of every walker.
!--------------------------------------------------------------------
      Subroutine MALA_step(this, lanes, Phase, GR, stack, measure)
        use Global_mod, only: Compute_Ratio_Global
        use Fields_mod, only: Fields
        use replay_mod, only: REPLAY_HMC
        use move_decision_mod, only: Decide_move
#ifdef ALF_TRACE_UPDATES
        Use Trace_updates_mod, only: Trace_update_write, MOVE_MALA_GLOBAL
#endif
        Type (langevin_ref_t), intent(in) :: this(:)
        Type(field_view_t), intent(in) :: lanes(:)
        Complex (Kind=Kind(0.d0)), intent(inout) :: Phase(:)
        COMPLEX (Kind=Kind(0.d0)), intent(inout) :: GR(Ndim,Ndim,N_FL,size(lanes))
        Type(stack_t), intent(inout) :: stack(:)
        Type(Measure_workspace), intent(inout) :: measure

        Integer                   :: n, nt, n1, n2, w, nw
        Real    (Kind=Kind(0.d0)) :: log_T0_Proposal_ratio, weight, ranf_val
        Real    (Kind=Kind(0.d0)) :: delta_t_running_old(size(lanes)), delta_t_running_new
        Logical                   :: toggle
        Real    (Kind=Kind(0.d0)), allocatable :: Det_vec_old(:,:,:), Det_vec_new(:,:,:), Forces_0_old(:,:,:)
        Complex (Kind=Kind(0.d0)), allocatable :: Phase_Det_new(:,:), Phase_Det_old(:,:), Forces_old(:,:,:)
        Type    (Fields), allocatable :: nsigma_old(:)
        Complex (Kind=Kind(0.d0))  :: Ratio(2), Phase_old(size(lanes)), Ratiotot, Z
        Integer,      allocatable :: Flip_list(:,:,:)

        nw = size(lanes)
        n1 = size(lanes(1)%sigma%f,1)
        n2 = size(lanes(1)%sigma%f,2)
        Allocate ( Phase_Det_new(N_FL,nw), Det_vec_new(NDIM,N_FL,nw))
        Allocate ( Phase_Det_old(N_FL,nw), Det_vec_old(NDIM,N_FL,nw))
        Allocate ( Forces_old(n1,n2,nw)  , Forces_0_old(n1,n2,nw), Flip_list(n1,n2,nw), nsigma_old(nw) )
        Det_vec_new = 0.d0; Phase_Det_new = (0.d0,0.d0); Det_vec_old = 0.d0; Phase_Det_old = (0.d0,0.d0)
        Phase_old = Phase
        Do w = 1, nw
           Call nsigma_old(w)%make_like(lanes(w)%sigma)
           nsigma_old(w)%f = lanes(w)%sigma%f
           If (.not. this(w)%p%L_Forces) cycle
           Det_vec_old(:,:,w) = this(w)%p%Det_vec_old
           Phase_det_old(:,w) = this(w)%p%Phase_det_old
        Enddo
        Call Missing_forces(this, lanes, Phase, GR, stack, measure, 0, 0, .false., Phase_Det_old, Det_vec_old)

        Do w = 1, nw
           Call Bosonic_forces(this(w)%p, lanes(w))
           forces_old(:,:,w)   = this(w)%p%Forces
           forces_0_old(:,:,w) = this(w)%p%Forces_0
           
           Call Model_enter()
           call ham%Global_MALA_move(lanes(w)%sigma, lanes(w)%rng, Flip_list(:,:,w))
           Call Model_leave()

           call Control_MALA_Global(lanes(w)%report%stats, forces_old(:,:,w), forces_0_old(:,:,w), flip_list(:,:,w))
           Delta_t_running_old(w) = Running_step(this(w)%p, flip_list(:,:,w))

           do n = 1, n1
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1, n2
                    if ( flip_list(n,nt,w) == 1 ) then
                       lanes(w)%sigma%f(n,nt)   = lanes(w)%sigma%f(n,nt)  -  ( this(w)%p%Forces_0(n,nt) +  &
                            &  real( Phase(w)*this(w)%p%Forces(n,nt),kind(0.d0)) / Real(Phase(w),kind(0.d0)) ) * Delta_t_running_old(w) + &
                            &  sqrt( 2.d0 * Delta_t_running_old(w)) * lanes(w)%rng%gaussian()
                    endif
                 enddo
              endif
           enddo
        Enddo

        Call Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)
        Call Stack_det(lanes, stack, .false., Phase_det_new, Det_Vec_new)
        Call Langevin_HMC_Forces(this, lanes, Phase, GR, stack, measure, 0, 0, .false.)

        Do w = 1, nw
           Call Bosonic_forces(this(w)%p, lanes(w))
           call Control_MALA_Global(lanes(w)%report%stats, this(w)%p%forces, this(w)%p%forces_0, flip_list(:,:,w))
           Delta_t_running_new = Running_step(this(w)%p, flip_list(:,:,w))
           
           log_T0_Proposal_ratio = 0.d0
           do n = 1, n1
              if (OP_V(n,1)%type == 3 ) then
                 do nt = 1, n2
                    if ( flip_list(n,nt,w) == 1 ) then
                       log_T0_Proposal_ratio = log_t0_proposal_ratio  +  & 
                         &  0.5d0 * log(Delta_t_running_old(w)/Delta_t_running_new)  &
                         & -0.25d0/Delta_t_running_new * (Abs(nsigma_old(w)%f(n,nt) - lanes(w)%sigma%f(n,nt) + &
                         & Delta_t_running_new*(this(w)%p%forces_0(n,nt) +  real( Phase(w)*this(w)%p%forces(n,nt),kind(0.d0)) &
                         &   / Real(Phase(w),kind(0.d0))) )**2 )  & 
                         & + 0.25d0/Delta_t_running_old(w) * ( &
                         & Abs(lanes(w)%sigma%f(n,nt) - nsigma_old(w)%f(n,nt) + Delta_t_running_old(w)*(forces_0_old(n,nt,w) + &
                         & real( phase_old(w)*forces_old(n,nt,w),kind(0.d0)) / Real(phase_old(w),kind(0.d0)))  )**2 ) 
                    endif
                 enddo
              endif
           enddo 

           Ratiotot = Compute_Ratio_Global(lanes(w)%sigma, Phase_Det_old(:,w), Phase_Det_new(:,w), &
                &                          Det_vec_old(:,:,w), Det_vec_new(:,:,w), nsigma_old(w), log_T0_Proposal_ratio, Ratio)

           ranf_val = lanes(w)%rng%uniform()
           call Decide_move(lanes(w)%report, REPLAY_HMC, lanes(w)%rng%position(), Phase_old(w), Ratiotot, 1.d0, 1.d0, &
                & ranf_val, Weight, TOGGLE)
           if ( TOGGLE )  Then
              this(w)%p%Det_vec_old   = Det_vec_new(:,:,w)
              this(w)%p%Phase_Det_old = Phase_det_new(:,w)
           else
              this(w)%p%Det_vec_old   = Det_vec_old(:,:,w)
              this(w)%p%Phase_Det_old = Phase_det_old(:,w)
              lanes(w)%sigma%f = nsigma_old(w)%f
              this(w)%p%Forces   = forces_old(:,:,w)
              this(w)%p%Forces_0 = forces_0_old(:,:,w)
           endif
#ifdef ALF_TRACE_UPDATES
           Call Trace_update_write(lanes(w)%report, MOVE_MALA_GLOBAL, 0, 0, Ratiotot, Weight, ranf_val, TOGGLE, &
                & merge(Phase(w), Phase_old(w), TOGGLE))
#endif

           if (Predicted_phase(Phase_old(w), Ratiotot, Ratio, Z)) Call Control_PrecisionP_MALA(lanes(w)%report%stats, Z,Phase(w))
           Call Control_upgrade_MALA(lanes(w)%report%stats, TOGGLE)
        Enddo

        Call Langevin_HMC_Reset_storage(lanes, stack, Phase, GR)

      Contains

        !> The time step for the largest force among the fields of the move.
        Real (Kind=Kind(0.d0)) Function Running_step(obj, flip)
          Type (Langevin_HMC_type), intent(in) :: obj
          Integer, intent(in) :: flip(:,:)
          Real (Kind=Kind(0.d0)) :: X, Xmax
          Integer :: i, it
          Xmax = 0.d0
          do i = 1,n1
             do it = 1,n2
                if ( flip(i,it) == 1 ) then
                   X = abs(Real(obj%Forces  (i,it), Kind(0.d0)))
                   if (X > Xmax) Xmax = X
                   X = abs(Real(obj%Forces_0(i,it), Kind(0.d0)))
                   if (X > Xmax) Xmax = X
                endif
             enddo
          enddo
          Running_step = obj%Delta_t_Langevin_HMC
          If (Xmax > obj%Max_Force) Running_step = obj%Max_Force*obj%Delta_t_Langevin_HMC/Xmax
        End Function Running_step
      end Subroutine MALA_step
     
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
        Character (len=*), parameter :: steps = "Langevin_time_steps"
        Character (len=64) :: line
        Character (:), allocatable :: text
        Logical :: written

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
                 ! Complete and on disk before it gets its name: a kill leaves the old file or the new one (RS3)
                 Write(line,*) this%Delta_t_running
                 text = trim(line)//new_line('a')
                 Do I = 1, Isize-1
                    CALL comm_recv(X, I, I + 1024)
                    Write(line,*) X
                    text = text//trim(line)//new_line('a')
                 enddo
                 Call Write_file(steps//".tmp", text, written, .false.)
                 If (written) written = Rename_path(steps//".tmp", steps)
                 If (.not. written) then
                    If (.not. Remove_path(steps//".tmp")) Write(error_unit,*) 'Cannot remove ', steps//".tmp"
                    Write(error_unit,*) 'ERROR: cannot write ', steps, '. The step of each walker is also in Langevin_step_<number>.'
                    CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
                 Endif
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
!> @brief
!> Force of the field n at slice ntau from G behind the vertex n, for every walker of lanes.
!--------------------------------------------------------------------
      function calculate_Force(lanes, n, ntau, gr) result(force)
        Type(field_view_t), intent(in) :: lanes(:)
        integer, intent(in) :: n, ntau
        Complex (Kind=Kind(0.d0)), intent(in) :: Gr(Ndim,Ndim,N_FL,size(lanes))
        Complex (Kind=Kind(0.d0)) :: force(size(lanes)), Z(N_FL,size(lanes))
        Integer :: w

        force = cmplx(0.d0, 0.d0, kind(0.d0))
        If (Op_V(n,1)%type /= 3) return
        Call Local_force(lanes, Gr, Ndim, N_FL, size(lanes), n, Z)
        Do w = 1, size(lanes)
           force(w) = Force_combine(lanes(w)%sigma, n, ntau, Z(:,w))
        Enddo
      end function calculate_Force

    end Module Langevin_HMC_mod
