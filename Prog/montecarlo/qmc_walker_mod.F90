!  Copyright (C) 2026 The ALF project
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

Module qmc_walker_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> State of one Monte Carlo walker: Green function, phase, the current
  !> left/right UDV propagations and the storage of UDV states at the
  !> stabilisation time slices.
  !>
  !> Walker_alloc owns host scratch. The device path owns the mapping and
  !> passes its per-walker validity through walker%device.
  !>
  !> @details
  !> - GR(Ndim,Ndim,N_FL) holds the equal-time Green function. It points into
  !>   the array of the walker's group (grouped, Group_make of qmc_group_mod),
  !>   or, for a walker without a group, to an array of its own from
  !>   Walker_alloc. Test(Ndim,Ndim) holds a single flavour for precision checks.
  !> - Phase, Phase_array(N_FL): total phase and phase per flavour.
  !> - udvl(N_FL_eff), udvr(N_FL_eff): current left and right propagations.
  !> - Storage: udvst(NSTM, N_FL_eff) holds the UDV states at the time slices
  !>   Stab_nt(0:NSTM), with Stab_nt(0) = 0 and Stab_nt(NSTM) = Ltrot.
  !>
  !> The UDV components are ALLOCATABLE, as the routines that receive them
  !> (WRAPUL, WRAPUR, Global_Updates, Langevin_HMC, Tau_m, Tau_p, ...)
  !> declare their dummy arguments ALLOCATABLE.
  !>
  !> Each walker owns sigma from initialisation through checkpoint, including
  !> any restart cache. Draws use explicit handles with no stream switching. Group
  !> calls pass the walkers' fields directly (ADR 0012).
  !--------------------------------------------------------------------

  Use iso_fortran_env, only: error_unit
  Use UDV_State_mod, only: UDV_State
  Use Hamiltonian_main, only: observable_owner, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Projector, WF_L, WF_R, Symm, &
       &                      ham, Op_V, reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR, CGR_workspace
  Use QMC_runtime_var, only: get_Ltau, get_N_walkers
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use Fields_mod, only: Fields
  Use field_state_mod, only: field_view_t, local_update_t
  Use Random_Wrap, only: legacy_rng_t
  Use walker_report_mod, only: walker_report_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accel_config_mod, only: Accel_declare_number, Accel_declare_flag, Accel_get_int, ACCEL_STABLE, ACCEL_EXPERIMENTAL
  Use Langevin_HMC_mod, only: Langevin_HMC_type
  Use time_displaced_mod, only: Tau_workspace
  Use slot_measure_mod, only: Measure_workspace
  Use device_memory_mod, only: Device_workspace
  Use group_ctx_mod, only: Group_error

  Implicit none
  private

  Type, public :: qmc_walker_t
     ! Green function and work arrays of the same shape
     Complex (Kind=Kind(0.d0)), pointer, contiguous           :: GR(:,:,:) => null()
     Logical :: grouped = .false.  ! GR belongs to the walker's group (set by Group_make)
     Complex (Kind=Kind(0.d0)), Dimension(:,:),   Allocatable :: Test
     ! Phase: total and per flavour
     Complex (Kind=Kind(0.d0))                                :: Phase
     Complex (Kind=Kind(0.d0)), Dimension(:),     Allocatable :: Phase_array
     ! Current left and right propagations
     Class (UDV_State),         Dimension(:),     Allocatable :: udvl, udvr
     ! Storage of UDV states at the stabilisation time slices
     Integer                                                  :: NSTM
     Integer,                   Dimension(:),     Allocatable :: Stab_nt
     Class (UDV_State),         Dimension(:,:),   Allocatable :: udvst
     ! Stable identity within a parameter set. The file suffix is logical_id.
     Integer :: parameter_group=0, logical_id=0
     Type(Fields) :: sigma
     Type(Langevin_HMC_type) :: Langevin_HMC, Metropolis_Langevin
     Type(local_update_t) :: updates
     Type(observable_owner) :: obs
     Type(legacy_rng_t) :: rng
     Type(walker_report_t) :: report
     Type(Tau_workspace) :: tau
     Type(Measure_workspace) :: measure
     Type(Device_workspace) :: device
     Type(CGR_workspace) :: cgr
     Logical :: in_slot = .false.  ! reserved by a slot call of its group
  end Type qmc_walker_t

  public :: Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR, &
       &    Walker_set_nwrap, Reset_udv, Walker_view, Walker_bind_view, Walker_assert_ready, Walker_check_completion
  public :: Walker_declare_settings, Walker_group_check, Walker_group_size, Walker_group_count, Walker_group_first, &
       &    Walker_group_last

  contains

    !--------------------------------------------------------------------
    !> @brief
    !> Sets the storage layout: NSTM stabilisation intervals of Nwrap time
    !> slices (the last one may be shorter), Stab_nt(0:NSTM) with
    !> Stab_nt(0) = 0 and Stab_nt(NSTM) = Ltrot.
    !--------------------------------------------------------------------
    Subroutine Walker_layout(walker, Ltrot, Nwrap)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer,             intent(in)    :: Ltrot, Nwrap
      Integer :: n

      If ( Nwrap < 1 ) then
         write(error_unit,*) "Error: Nwrap must be >= 1 (Nwrap = 0 or missing gives no stabilisation)."
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      If ( mod(Ltrot,Nwrap) == 0  ) then
         walker%NSTM = Ltrot/Nwrap
      else
         walker%NSTM = Ltrot/Nwrap + 1
      endif
      allocate ( walker%Stab_nt(0:walker%NSTM) )
      walker%Stab_nt(0) = 0
      do n = 1,walker%NSTM -1
         walker%Stab_nt(n) = Nwrap*n
      enddo

      walker%Stab_nt(walker%NSTM) = Ltrot
    end Subroutine Walker_layout

    !--------------------------------------------------------------------
    !> @brief
    !> Allocates the walker arrays for the model in Hamiltonian_main and
    !> sets the UDV states to the identity (or to the trial wave functions
    !> in the projector code). Walker_layout must have been called.
    !> A walker without a group gets a Green function of its own. A walker of a
    !> group that was released (Walker_dealloc) stops the run here: its own
    !> array would silently detach it from the group.
    !--------------------------------------------------------------------
    Subroutine Walker_alloc(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: nf, nf_eff, n

      allocate(walker%Phase_array(N_FL))
      Allocate ( walker%Test(Ndim,Ndim) )
      If (.not. associated(walker%GR)) then
         If (walker%grouped) Call Group_error("Walker of a group was released and cannot be allocated again")
         Allocate ( walker%GR(Ndim,Ndim,N_FL) )
      Endif
      Call walker%cgr%alloc(Ndim)
      Call walker%measure%alloc(Ndim,N_FL,Symm,get_Ltau()==1)
      ALLOCATE(walker%udvl(N_FL_eff), walker%udvr(N_FL_eff), walker%udvst(walker%NSTM, N_FL_eff))
      do nf_eff = 1, N_FL_eff
         nf=Calc_Fl_map(nf_eff)
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%alloc(ndim)
         ENDDO
         if (Projector) then
            CALL walker%udvl(nf_eff)%init(ndim,'l',WF_L(nf)%P)
            CALL walker%udvr(nf_eff)%init(ndim,'r',WF_R(nf)%P)
            CALL walker%udvst(walker%NSTM, nf_eff)%reset('l',WF_L(nf)%P)
         else
            CALL walker%udvl(nf_eff)%init(ndim,'l')
            CALL walker%udvr(nf_eff)%init(ndim,'r')
            CALL walker%udvst(walker%NSTM, nf_eff)%reset('l')
         endif
      enddo
      If (get_Ltau()==1) then
         If (Projector) then
            Call walker%tau%alloc(Ndim,N_FL,N_FL_eff,walker%udvr)
         Else
            Call walker%tau%alloc(Ndim,N_FL,N_FL_eff)
         Endif
      Endif
    end Subroutine Walker_alloc

    !--------------------------------------------------------------------
    !> @brief
    !> Releases everything Walker_layout and Walker_alloc allocated. The array of a group stays,
    !> and the group cannot be used in a slot call any more.
    !--------------------------------------------------------------------
    Subroutine Walker_dealloc(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: nf_eff, n

      Call Lowrank_assert_flushed("Walker_dealloc", walker%updates%pending)
      If (walker%in_slot) Call Group_error("Group workspace in use")
      Call walker%device%dealloc()
      Call walker%measure%dealloc()
      Call walker%cgr%dealloc()
      Call walker%tau%dealloc()
      DO nf_eff = 1, N_FL_eff
         CALL walker%udvl(nf_eff)%dealloc
         CALL walker%udvr(nf_eff)%dealloc
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%dealloc
         ENDDO
      ENDDO
      DEALLOCATE(walker%udvl, walker%udvr, walker%udvst)
      If (.not. walker%grouped) Deallocate(walker%GR)
      Nullify(walker%GR)
      DEALLOCATE(walker%TEST, walker%Stab_nt)
      deallocate(walker%Phase_array)
      Call Clear_updates(walker%updates)
    end Subroutine Walker_dealloc

    ! INTENT(OUT) deallocates every workspace and resets nested counters.
    Pure Subroutine Clear_updates(work)
      Type(local_update_t), intent(out) :: work
    end Subroutine Clear_updates

    !--------------------------------------------------------------------
    !> @brief
    !> Bind a non-owning view to one walker. Its lifetime ends before the caller
    !> changes the group or ends the lifetime of the target.
    !> @details The pointer dummy requires a TARGET or pointer actual. An
    !> ordinary dummy could leave undefined pointers as soon as we return.
    Function Walker_view(walker) result(view)
      Type(qmc_walker_t), pointer, intent(in) :: walker
      Type(field_view_t) :: view
      Call Walker_assert_ready(walker)
      view = Walker_bind_view(walker)
    End Function Walker_view

    !> @brief Walker_view without the check: Group_make binds a group once, Group_begin checks it before each slot call.
    Function Walker_bind_view(walker) result(view)
      Type(qmc_walker_t), pointer, intent(in) :: walker
      Type(field_view_t) :: view
      view%sigma => walker%sigma
      view%rng => walker%rng
      view%report => walker%report
      view%updates => walker%updates
      view%logical_id = walker%logical_id
      view%parameter_group = walker%parameter_group
    End Function Walker_bind_view

    !> @brief Check owner identity and completion at a synchronous walker boundary.
    !> @details Refuse a walker reserved by a slot call of its group, a prepared draw, unconsumed ratio,
    !> rollback snapshot or pending low-rank update. This never changes state.
    Subroutine Walker_assert_ready(walker)
      Type(qmc_walker_t), intent(in) :: walker
      If (walker%in_slot) Call Group_error("Group workspace in use")
      Call Walker_check_completion(walker)
    end Subroutine Walker_assert_ready

    !> @brief The checks of Walker_assert_ready for a walker whose group is still reserved (Group_end).
    Subroutine Walker_check_completion(walker)
      Type(qmc_walker_t), intent(in) :: walker

      If (.not.walker%rng%owns(walker%parameter_group,walker%logical_id)) Call Group_error("Wrong stream owner")
      If (walker%report%parameter_group /= walker%parameter_group .or. &
           & walker%report%logical_id /= walker%logical_id) Call Group_error("Wrong report owner")
      If (.not.walker%rng%idle()) Call Group_error("Pending decision")
      Associate (work => walker%updates)
         If (work%valid .or. work%pending%prop_valid) Call Group_error("Pending proposal")
         If (work%saved .or. work%gsave_on) Call Group_error("Pending rollback")
         Call Lowrank_assert_flushed("Walker_assert_ready", work%pending)
      End associate
    end Subroutine Walker_check_completion

    !--------------------------------------------------------------------
    !> @brief
    !> Builds the initial storage: left propagation from Ltrot down to 0,
    !> storing the UDV state at every stabilisation slice.
    !--------------------------------------------------------------------
    Subroutine Walker_init_stack(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: NST, NT, NT1, nf_eff

      DO NST = walker%NSTM-1,1,-1
         NT1 = walker%Stab_nt(NST+1)
         NT  = walker%Stab_nt(NST  )
         !Write(6,*)'Hi', NT1,NT, NST
         CALL WRAPUL(walker%sigma, NT1, NT, walker%UDVL)
         Do nf_eff = 1,N_FL_eff
            ! Invoke the defined assignment directly. Generic assignment of these
            ! class components can produce an invalid temporary on GNU 16.
            Call walker%UDVST(NST, nf_eff)%assign(walker%UDVL(nf_eff))
         ENDDO
      ENDDO
      NT1 = walker%stab_nt(1)
      CALL WRAPUL(walker%sigma, NT1, 0, walker%UDVL)
    end Subroutine Walker_init_stack

    !--------------------------------------------------------------------
    !> @brief
    !> Green function and phase on time slice 0 from the initial storage
    !> (no precision check: there is no previous Green function).
    !--------------------------------------------------------------------
    Subroutine Walker_init_GR(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: NVAR, nf, nf_eff
      Complex (Kind=Kind(0.d0)) :: Z

      NVAR = 1
      walker%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
      do nf_eff = 1,N_Fl_eff
         nf=Calc_Fl_map(nf_eff)
         CALL CGR(Z, NVAR, walker%GR(:,:,nf), walker%UDVR(nf_eff), walker%UDVL(nf_eff), walker%cgr)
         call Op_phase(Z,OP_V,walker%sigma,nf)
         walker%Phase_array(nf)=Z
      Enddo
      if (reconstruction_needed) call ham%weight_reconstruction(walker%sigma, walker%Phase_array)
      walker%Phase=product(walker%Phase_array)
      walker%Phase=walker%Phase**N_SUN
    end Subroutine Walker_init_GR

    !--------------------------------------------------------------------
    !> @brief
    !> Changes the stabilisation interval to Nwrap between two sweeps (spec #2, story 59): rebuilds Stab_nt and the
    !> storage udvst for the new layout, then the left storage from the current fields as Walker_init_stack does.
    !> Does nothing if the layout does not change, so the sweeps themselves never pay for a variable Nwrap.
    !> @details
    !> Call it after Sweep_down (G on slice 0, udvr reset) and before Sweep_up; G and the phase stay as they are. The
    !> walker is then bit for bit the walker a run started with this Nwrap would have after Walker_init_stack.
    !> Host storage only: with a device-resident stack (walker%device%stack_on_device) a change of the layout stops the run (the
    !> device buffers are sized by NSTM once; no caller changes Nwrap in production yet).
    !--------------------------------------------------------------------
    Subroutine Walker_set_nwrap(walker, Ltrot, Nwrap)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer,             intent(in)    :: Ltrot, Nwrap
      Type (qmc_walker_t) :: new
      Integer :: nf_eff, n

      Call Walker_layout(new, Ltrot, Nwrap)
      If (new%NSTM == walker%NSTM) then
         If (all(new%Stab_nt == walker%Stab_nt)) return
      endif
      If (walker%device%stack_on_device) then
         write(error_unit,*) 'Error: Walker_set_nwrap: the UDV stack lives on the device (device stabilisation), a new Nwrap is not supported there.'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      do nf_eff = 1, N_FL_eff
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%dealloc
         enddo
      enddo
      Call walker%Langevin_HMC%invalidate()
      Call walker%Metropolis_Langevin%invalidate()
      deallocate(walker%udvst, walker%Stab_nt)
      walker%NSTM = new%NSTM
      Call move_alloc(new%Stab_nt, walker%Stab_nt)
      allocate(walker%udvst(walker%NSTM, N_FL_eff))
      do nf_eff = 1, N_FL_eff
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%alloc(ndim)
         enddo
      enddo
      Call Reset_udv(walker%udvst(walker%NSTM,:), 'l')
      Call Reset_udv(walker%udvl, 'l')
      Call Walker_init_stack(walker)
    end Subroutine Walker_set_nwrap

    !--------------------------------------------------------------------
    !> @brief
    !> Resets the UDV states udv(1:N_FL_eff) of one side ('l' or 'r') to the
    !> start of a propagation: the identity, or the trial wave function
    !> (WF_L for 'l', WF_R for 'r') in the projector code.
    !> udv is walker%udvl, walker%udvr or a storage column walker%udvst(n,:).
    !--------------------------------------------------------------------
    Subroutine Reset_udv(udv, side)
      Class (UDV_State), Dimension(:), intent(inout) :: udv
      Character (len=1),               intent(in)    :: side
      Integer :: nf, nf_eff

      do nf_eff = 1,N_FL_eff
         nf=Calc_Fl_map(nf_eff)
         if (Projector) then
            if (side == 'r') then
               CALL udv(nf_eff)%reset('r',WF_R(nf)%P)
            else
               CALL udv(nf_eff)%reset('l',WF_L(nf)%P)
            endif
         else
            CALL udv(nf_eff)%reset(side)
         endif
      enddo
    end Subroutine Reset_udv

    !--------------------------------------------------------------------
    !> @brief
    !> Declares walker_group_size (acceleration file): the number of walkers that every algorithm step advances
    !> together. Default: all walkers of the process on the host; \p single = .true. (device builds, until
    !> luisthremer/ALF#517): each walker its own group.
    !--------------------------------------------------------------------
    Subroutine Walker_declare_settings(single)
      Logical, intent(in) :: single
      Call Accel_declare_number('walker_group_size', merge(1, get_N_walkers(), single), 1, huge(0), ACCEL_STABLE)
      ! Keep the single-walker settings and info file unchanged.
      If (get_N_walkers() > 1) Call Accel_declare_flag('walker_parallel', .false., ACCEL_EXPERIMENTAL)
    end Subroutine Walker_declare_settings

    !> @brief Walkers per group (walker_group_size of the acceleration file).
    Integer function Walker_group_size()
      Walker_group_size = Accel_get_int('walker_group_size')
    end function Walker_group_size

    !--------------------------------------------------------------------
    !> @brief
    !> Stops the run unless N_walkers is a multiple of walker_group_size (after Accel_check and the VAR_QMC checks).
    !--------------------------------------------------------------------
    Subroutine Walker_group_check()
      If (mod(get_N_walkers(), Walker_group_size()) /= 0) then
         write(error_unit,'(A,I0,A,I0)') ' Error: walker_group_size = ', Walker_group_size(), &
              &              ' (acceleration file) must divide N_walkers = ', get_N_walkers()
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
    end Subroutine Walker_group_check

    !> @brief Number of walker groups of this process.
    Integer function Walker_group_count()
      Walker_group_count = get_N_walkers() / Walker_group_size()
    end function Walker_group_count

    !> @brief Index of the first walker of group ig.
    Integer function Walker_group_first(ig)
      Integer, intent(in) :: ig
      Walker_group_first = (ig - 1) * Walker_group_size() + 1
    end function Walker_group_first

    !> @brief Index of the last walker of group ig.
    Integer function Walker_group_last(ig)
      Integer, intent(in) :: ig
      Walker_group_last = ig * Walker_group_size()
    end function Walker_group_last

end Module qmc_walker_mod
