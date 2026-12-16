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
  !> All large per-walker arrays live in this one type, so that their
  !> allocation (and, in a GPU build, their mapping to the device) happens
  !> in one place.
  !>
  !> @details
  !> - GR(Ndim,Ndim,N_FL): equal-time Green function; GR_Tilde and Test are
  !>   work arrays of the same shape (symmetrised G, precision check).
  !> - Phase, Phase_array(N_FL): total phase and phase per flavour.
  !> - udvl(N_FL_eff), udvr(N_FL_eff): current left and right propagations.
  !> - Storage: udvst(NSTM, N_FL_eff) holds the UDV states at the time slices
  !>   Stab_nt(0:NSTM), with Stab_nt(0) = 0 and Stab_nt(NSTM) = Ltrot.
  !>
  !> The UDV components are ALLOCATABLE, as the routines that receive them
  !> (WRAPUL, WRAPUR, Global_Updates, Langevin_HMC, Tau_m, Tau_p, ...)
  !> declare their dummy arguments ALLOCATABLE.
  !>
  !> Several walkers in one process (N_walkers > 1, task T12): the field
  !> configuration (nsigma%f) and the random number generator state are per
  !> chain but live outside the walker (nsigma%t and %flip_protocol come from
  !> Op_V and are the same for all chains). Walker_activate moves
  !> them from the walker into nsigma and the generator, Walker_deactivate
  !> moves them back (move_alloc, no copy). The Langevin/HMC and global
  !> MALA caches move with the fields. Walkers run one after another;
  !> all other module state is scratch, statistics or model data.
  !> With N_walkers = 1 both routines do nothing.
  !>
  !> Walker groups (ticket #31, ADR 0005, batching level W1): the N_walkers walkers of a process form
  !> N_walkers/walker_group_size groups of consecutive walkers (walker_group_size from the acceleration file,
  !> default 1). Every algorithm step takes a group. A group of one walker is activated once around the whole
  !> sweep (Walker_group_enter / _leave), exactly as before; in a larger group each step activates every walker in turn
  !> (Walker_select / Walker_release), so the per-walker model data (today the fields and the random number state;
  !> with W2 also the couplings) is reached through the walker. W1: the walkers of a group share the model, the
  !> parameters and the storage layout Stab_nt.
  !> A step that hands the whole group to a slot in one call (luisthremer/ALF#327) lends the fields and random number
  !> states of its walkers to group_fields_mod for the time of the step (Walker_group_lend / Walker_group_return).
  !--------------------------------------------------------------------

  Use iso_fortran_env, only: error_unit
  Use UDV_State_mod, only: UDV_State
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Projector, WF_L, WF_R, &
       &                      ham, nsigma, Op_V, reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR, CGR_work_alloc, CGR_work_dealloc
  Use QMC_runtime_var, only: get_Ltau, get_N_walkers
  Use Langevin_HMC_mod, only: Langevin_HMC, Metropolis_Langevin, Langevin_load, Langevin_store, Langevin_HMC_cache_restore
  Use lowrank_update_mod, only: Lowrank_assert_flushed
  Use group_fields_mod, only: Group_begin, Group_lend, Group_return, Group_end
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use accel_config_mod, only: Accel_declare_number, Accel_get_int, ACCEL_STABLE
  Use Tau_m_mod, only: Tau_m_work_alloc, Tau_m_work_dealloc
  Use Tau_p_mod, only: Tau_p_work_alloc, Tau_p_work_dealloc

  Implicit none
  private

  Type, public :: qmc_walker_t
     ! Green function and work arrays of the same shape
     Complex (Kind=Kind(0.d0)), Dimension(:,:,:), Allocatable :: GR, GR_Tilde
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
     ! Chain index (seed line, confin_/confout_ number) and, while the walker
     ! is not active, its fields nsigma%f and random number generator state
     Integer                                                  :: chain
     Complex (Kind=Kind(0.d0)), Dimension(:,:),   Allocatable :: f
     Integer,                   Dimension(:),     Allocatable :: rng
     ! Cached forces, determinant and running step of the two independent updates.
     Complex(Kind=Kind(0.d0)), allocatable :: forces(:,:), phase_det(:), mala_forces(:,:), mala_phase_det(:)
     Real(Kind=Kind(0.d0)), allocatable :: det(:,:), mala_det(:,:)
     Logical :: forces_valid, mala_valid
     Real(Kind=Kind(0.d0)) :: step
     Real(Kind=Kind(0.d0)), allocatable :: restart_cache(:)
  end Type qmc_walker_t

  ! Walkers allocated so far: the kernel work arrays exist once per process
  Integer :: n_walkers_alloc = 0

  !> .true. while the UDV stack lives on the device (set by the device stabilisation, gpu_stab_mod).
  Logical :: Walker_stack_on_device = .false.

  public :: Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR, &
       &    Walker_set_nwrap, Reset_udv, Walker_activate, Walker_deactivate, Walker_stack_on_device
  public :: Walker_declare_settings, Walker_group_check, Walker_group_size, Walker_group_count, Walker_group_first, &
       &    Walker_group_last, Walker_group_enter, Walker_group_leave, Walker_select, Walker_release, &
       &    Walker_group_lend, Walker_group_return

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
    !--------------------------------------------------------------------
    Subroutine Walker_alloc(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: nf, nf_eff, n

      allocate(walker%Phase_array(N_FL))
      Allocate ( walker%Test(Ndim,Ndim), walker%GR(NDIM,NDIM,N_FL), walker%GR_Tilde(NDIM,NDIM,N_FL)  )
      ! Work arrays of the numerical kernels: module arrays, allocated once per run
      If (n_walkers_alloc == 0) then
         Call CGR_work_alloc(Ndim)
         If (get_Ltau() == 1 .and. .not. Projector) Call Tau_m_work_alloc
         If (get_Ltau() == 1 .and.       Projector) Call Tau_p_work_alloc
      endif
      n_walkers_alloc = n_walkers_alloc + 1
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
    end Subroutine Walker_alloc

    !--------------------------------------------------------------------
    !> @brief
    !> Releases everything Walker_layout and Walker_alloc allocated.
    !--------------------------------------------------------------------
    Subroutine Walker_dealloc(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: nf_eff, n

      DO nf_eff = 1, N_FL_eff
         CALL walker%udvl(nf_eff)%dealloc
         CALL walker%udvr(nf_eff)%dealloc
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%dealloc
         ENDDO
      ENDDO
      DEALLOCATE(walker%udvl, walker%udvr, walker%udvst)
      DEALLOCATE(walker%GR, walker%TEST, walker%Stab_nt,walker%GR_Tilde)
      deallocate(walker%Phase_array)
      n_walkers_alloc = n_walkers_alloc - 1
      If (n_walkers_alloc == 0) then
         Call CGR_work_dealloc
         If (get_Ltau() == 1 .and. .not. Projector) Call Tau_m_work_dealloc
         If (get_Ltau() == 1 .and.       Projector) Call Tau_p_work_dealloc
      endif
    end Subroutine Walker_dealloc

    !--------------------------------------------------------------------
    !> @brief
    !> Makes the walker the active chain: its fields go into nsigma%f and its
    !> random number generator state into the generator. Does nothing with
    !> N_walkers = 1 (the single walker is always active).
    !--------------------------------------------------------------------
    Subroutine Walker_activate(walker)
      Type (qmc_walker_t), intent(inout) :: walker

      If (get_N_walkers() == 1) return
      Call move_alloc(walker%f, nsigma%f)
      Call Langevin_load(Langevin_HMC, walker%forces, walker%det, walker%phase_det, walker%forces_valid, walker%step)
      Call Langevin_load(Metropolis_Langevin, walker%mala_forces, walker%mala_det, walker%mala_phase_det, walker%mala_valid)
      ! The first activation follows update setup. Restore only this walker's restart block.
      If (allocated(walker%restart_cache)) then
         Call Langevin_HMC_cache_restore(walker%restart_cache, get_Ltau())
         Deallocate(walker%restart_cache)
      Endif
      ! RANDOM_SEED directly, not Ranset: Ranset reseeds when the first state word is 0
      Call random_seed(put=walker%rng)
    end Subroutine Walker_activate

    !--------------------------------------------------------------------
    !> @brief
    !> Stores the active chain's fields and random number generator state in
    !> the walker. No low-rank update may be pending (they are flushed at the
    !> end of every time slice). Does nothing with N_walkers = 1.
    !--------------------------------------------------------------------
    Subroutine Walker_deactivate(walker)
      Type (qmc_walker_t), intent(inout) :: walker
      Integer :: k

      If (get_N_walkers() == 1) return
      Call Lowrank_assert_flushed("Walker_deactivate")
      Call move_alloc(nsigma%f, walker%f)
      Call Langevin_store(Langevin_HMC, walker%forces, walker%det, walker%phase_det, walker%forces_valid, walker%step)
      Call Langevin_store(Metropolis_Langevin, walker%mala_forces, walker%mala_det, walker%mala_phase_det, walker%mala_valid)
      If (.not. allocated(walker%rng)) then
         Call random_seed(size=k)
         allocate(walker%rng(k))
      endif
      Call random_seed(get=walker%rng)
    end Subroutine Walker_deactivate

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
         CALL WRAPUL(NT1, NT, walker%UDVL)
         Do nf_eff = 1,N_FL_eff
            walker%UDVST(NST, nf_eff) = walker%UDVL(nf_eff)
         ENDDO
      ENDDO
      NT1 = walker%stab_nt(1)
      CALL WRAPUL(NT1, 0, walker%UDVL)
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
         CALL CGR(Z, NVAR, walker%GR(:,:,nf), walker%UDVR(nf_eff), walker%UDVL(nf_eff))
         call Op_phase(Z,OP_V,Nsigma,nf)
         walker%Phase_array(nf)=Z
      Enddo
      if (reconstruction_needed) call ham%weight_reconstruction(walker%Phase_array)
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
    !> Host storage only: with a device-resident stack (Walker_stack_on_device) a change of the layout stops the run (the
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
      If (Walker_stack_on_device) then
         write(error_unit,*) 'Error: Walker_set_nwrap: the UDV stack lives on the device (device stabilisation), a new Nwrap is not supported there.'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      do nf_eff = 1, N_FL_eff
         do n = 1, walker%NSTM
            CALL walker%udvst(n,nf_eff)%dealloc
         enddo
      enddo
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
    !> together. Default 1 (each walker its own group, as before walker groups).
    !--------------------------------------------------------------------
    Subroutine Walker_declare_settings()
      Call Accel_declare_number('walker_group_size', 1, 1, huge(0), ACCEL_STABLE)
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

    !> @brief Start of a sweep of a group: a group of one walker is activated here for the whole sweep.
    Subroutine Walker_group_enter(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      If (size(group) == 1) Call Walker_activate(group(1))
    end Subroutine Walker_group_enter

    !> @brief End of a sweep of a group (counterpart of Walker_group_enter).
    Subroutine Walker_group_leave(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      If (size(group) == 1) Call Walker_deactivate(group(1))
    end Subroutine Walker_group_leave

    !> @brief Inside an algorithm step: makes walker iw of a larger group active (a group of one already is).
    Subroutine Walker_select(group, iw)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: iw
      If (size(group) > 1) Call Walker_activate(group(iw))
    end Subroutine Walker_select

    !> @brief Inside an algorithm step: stores walker iw of a larger group again (counterpart of Walker_select).
    Subroutine Walker_release(group, iw)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer,             intent(in)    :: iw
      If (size(group) > 1) Call Walker_deactivate(group(iw))
    end Subroutine Walker_release

    !> @brief Start of a step that hands a group of several walkers to a slot in one call: the fields and random number
    !> states of the (inactive) walkers are lent to group_fields_mod, where the vertex loop and the host variants reach
    !> them per walker (no copy). No low-rank update may be pending (as Walker_deactivate).
    Subroutine Walker_group_lend(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Call Lowrank_assert_flushed("Walker_group_lend")
      Call Group_begin(size(group))
      Do iw = 1, size(group)
         Call Group_lend(iw, group(iw)%f, group(iw)%rng)
      Enddo
    end Subroutine Walker_group_lend

    !> @brief End of such a step: the walkers get their fields and random number states back.
    Subroutine Walker_group_return(group)
      Type (qmc_walker_t), intent(inout) :: group(:)
      Integer :: iw
      Do iw = 1, size(group)
         Call Group_return(iw, group(iw)%f, group(iw)%rng)
      Enddo
      Call Group_end()
    end Subroutine Walker_group_return

end Module qmc_walker_mod
