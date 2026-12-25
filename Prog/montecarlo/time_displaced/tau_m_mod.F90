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
!> The time-displaced walk of the host code (Tau_walk): imaginary-time-displaced Green functions of a walker group,
!> measured through the slot measure (ham%ObserT of the model), at finite temperature and with the projector. Also the
!> host variant of the slot time_displaced.
!>
!> @details
!> The order of the walk is written once. What differs between the two algorithms, and between the sequential sweep and
!> the continuous updates, is data (tau_spec_t of time_displaced_mod).
!--------------------------------------------------------------------
     Module Tau_m_mod
       Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Thtrot, Projector, Op_V
       Use Operator_mod, only: Op_mmultL, Op_mmultR
       Use Control, only: Control_Precision_tau_vals
       Use MyMats, only: COMPARE
       Use Hop_mod, only: Hop_mod_mmthR, Hop_mod_mmthl_m1
       Use accelerate_mod, only: Measure_eq, Measure_tau
       Use accel_config_mod, only: ACCEL_STABLE
       Use time_displaced_mod, only: Tau_workspace, tau_check_t, tau_member_t, tau_spec_t, Tau_spec, TAU_SOLVE, TAU_GREEN, &
            &                        Tau_step_add, Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end
       Use Tau_p_mod, only: Tau_p_begin, Tau_p_open, Tau_p_refresh
       Use UDV_State_mod, only: UDV_State
       Use Langevin_HMC_mod, only: Langevin_HMC_type
       Use field_state_mod, only: field_view_t
       Use slot_measure_mod, only: Measure_workspace
       Use device_memory_mod, only: Device_workspace
       use wrapur_mod, only: WRAPUR
       use cgr1_mod, only: CGR_workspace
       use cgr2_2_mod, only: CGR2_2
       Use files_mod, only: str_to_upper
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
       Use iso_fortran_env, only: int64
       Use qmc_walker_mod, only: qmc_walker_t, Walker_view
       Implicit none
       Private
       Public :: Tau_m_declare_settings, tau_pass_t, Tau_bind, Tau_run, TAU_M, Tau_m_samples, tau_resident_t
       Public :: Tau_m_begin_host, Tau_m_slice_host, Tau_m_stab_host, Tau_m_end_host

       !> @brief Call-scoped access to a locked resident group.
       !> @details Sample traffic belongs to the measurement slot, separately
       !> from the numerical work of time_displaced.
       Type :: tau_resident_t
          Type(qmc_walker_t), pointer :: group(:)=>null()
          Integer :: first=0
          Integer(int64) :: samples=0, measure_bytes=0
       End Type

       !> @brief One set of the four Green functions in a walk, with everything its steps read. Nothing is owned.
       !> @details On the host a set belongs to one walker, and a group is an array of sets. A resident group is one set
       !> with one lane per walker. The pointers are valid during one walk.
       Type :: tau_pass_t
          Type(field_view_t), allocatable :: lanes(:)
          Complex (Kind=Kind(0.d0)), allocatable :: phase(:)
          Real (Kind=Kind(0.d0)) :: weight = 1.d0     !< Langevin: the running time step
          Complex (Kind=Kind(0.d0)), pointer, contiguous :: GT0(:,:,:)=>null(), G0T(:,:,:)=>null(), &
               &                                            G00(:,:,:)=>null(), GTT(:,:,:)=>null()
          Type(Measure_workspace), pointer :: measure=>null()
          ! one walker
          Type(Tau_workspace), pointer :: work=>null()
          Type(Device_workspace), pointer :: device=>null()
          Type(Langevin_HMC_type), pointer :: Langevin_HMC=>null()
          Type(CGR_workspace), pointer :: solver=>null()              !< projector only
          Class(UDV_State), pointer :: udvr(:)=>null()                !< projector only
          Class(UDV_State), pointer :: udvst(:,:)=>null()
          Complex (Kind=Kind(0.d0)), pointer, contiguous :: GR(:,:,:)=>null()
          ! resident group
          Type(tau_resident_t), pointer :: resident=>null()
          Type(tau_member_t), allocatable :: members(:)
       End Type tau_pass_t

       Contains

         !> @brief Offers the host variant of the slot time_displaced (called by Setup_accel; tests call it, then Tau_step_pick('host')).
         SUBROUTINE Tau_m_declare_settings
           Call Tau_step_add('host', Tau_m_begin_host, Tau_m_slice_host, Tau_m_stab_host, Tau_m_end_host, ACCEL_STABLE, .false.)
         END SUBROUTINE Tau_m_declare_settings

!> @brief Binds pass to one walker, for one walk.
         SUBROUTINE Tau_bind(pass, walker)
           Type(tau_pass_t), intent(inout) :: pass
           Type(qmc_walker_t), pointer, intent(in) :: walker

           pass%lanes = [Walker_view(walker)]
           pass%phase = [walker%Phase]
           pass%measure => walker%measure
           pass%work => walker%tau
           pass%device => walker%device
           pass%Langevin_HMC => walker%Langevin_HMC
           pass%solver => walker%cgr
           pass%udvr => walker%udvr
           pass%udvst => walker%udvst
           pass%GR => walker%GR
         END SUBROUTINE Tau_bind

!--------------------------------------------------------------------
!> @brief
!> One time-displaced walk of a walker group on the host: start, walk, end.
!> @details
!> On input G of every walker is on slice stab_nt(start), and udvst holds the left propagations of all later stabilisation
!> slices. The projector also needs udvr on slice stab_nt(start). With Langevin or HMC the walk computes the forces of
!> every slice after stab_nt(start), so all of them if start = 0, and measures equal-time observables on the slices
!> lo..hi.
!> @param[in] passes      one per walker (Tau_bind), all with the same stab_nt and update scheme
!> @param[in] cache_only  a restart reconstructs only the original wrap sequence, without collecting another bin
!--------------------------------------------------------------------
         SUBROUTINE Tau_run(passes, stab_nt, start, lo, hi, cache_only)
           Type(tau_pass_t), intent(inout) :: passes(:)
           Integer, intent(in) :: stab_nt(0:), start, lo, hi
           Logical, optional, intent(in) :: cache_only
           Type(tau_spec_t) :: spec
           Character(len=:), allocatable :: scheme
           Logical :: collect
           Integer :: ip

           collect = .true.
           If (present(cache_only)) collect = .not. cache_only
           scheme = trim(str_to_upper(passes(1)%Langevin_HMC%get_Update_scheme()))
           spec = Tau_spec(Projector, start, stab_nt, Ltrot, Thtrot, scheme == "LANGEVIN" .or. scheme == "HMC")
           Do ip = 1, size(passes)
              ! integration weight in Langevin; HMC takes care of it in the acceptance ratio
              passes(ip)%weight = 1.d0
              If (scheme == "LANGEVIN") passes(ip)%weight = passes(ip)%Langevin_HMC%get_Delta_t_running()
              Call Tau_begin(passes(ip), spec)
           Enddo
           Call Tau_walk(passes, spec, stab_nt, collect, lo, hi)
           Do ip = 1, size(passes)
              Call Tau_end(passes(ip), spec)
           Enddo
         END SUBROUTINE Tau_run

!--------------------------------------------------------------------
!> @brief
!> The order of the time-displaced walk, for both algorithms and every group: propagate to the next slice, measure,
!> recompute at a stabilisation slice. On the reference slice the displacement starts at zero.
!> @details
!> An equal-time measurement (Langevin, HMC) belongs to the step that reaches a slice.
!> Known defect, kept because a fix changes results: if the projector walk starts on the reference slice Thtrot+1 (a
!> stabilisation slice falls there), no step reaches this slice, and its equal-time measurement with HMC and a sequential
!> sweep is skipped (luisthremer/ALF#491).
!--------------------------------------------------------------------
         Subroutine Tau_walk(passes, spec, stab_nt, collect, lo, hi)
           Type(tau_pass_t), intent(inout) :: passes(:)
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: stab_nt(0:), lo, hi
           Logical, intent(in) :: collect
           Integer :: t, nst, ip
           Logical :: displaced, with_eq

           nst = spec%start+1                ! next stabilisation slice
           Do t = stab_nt(spec%start), spec%last
              If (t > stab_nt(spec%start)) then
                 displaced = t > spec%origin .and. t <= spec%last_tau
                 with_eq = spec%has_forces .and. t >= lo .and. t <= hi
                 Do ip = 1, size(passes)
                    Call Tau_advance(passes(ip), spec, t, nst-1, displaced)
                 Enddo
                 If (collect) then
                    Do ip = 1, size(passes)
                       If (displaced) then
                          Call Tau_sample(passes(ip), t-spec%origin, t, spec%origin, with_eq)
                       elseif (with_eq) then
                          Call Measure_eq(passes(ip)%measure, passes(ip)%lanes, passes(ip)%GTT, Ndim, N_FL, &
                               &          size(passes(ip)%lanes), passes(ip)%phase, t, passes(ip)%weight)
                       endif
                    Enddo
                 Endif
                 If (t == stab_nt(nst)) then
                    If (t <= spec%last_refresh) then
                       Do ip = 1, size(passes)
                          Call Tau_refresh(passes(ip), spec, stab_nt, nst, collect)
                       Enddo
                    Endif
                    nst = nst+1
                 Endif
              Endif
              If (t == spec%origin) then
                 Do ip = 1, size(passes)
                    If (spec%refresh == TAU_GREEN) Call Tau_p_open(passes(ip)%work)   ! TAU_SOLVE: done at the start
                    If (collect) Call Tau_sample(passes(ip), 0, t, spec%origin, .false.)
                 Enddo
              Endif
           Enddo
         End Subroutine Tau_walk

!> @brief Start of one pass: the functions of the first slice, a right propagation of its own.
         Subroutine Tau_begin(pass, spec)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec

           pass%measure%g00_same = .false.
           Select case (spec%refresh)
           case (TAU_SOLVE)
              Call Tau_step_begin(pass%work, pass%device, pass%GR, pass%GT0, pass%G0T, pass%G00, pass%GTT)
           case (TAU_GREEN)
              Call Tau_p_begin(pass%work, pass%udvr, pass%GR)
              pass%GT0 => pass%work%GT0
              pass%G0T => pass%work%G0T
              pass%G00 => pass%work%G00
              pass%GTT => pass%work%GTT
           case default
              Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           end select
         End Subroutine Tau_begin

!> @brief End of one pass: releases the workspace.
         Subroutine Tau_end(pass, spec)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec

           Select case (spec%refresh)
           case (TAU_SOLVE)
              Call Tau_step_end(pass%work, pass%device)
           case (TAU_GREEN)
              Call pass%work%complete()
           case default
              Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           end select
           pass%measure%g00_same = .false.
         End Subroutine Tau_end

!> @brief Propagates to slice t: GT0 and G0T if displaced, GTT always (with forces: by Wrap_Forces, which fills them).
!> @param[in] interval  index of the last stabilisation slice before t
         Subroutine Tau_advance(pass, spec, t, interval, displaced)
           Use time_displaced_mod, only: Tau_resident_slice
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: t, interval
           Logical, intent(in) :: displaced

           If (associated(pass%resident)) then
              Call Tau_resident_slice(pass%members, pass%resident%first, t, interval)
              Return
           Endif
           If (displaced) then
              Call Tau_step_slice(pass%work, pass%device, pass%lanes(1)%sigma, t, .not. spec%has_forces)
           elseif (.not. spec%has_forces) then
              CALL PROPRM1 (pass%lanes(1)%sigma, pass%GTT, t)
              CALL PROPR   (pass%lanes(1)%sigma, pass%GTT, t)
           endif
           If (spec%has_forces) Call pass%Langevin_HMC%Wrap_Forces(pass%lanes(1)%sigma, pass%GTT, t)
         End Subroutine Tau_advance

!> @brief Time-displaced measurement at displacement nt = t - t0; with_eq: also the equal-time one on slice t.
         Subroutine Tau_sample(pass, nt, t, t0, with_eq)
           Use device_memory_mod, only: Sync_bytes, SYNC_SETUP, SYNC_RUN
           Type(tau_pass_t), intent(inout) :: pass
           Integer, intent(in) :: nt, t, t0
           Logical, intent(in) :: with_eq
           Integer(int64) :: before

           before = 0
           If (associated(pass%resident)) before = Sync_bytes(SYNC_SETUP,'')+Sync_bytes(SYNC_RUN,'')
           Call Measure_tau(pass%measure, pass%lanes, pass%GT0, pass%G0T, pass%G00, pass%GTT, Ndim, N_FL, &
                &           size(pass%lanes), pass%phase, nt, t, t0, pass%weight, with_eq)
           If (associated(pass%resident)) then
              pass%resident%samples = pass%resident%samples+1
              pass%resident%measure_bytes = pass%resident%measure_bytes &
                   &                      + (Sync_bytes(SYNC_SETUP,'')+Sync_bytes(SYNC_RUN,'')-before)
           Endif
         End Subroutine Tau_sample

!> @brief Recomputation at stabilisation slice stab_nt(nst); book adds the deviations to the precision report.
         Subroutine Tau_refresh(pass, spec, stab_nt, nst, book)
           Use time_displaced_mod, only: Tau_resident_stab
           Use stabilisation_mod, only: Stab_resident_tau_wrap
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: stab_nt(0:), nst
           Logical, intent(in) :: book
           Type(tau_check_t) :: chk(4,N_FL,size(pass%lanes))
           Integer :: t, ncheck, iw, nf_eff, nf, k

           t = stab_nt(nst)
           ncheck = 0
           pass%measure%g00_same = .false.
           Select case (spec%refresh)
           case (TAU_SOLVE)
              ncheck = 4                     ! G00, GTT, GT0, G0T
              If (associated(pass%resident)) then
                 Call Stab_resident_tau_wrap(pass%resident%group, pass%resident%first, stab_nt(nst-1), t)
                 Call Tau_resident_stab(pass%members, pass%resident%first, nst, chk)
              Else
                 Call Tau_step_stab(pass%work, pass%device, pass%lanes(1)%sigma, pass%GR, pass%udvst, nst, &
                      &             stab_nt(nst-1), t, chk(:,:,1))
              Endif
           case (TAU_GREEN)
              ncheck = 1                     ! GTT
              Call Tau_p_refresh(pass%work, pass%solver, pass%lanes(1)%sigma, pass%udvst, nst, stab_nt(nst-1), t, &
                   &             t > spec%origin .and. t < spec%last_tau, chk(1,:,1))
           case default
              Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           end select
           If (.not. book) Return
           Do iw = 1, size(pass%lanes)
              Do nf_eff = 1, N_FL_eff
                 nf = Calc_Fl_map(nf_eff)
                 Do k = 1, ncheck
                    Call Control_Precision_tau_vals(pass%lanes(iw)%report%stats, chk(k,nf,iw)%xmax, chk(k,nf,iw)%xmean)
                 Enddo
              Enddo
           Enddo
         End Subroutine Tau_refresh

!--------------------------------------------------------------------
!> @brief
!> The walk for one walker at finite temperature, given by its parts (for callers without a qmc_walker_t).
!> @details NWRAP is not used (Stab_nt holds the stabilisation points).
!--------------------------------------------------------------------
         SUBROUTINE TAU_M(work, Langevin_HMC, device, measure, lanes, udvst, GR, PHASE, NSTM, NWRAP, STAB_NT, LOBS_ST, LOBS_EN, cache_only)
           Type(Device_workspace), target, intent(inout) :: device
           Type(Langevin_HMC_type), target, intent(inout) :: Langevin_HMC
           Type(Measure_workspace), target, intent(inout) :: measure
           Type(Tau_workspace), target, intent(inout) :: work
           Type(field_view_t), intent(in) :: lanes(:)
           Integer, Intent(In) :: NSTM, NWRAP
           CLASS(UDV_State), Dimension(:,:), ALLOCATABLE, TARGET, INTENT(IN) :: udvst
           Complex (Kind=Kind(0.d0)), target, Intent(in) :: GR(NDIM,NDIM,N_FL)
           Complex (Kind=Kind(0.d0)), Intent(in) :: Phase
           Integer, Intent(In) :: STAB_NT(0:NSTM)
           Integer, Intent(In) :: LOBS_ST, LOBS_EN
           Logical, optional, intent(in) :: cache_only
           Type(tau_pass_t) :: pass(1)

           pass(1)%lanes = lanes
           pass(1)%phase = [PHASE]
           pass(1)%measure => measure
           pass(1)%work => work
           pass(1)%device => device
           pass(1)%Langevin_HMC => Langevin_HMC
           pass(1)%udvst => udvst
           pass(1)%GR => GR
           Call Tau_run(pass, STAB_NT, 0, LOBS_ST, LOBS_EN, cache_only)
         END SUBROUTINE TAU_M

!--------------------------------------------------------------------
!> @brief The walk for a locked resident group, one set of functions with a lane per walker (gpu_tau_mod).
!> @details The caller has set the functions to displacement zero and reserved the workspaces.
!--------------------------------------------------------------------
         Subroutine Tau_m_samples(measure,lanes,GT0,G0T,G00,GTT,phase,stab_nt,collect,forces,lo,hi,weight,resident)
           Use time_displaced_mod, only: Tau_resident_slice, Tau_resident_stab
           Use stabilisation_mod, only: Stab_resident_tau_wrap
           Type(Measure_workspace), target, intent(inout) :: measure
           Type(field_view_t), intent(in) :: lanes(:)
           Complex(Kind=Kind(0.d0)), target, contiguous, intent(inout) :: GT0(:,:,:),G0T(:,:,:),G00(:,:,:),GTT(:,:,:)
           Complex(Kind=Kind(0.d0)), intent(in) :: phase(:)
           Integer, intent(in) :: stab_nt(0:),lo,hi
           Logical, intent(in) :: collect,forces
           Real(Kind=Kind(0.d0)), intent(in) :: weight
           Type(tau_resident_t), target, intent(inout) :: resident
           Type(tau_pass_t) :: pass(1)
           Integer :: iw,nw

           nw=size(lanes)
           If (nw<1 .or. size(phase)/=nw .or. any(shape(GT0)/=[Ndim,Ndim,N_FL*nw]) .or. &
                & any(shape(G0T)/=shape(GT0)) .or. any(shape(G00)/=shape(GT0)) .or. any(shape(GTT)/=shape(GT0))) &
                & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           If (forces .or. .not.associated(resident%group) .or. .not.associated(Tau_resident_slice) .or. &
                & .not.associated(Tau_resident_stab) .or. .not.associated(Stab_resident_tau_wrap)) &
                & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           If (size(resident%group)/=nw) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           pass(1)%lanes = lanes
           pass(1)%phase = phase
           pass(1)%weight = weight
           pass(1)%measure => measure
           pass(1)%GT0 => GT0
           pass(1)%G0T => G0T
           pass(1)%G00 => G00
           pass(1)%GTT => GTT
           pass(1)%resident => resident
           Allocate(pass(1)%members(nw))
           Do iw=1,nw
              pass(1)%members(iw)%device => resident%group(iw)%device
           Enddo
           Call Tau_walk(pass, Tau_spec(.false., 0, stab_nt, Ltrot, 0, forces), stab_nt, collect, lo, hi)
         End Subroutine Tau_m_samples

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
