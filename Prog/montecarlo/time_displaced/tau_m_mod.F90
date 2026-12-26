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
       Use time_displaced_mod, only: tau_pass_t, tau_check_t, tau_spec_t, Tau_spec, TAU_SOLVE, TAU_GREEN, &
            &                        Tau_step_add, Tau_step_begin, Tau_step_open, Tau_step_slice, Tau_step_stab, Tau_step_end
       Use Tau_p_mod, only: Tau_p_begin, Tau_p_open, Tau_p_refresh
       use wrapur_mod, only: WRAPUR
       use cgr2_2_mod, only: CGR2_2
       Use files_mod, only: str_to_upper
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
       Use Langevin_HMC_mod, only: langevin_ref_t, Wrapgrup_Forces
       Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_stack
       Implicit none
       Private
       !> Points a pass to its walkers: one walker, or a whole group for a variant that keeps the state of the group.
       interface Tau_bind
          module procedure Tau_bind_walker, Tau_bind_group
       end interface Tau_bind
       Public :: Tau_m_declare_settings, tau_pass_t, Tau_bind, Tau_run
       Public :: Tau_begin_host, Tau_open_host, Tau_slice_host, Tau_stab_host, Tau_end_host

       Contains

         !> @brief Offers the host variant of the slot time_displaced (called by Setup_accel; tests call it, then Tau_step_pick('host')).
         SUBROUTINE Tau_m_declare_settings
           Call Tau_step_add('host', Tau_begin_host, Tau_open_host, Tau_slice_host, Tau_stab_host, Tau_end_host, ACCEL_STABLE, .false.)
         END SUBROUTINE Tau_m_declare_settings

!> @brief Binds pass to one walker, for one walk.
         SUBROUTINE Tau_bind_walker(pass, walker)
           Type(tau_pass_t), intent(inout) :: pass
           Type(qmc_walker_t), pointer, intent(in) :: walker

           pass%lanes = [Walker_view(walker)]
           pass%phase = [walker%Phase]
           pass%Langevin_HMC = [langevin_ref_t(walker%Langevin_HMC)]
           pass%measure => walker%measure
           pass%work => walker%tau
           pass%stack = Walker_stack(walker)
           pass%GR(1:Ndim,1:Ndim,1:N_FL,1:1) => walker%GR
         END SUBROUTINE Tau_bind_walker

!> @brief Binds pass to all walkers of a group with the Green functions GR, for a variant that keeps the state of the group.
         SUBROUTINE Tau_bind_group(pass, walkers, GR)
           Type(tau_pass_t), intent(inout) :: pass
           Type(qmc_walker_t), pointer, intent(in) :: walkers(:)
           Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(in) :: GR(:,:,:,:)
           Type(qmc_walker_t), pointer :: walker
           Integer :: iw

           Allocate (pass%lanes(size(walkers)), pass%phase(size(walkers)), pass%Langevin_HMC(size(walkers)))
           Do iw = 1, size(walkers)
              walker => walkers(iw)
              pass%lanes(iw) = Walker_view(walker)
              pass%phase(iw) = walker%Phase
              pass%Langevin_HMC(iw)%p => walker%Langevin_HMC
           Enddo
           pass%measure => walkers(1)%measure
           pass%GR => GR
         END SUBROUTINE Tau_bind_group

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
           Integer :: ip, iw

           collect = .true.
           If (present(cache_only)) collect = .not. cache_only
           scheme = trim(str_to_upper(passes(1)%Langevin_HMC(1)%p%get_Update_scheme()))
           spec = Tau_spec(Projector, start, stab_nt, Ltrot, Thtrot, scheme == "LANGEVIN" .or. scheme == "HMC")
           Do ip = 1, size(passes)
              ! integration weight in Langevin; HMC takes care of it in the acceptance ratio
              passes(ip)%weight = spread(1.d0, 1, size(passes(ip)%lanes))
              If (scheme == "LANGEVIN") then
                 Do iw = 1, size(passes(ip)%lanes)
                    passes(ip)%weight(iw) = passes(ip)%Langevin_HMC(iw)%p%get_Delta_t_running()
                 Enddo
              Endif
              passes(ip)%measure%g00_same = .false.
              Call Tau_step_begin(passes(ip), spec)
           Enddo
           Call Tau_walk(passes, spec, stab_nt, collect, lo, hi)
           Do ip = 1, size(passes)
              Call Tau_step_end(passes(ip), spec)
              passes(ip)%measure%g00_same = .false.
           Enddo
         END SUBROUTINE Tau_run

!--------------------------------------------------------------------
!> @brief
!> The order of the time-displaced walk, for both algorithms and every group: propagate to the next slice, measure,
!> recompute at a stabilisation slice. On the reference slice the displacement starts at zero.
!> @details
!> An equal-time measurement (Langevin, HMC) belongs to the step that reaches a slice: a walk has to start before the first
!> slice of the window (Tau_p_start in qmc_sweep_mod).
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
                    Call Tau_advance(passes(ip), spec, t, displaced)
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
                    If (spec%refresh == TAU_GREEN) Call Tau_step_open(passes(ip), spec)   ! TAU_SOLVE: done at the start
                    If (collect) Call Tau_sample(passes(ip), 0, t, spec%origin, .false.)
                 Enddo
              Endif
           Enddo
         End Subroutine Tau_walk

!> @brief Propagates to slice t: GT0 and G0T if displaced, GTT always (with forces: by Wrap_Forces, which fills them).
!> @param[in] interval  index of the last stabilisation slice before t
         Subroutine Tau_advance(pass, spec, t, displaced)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: t
           Logical, intent(in) :: displaced

           Call Tau_step_slice(pass, t, displaced, .not. spec%has_forces)
           If (spec%has_forces) Call Wrapgrup_Forces(pass%Langevin_HMC, pass%lanes, pass%GTT, t)
         End Subroutine Tau_advance

         !> @brief Measurement at time displacement nt.
         Subroutine Tau_sample(pass, nt, t, t0, with_eq)
           Type(tau_pass_t), intent(inout) :: pass
           Integer, intent(in) :: nt, t, t0
           Logical, intent(in) :: with_eq
           Call Measure_tau(pass%measure, pass%lanes, pass%GT0, pass%G0T, pass%G00, pass%GTT, Ndim, N_FL, &
                &           size(pass%lanes), pass%phase, nt, t, t0, pass%weight, with_eq)
         End Subroutine Tau_sample

         !> @brief Recomputation at the stabilisation slice nst, and its precision.
         Subroutine Tau_refresh(pass, spec, stab_nt, nst, book)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: stab_nt(0:), nst
           Logical, intent(in) :: book
           Type(tau_check_t) :: chk(4,N_FL,size(pass%lanes))
           Integer :: iw, nf_eff, nf, k

           pass%measure%g00_same = .false.
           Call Tau_step_stab(pass, spec, stab_nt, nst, chk)
           If (.not. book) Return
           Do iw = 1, size(pass%lanes)
              Do nf_eff = 1, N_FL_eff
                 nf = Calc_Fl_map(nf_eff)
                 Do k = 1, merge(4, 1, spec%refresh == TAU_SOLVE)      ! G00, GTT, GT0, G0T, or GTT alone
                    Call Control_Precision_tau_vals(pass%lanes(iw)%report%stats, chk(k,nf,iw)%xmax, chk(k,nf,iw)%xmean)
                 Enddo
              Enddo
           Enddo
         End Subroutine Tau_refresh

!--------------------------------------------------------------------
!> @brief
!> Host variant of the slot time_displaced: one walker per pass.
!--------------------------------------------------------------------
         SUBROUTINE Tau_begin_host(pass, spec)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Complex (Kind=Kind(0.d0))  ::  Z
           Integer  ::  I, J, nf, nf_eff

           Associate (work => pass%work, GR => pass%GR)
             If (spec%refresh == TAU_GREEN) then
                Call Tau_p_begin(work, pass%stack%udvr, GR(:,:,:,1))
             Else
                Call work%reset(Ndim,N_FL,N_FL_eff,.false.)
                Do nf_eff = 1, N_FL_eff
                   nf=Calc_Fl_map(nf_eff)
                   DO J = 1,Ndim
                      DO I = 1,Ndim
                         Z = cmplx(0.d0, 0.d0, kind(0.D0))
                         if (I == J ) Z = cmplx(1.d0,0.d0,kind(0.d0))
                         work%G00(I,J,nf) = GR(I,J,nf,1)
                         work%GT0(I,J,nf) = GR(I,J,nf,1)
                         work%GTT(I,J,nf) = GR(I,J,nf,1)
                         work%G0T(I,J,nf) = -(Z - GR(I,J,nf,1))
                      ENDDO
                   ENDDO
                Enddo
                Do nf_eff = 1,N_FL_eff
                   Call work%right(nf_eff)%reset('r')
                Enddo
             Endif
           End associate
           pass%GT0(1:Ndim,1:Ndim,1:N_FL,1:1) => pass%work%GT0
           pass%G0T(1:Ndim,1:Ndim,1:N_FL,1:1) => pass%work%G0T
           pass%G00(1:Ndim,1:Ndim,1:N_FL,1:1) => pass%work%G00
           pass%GTT(1:Ndim,1:Ndim,1:N_FL,1:1) => pass%work%GTT
         END SUBROUTINE Tau_begin_host

         SUBROUTINE Tau_open_host(pass, spec)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Call Tau_p_open(pass%work)
         END SUBROUTINE Tau_open_host

         SUBROUTINE Tau_slice_host(pass, t, displaced, gtt)
           Type(tau_pass_t), intent(inout) :: pass
           Integer, intent(in) :: t
           Logical, intent(in) :: displaced, gtt
           Associate (work => pass%work, nsigma => pass%lanes(1)%sigma)
             Call work%require_active()
             If (displaced) then
                CALL PROPR   (nsigma, work%GT0,t)
                CALL PROPRM1 (nsigma, work%G0T,t)
             endif
             If (gtt) then
                CALL PROPRM1 (nsigma, work%GTT,t)
                CALL PROPR   (nsigma, work%GTT,t)
             endif
           End associate
         END SUBROUTINE Tau_slice_host

         SUBROUTINE Tau_stab_host(pass, spec, stab_nt, nst, chk)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Integer, intent(in) :: stab_nt(0:), nst
           Type (tau_check_t), intent(inout) :: chk(:,:,:)
           Integer :: nf, nf_eff, t

           t = stab_nt(nst)
           Associate (work => pass%work, nsigma => pass%lanes(1)%sigma, GR => pass%GR)
             If (spec%refresh == TAU_GREEN) then
                Call Tau_p_refresh(work, pass%stack%solver, nsigma, pass%stack%udvst, nst, stab_nt(nst-1), t, &
                     &             t > spec%origin .and. t < spec%last_tau, chk(1,:,1))
             Else
                Call work%require_active()
                CALL WRAPUR(nsigma, stab_nt(nst-1), t, work%right)
                DO nf_eff = 1,N_FL_eff
                   nf=Calc_Fl_map(nf_eff)
                   work%temp(:,:) = work%GTT(:,:,nf)
                   work%HLP5(:,:) = work%GT0(:,:,nf)
                   work%HLP6(:,:) = work%G0T(:,:,nf)
                   Call CGR2_2(work%GT0(:,:,nf), work%G00(:,:,nf), work%GTT(:,:,nf), work%G0T(:,:,nf), &
                        & work%right(nf_eff), pass%stack%udvst(NST, nf_eff), NDIM)
                   Call COMPARE(GR(:,:,nf,1), work%G00(:,:,nf), chk(1,nf,1)%xmax, chk(1,nf,1)%xmean)
                   Call COMPARE(work%temp      , work%GTT(:,:,nf), chk(2,nf,1)%xmax, chk(2,nf,1)%xmean)
                   Call COMPARE(work%HLP5      , work%GT0(:,:,nf), chk(3,nf,1)%xmax, chk(3,nf,1)%xmean)
                   Call COMPARE(work%HLP6      , work%G0T(:,:,nf), chk(4,nf,1)%xmax, chk(4,nf,1)%xmean)
                Enddo
             Endif
           End associate
         END SUBROUTINE Tau_stab_host

         SUBROUTINE Tau_end_host(pass, spec)
           Type(tau_pass_t), intent(inout) :: pass
           Type(tau_spec_t), intent(in) :: spec
           Call pass%work%complete()
         END SUBROUTINE Tau_end_host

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
