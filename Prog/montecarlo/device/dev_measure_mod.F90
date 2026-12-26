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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!> @brief
!> Device variant of the slot measure.
!> @details
!> The half step of the symmetric Trotter splitting, the reconstruction of flavours and the observables run on the device for
!> the whole group (dev_obs_plan_mod: what the model measures; dev_obs_kernels_mod: the formulas). ham%Obser and ham%ObserT
!> are called for every walker, for the signs, the weights and what depends on the fields only; the Green functions stay
!> on the device. The sums of a bin stay there too and come to the host at its end (Dev_measure_flush).
!> A model with formulas of its own on G (plan%ok false) gets the Green functions of the group, once per measured slice.
#ifdef ALF_GPU
Module dev_measure_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use model_turn_mod, only: Model_enter, Model_leave
  Use Hamiltonian_main, only: Ltrot, ham, reconstruction_needed, Observable_destination
  Use Observables, only: observable_set
  Use field_state_mod, only: field_view_t
  Use Fields_mod, only: Fields
  Use slot_measure_mod, only: Measure_workspace
  Use measure_mod, only: Observe_eq, Observe_tau
  Use Predefined_Obs_device, only: OBS_PARITY, OBS_PLAN_EQ, OBS_PLAN_TAU, OBS_RC_PH, OBS_STEP_CORR, OBS_STEP_DIMER, OBS_STEP_RECON, &
       &                   OBS_STEP_TBOND, OBS_STEP_TRECON, OBS_STEP_VEC, OBS_STEP_WCORR, Obs_dev_install, Obs_dev_new_bin, Obs_dev_run_begin, &
       &                   Obs_dev_run_end, obs_nfield, obs_nref, obs_nstep, obs_ntarget, obs_plan_hi, obs_plan_lo, obs_refs, obs_steps, &
       &                   obs_tg
  Use dev_kernels_mod, only: Ker_copy_flavours
  Use dev_obs_kernels_mod, only: Ker_obs_scalars, Ker_obs_targets, Ker_obs_eq, Ker_obs_tau, Ker_obs_field_sum, Ker_obs_field_corr, &
       &                         Ker_obs_recon, Ker_obs_recon_tau, Ker_obs_diagonal, Ker_obs_pairs, Ker_obs_collect, OBS_PARTS
  Use dev_obs_plan_mod, only: plan, Plan_make, Plan_free
  Use dev_group_mod, only: dev_group_t, model, groups, n_groups, Dev_find, Dev_need, Dev_get_z, Dev_put_z, Dev_put_d, Dev_map_z, &
       &                   Dev_map_d, Dev_error, Dev_hop, HOP_HALF, HOP_HALF_INV, Dev_stage, AT_MEASURE
  Implicit none
  Private
  Public :: Dev_measure_eq, Dev_measure_tau, Dev_measure_setup, Dev_measure_flush, Dev_measure_free

  Integer, parameter :: dp = kind(0.d0)

Contains

  !> @brief The plan of the model and the accumulators of every group.
  Subroutine Dev_measure_setup(sigma)
    Type (Fields), intent(in) :: sigma
    Integer :: ig
    Call Plan_make(sigma)
    If (.not. any(plan%ok)) Return
    Call Obs_dev_install(field_sum)
    Do ig = 1, n_groups
       Associate (o => groups(ig)%obs, nw => groups(ig)%nw)
         Allocate (o%S(obs_nstep,nw), o%Z(obs_nstep,nw), o%x(max(obs_nfield,1),nw), o%V(max(obs_ntarget,1),nw))
         Allocate (o%A(plan%cells,plan%nb,plan%nb,max(plan%na(1),1),nw), o%B(plan%nb,max(plan%na(1),1),nw))
         If (plan%ok(OBS_PLAN_TAU)) then
            Allocate (o%TA(plan%cells,plan%nt,plan%nb,plan%nb,max(plan%na(2),1),nw), o%TB(plan%nb,max(plan%na(2),1),nw))
         else
            Allocate (o%TA(1,1,1,1,1,nw), o%TB(1,1,nw))
         Endif
         If (any(plan%fused)) then
            Allocate (o%P(plan%cells,plan%nblk,5,maxval(plan%no),maxval(plan%no),nw), o%D(model%n,model%nfl,nw,2))
         else
            Allocate (o%P(1,1,1,1,1,1), o%D(1,1,1,1))
         Endif
         Allocate (o%R(OBS_PARTS,max(size(plan%scal),2*maxval(plan%no),1),nw))
         o%P = 0.d0; o%D = 0.d0; o%R = 0.d0
         o%S = 0.d0; o%Z = 0.d0; o%x = 0.d0; o%V = 0.d0; o%A = 0.d0; o%B = 0.d0; o%TA = 0.d0; o%TB = 0.d0
       End associate
       Call map_obs(groups(ig), .true.)
    Enddo
  End Subroutine Dev_measure_setup

  Subroutine map_obs(d, enter)
    Type (dev_group_t), intent(inout) :: d
    Logical, intent(in) :: enter
    Associate (o => d%obs)
      Call Dev_map_z(enter, size(o%S,kind=int64), o%S)
      Call Dev_map_z(enter, size(o%Z,kind=int64), o%Z)
      Call Dev_map_d(enter, size(o%x,kind=int64), o%x)
      Call Dev_map_z(enter, size(o%V,kind=int64), o%V)
      Call Dev_map_z(enter, size(o%A,kind=int64), o%A)
      Call Dev_map_z(enter, size(o%B,kind=int64), o%B)
      Call Dev_map_z(enter, size(o%TA,kind=int64), o%TA)
      Call Dev_map_z(enter, size(o%TB,kind=int64), o%TB)
      Call Dev_map_z(enter, size(o%P,kind=int64), o%P)
      Call Dev_map_z(enter, size(o%D,kind=int64), o%D)
      Call Dev_map_z(enter, size(o%R,kind=int64), o%R)
    End associate
  End Subroutine map_obs

  Subroutine Dev_measure_free()
    Integer :: ig
    Do ig = 1, n_groups
       If (.not. allocated(groups(ig)%obs%S)) cycle
       Call map_obs(groups(ig), .false.)
       Associate (o => groups(ig)%obs)
         Deallocate (o%S, o%Z, o%x, o%V, o%A, o%B, o%TA, o%TB, o%P, o%D, o%R)
       End associate
    Enddo
    Call Plan_free()
  End Subroutine Dev_measure_free

  !> @brief End of a bin: the sums of every group into the observables of its walkers, zero on the device.
  Subroutine Dev_measure_flush()
    Type (observable_set), pointer :: dest
    Integer :: ig, w, r, g, k, p, q
    Call Obs_dev_new_bin()
    Do ig = 1, n_groups
       If (.not. groups(ig)%obs%filled) cycle
       Associate (o => groups(ig)%obs)
         Call Dev_get_z(size(o%V), o%V)
         Call Dev_get_z(size(o%A), o%A)
         Call Dev_get_z(size(o%B), o%B)
         Do w = 1, groups(ig)%nw                              ! by walker: all of them may be more than 2^31 numbers
            Call Dev_get_z(size(o%TA)/groups(ig)%nw, o%TA(1,1,1,1,1,w))
         Enddo
         Call Dev_get_z(size(o%TB), o%TB)
         Do w = 1, groups(ig)%nw
            dest => Observable_destination(groups(ig)%ids(w))
            If (.not. associated(dest)) Call Dev_error('a walker without observables')
            Do r = 1, obs_nref
               k = plan%at(r,OBS_PLAN_EQ)
               If (k > 0) then
                  Associate (x => dest%eq(obs_refs(r)%channel))
                    p = size(x%Obs_Latt,3)
                    q = size(x%Obs_Latt,4)
                    x%Obs_Latt(:,1,:,:) = x%Obs_Latt(:,1,:,:)+o%A(:,1:p,1:q,k,w)
                    If (obs_refs(r)%with_latt0) x%Obs_Latt0 = x%Obs_Latt0+o%B(1:size(x%Obs_Latt0),k,w)
                  End associate
               Endif
               k = plan%at(r,OBS_PLAN_TAU)
               If (k > 0) then
                  Associate (x => dest%tau(obs_refs(r)%channel))
                    p = size(x%Obs_Latt,3)
                    q = size(x%Obs_Latt,4)
                    x%Obs_Latt = x%Obs_Latt+o%TA(:,1:size(x%Obs_Latt,2),1:p,1:q,k,w)
                    If (obs_refs(r)%with_latt0) x%Obs_Latt0 = x%Obs_Latt0+o%TB(1:size(x%Obs_Latt0),k,w)
                  End associate
               Endif
            Enddo
            Do g = 1, obs_ntarget
               Call add_at(dest%local(obs_refs(obs_tg(1,g))%channel)%Obs_Latt, obs_tg(2,g), o%V(g,w))
            Enddo
         Enddo
         o%V = 0.d0; o%A = 0.d0; o%B = 0.d0; o%TA = 0.d0; o%TB = 0.d0
         Call Dev_put_z(size(o%V), o%V)
         Call Dev_put_z(size(o%A), o%A)
         Call Dev_put_z(size(o%B), o%B)
         Do w = 1, groups(ig)%nw
            Call Dev_put_z(size(o%TA)/groups(ig)%nw, o%TA(1,1,1,1,1,w))
         Enddo
         Call Dev_put_z(size(o%TB), o%TB)
         o%filled = .false.
       End associate
    Enddo
  End Subroutine Dev_measure_flush

  Subroutine add_at(x, e, v)
    Complex (dp), intent(inout) :: x(*)
    Integer, intent(in) :: e
    Complex (dp), intent(in) :: v
    x(e) = x(e)+v
  End Subroutine add_at

  !> Hook of Predefined_Obs_device: a sum whose weights the model forms during its call.
  Subroutine field_sum(k, G, nd, nfl, w, nw, Z)
    Integer, intent(in) :: k, nd, nfl, nw
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Real (dp), intent(in) :: w(nw)
    Complex (dp), intent(out) :: Z
    Call Ker_obs_field_sum(obs_steps(k)%n, obs_steps(k)%nsun, nd, nfl, G, nw, w, Z)
  End Subroutine field_sum

  !> @brief G with the half steps at slice t1 (left) and t2 (right) in d%Gsym(:,:,:,:,k), on the device.
  Subroutine prepare(d, w0, nw, k, t1, t2, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, k, t1, t2
    Complex (dp), intent(in) :: G(model%n,model%n,model%nfl,nw)
    Call Dev_need(d, 'symm')
    Call Ker_copy_flavours(model%n, model%nfl*nw, (1.d0,0.d0), G, d%Gsym(1,1,1,w0,k))
    Call half_step(d, nw, t1, t2, d%Gsym(1,1,1,w0,k))
    d%launches = d%launches+1
  End Subroutine prepare

  !> G <- e^{-Dtau T(t1)/2} G e^{Dtau T(t2)/2}
  Subroutine half_step(d, nw, t1, t2, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, t1, t2
    Complex (dp), intent(inout) :: G(model%n,model%n,model%nfl,nw)
    Integer :: fe, f
    Do fe = 1, model%nfe
       f = model%fl(fe)
       Call Dev_hop(d, nw, fe, HOP_HALF, t1, HOP_HALF_INV, t2, model%n, model%nfl, G(1,1,f,1), d%a)
    Enddo
  End Subroutine half_step

  Subroutine Dev_measure_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Type (dev_group_t), pointer :: d
    Integer :: before, w0
    Call Dev_find(lanes, d, w0)
    Call Dev_stage(d, AT_MEASURE, before)
    d%measures = d%measures+1
    If (model%symm) then
       Call prepare(d, w0, nw, 1, ntau, ntau, G)
       Call equal_time(d, w0, lanes, n, nfl, nw, d%Gsym(1,1,1,w0,1), phase, ntau, weight)
    else
       Call equal_time(d, w0, lanes, n, nfl, nw, G, phase, ntau, weight)
    Endif
    Call Dev_stage(d, before)
  End Subroutine Dev_measure_eq

  Subroutine equal_time(d, w0, lanes, n, nfl, nw, G, phase, ntau, weight)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, n, nfl, nw, ntau
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Type (observable_set), pointer :: dest
    Integer :: w, k, r
    r = merge(2, 1, plan%derive(OBS_PLAN_EQ))
    If (.not. plan%ok(OBS_PLAN_EQ)) then
       Call Dev_get_z(size(G), G)
       Call observe_eq_group(lanes, n, nfl, nw, G, phase, ntau, weight)
       Return
    Endif
    Do k = obs_plan_lo(OBS_PLAN_EQ), obs_plan_hi(OBS_PLAN_EQ)
       If (obs_steps(k)%knd == OBS_STEP_RECON .and. .not. plan%derive(OBS_PLAN_EQ)) Call reconstruct(d, k, n, nfl, nw, G)
    Enddo
    Associate (o => d%obs, ls => obs_nstep)
      o%filled = .true.
      If (size(plan%scal) > 0) then
         Call Ker_obs_scalars(size(plan%scal), plan%scal, plan%t0, plan%t1, size(plan%tc), plan%te, plan%tc, n, nfl, nw, G, plan%rf, plan%rm(1,r), plan%sg, ls, &
              & o%S(1,w0), size(o%R,2), o%R(1,1,w0))
         Call Dev_get_z(ls*nw, o%S(1,w0))
         d%launches = d%launches+2
      Endif
      Do w = 1, nw
         dest => Observable_destination(lanes(w)%logical_id)
         o%Z(:,w0+w-1) = 0.d0
         Call Model_enter()
         Call Obs_dev_run_begin(OBS_PLAN_EQ, o%S(:,w0+w-1), o%Z(:,w0+w-1), o%x(:,w0+w-1), G(:,:,:,w))
         If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, G(:,:,:,w))
         Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, G(:,:,:,w), phase(w), ntau, weight(w))
         Call Obs_dev_run_end()
         Call Model_leave()
      Enddo
      Call Dev_put_z(ls*nw, o%Z(1,w0))
      If (obs_nfield > 0) Call Dev_put_d(obs_nfield*nw, o%x(1,w0))
      Do k = obs_plan_lo(OBS_PLAN_EQ), obs_plan_hi(OBS_PLAN_EQ)
         Associate (s => obs_steps(k), p => plan%slot(:,k))
           Select case (s%knd)
           case (OBS_STEP_VEC)
              If (s%g1 < s%g0) cycle
              Call Ker_obs_targets(s%g0, s%g1, s%t1, size(plan%tg,2), plan%tg, size(plan%tc), plan%te, plan%tc, n, nfl, nw, G, &
                   & plan%rf, plan%rm(1,r), plan%sg, k, ls, o%Z(1,w0), o%V(1,w0))
           case (OBS_STEP_CORR, OBS_STEP_DIMER)
              If (plan%kind_(k) == 0) cycle
              Call Ker_obs_eq(plan%kind_(k), plan%cells, s%norb, merge(2,1,s%knd == OBS_STEP_DIMER), plan%ti(s%i0+1), plan%jc, &
                   & s%nsun, n, nfl, nw, G, k, ls, o%Z(1,w0), plan%nb, size(o%B,2), p(1), p(2), p(3), o%A(1,1,1,1,w0), o%B(1,1,w0))
           case (OBS_STEP_WCORR)
              Call Ker_obs_field_corr(s%sub == OBS_PARITY, plan%cells, plan%jc, s%nsun, n, nfl, nw, G, size(o%x,1), s%x0, &
                   & o%x(1,w0), k, ls, o%Z(1,w0), plan%nb, size(o%B,2), p(1), o%A(1,1,1,1,w0), o%B(1,1,w0))
           case default
              Cycle
           End select
           d%launches = d%launches+1
         End associate
      Enddo
      If (plan%fused(OBS_PLAN_EQ)) Call pairs(d, w0, OBS_PLAN_EQ, n, nfl, nw, G, G, G, G, 1, 1, o%A(1,1,1,1,w0), o%B(1,1,w0))
    End associate
  End Subroutine equal_time

  !> The correlations of site pairs of plan p in one kernel. GA(j,i), GB(i,j), GI, GJ: see Ker_obs_pairs; accumulators A, B of
  !> nt displacements, it is the present one.
  Subroutine pairs(d, w0, p, n, nfl, nw, GA, GB, GI, GJ, it, nt, A, B)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, p, n, nfl, nw, it, nt
    Complex (dp), intent(in) :: GA(n,n,nfl,nw), GB(n,n,nfl,nw), GI(n,n,nfl,nw), GJ(n,n,nfl,nw)
    Complex (dp), intent(inout) :: A(*), B(*)
    Integer :: r, j
    Integer, parameter :: none(3) = 0
    r = merge(2, 1, plan%derive(p))
    j = merge(1, 2, p == OBS_PLAN_EQ)
    Associate (o => d%obs, ls => obs_nstep, no => plan%no(p))
      Call Ker_obs_diagonal(plan%cells, no, plan%ti(plan%i0(p)+1), plan%nsun(p), merge(1.d0, -1.d0, p == OBS_PLAN_EQ), n, nfl, nw, GI, &
           & plan%rf, plan%rm(1,r), plan%sg, o%D(1,1,w0,1), plan%ko([3,4,6],p), plan%oo([3,4,6],p), ls, o%Z(1,w0), plan%nb, max(plan%na(p),1), B, &
           & size(o%R,2), o%R(1,1,w0))
      If (j == 2) Call Ker_obs_diagonal(plan%cells, no, plan%ti(plan%i0(p)+1), 1, 1.d0, n, nfl, nw, GJ, plan%rf, plan%rm(1,r), plan%sg, &
           & o%D(1,1,w0,2), none, none, ls, o%Z(1,w0), plan%nb, max(plan%na(p),1), B, size(o%R,2), o%R(1,1,w0))
      Call Ker_obs_pairs(p == OBS_PLAN_EQ, plan%cells, no, plan%ti(plan%i0(p)+1), plan%ic, plan%nsun(p), n, nfl, nw, GA, GB, &
           & o%D(1,1,w0,1), o%D(1,1,w0,j), plan%fc, plan%fr, plan%rm(plan%fr,r), plan%sg, plan%nblk, o%P(1,1,1,1,1,w0))
      Call Ker_obs_collect(plan%cells, no, nw, plan%nblk, o%P(1,1,1,1,1,w0), plan%ko(:,p), plan%oo(:,p), ls, o%Z(1,w0), it, nt, plan%nb, &
           & max(plan%na(p),1), A)
      d%launches = d%launches+5+j
    End associate
  End Subroutine pairs

  !> Step k: a flavour of G from another one, for the whole group.
  Subroutine reconstruct(d, k, n, nfl, nw, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: k, n, nfl, nw
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Associate (s => obs_steps(k), ph => obs_steps(k)%sub == OBS_RC_PH)
      Call Ker_obs_recon(ph, s%conj, s%nfr, s%nfc, merge(s%n,n,ph), n, nfl, nw, G, merge(s%n**2,1,ph), plan%tx(merge(s%x0+1,1,ph)))
    End associate
    d%launches = d%launches+1
  End Subroutine reconstruct

  Subroutine reconstruct_pair(d, k, n, nfl, nw, GT0, G0T)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: k, n, nfl, nw
    Complex (dp), intent(inout) :: GT0(n,n,nfl,nw), G0T(n,n,nfl,nw)
    Associate (s => obs_steps(k), ph => obs_steps(k)%sub == OBS_RC_PH)
      Call Ker_obs_recon_tau(ph, s%conj, s%nfr, s%nfc, merge(s%n,n,ph), n, nfl, nw, GT0, G0T, merge(s%n**2,1,ph), &
           & plan%tx(merge(s%x0+1,1,ph)))
    End associate
    d%launches = d%launches+1
  End Subroutine reconstruct_pair

  Subroutine observe_eq_group(lanes, n, nfl, nw, G, phase, ntau, weight)
    Integer, intent(in) :: n, nfl, nw, ntau
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Integer :: w
    Do w = 1, nw
       Call Model_enter()
       If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, G(:,:,:,w))
       Call Model_leave()
       Call Observe_eq(lanes(w), G(:,:,:,w), phase(w), ntau, weight(w))
    Enddo
  End Subroutine observe_eq_group

  Subroutine Dev_measure_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (dp), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), GTT(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Type (dev_group_t), pointer :: d
    Integer :: before, w0, s0, te
    Call Dev_find(lanes, d, w0)
    Call Dev_stage(d, AT_MEASURE, before)
    d%measures = d%measures+1
    s0 = merge(t, t0, nt == 0)
    te = merge(Ltrot, s0, s0 == 0)
    If (model%symm) then
       Call prepare(d, w0, nw, 1, t, te, GT0)
       Call prepare(d, w0, nw, 2, te, t, G0T)
       Call prepare(d, w0, nw, 3, s0, s0, G00)
       Call prepare(d, w0, nw, 4, t, t, GTT)
       Call displaced(d, w0, lanes, n, nfl, nw, d%Gsym(1,1,1,w0,1), d%Gsym(1,1,1,w0,2), d%Gsym(1,1,1,w0,3), d%Gsym(1,1,1,w0,4), &
            & phase, nt, weight)
       If (with_eq) Call equal_time(d, w0, lanes, n, nfl, nw, d%Gsym(1,1,1,w0,4), phase, t, weight)
    else
       Call displaced(d, w0, lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, weight)
       If (with_eq) Call equal_time(d, w0, lanes, n, nfl, nw, GTT, phase, t, weight)
    Endif
    Call Dev_stage(d, before)
  End Subroutine Dev_measure_tau

  Subroutine displaced(d, w0, lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, weight)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, n, nfl, nw, nt
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: GT0(n,n,nfl,nw), G0T(n,n,nfl,nw), G00(n,n,nfl,nw), GTT(n,n,nfl,nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Type (observable_set), pointer :: dest
    Integer :: w, k, seen, half
    If (.not. plan%ok(OBS_PLAN_TAU)) then
       Call Dev_get_z(size(GT0), GT0)
       Call Dev_get_z(size(G0T), G0T)
       Call Dev_get_z(size(G00), G00)
       Call Dev_get_z(size(GTT), GTT)
       Call observe_tau_group(lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, weight)
       Return
    Endif
    ! the recording went through G00, then GTT, then the pair
    half = count(obs_steps(obs_plan_lo(OBS_PLAN_TAU):obs_plan_hi(OBS_PLAN_TAU))%knd == OBS_STEP_RECON)/2
    seen = 0
    Do k = obs_plan_lo(OBS_PLAN_TAU), obs_plan_hi(OBS_PLAN_TAU)
       If (plan%derive(OBS_PLAN_TAU)) exit
       Select case (obs_steps(k)%knd)
       case (OBS_STEP_RECON)
          seen = seen+1
          If (seen <= half) then
             Call reconstruct(d, k, n, nfl, nw, G00)
          else
             Call reconstruct(d, k, n, nfl, nw, GTT)
          Endif
       case (OBS_STEP_TRECON)
          Call reconstruct_pair(d, k, n, nfl, nw, GT0, G0T)
       case default
          Cycle
       End select
    Enddo
    Associate (o => d%obs, ls => obs_nstep)
      o%filled = .true.
      Do w = 1, nw
         dest => Observable_destination(lanes(w)%logical_id)
         o%Z(:,w0+w-1) = 0.d0
         Call Model_enter()
         Call Obs_dev_run_begin(OBS_PLAN_TAU, o%S(:,w0+w-1), o%Z(:,w0+w-1), o%x(:,w0+w-1), GTT(:,:,:,w))
         If (reconstruction_needed) then
            Call ham%GR_reconstruction(lanes(w)%sigma, G00(:,:,:,w))
            Call ham%GR_reconstruction(lanes(w)%sigma, GTT(:,:,:,w))
            Call ham%GRT_reconstruction(lanes(w)%sigma, GT0(:,:,:,w), G0T(:,:,:,w))
         Endif
         Call ham%ObserT(lanes(w)%sigma, dest%tau, nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight(w))
         Call Obs_dev_run_end()
         Call Model_leave()
      Enddo
      Call Dev_put_z(ls*nw, o%Z(1,w0))
      Do k = obs_plan_lo(OBS_PLAN_TAU), obs_plan_hi(OBS_PLAN_TAU)
         If (plan%kind_(k) == 0) cycle
         Associate (s => obs_steps(k), p => plan%slot(:,k))
           If (nt >= s%nt) Call Dev_error('a displacement outside the observable')
           Call Ker_obs_tau(plan%kind_(k), plan%cells, s%norb, merge(2,1,s%knd == OBS_STEP_TBOND), plan%ti(s%i0+1), plan%jc, &
                & s%nsun, n, nfl, nw, GT0, G0T, G00, GTT, k, ls, o%Z(1,w0), nt+1, plan%nt, plan%nb, size(o%TB,2), &
                & p(1), p(2), p(3), o%TA(1,1,1,1,1,w0), o%TB(1,1,w0))
         End associate
         d%launches = d%launches+1
      Enddo
      If (plan%fused(OBS_PLAN_TAU)) Call pairs(d, w0, OBS_PLAN_TAU, n, nfl, nw, G0T, GT0, GTT, G00, nt+1, plan%nt, o%TA(1,1,1,1,1,w0), o%TB(1,1,w0))
    End associate
  End Subroutine displaced

  Subroutine observe_tau_group(lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, weight)
    Integer, intent(in) :: n, nfl, nw, nt
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), GTT(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight(nw)
    Integer :: w
    Do w = 1, nw
       If (reconstruction_needed) then
          Call Model_enter()
          Call ham%GR_reconstruction(lanes(w)%sigma, G00(:,:,:,w))
          Call Model_leave()
          Call Model_enter()
          Call ham%GR_reconstruction(lanes(w)%sigma, GTT(:,:,:,w))
          Call Model_leave()
          Call Model_enter()
          Call ham%GRT_reconstruction(lanes(w)%sigma, GT0(:,:,:,w), G0T(:,:,:,w))
          Call Model_leave()
       Endif
       Call Observe_tau(lanes(w), nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight(w))
    Enddo
  End Subroutine observe_tau_group

End Module dev_measure_mod
#endif
