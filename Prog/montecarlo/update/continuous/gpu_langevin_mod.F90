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

!--------------------------------------------------------------------
!> @brief
!> P2.6 (p26-langevin): the Langevin force pass and the storage reset of Langevin_HMC_mod on the device path.
!> @details
!> Device variant openmp_offload of the slots langevin_forces (slot_forces_mod) and walker_sync (slot_walker_sync_mod), offered by
!> Lang_declare_settings; with the device stabilisation off (gpu_stab_on false) the forces variant runs the host variant.
!> gpu_lang_forces = Forces_pass when the device stabilisation is on (gpu_stab_on): G is wrapped upward over all
!> slices on the device (hopping, then per operator segment the Op_Wrapup N_Type 1 and 2 of gpu_wrap_mod), the force of every
!> field of type 3 is formed on the device right after its segment is wrapped (Wrapgrup_Forces: Z = sum O(I,J) (delta_IJ -
!> G(P(J),P(I))) + alpha per flavour, F = - sum_nf g Z N_SUN), and the stabilisation points use the stored left propagations
!> read only.  The forces leave the device once per pass (N_op x Ltrot); G only for the host observables.
!> gpu_lang_reset = Forces_reset: H->D of the fields (changed on the host by the update), storage and
!> G on time slice 0 rebuilt on the device; with Ltau = 1 the storage and G are copied to the host for Tau_m.
!> The field update, S0, clipping and every random number stay on the host in the CPU order (Langevin_HMC_update).
!> Operators of one segment (v_seg kind 1) have pairwise disjoint P, so wrapping a later operator of the segment does not
!> change G(P_n,P_n) of an earlier one: the sequential result of the CPU loop, bit for bit in the force inputs.
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_langevin_mod

  Use iso_fortran_env, only: int64
  Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Ltrot, Op_V, &
       &                      reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use Control, only: Control_PrecisionP
  Use QMC_runtime_var, only: get_Ltau
  Use UDV_State_mod, only: UDV_State
  Use device_memory_mod, only: G_mirror_t, Device_workspace
  Use cgr1_mod, only: CGR_workspace
  Use device_memory_mod, only: Dev_map_langevin, Dev_unmap_langevin, G_d, nsigma_d, V_meta, V_type, V_g, V_P, lg_O, lg_ooff, &
       &                       lg_alpha, lg_Z, lg_F, Sync_to_device, Sync_to_host, V_E, V_phi4, V_M, V_U, V_exp, &
       &                       hop_cval, hop_gptr, hop_meta, hop_p, hop_rval
  Use gpu_state_mod, only: gpu_is_g_d, v_sstart, v_seg, v_hasnd, info_line, gpu_active
  Use debug_config_mod, only: Debug_is
  Use gpu_wrap_mod, only: gpu_Vop_wrap, gpu_nd_wrap_seg, gpu_fuse_on, nd_rows_d, nd_cols_d, gpu_n_launch, &
       &                     hop_two_d, hop_fwd_fuse_ok
  Use accel_kernels_mod, only: kn_nd
  Use accelerate_mod, only: Propagate_slice, Measure_eq
  Use gpu_stab_mod, only: gpu_stab_wrapur, gpu_stab_wrapul, gpu_stab_store_l, gpu_stab_reset_l, gpu_stab_reset_r, &
       &                  gpu_stab_reset_st, gpu_stab_cgr, gpu_stab_load_l, gpu_stab_get_st, gpu_stab_on, gpu_stab_require, &
       &                  gpu_temper_pre, gpu_temper_post, gpu_stab_export_r
  Use gpu_tau_mod, only: gpu_host_sweep, gpu_tau_on
  Use gpu_update_mod, only: gpu_g_host, gpu_upd_enabled, gpu_g_wrap
  Use gpu_measure_mod, only: gpu_measure_eq_dev, gpu_measure_g_dev
  Use Langevin_HMC_mod, only: Forces_pass_host, Forces_reset_host
  Use slot_forces_mod, only: Forces_add, Forces_on_device
  Use slot_walker_sync_mod, only: Walker_sync_add, Walker_sync_on_device, SYNC_G_MEASURE, SYNC_G_TAU_P_STAB, &
       &                          SYNC_G_TAU_P_END, SYNC_G_TAU_M, SYNC_G_WRAP, SYNC_PHASE
  Use qmc_walker_mod, only: qmc_walker_t
  Use accel_config_mod, only: ACCEL_STABLE
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit

  Implicit none
  Private
  Public :: gpu_lang_forces, gpu_lang_reset, gpu_lang_finalize, Lang_declare_settings, gpu_lang_check

  Logical, Save :: lg_ready = .false.
  Integer, Save :: lg_nop = 0
  Integer, Parameter :: LG_NFMAX = 8        ! most computed flavours of the fused slice kernel (tab by firstprivate)
  Integer(int64), Save :: lg_npass = 0, lg_nreset = 0

Contains

!--------------------------------------------------------------------
!> Offers the device variants openmp_offload of the slots langevin_forces and walker_sync (Setup_accel).
  Subroutine Lang_declare_settings()
    Implicit none
    Call Forces_add('openmp_offload', gpu_lang_forces, gpu_lang_reset, gpu_lang_now, ACCEL_STABLE, .true.)
    Call Walker_sync_add('openmp_offload', gpu_walker_to_host, gpu_walker_to_device, gpu_walker_host_sweep, gpu_walker_sync_g, &
         &               ACCEL_STABLE, .true., sync_group=gpu_walker_sync_group)
  end subroutine Lang_declare_settings

!> Setup_gpu_stack, once the GPU path is known: a host variant cannot see device data, so it stops the run there.
  Subroutine gpu_lang_check()
    Implicit none
    if (gpu_stab_on .and. .not. Forces_on_device()) then
       write(error_unit,'(A)') ' Error: langevin_forces = host needs the GPU path off (gpu_disable = .true.)'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    if (gpu_active .and. .not. Walker_sync_on_device()) then
       write(error_unit,'(A)') ' Error: walker_sync = host needs the GPU path off (gpu_disable = .true.)'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
  end subroutine gpu_lang_check

!> walker_sync, device variant: before a host-only step (tempering exchange, global moves) the host walker becomes current
!> (gpu_temper_pre), after it the configuration goes back to the device (gpu_temper_post). Both do nothing on an inactive path.
  Subroutine gpu_walker_to_host(walker)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    call gpu_temper_pre(walker)
  end subroutine gpu_walker_to_host

  Subroutine gpu_walker_to_device(walker)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    call gpu_temper_post(walker)
  end subroutine gpu_walker_to_device

!> walker_sync, device variant: sequential / global-tau MALA sweeps run on the host G (gpu_host_sweep, gpu_tau_mod).
  Subroutine gpu_walker_host_sweep(walker, on)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    Logical, intent(in) :: on
    call gpu_host_sweep(walker, on)
  end subroutine gpu_walker_host_sweep

!> walker_sync, device variant: synchronisation points of the sweep before a host reader of G. Equal-time measurement:
!> on the device (H->D of the stale flavours, on_dev = .true.) when the device measurement is active, else G to the host.
!> Projector Tau_p: udvr (after a stabilisation) and G to the host. Tau_m: G to the host if the host variant of
!> time_displaced runs while the stabilisation is on the device.
  Subroutine gpu_walker_sync_g(walker, point, on_dev)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: point
    Logical, intent(out) :: on_dev
    on_dev = .false.
    if (walker%device%host_sweep) return
    select case (point)
    case (SYNC_G_WRAP)
       on_dev = gpu_upd_enabled()
       if (on_dev) call gpu_g_wrap(walker%device%g,walker%GR,walker%updates)
    case (SYNC_G_MEASURE)
       if (gpu_measure_eq_dev()) then
          call gpu_measure_g_dev(walker%device%g,walker%GR)
          on_dev = .true.
       elseif (gpu_stab_on) then
          call gpu_g_host(walker%device%g,walker%GR)
       endif
    case (SYNC_G_TAU_P_STAB)
       if (gpu_stab_on) then
          call gpu_stab_export_r(walker%device, walker%udvr)
          call gpu_g_host(walker%device%g,walker%GR)
       endif
    case (SYNC_G_TAU_P_END)
       if (gpu_stab_on) call gpu_g_host(walker%device%g,walker%GR)
    case (SYNC_G_TAU_M)
       if (gpu_stab_on .and. .not. gpu_tau_on) call gpu_g_host(walker%device%g,walker%GR)
    end select
  end subroutine gpu_walker_sync_g

  !> @brief Verify the locked owners before a group reads G in place.
  !> @details Queue completion belongs to the sweep boundary. The slot
  !> returns a physical offset without touching the old host matrices.
  Subroutine gpu_walker_sync_group(group, point, first)
    Use device_memory_mod, only: residence, Dev_resident_active, Dev_resident_member, phase_d, Sync_to_device, Sync_skipped
    Use resident_layout_mod, only: Resident_error
    Type(qmc_walker_t), intent(in) :: group(:)
    Integer, intent(in) :: point
    Integer, intent(out) :: first
    Integer :: w
    If (size(group)==0) Call Resident_error('empty walker group')
    If (all(point/=[SYNC_G_WRAP,SYNC_G_MEASURE,SYNC_G_TAU_M,SYNC_PHASE])) Call Resident_error('unsupported group sync')
    If (point==SYNC_G_TAU_M.and..not.residence%shape%with_tau_solver) Call Resident_error('inactive tau pass')
    first=1+(group(1)%logical_id-residence%shape%first_id)
    Call Dev_resident_active(first,size(group))
    Do w=1,size(group)
       If (group(w)%logical_id-group(1)%logical_id/=w-1.or.group(w)%parameter_group/=residence%shape%parameter_group) &
            & Call Resident_error('wrong sync owner')
       Call Dev_resident_member(group(w)%device%range,first+(w-1),.false.)
    Enddo
    If (point/=SYNC_PHASE) Return
    Do w=1,size(group)
       phase_d(:residence%shape%nfl,first+(w-1))=group(w)%Phase_array
       phase_d(residence%shape%nfl+1,first+(w-1))=group(w)%Phase
    Enddo
    Call Sync_to_device('resident stabilisation phases',size(group)*size(phase_d,1),phase_d(1,first))
    If (Sync_skipped()/=0) Call Resident_error('missing stabilisation transfer')
  End Subroutine gpu_walker_sync_group

!> langevin_forces, device variant: G and the storage are on the device iff the device stabilisation is on.
  Logical function gpu_lang_now(device)
    Implicit none
    Type(Device_workspace), intent(in) :: device
    gpu_lang_now = gpu_stab_on .and. .not.device%host_sweep
  end function gpu_lang_now

!--------------------------------------------------------------------
!> device copies of Op_V%O (N x N per operator and flavour), alpha, and the force buffers
  Subroutine lg_setup()
    Implicit none
    Integer :: n, nf, no, N1
    if (lg_ready) return
    lg_nop = size(Op_V,1)
    allocate(lg_ooff(lg_nop,N_FL), lg_alpha(lg_nop,N_FL), lg_Z(lg_nop,N_FL), lg_F(lg_nop,Ltrot))
    no = 0
    do nf = 1, N_FL
       do n = 1, lg_nop
          lg_ooff(n,nf) = no
          no = no + Op_V(n,nf)%N**2
          lg_alpha(n,nf) = Op_V(n,nf)%alpha
       enddo
    enddo
    allocate(lg_O(max(no,1)))
    lg_O = cmplx(0.d0,0.d0,kind(0.d0))
    do nf = 1, N_FL
       do n = 1, lg_nop
          N1 = Op_V(n,nf)%N
          if (Op_V(n,1)%type == 3) lg_O(lg_ooff(n,nf)+1:lg_ooff(n,nf)+N1*N1) = reshape(Op_V(n,nf)%O(1:N1,1:N1), (/N1*N1/))
       enddo
    enddo
    lg_Z = cmplx(0.d0,0.d0,kind(0.d0)); lg_F = cmplx(0.d0,0.d0,kind(0.d0))
    call Dev_map_langevin()
    lg_ready = .true.
    call info_line(' GPU Langevin force pass: ACTIVE (forces on the device, one D->H of the forces per pass)')
  end subroutine lg_setup

  Subroutine gpu_lang_finalize()
    Implicit none
    character(len=160) :: line
    if (.not. lg_ready) return
    call Dev_unmap_langevin()
    deallocate(lg_O, lg_ooff, lg_alpha, lg_Z, lg_F)
    lg_ready = .false.
    write(line,'(A,I0,A,I0)') ' GPU Langevin: device force passes ', lg_npass, ', device storage resets ', lg_nreset
    call info_line(trim(line))
  end subroutine gpu_lang_finalize

!--------------------------------------------------------------------
!> H->D of the host G for the computed flavours whose device copy is stale (start of the run, after a host write)
  Subroutine lg_g_in(mirror,GR)
    Implicit none
    Type(G_mirror_t), intent(inout) :: mirror
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Integer :: nf_eff,nf,id
    id=mirror%owner()
    do nf_eff=1,N_FL_eff
       nf=Calc_Fl_map(nf_eff)
       call mirror%to_device(id,nf,GR,'G, before the Langevin forces')
       call mirror%device_read(id,nf)
    enddo
  end subroutine lg_g_in

!--------------------------------------------------------------------
!> Z(n,nf) = sum_{I,J} O(I,J) (delta_IJ - G(P(J),P(I))) + alpha for the type-3 operators n1..n2 of flavour nf (Wrapgrup_Forces,
!> same order of the sums).  Thread = operator.
  Subroutine k_force_z(G, ld, nf, n1, n2)
    Implicit none
    Integer, intent(in) :: ld, nf, n1, n2
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,Ndim)
    Integer :: n, i, j, nsz, po, oo
    Complex (Kind=Kind(0.d0)) :: z, z1
    !$omp target teams distribute parallel do private(i, j, nsz, po, oo, z, z1) OMP_TARGET_TL
    do n = n1, n2
       if (V_type(n) == 3) then
          nsz = V_meta(1,n,nf); po = V_meta(2,n,nf); oo = lg_ooff(n,nf)
          z = cmplx(0.d0,0.d0,kind(0.d0))
          do i = 1, nsz
             do j = 1, nsz
                z1 = cmplx(0.d0,0.d0,kind(0.d0))
                if (i == j) z1 = cmplx(1.d0,0.d0,kind(0.d0))
                z = z + lg_O(oo + i + (j-1)*nsz) * (z1 - G(V_P(po+j), V_P(po+i)))
             enddo
          enddo
          lg_Z(n,nf) = z + lg_alpha(n,nf)
       endif
    enddo
  end subroutine k_force_z

!> F(n,nt) = - sum_nf g(n,nf) Z(n,nf) N_SUN (flavours in order), 0 for the fields of other types
  Subroutine k_force_f(nt, nsun)
    Implicit none
    Integer, intent(in) :: nt, nsun
    Integer :: n, nf
    Complex (Kind=Kind(0.d0)) :: f
    !$omp target teams distribute parallel do private(nf, f) OMP_TARGET_TL
    do n = 1, lg_nop
       f = cmplx(0.d0,0.d0,kind(0.d0))
       if (V_type(n) == 3) then
          do nf = 1, N_FL
             f = f - V_g(n,nf) * lg_Z(n,nf) * cmplx(real(nsun,kind(0.d0)), 0.d0, kind(0.d0))
          enddo
       endif
       lg_F(n,nt) = f
    enddo
  end subroutine k_force_f

!--------------------------------------------------------------------
!> Wrapgrup_Forces of one slice on G_d: hopping of every computed flavour, then the operators segment by segment with the
!> force inputs Z after each segment, then the forces of the slice
  Subroutine lg_wrap_forces(nt1)
    Implicit none
    Integer, intent(in) :: nt1
    Integer :: nf_eff, nf, k, n, ga, gb, tab(6,LG_NFMAX)
    Logical :: ok, dohop
    if (lg_fuse_ok()) then                                ! ticket #154: one target region; #206: all flavours, hopping too
       dohop = lg_hop_fuse_ok()
       if (.not. dohop) call Propagate_slice(G_d, Ndim, N_FL, 1, nt1, +1)    ! the hopping through the slot, on G_d
       tab = 0
       do nf_eff = 1, N_FL_eff
          nf = Calc_Fl_map(nf_eff)
          k = v_sstart(nf)
          ga = 1; gb = 0
          if (dohop) then
             ok = hop_fwd_fuse_ok(nf, ga, gb)
             if (.not. ok) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          endif
          tab(1,nf_eff) = nf; tab(2,nf_eff) = v_seg(2,k); tab(3,nf_eff) = v_seg(3,k)
          if (.not. all(V_meta(6,v_seg(2,k):v_seg(3,k),nf) == 1)) tab(4,nf_eff) = 1
          tab(5,nf_eff) = ga; tab(6,nf_eff) = gb
       enddo
       call k_lg_wrap_all(G_d(1,1,1), Ndim, N_FL, nt1, N_FL_eff, tab, N_SUN, dohop)
       gpu_n_launch = gpu_n_launch + 1
       return
    endif
    call Propagate_slice(G_d, Ndim, N_FL, 1, nt1, +1)    ! the hopping through the slot, on G_d
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (.not. v_hasnd(nf)) then
          do n = 1, lg_nop                                   ! table operators only (no field of type 3 in this flavour)
             call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, nt1, 1, 1)
          enddo
          cycle
       endif
       do k = v_sstart(nf), v_sstart(nf+1) - 1
          if (v_seg(1,k) == 0) then
             do n = v_seg(2,k), v_seg(3,k)
                call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, nt1, 1, 1)
             enddo
          else
             call gpu_nd_wrap_seg(G_d(1,1,nf), Ndim, v_seg(2,k), v_seg(3,k), nf, nt1, 1, 1)
             call gpu_nd_wrap_seg(G_d(1,1,nf), Ndim, v_seg(2,k), v_seg(3,k), nf, nt1, 1, 2)
             call k_force_z(G_d(1,1,nf), Ndim, nf, v_seg(2,k), v_seg(3,k))
          endif
       enddo
    enddo
    call k_force_f(nt1, N_SUN)
  end subroutine lg_wrap_forces

!> Ticket #206: the hopping of every computed flavour may run inside k_lg_wrap_seg (the conditions of hop_two, on G_d)
  Logical function lg_hop_fuse_ok()
    Implicit none
    Integer :: nf_eff, nf, ga, gb
    lg_hop_fuse_ok = .false.
    if (.not. gpu_is_g_d(G_d)) return
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (.not. hop_fwd_fuse_ok(nf, ga, gb)) return
    enddo
    lg_hop_fuse_ok = .true.
  end function lg_hop_fuse_ok

!> Ticket #154: the operator part of lg_wrap_forces may run as k_lg_wrap_seg: small N (gpu_fuse_on), no native nd kernel,
!> and the operators of every computed flavour form one segment of non-table operators.
  Logical function lg_fuse_ok()
    Implicit none
    Integer :: nf_eff, nf
    lg_fuse_ok = .false.
    if (.not. gpu_fuse_on() .or. associated(kn_nd) .or. N_FL_eff > LG_NFMAX) return
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (.not. v_hasnd(nf)) return
       if (v_sstart(nf+1) - v_sstart(nf) /= 1) return
       if (v_seg(1,v_sstart(nf)) == 0) return
    enddo
    lg_fuse_ok = .true.
  end function lg_fuse_ok

!> Ticket #154: for one segment n1..n2 of every computed flavour (tab(1:6,i) = nf, n1, n2, ty2 (0/1), hop groups ga, gb), at
!> slice nt, in one serial target region (small N): Op_Wrapup N_Type 1 (columns G(:,P) U D(-), then rows D(+) U^H G(P,:)),
!> N_Type 2 if ty2 (rows U G(P,:), columns G(:,P) U^H), the force inputs Z (k_force_z) and, after the last flavour, the
!> forces F of the slice (k_force_f).  The bodies and their order are those of gpu_nd_wrap_seg, k_force_z and k_force_f, so
!> the forces are the same bit for bit.  Ticket #206: with dohop the forward hopping of the slot (hop_two: mmthr, mmthl_m1
!> over groups gb..ga) runs first for each flavour; tab goes to the device by firstprivate (no map, no extra launch).
  Subroutine k_lg_wrap_all(G, ld, nflt, nt, nfe, tab, nsun, dohop)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: ld, nflt, nt, nfe, nsun, tab(6,LG_NFMAX)
    Logical, intent(in) :: dohop
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,Ndim,nflt)
    Integer :: ff, nf, n1, n2, hga, hgb
    Logical :: ty2
    Integer :: j, n, i, nsz, po, oo, ldm, nop, ldn, ldg, nfl, nd, nopf
    Complex (Kind=Kind(0.d0)) :: z, z1, f
    ldm = size(V_meta,1); nop = size(V_meta,2); ldn = size(nsigma_d,1); ldg = size(V_g,1); nfl = N_FL; nd = Ndim; nopf = lg_nop
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1) firstprivate(tab)
    do ser_i = 1, 1
    do ff = 1, nfe
    nf = tab(1,ff); n1 = tab(2,ff); n2 = tab(3,ff); ty2 = tab(4,ff) == 1; hga = tab(5,ff); hgb = tab(6,ff)
    if (dohop) call hop_two_d(G(1,1,nf), nd, hgb, hga, -1, 1, .true., hgb, hga, -1, 2, &       ! #206: mmthr, mmthl_m1 of the slot
         &                    hop_gptr, hop_meta, hop_P, hop_Rval, hop_Cval)
    do j = 1, nd
       do n = n1, n2
          call nd_cols_d(G(1,1,nf), ld, j, n, nf, nt, 4, -1, ldm, nop, ldn, ldg, V_meta, V_type, V_g, V_E, V_phi4, nsigma_d, &
               & V_P, V_M, V_U, V_exp)
       enddo
    enddo
    do j = 1, nd
       do n = n1, n2
          call nd_rows_d(G(1,1,nf), ld, j, n, nf, nt, 5, 1, 0, ldm, nop, ldn, ldg, V_meta, V_type, V_g, V_E, V_phi4, nsigma_d, &
               & V_P, V_M, V_U, V_exp)
       enddo
    enddo
    if (ty2) then
       do j = 1, nd
          do n = n1, n2
             call nd_rows_d(G(1,1,nf), ld, j, n, nf, nt, 6, 1, 0, ldm, nop, ldn, ldg, V_meta, V_type, V_g, V_E, V_phi4, nsigma_d, &
                  & V_P, V_M, V_U, V_exp)
          enddo
       enddo
       do j = 1, nd
          do n = n1, n2
             call nd_cols_d(G(1,1,nf), ld, j, n, nf, nt, 7, 1, ldm, nop, ldn, ldg, V_meta, V_type, V_g, V_E, V_phi4, nsigma_d, &
                  & V_P, V_M, V_U, V_exp)
          enddo
       enddo
    endif
    do n = n1, n2
       if (V_type(n) == 3) then
          nsz = V_meta(1,n,nf); po = V_meta(2,n,nf); oo = lg_ooff(n,nf)
          z = cmplx(0.d0,0.d0,kind(0.d0))
          do i = 1, nsz
             do j = 1, nsz
                z1 = cmplx(0.d0,0.d0,kind(0.d0))
                if (i == j) z1 = cmplx(1.d0,0.d0,kind(0.d0))
                z = z + lg_O(oo + i + (j-1)*nsz) * (z1 - G(V_P(po+j), V_P(po+i), nf))
             enddo
          enddo
          lg_Z(n,nf) = z + lg_alpha(n,nf)
       endif
    enddo
    enddo
    ! the forces of the slice, after the last flavour
       do n = 1, nopf
          f = cmplx(0.d0,0.d0,kind(0.d0))
          if (V_type(n) == 3) then
             do j = 1, nfl
                f = f - V_g(n,j) * lg_Z(n,j) * cmplx(real(nsun,kind(0.d0)), 0.d0, kind(0.d0))
             enddo
          endif
          lg_F(n,nt) = f
       enddo
    enddo
  end subroutine k_lg_wrap_all

!--------------------------------------------------------------------
!> Langevin_HMC_Forces on the device.  On input G (host GR or G_d) on slice 0 and the device storage full of left propagations.
!> On output the forces in Forces(:,:), Phase updated at the stabilisation points, the equal-time observables measured
!> (Calc_Obser_eq) with weight Delta_t_running; G_d on slice Ltrot (as the CPU routine leaves GR).
  Subroutine gpu_lang_forces(lanes, Forces, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, &
       &                     Calc_Obser_eq, Delta_t_running)
    Use field_state_mod, only: field_view_t
    Use slot_measure_mod, only: Measure_workspace
    Implicit none
    Type(Measure_workspace), intent(inout) :: measure
    Type(Device_workspace), intent(inout) :: device
    Type(CGR_workspace), intent(inout) :: solver
    Type(field_view_t), intent(in) :: lanes(:)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Forces(:,:), Phase
    Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(inout), allocatable :: Test(:,:)
    Class (UDV_State), intent(inout), allocatable :: udvr(:), udvl(:)
    Integer, intent(in), allocatable :: Stab_nt(:)
    Class (UDV_State), intent(in), allocatable :: udvst(:,:)
    Integer, intent(in) :: LOBS_ST, LOBS_EN
    Logical, intent(in) :: Calc_Obser_eq
    Real (Kind=Kind(0.d0)), intent(in) :: Delta_t_running
    Integer :: nf_eff, nf, NST, NTAU, NTAU1, NT1, NVAR, owner
    Complex (Kind=Kind(0.d0)) :: Z, Z1, Phase_array(N_FL)

    if (.not. gpu_stab_on .or. device%host_sweep) then       ! host data (GPU path off): the host variant
       call Forces_pass_host(lanes, Forces, Phase, GR, solver, device, measure, Test, udvr, udvl, Stab_nt, udvst, LOBS_ST, LOBS_EN, &
            &                Calc_Obser_eq, Delta_t_running)
       return
    endif
    call gpu_stab_require(device)
    call lg_setup()
    lg_npass = lg_npass + 1
    owner=device%g%owner()
    call lg_g_in(device%g,GR)
    do nf_eff = 1, N_FL_eff
       call gpu_stab_reset_r(device, nf_eff)
    enddo
    NST = 1
    do NTAU = 0, Ltrot - 1
       NTAU1 = NTAU + 1
       call lg_wrap_forces(NTAU1)
       do nf_eff = 1, N_FL_eff
          call device%g%device_wrote(owner,Calc_Fl_map(nf_eff))       ! G_d moved on: a host reader must fetch it again
       enddo
       if (NTAU1 == Stab_nt(NST)) then
          NT1 = Stab_nt(NST-1)
          call gpu_stab_wrapur(device, NT1, NTAU1)
          Phase_array = cmplx(1.d0, 0.d0, kind(0.d0))
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             call gpu_stab_load_l(device, NST, nf_eff)               ! udvl = udvst(NST), the storage unchanged
             NVAR = 1
             if (NTAU1 > Ltrot/2) NVAR = 2
             call gpu_stab_cgr(device, nf_eff, nf, NVAR, GR, Z1, .true., .true., stats=lanes(1)%report%stats)     ! CGR + Control_PrecisionG, G stays on the device
             call Op_phase(Z1, Op_V, lanes(1)%sigma, nf)
             Phase_array(nf) = Z1
          enddo
          if (reconstruction_needed) call ham%weight_reconstruction(lanes(1)%sigma, Phase_array)
          Z = product(Phase_array)
          Z = Z**N_SUN
          call Control_PrecisionP(lanes(1)%report%stats, Z, Phase)
          Phase = Z
          NST = NST + 1
       endif
       if (NTAU1 >= LOBS_ST .and. NTAU1 <= LOBS_EN .and. Calc_Obser_eq) then
          if (gpu_measure_eq_dev()) then
             call gpu_measure_g_dev(device%g,GR)
             call Measure_eq(measure, lanes, G_d, Ndim, N_FL, 1, [Phase], NTAU1, Delta_t_running)   ! slot measure, device variant on G_d
          else
             call gpu_g_host(device%g,GR)
             call Measure_eq(measure, lanes, GR, Ndim, N_FL, 1, [Phase], NTAU1, Delta_t_running)   ! slot measure, host data
          endif
       endif
    enddo
    ! D->H of the forces of the pass (16 N_op Ltrot B)
    call Sync_to_host('Langevin forces', size(lg_F), lg_F)
    Forces(1:lg_nop,1:Ltrot) = lg_F
  end subroutine gpu_lang_forces

!--------------------------------------------------------------------
!> Langevin_HMC_Reset_storage on the device: storage from Ltrot down to 0 and G on slice 0 with the phase (CGR NVAR = 1, no
!> precision control, as the CPU routine).  The fields were changed on the host: H->D of nsigma first.
  Subroutine gpu_lang_reset(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
    Use Fields_mod, only: Fields
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Type(CGR_workspace), intent(inout) :: solver
    Type(Fields), intent(in) :: nsigma
    Complex (Kind=Kind(0.d0)), intent(inout) :: Phase
    Complex (Kind=Kind(0.d0)), contiguous, intent(inout) :: GR(:,:,:)
    Class (UDV_State), intent(inout), allocatable :: udvr(:), udvl(:)
    Integer, intent(in), allocatable :: Stab_nt(:)
    Class (UDV_State), intent(inout), allocatable :: udvst(:,:)
    Integer :: NSTM, nf_eff, nf, NST
    Complex (Kind=Kind(0.d0)) :: Z, Phase_array(N_FL)

    if (.not. gpu_stab_on .or. device%host_sweep) then       ! host data (GPU path off): the host variant
       call Forces_reset_host(solver, device, nsigma, Phase, GR, udvr, udvl, Stab_nt, udvst)
       return
    endif
    call gpu_stab_require(device)
    call lg_setup()
    lg_nreset = lg_nreset + 1
    ! ALF_GPU_FAULT=lang (negative control of Langevin, HMC and global MALA): the device keeps the old fields
    if (.not. Debug_is('gpu_fault', 'lang')) then
       nsigma_d = nsigma%f
       call Sync_to_device('fields, after the Langevin step', size(nsigma_d), nsigma_d)
    endif
    NSTM = size(Stab_nt) - 1
    do nf_eff = 1, N_FL_eff
       call gpu_stab_reset_l(device, nf_eff)
       call gpu_stab_reset_st(device, NSTM, nf_eff)
    enddo
    do NST = NSTM-1, 1, -1
       call gpu_stab_wrapul(device, Stab_nt(NST+1), Stab_nt(NST))
       do nf_eff = 1, N_FL_eff
          call gpu_stab_store_l(device, NST, nf_eff)
       enddo
    enddo
    call gpu_stab_wrapul(device, Stab_nt(1), 0)
    do nf_eff = 1, N_FL_eff
       call gpu_stab_reset_r(device, nf_eff)
    enddo
    Phase_array = cmplx(1.d0, 0.d0, kind(0.d0))
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       call gpu_stab_cgr(device, nf_eff, nf, 1, GR, Z, .false., .true.)
       call Op_phase(Z, Op_V, nsigma, nf)
       Phase_array(nf) = Z
    enddo
    if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Phase_array)
    Phase = product(Phase_array)
    Phase = Phase**N_SUN
    if (get_Ltau() == 1) then
       ! Tau_m runs on the host after the update (qmc_driver_mod): it reads walker%udvst and GR
       do NST = 1, NSTM
          do nf_eff = 1, N_FL_eff
             call gpu_stab_get_st(device, NST, nf_eff, udvst(NST, nf_eff))
          enddo
       enddo
       call gpu_g_host(device%g,GR)
    endif
  end subroutine gpu_lang_reset

end Module gpu_langevin_mod
#endif
