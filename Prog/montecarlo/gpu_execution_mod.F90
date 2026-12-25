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

!> @brief Reconcile the device execution plan with completed slot calls.
!> @details One routing decision per run, after the slots have been selected.
!> The experimental schedule holds all owners between sweeps. It releases
!> only the active group's scratch at a sweep boundary. No walker pointers
!> are retained here. The initial OpenMP device never earns offload credit.
Module gpu_execution_mod
  Use iso_fortran_env, only: int64
  Use qmc_walker_mod, only: qmc_walker_t, Walker_group_size, Walker_assert_ready
  Use QMC_runtime_var, only: get_N_walkers, get_Sequential, get_LOBS_ST, get_LOBS_EN, get_NSweep, get_Ltau, &
       & get_Langevin, get_HMC, get_Propose_S0, get_Sequential_MALA, get_Global_moves, get_Global_tau_moves, &
       & get_Global_MALA_moves, get_Global_tau_MALA_moves
  Use Hamiltonian_main, only: Op_V, N_FL, N_FL_eff, Calc_Fl_map, Ndim, Projector
  Use Fields_mod, only: Fields
  Use Hop_mod, only: Hop_mod_gpu_ncheck, Hop_mod_gpu_element, Hop_mod_gpu_td_element
  Use UDV_State_mod, only: UDV_LAYOUT
  Use stabilisation_mod, only: Stab_resident_tau_reset
  Use time_displaced_mod, only: Tau_step_on_device, Tau_resident_slice
  Use linalg_mod, only: la_batch_available
  Use comm_mod, only: mpi_enabled
  Use resident_layout_mod, only: resident_shape_t, Resident_error, Resident_product
  Use device_memory_mod, only: residence, Dev_resident_begin, Dev_resident_end, Dev_resident_publish, Dev_initial_target, &
       & G_d, nsigma_d, phase_d, prepared_d, Sync_bytes, Sync_skipped, SYNC_RUN
  Use accel_config_mod, only: Accel_get_log, Accel_get_str, Accel_get_text, Accel_backend_tag
  Use accel_coverage_mod, only: Coverage_set_path, Coverage_enforce, Coverage_add, Coverage_assisted, COV_ASSISTED, COV_DEVICE
  Use accelerate_mod, only: Propagate_slice_on_device, Local_update_on_device, Measure_on_device
  Use slot_walker_sync_mod, only: Walker_sync_group, Walker_sync_on_device
  Use debug_config_mod, only: Debug_get, Debug_is
  Use linalg_mod, only: LA_BATCH_HOST, LA_BATCH_GROUP, LA_BATCH_SINGLE
  Use gpu_state_mod, only: gpu_active, gpu_supported, gpu_resident_prepare, gpu_resident_start, gpu_resident_finish, info_line
  Use gpu_wrap_mod, only: gpu_group_hop_init, gpu_group_slices, gpu_group_products, gpu_group_gemms, gpu_individual_slices
  Use gpu_wrap_mod, only: gpu_group_visits, gpu_wrap_hook, gpu_vb
  Use gpu_vxb_mod, only: vertex_passes=>n_pass, vertex_blocks=>n_blk
  Use gpu_update_mod, only: gpu_individual_ratios, gpu_local_group_plan, gpu_upd_enabled
  Use gpu_update_block_mod, only: Block_refusal, Block_plan, Block_setup, Block_finalize, block_slices, block_visits, block_launches
  Use householder_qr_device_mod, only: gpu_individual_steps
  Use gpu_stab_mod, only: gpu_precision_map_bytes
  Use gpu_stab_group_mod, only: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_pack, gpu_stab_group_finalize, &
       & group_stab_stats_t, gpu_stab_group_stats
  Use gpu_measure_mod, only: gpu_measure_group_plan, gpu_measure_group_setup, gpu_measure_finalize, &
       & group_measure_stats_t, gpu_measure_group_stats, gpu_individual_eq, gpu_individual_tau, gpu_scalar_map_bytes
  Use gpu_tau_mod, only: gpu_tau_group_plan, gpu_tau_group_setup, gpu_tau_group_finalize, &
       & group_tau_stats_t, gpu_tau_group_stats, gpu_individual_passes => n_pass
  Implicit none
  Private
  Public :: Execution_refusal, Execution_setup, Execution_upload, Execution_plan, Execution_begin, Execution_end, Execution_finish, Execution_observed

  Integer(int64) :: completed=0
  Character(10) :: schedule='inactive'
  Character(7) :: target_name='off'
  Integer(int64) :: before(6)=0, scalar_before=0, precision_before=0

Contains

  !> @brief Why this run cannot take the group route of the device, else empty. Allocates and stops nothing.
  !> @details The one list of properties that chooses between the resident groups, at every width, and the device mirror
  !> of one walker. The checks of the slots at setup (Resident_error) repeat them. sigma is needed for the test of the
  !> flavour reconstruction only; a caller before the fields exist leaves it out.
  Subroutine Execution_refusal(reason,sigma)
    Character(*), intent(out) :: reason
    Type(Fields), intent(in), optional :: sigma
    Character(128) :: value
    Integer :: fe,nf
    reason=''
    If (.not.gpu_supported(reason)) Return
    reason=''
    ! the run
    If (mpi_enabled) reason='MPI build (issue #466)'
    If (UDV_LAYOUT/='default') reason='storage layout of the stabilisation (issue #455)'
    If (Projector) reason='projector (issue #525)'
    If (.not.get_Sequential()) reason='no sequential sweep (issue #465)'
    If (get_Langevin().or.get_HMC().or.get_Global_moves().or.get_Global_MALA_moves()) &
         & reason='global moves or a continuous update (issue #465)'
    If (get_Sequential_MALA().or.get_Global_tau_moves().or.get_Global_tau_MALA_moves()) &
         & reason='MALA or moves on one time slice (issue #521)'
    If (get_Propose_S0()) reason='Propose_S0 (issue #523)'
    ! the variants
    If (.not.(Propagate_slice_on_device().and.Local_update_on_device().and.Walker_sync_on_device().and. &
         & Measure_on_device())) reason='a host variant is chosen (issue #451)'
    If (.not.associated(Walker_sync_group).or..not.associated(Stab_resident_tau_reset)) &
         & reason='a variant without a group form (issue #451)'
    If (get_Ltau()==1) Then
       If (.not.Tau_step_on_device().or..not.associated(Tau_resident_slice)) &
            & reason='time_displaced without a group form (issue #460)'
    Endif
    If (Accel_get_str('Sequential_scheme')/='standard') &
         & reason='Sequential_scheme = '//trim(Accel_get_str('Sequential_scheme'))//' (issue #457)'
    If (Accel_get_log('gpu_stab_bgs').or.Accel_get_log('gpu_stab_bgs_cgr')) reason='gpu_stab_bgs (issue #481)'
    If (Accel_get_log('gpu_hopd').or.len_trim(Accel_get_text('gpu_vxb_host'))/=0) &
         & reason='tuning of the one-walker kernels (issue #461)'
    If (.not.la_batch_available().and.Accel_backend_tag()/='HOST') reason='no batched linear algebra (issue #495)'
    ! debug settings that the one-walker kernels read
    If (Debug_get('gpu_selftest',value)) Then
       If (trim(value)/='0') reason='debug setting gpu_selftest (issue #461)'
    Endif
    If (Debug_get('gpu_fault',value)) Then
       If (trim(value)/='obs') reason='debug setting gpu_fault (issue #461)'
    Endif
    If (Debug_get('gpu_fault_stab',value).or.Debug_get('gpu_fault_tau',value).or.Debug_get('gpu_vxb_dbg',value).or. &
         & Debug_is('gpu_uprof','1').or.Debug_is('gpu_noupdate','1')) reason='debug setting of the one-walker kernels (issue #461)'
    ! the model
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       If (any(Op_V(:,nf)%type<1.or.Op_V(:,nf)%type>2)) reason='fields of type 3 or 4 (issue #454)'
       If (any(Op_V(:,nf)%N/=1.or.Op_V(:,nf)%N_non_zero/=1)) reason='interaction on more than one site (issue #454)'
       If (time_dependent_vertex(nf)) reason='time-dependent interaction (issue #454)'
    Enddo
    If (len_trim(reason)==0) Call hopping_refusal(reason)
    If (len_trim(reason)==0.and.present(sigma)) Call Block_refusal(sigma,reason)
  End Subroutine

  Logical Function time_dependent_vertex(nf)
    Integer, intent(in) :: nf
    Integer :: n
    time_dependent_vertex=.false.
    Do n=1,size(Op_V,1)
       If (Op_V(n,nf)%get_g_t_alloc()) time_dependent_vertex=.true.
    Enddo
  End Function

  ! The group kernels know small elements, or one dense element per flavour on all sites in their natural order.
  Subroutine hopping_refusal(reason)
    Character(*), intent(inout) :: reason
    Integer :: nf,nc,kind_el,nh,elements(N_FL),i
    Integer, allocatable :: P(:)
    Real(Kind=Kind(0.d0)), allocatable :: rm(:,:,:),E(:)
    Complex(Kind=Kind(0.d0)), allocatable :: cm(:,:,:),U(:,:),gt(:)
    Real(Kind=Kind(0.d0)) :: zero
    Logical :: act,is_td,symm_el,dense,natural
    elements=0
    dense=.false.
    natural=.true.
    Do nf=1,N_FL
       Do nc=1,Hop_mod_gpu_ncheck()
          Call Hop_mod_gpu_element(nf,nc,kind_el,nh,act,P,rm,cm)
          If (kind_el==3) Then
             Call Hop_mod_gpu_td_element(nf,nc,is_td,nh,symm_el,zero,P,U,E,gt)
             If (is_td) reason='time-dependent hopping (issue #454)'
          Endif
          If (.not.act) Cycle
          elements(nf)=elements(nf)+1
          If (nh>8) Then
             dense=.true.
             natural=natural.and.nh==Ndim
             If (natural) natural=all(P==[(i,i=1,Ndim)])
          Endif
       Enddo
    Enddo
    If (dense.and.(any(elements/=1).or..not.natural)) reason='several dense hopping elements (issue #454)'
  End Subroutine

  !> @brief Check every participating variant and reserve the complete working set.
  !> @details No owner has advanced when a capability or allocation is refused.
  Subroutine Execution_setup(walker,file_info)
    Type(qmc_walker_t), intent(inout) :: walker
    Character(*), intent(in) :: file_info
    Type(resident_shape_t) :: s
    Character(128) :: value,no_blocks
    Call gpu_resident_prepare(walker,file_info,s)
    s%width=Walker_group_size()
    s%owners=get_N_walkers()
    s%with_philox=walker%rng%uses_philox()
    If (mpi_enabled) Call Resident_error('resident execution requires a serial build')
    If (.not.get_Sequential()) Call Resident_error('sequential sweep required')
    Call Coverage_set_path(.true.)
    Call Coverage_enforce(Accel_get_log('coverage_strict'),.true.,file_info,.true.)
    If (.not.Propagate_slice_on_device()) Call Resident_error('no resident propagation')
    If (.not.Walker_sync_on_device().or..not.associated(Walker_sync_group)) Call Resident_error('no resident walker sync')
    If (Debug_get('gpu_selftest',value)) Then
       If (trim(value)/='0') Call Resident_error('unsupported resident self-test')
    Endif
    If (Debug_get('gpu_fault_stab',value)) Call Resident_error('unsupported resident stabilisation fault')
    If (Debug_get('gpu_fault_tau',value)) Call Resident_error('unsupported resident tau fault')
    If (Debug_get('gpu_fault',value)) Then
       If (trim(value)/='obs') Call Resident_error('unsupported resident fault')
    Endif
    If (Debug_is('gpu_uprof','1')) Call Resident_error('resident slot timers unavailable')
    If (Debug_get('gpu_vxb_dbg',value)) Call Resident_error('resident vertex blocks unavailable')
    If (Debug_is('gpu_noupdate','1')) Call Resident_error('resident updates disabled')
    If (len_trim(Accel_get_text('gpu_vxb_host'))/=0) Call Resident_error('resident vertex blocks unavailable')
    If (Accel_get_log('gpu_hopd')) Call Resident_error('resident hopping excludes gpu_hopd')
    Call gpu_local_group_plan(s)
    Call Block_plan(s,walker%sigma,no_blocks)
    If (len_trim(no_blocks)>0) Call Resident_error('no block update: '//trim(no_blocks))
    If (.not.Local_update_on_device()) Call Resident_error('no resident local update')
    Call gpu_stab_group_plan(s)
    Call gpu_measure_group_plan(walker%sigma,s)
    If (s%with_tau) Call gpu_tau_group_plan(s)
    Call gpu_resident_start(s)
    If (residence%initial.neqv.(Accel_backend_tag()=='HOST')) Call Resident_error('unexpected OpenMP execution target')
    Call gpu_wrap_hook(walker%sigma)
    gpu_vb=min(gpu_vb,s%n)
    Call gpu_group_hop_init()
    Call Block_setup()
    Call gpu_stab_group_setup()
    Call gpu_measure_group_setup()
    If (s%with_tau) Call gpu_tau_group_setup()
    If (.not.gpu_upd_enabled()) Call Resident_error('resident updates disabled')
    Call Coverage_add('Sequential_scheme','resident decisions and updates in blocks',COV_DEVICE)
    Call Coverage_add('Sequential_scheme','proposals',COV_ASSISTED,'host action, proposed fields and draws, one upload per slice')
    Call info_line('GPU path (gpu_state): ACTIVE (resident groups, device decisions)')
    Call info_line('Walker groups, wrap and local update: one slot call per group')
    Call info_line('Walker groups, equal-time measurement: one slot call per group')
  End Subroutine

  !> @brief Hand over one owner's initial state, including both stack endpoints.
  !> @details Fields stay current on the host: Commit_slice books every decision of the device.
  !> A checkpoint needs fields and the stream, never the stale host matrices.
  Subroutine Execution_upload(walker)
    Type(qmc_walker_t), intent(inout) :: walker
    Integer :: i,f
    Associate(s=>residence%shape)
      i=1+(walker%logical_id-s%first_id)
      Call gpu_stab_group_pack(walker,i)
      f=1+(i-1)*s%nfl
      G_d(:,:,f:f+(s%nfl-1))=walker%GR
      phase_d(:s%nfl,i)=walker%Phase_array
      phase_d(s%nfl+1,i)=walker%Phase
      prepared_d(:,i)=0
      nsigma_d(:,1+(i-1)*s%ltrot:i*s%ltrot)=walker%sigma%f
      Call Dev_resident_publish(walker%device%range,walker%logical_id,walker%parameter_group)
    End Associate
  End Subroutine

  Function individual_counts() Result(counts)
    Integer(int64) :: counts(6)
    counts=[gpu_individual_slices,gpu_individual_ratios+vertex_passes,gpu_individual_steps,gpu_individual_eq,gpu_individual_passes,gpu_individual_tau]
  End Function

  !> @brief Record the startup route, excluding all setup probes from work.
  Subroutine Execution_plan()
    Character(512) :: line
    completed=0
    before=individual_counts()
    scalar_before=gpu_scalar_map_bytes
    precision_before=gpu_precision_map_bytes
    schedule='inactive'
    target_name='off'
    If (residence%shape%with_local) Then
       schedule='resident'
       target_name=merge('initial','device ',residence%initial)
       Write(line,'(a,i0)') 'GPU resident settings gpu_vb=',gpu_vb
       Call info_line(line)
       Call info_line('Resident groups use ordered hopping and group Symm. Individual fusion and vertex-block tuning are inactive.')
       Associate(p=>residence)
         Write(line,'(a,7(a,i0))') 'GPU resident memory',' shared=',p%shape%shared_bytes,' state=',p%state_bytes, &
              & ' observables=',p%obs_bytes,' work=',p%work_bytes,' backend=',p%shape%backend_bytes, &
              & ' total=',p%total_bytes,' budget=',p%budget
         Call info_line(line)
       End Associate
    Else if (gpu_active) Then
       schedule='individual'
       target_name=merge('initial','device ',Dev_initial_target())
    Endif
    Write(line,'(a,i0,a,i0,4a)') 'GPU execution plan requested=',Walker_group_size(),' owners=',get_N_walkers(), &
         & ' schedule=',trim(schedule),' target=',trim(target_name)
    Call info_line(line)
  End Subroutine

  !> @brief Lock one disjoint group after checking all of its owners.
  Subroutine Execution_begin(group)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer :: first
    If (.not.residence%shape%with_local) Return
    Call Dev_resident_begin(group%device%range,group%logical_id,group(1)%parameter_group,first)
  End Subroutine

  !> @brief Wait for device completion and count only completed owner sweeps.
  Subroutine Execution_end(group)
    Type(qmc_walker_t), intent(inout) :: group(:)
    If (residence%shape%with_local) Call Dev_resident_end(group%device%range)
    completed=completed+size(group,kind=int64)
  End Subroutine

  !> @brief Verify all slots before releasing the pools and model tables.
  !> @details Independent denominators come from the acquisition window,
  !> physical wrap schedule, flavour map and completed owner sweeps.
  Subroutine Execution_finish(walkers)
    Type(qmc_walker_t), intent(inout) :: walkers(:)
    Integer(int64) :: calls(6),proposals,ratios
    Character(200) :: line
    Integer :: i
    proposals=0
    Do i=1,size(walkers)
       Call Walker_assert_ready(walkers(i))
       proposals=proposals+walkers(i)%updates%gpu_counts%site_proposals
    Enddo
    If (residence%shape%with_local) Then
       Call resident_counts(calls,proposals)
       ratios=block_visits
       If (residence%shape%with_tau_solver) Call gpu_tau_group_finalize()
       Call gpu_measure_finalize()
       Call gpu_stab_group_finalize()
       Call Block_finalize()
       Call gpu_resident_finish(walkers%device%range)
    Else
       calls=individual_counts()-before
       ratios=gpu_individual_ratios
       If (.not.gpu_active.and.any(calls/=0)) Call Resident_error('work on disabled path')
    Endif
    Write(line,'(a,4(a,i0))') 'GPU local totals',' proposals=',proposals,' ratios=',ratios, &
         & ' passes=',vertex_passes,' blocks=',vertex_blocks
    Call info_line(line)
    ! Logical payload of the two scalar tofrom reductions, per direction.
    ! These implicit maps are separate from explicit Sync transfers.
    Write(line,'(a,2(a,i0))') 'GPU mapped reductions',' scalar_bytes=',gpu_scalar_map_bytes-scalar_before, &
         & ' precision_bytes=',gpu_precision_map_bytes-precision_before
    Call info_line(line)
    Call report_work(calls)
  End Subroutine

  Subroutine resident_counts(calls,proposals)
    Integer(int64), intent(out) :: calls(6)
    Integer(int64), intent(in) :: proposals
    Type(group_stab_stats_t) :: b
    Type(group_measure_stats_t) :: m
    Type(group_tau_stats_t) :: t
    Integer(int64) :: groups,intervals,bins,eq,passes,blocks,ratio,per_bin
    Integer :: n,lo,hi,method
    Character(512) :: line
    b=gpu_stab_group_stats()
    Call gpu_measure_group_stats(m)
    t=gpu_tau_group_stats()
    Associate(s=>residence%shape)
      n=s%ltrot
      lo=get_LOBS_ST()
      hi=get_LOBS_EN()
      per_bin=Resident_product([s%owners,get_NSweep()],1_int64)
      If (mod(completed,per_bin)/=0) Call Resident_error('partial bin')
      bins=completed/per_bin
      groups=completed/s%width
      intervals=Resident_product([s%nstm],groups)
      passes=merge(groups,0_int64,s%with_tau_solver)
      blocks=Resident_product([s%nstm,s%nfe],passes)
      eq=int(min(hi,n),int64)-max(lo,1)+1
      eq=eq+int(min(hi,n-1),int64)-max(lo,0)+1
      method=merge(LA_BATCH_HOST,LA_BATCH_GROUP,residence%initial)
      If (s%width==1) method=LA_BATCH_SINGLE
      If (b%width/=s%width.or.m%width/=s%width) Call Resident_error('inconsistent width')
      If (groups>0.and.b%method/=method) Call Resident_error('unverified stabilisation batch')
      If (gpu_group_visits/=Resident_product([2,n],groups)) Call Resident_error('missing propagation')
      If (s%dense.and.method==LA_BATCH_GROUP.and.gpu_group_gemms/=gpu_group_products) &
           & Call Resident_error('unverified dense products')
      ratio=Resident_product([s%nop],gpu_group_visits)
      If (block_slices/=gpu_group_visits.or.block_visits/=ratio.or.proposals/=ratio*s%width) &
           & Call Resident_error('incomplete block updates')
      If (b%steps/=2*intervals.or.b%cgr/=b%steps*s%nfe.or.b%qr/=2*(b%cgr+blocks).or. &
           & (b%qr-b%apply_q)*s%width/=b%member_q.or. &
           & b%decompose/=b%cgr+blocks) Call Resident_error('incomplete stabilisation')
      If (m%eq/=eq*groups.or.m%tau/=(n+1_int64)*passes.or. &
           & m%flush/=merge(0_int64,bins,m%on_host)) Call Resident_error('incomplete measurements')
      If (passes>0.and.(t%method/=method.or.t%width/=s%width)) Call Resident_error('unverified tau batch')
      If (t%passes/=passes.or.t%slices/=n*passes.or.t%samples/=m%tau.or.t%cgr/=blocks.or. &
           & t%lu/=blocks.or.t%inverse/=blocks.or.t%trsm/=blocks) Call Resident_error('incomplete time-displaced work')
      If (Sync_skipped()/=0.or.Sync_bytes(SYNC_RUN,'resident fetch G')/=0.or.Sync_bytes(SYNC_RUN,'resident fetch stack')/=0) &
           & Call Resident_error('unexpected resident transfer')
      If (m%scalar_bytes/=Sync_bytes(SYNC_RUN,'resident scalar measurements').or. &
           & m%weight_bytes/=Sync_bytes(SYNC_RUN,'resident measurement weights').or. &
           & m%bin_bytes/=Sync_bytes(SYNC_RUN,'observables, end of bin')+Sync_bytes(SYNC_RUN,'tau observables, end of bin')) &
           & Call Resident_error('unaccounted measurement traffic')
      If (any(individual_counts()-before/=0)) Call Resident_error('individual calls during resident work')
    End Associate
    calls=[gpu_group_slices,block_visits,b%steps,m%eq,t%passes,m%tau]
    Write(line,'(a,12(a,i0))') 'GPU resident batches',' qr=',b%qr,' cgr=',b%cgr,' flushes=',m%flush,' tau_samples=',m%tau, &
         & ' hops=',gpu_group_products,' dense_gemm=',gpu_group_gemms, &
         & ' apply_q=',b%apply_q,' stab_gemm=',b%gemm,' trsm=',b%trsm+t%trsm,' lu=',b%lu+t%lu,' inverse=',t%inverse,' tau_cgr=',t%cgr
    Call info_line(line)
    If (b%member_q>0) Then
       Write(line,'(a,i0)') 'GPU resident individual device calls unmqr=',b%member_q
       Call info_line(line)
    Endif
    Write(line,'(a,3(a,i0))') 'GPU resident blocks',' slices=',block_slices,' visits=',block_visits,' launches=',block_launches
    Call info_line(line)
    Write(line,'(a,6(a,i0))') 'GPU resident measurements',' scalar=',m%scalar,' local=',m%vec,' corr=',m%corr, &
         & ' tau_corr=',m%tcorr,' reconstruction=',m%recon,' tau_solver_bytes=',t%bytes
    Call info_line(line)
  End Subroutine

  Subroutine report_work(calls)
    Integer(int64), intent(in) :: calls(6)
    Character(16), parameter :: name(6)=[character(16):: 'propagate_slice','local_update','stabilise', &
         & 'measure_eq','time_displaced','measure_tau']
    Character(18), parameter :: slot(6)=[character(18):: 'propagate_slice','Sequential_scheme','stab_scheme', &
         & 'measure','time_displaced','measure']
    Character(240) :: line
    Integer :: i,width,offloaded
    Logical :: assisted
    Do i=1,size(calls)
       width=0
       If (calls(i)>0) width=merge(Walker_group_size(),1,schedule=='resident')
       offloaded=merge(width,0,target_name=='device')
       assisted=width>0.and.Coverage_assisted(slot(i))
       Write(line,'(3a,i0,a,i0,a,i0,2a)') 'GPU work ',trim(name(i)),' calls=',calls(i),' width=',width, &
            & ' offload_width=',offloaded,' assisted=',merge('yes','no ',assisted)
       Call info_line(line)
    Enddo
  End Subroutine

  !> @brief Mark execution complete only after successful device teardown.
  Subroutine Execution_observed()
    Character(160) :: line
    Write(line,'(5a,i0)') 'GPU execution observed schedule=',trim(schedule),' target=',trim(target_name),' sweeps=',completed
    Call info_line(line)
  End Subroutine
End Module gpu_execution_mod
