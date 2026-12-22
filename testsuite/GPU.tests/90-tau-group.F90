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

!> @brief Observe the grouped tau pass through the measurement slot.
!> @details Compare each raw sample with the host operations and four dense
!> identities, independent of the QR, solves and branch of CGR2_2.
Module group_tau_reference
  Use, intrinsic :: iso_fortran_env, only: int64,error_unit
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Hamiltonian_main, only: Ltrot,Ndim,N_FL,N_FL_eff,Calc_Fl_map,Op_V
  Use Control, only: Control_All_Finite_Mat, Control_Precision_tau_vals
  Use linalg_mod, only: la_zgetrf, la_zgetrs
  Use Hop_mod, only: Hop_mod_mmthr
  Use Operator_mod, only: Op_mmultR
  Use qmc_walker_mod, only: qmc_walker_t
  Use field_state_mod, only: field_view_t
  Use slot_measure_mod, only: Measure_workspace
  Use device_memory_mod, only: Sync_to_host
  Use tau_m_mod, only: Tau_m_begin_host, Tau_m_slice_host, Tau_m_stab_host, Tau_m_end_host
  Use time_displaced_mod, only: tau_check_t
  Implicit none
  Private :: product, check_sample
  Integer, parameter :: dp=kind(0.d0),owners=4
  Real(dp), parameter :: tol=1.d-12
  Type(qmc_walker_t), target :: w(owners),h(owners)
  Character(32) :: mode
  Integer :: width,first,seen(owners),samples
  Real(dp) :: diff(4),residual(4),imaginary

Contains
  !> @brief Reject a bad sample independently of the production diagnostics.
  !> @details A refusal test also requires its exact reason.
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,'(2a)') 'Group tau test: ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine

  !> @brief Ensure sequential time displacement never requests an extra equal-time sample.
  !> @details This test intentionally registers both entries of the measurement slot.
  Subroutine unexpected_eq(measure,lanes,G,n,nfl,nw,phase,ntau,weight)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,ntau
    Complex(dp), intent(inout) :: G(n,n,nfl,nw)
    Complex(dp), intent(in) :: phase(nw)
    Real(dp), intent(in) :: weight
    Call require(.false.,'unexpected equal time')
  End Subroutine

  !> @brief Check one sample before any stabilisation at this slice.
  !> @details Explicit downloads belong to the test observer alone.
  Subroutine observe(measure,lanes,GT0,G0T,G00,GTT,n,nfl,nw,phase,nt,t,t0,weight,with_eq)
    Type(Measure_workspace), intent(inout) :: measure
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,nt,t,t0
    Logical, intent(in) :: with_eq
    Complex(dp), intent(inout) :: GT0(n,n,nfl,nw),G0T(n,n,nfl,nw),G00(n,n,nfl,nw),GTT(n,n,nfl,nw)
    Complex(dp), intent(in) :: phase(nw)
    Real(dp), intent(in) :: weight
    Integer :: m,k,fe,f,j,s
    Complex(dp), pointer, contiguous :: a(:,:,:),b(:,:,:),c(:,:,:),d(:,:,:)
    Type(tau_check_t) :: chk(4,nfl)
    Call require(n==Ndim .and. nfl==N_FL .and. nw==width .and. size(lanes)==width,'wrong shape')
    Call require(nt==t .and. t0==0 .and. .not.with_eq .and. weight==1.d0,'time labels or weight')
    Call require(measure%g00_same.eqv.(t>0 .and. all(w(first)%Stab_nt(1:)/=t-1)),'G00 reuse')
    measure%g00_same=.true.
    Call Sync_to_host('test tau oracle',size(GT0),GT0)
    Call Sync_to_host('test tau oracle',size(G0T),G0T)
    Call Sync_to_host('test tau oracle',size(G00),G00)
    Call Sync_to_host('test tau oracle',size(GTT),GTT)
    Call require(mode/='reject-tau-schedule','observed invalid schedule')
    samples=samples+1
    Do m=1,nw
       k=first+m-1
       If (mode=='reject-tau-swap') k=first+nw-m
       Call require(seen(k)==t,'missing or repeated time')
       seen(k)=seen(k)+1
       Call require(associated(lanes(m)%sigma,w(k)%sigma) .and. associated(lanes(m)%report,w(k)%report),'wrong view')
       Call require(lanes(m)%logical_id==w(k)%logical_id .and. lanes(m)%parameter_group==w(k)%parameter_group,'wrong ID')
       Call require(phase(m)==w(k)%Phase,'wrong phase')
       Associate(x=>h(k))
         If (t==0) Then
            Call Tau_m_begin_host(x%tau,x%device,x%GR,a,b,c,d)
         Else
            Call Tau_m_slice_host(x%tau,x%device,x%sigma,t,.true.)
         Endif
         Do fe=1,N_FL_eff
            f=Calc_Fl_map(fe)
            Call check_sample(k,f,t,GT0(:,:,f,m),G0T(:,:,f,m),G00(:,:,f,m),GTT(:,:,f,m))
         Enddo
         Do s=1,x%NSTM
            If (x%Stab_nt(s)/=t) Cycle
            Call Tau_m_stab_host(x%tau,x%device,x%sigma,x%GR,x%udvst,s,x%Stab_nt(s-1),t,chk)
            Do fe=1,N_FL_eff
               f=Calc_Fl_map(fe)
               Do j=1,4
                  Call Control_Precision_tau_vals(x%report%stats,chk(j,f)%xmax,chk(j,f)%xmean)
               Enddo
            Enddo
         Enddo
         If (t==Ltrot) Call Tau_m_end_host(x%tau,x%device)
       End Associate
    Enddo
  End Subroutine

  Subroutine product(k,f,lo,hi,P)
    Integer, intent(in) :: k,f,lo,hi
    Complex(dp), intent(out) :: P(Ndim,Ndim)
    Integer :: i,t
    P=0
    Do i=1,Ndim
       P(i,i)=1
    Enddo
    Do t=lo+1,hi
       Call Hop_mod_mmthr(P,f,t)
       Do i=1,size(Op_V,1)
          Call Op_mmultR(P,Op_V(i,f),h(k)%sigma%f(i,t),'n',t)
       Enddo
    Enddo
  End Subroutine

  ! A = B(t,0), B = B(beta,t). Verify the raw matrices before Symm
  ! without constructing an inverse or using a stabilised factorisation.
  Subroutine check_sample(k,f,t,gt0,g0t,g00,gtt)
    Integer, intent(in) :: k,f,t
    Complex(dp), intent(in) :: gt0(:,:),g0t(:,:),g00(:,:),gtt(:,:)
    Complex(dp) :: a(Ndim,Ndim),b(Ndim,Ndim),eye(Ndim,Ndim),z(Ndim,Ndim),ref(Ndim,Ndim)
    Integer :: piv(Ndim),info
    Logical :: injected,signature
    Call require(Control_All_Finite_Mat(gt0,Ndim) .and. Control_All_Finite_Mat(g0t,Ndim) .and. &
         & Control_All_Finite_Mat(g00,Ndim) .and. Control_All_Finite_Mat(gtt,Ndim),'non-finite sample')
    Associate(x=>h(k)%tau)
      diff=max(diff,[maxval(abs(gt0-x%GT0(:,:,f))),maxval(abs(g0t-x%G0T(:,:,f))), &
           & maxval(abs(g00-x%G00(:,:,f))),maxval(abs(gtt-x%GTT(:,:,f)))])
    End Associate
    Call product(k,f,0,t,a)
    Call product(k,f,t,Ltrot,b)
    Call product(k,f,0,0,eye)
    z=gt0
    injected=mode=='reject-tau-imag' .and. k==2 .and. f==1 .and. t==4
    If (injected) z(1,1)=z(1,1)+(0.d0,1.d-4)
    z=z-matmul(a,g00)
    residual(1)=max(residual(1),maxval(abs(z)))
    ! The negative control must find the signed error at its planted
    ! entry. Every other entry and every earlier sample must still pass.
    signature=.false.
    If (injected) Then
       z(1,1)=z(1,1)-(0.d0,1.d-4)
       signature=maxval(abs(z))<tol
    Endif
    residual(2)=max(residual(2),maxval(abs(matmul(g0t,a)-g00+eye)))
    residual(3)=max(residual(3),maxval(abs(matmul(eye+matmul(b,a),g00)-eye)))
    ! Solve the N by N system for GTT directly. Multiplying an already
    ! propagated GTT by I+AB would amplify even the host rounding error.
    z=eye+matmul(a,b)
    ref=eye
    Call la_zgetrf(Ndim,Ndim,z,Ndim,piv,info)
    Call require(info==0,'dense factorisation')
    Call la_zgetrs('N',Ndim,Ndim,z,Ndim,piv,ref,Ndim,info)
    Call require(info==0,'dense solve')
    residual(4)=max(residual(4),maxval(abs(gtt-ref)))
    imaginary=max(imaginary,maxval(abs(aimag(gt0))))
    If (maxval(residual)>=tol .or. maxval(diff)>=tol) &
         & Write(error_unit,'(a,3i5,8es12.4)') 'k f t residual diff ',k,f,t,residual,diff
    Call require(maxval(diff)<tol,'host matrix mismatch')
    Call require(maxval(residual(2:4))<tol,'dense identity mismatch')
    If (signature) Call require(residual(1)<tol,'imaginary GT0 mismatch at k=2 f=1 t=4')
    Call require(residual(1)<tol,'dense identity mismatch')
  End Subroutine
End Module group_tau_reference

Program test_group_tau
  Use group_tau_reference
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use omp_lib, only: omp_is_initial_device
  Use Hamiltonian_main, only: Clear_Ham_state, Set_Group_Comm
  Use Control, only: Control_init
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_walker_fields, Setup_update_schemes, Setup_accel
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR
  Use gpu_state_mod, only: gpu_resident_prepare, gpu_resident_start, gpu_resident_finish
  Use gpu_wrap_mod, only: gpu_group_hop_init
  Use gpu_stab_group_mod, only: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_pack, gpu_stab_group_finalize
  Use gpu_tau_mod, only: gpu_tau_group_plan, gpu_tau_group_setup, gpu_tau_group_pass, gpu_tau_group_finalize, &
       & gpu_tau_group_stats, group_tau_stats_t
  Use accel_config_mod, only: ACCEL_STABLE
  Use slot_measure_mod, only: Measure_add, Measure_pick
  Use time_displaced_mod, only: Tau_step_pick, Tau_resident_slice, tau_member_t
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan
  Use device_memory_mod, only: Dev_resident_publish, Dev_resident_begin, Dev_resident_end, Dev_resident_fetch, &
       & G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udw_U, udw_V, udw_D, Sync_sweep, Sync_bytes, SYNC_RUN
  Use linalg_mod, only: la_device_finalize, LA_BATCH_GROUP, LA_BATCH_HOST, LA_BATCH_SINGLE
  Implicit none
  Type(resident_shape_t) :: s
  Type(resident_plan_t) :: base,full
  Type(group_tau_stats_t) :: stats
  Type(tau_member_t) :: inactive(owners)
  Integer :: interval,nop,i,k,lo,hi,visit,passes,blocks,m,fe,f,e
  Integer(int64) :: before,bytes,position(owners)
  Real(dp) :: gap
  Logical :: initial

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1,mode)
  !$omp target map(from:initial)
  initial=omp_is_initial_device()
  !$omp end target
  Write(*,'(a,l1)') 'initial device=',initial
  width=2
  If (index(mode,'four')/=0) width=4
  If (mode=='one') width=1
  interval=3
  If (mode=='single-wrap') interval=9
  If (mode=='every-wrap') interval=1
  Call model()
  Call Control_init(comm_world())
  Call Measure_add('tau_probe',unexpected_eq,observe,ACCEL_STABLE,.true.,.true.)
  Call Measure_pick('tau_probe')
  Do i=1,owners
     If (mode=='offset-two') Then
        w(i)%logical_id=100+i
        w(i)%parameter_group=17
        Call w(i)%rng%fresh(17+100003*i,w(i)%parameter_group,w(i)%logical_id)
     Endif
     position(i)=w(i)%rng%position()
     h(i)%sigma=w(i)%sigma
     w(i)%report%logical_id=w(i)%logical_id
     w(i)%report%parameter_group=w(i)%parameter_group
     Call start(w(i))
     Call start(h(i))
     ! Distinct nontrivial signs expose a wrong lane or a common phase.
     w(i)%Phase=cmplx(cos(real(i,dp)),sin(real(i,dp)),dp)
  Enddo
  Call require(Ltrot==7 .and. N_FL_eff==merge(1,2,index(mode,'su2')/=0),'model')
  Call gpu_resident_prepare(w(1),'info',s)
  s%owners=owners
  s%width=width
  Call gpu_stab_group_plan(s)
  Call Resident_plan(s,base)
  If (mode=='reject-tau-slot') Call Tau_step_pick('host')
  Call gpu_tau_group_plan(s)
  Call Resident_plan(s,full)
  bytes=16_int64*(8*Ndim**2+8*Ndim)+4*(2*Ndim)+8*9
  Call require(full%work_bytes-base%work_bytes==bytes*width,'tau workspace charge')
  Call gpu_resident_start(s)
  Call gpu_group_hop_init()
  Call gpu_stab_group_setup()
  Call gpu_tau_group_setup()
  prepared_d=0
  Do i=1,owners
     f=1+(i-1)*N_FL
     G_d(:,:,f:f+N_FL-1)=w(i)%GR
     phase_d(:N_FL,i)=w(i)%Phase_array
     phase_d(N_FL+1,i)=w(i)%Phase
     nsigma_d(:,1+(i-1)*Ltrot:i*Ltrot)=w(i)%sigma%f
     Call gpu_stab_group_pack(w(i),i)
     ! D_L and the corresponding V_L column can take reciprocal
     ! powers of two. Force opposite CGR2_2 branches in the same batch.
     Do fe=1,N_FL_eff
        e=(i-1)*N_FL_eff+fe
        If (mode=='mixed-four') Then
           m=merge(5,-5,mod(i,2)==0)
           udv_D(1,:,e)=udv_D(1,:,e)*2.d0**m
           udv_V(:,1,:,e)=udv_V(:,1,:,e)*2.d0**(-m)
        Endif
        If (mode=='reject-tau-lu' .and. i==2 .and. fe==2) udv_V(:,:,1,e)=0
        If (mode=='reject-tau-scale' .and. i==2 .and. fe==2) Then
           udv_D(1,1,e)=1.d220
           udv_U(:,1,1,e)=1.d220
        Endif
     Enddo
     Call Dev_resident_publish(w(i)%device%range,w(i)%logical_id,w(i)%parameter_group)
     w(i)%GR=(-11.d0,13.d0)
     w(i)%udvst(1,1)%V=0
  Enddo
  samples=0
  diff=0
  residual=0
  imaginary=0
  gap=0
  Call Sync_sweep()
  If (mode=='reject-tau-observer') Call Measure_pick('host')
  Do visit=1,2
     seen=0
     Do k=1,owners/width
        lo=1+(k-1)*width
        If (visit==2) lo=owners+1-k*width
        hi=lo+width-1
        Call Dev_resident_begin(w(lo:hi)%device%range,w(lo:hi)%logical_id,s%parameter_group,first)
        Call require(first==lo,'first')
        If (mode=='reject-tau-busy') w(hi)%device%tau_active=.true.
        If (mode=='reject-tau-owner') w(hi)%device%range=w(lo)%device%range
        If (mode=='reject-tau-dropped') seen(hi)=1
        If (mode=='reject-tau-schedule') w(hi)%Stab_nt(1)=w(hi)%Stab_nt(1)-1
        If (mode=='reject-tau-inactive') Then
           Do i=lo,hi
              inactive(i)%device=>w(i)%device
           Enddo
           Call Tau_resident_slice(inactive(lo:hi),first,1,0)
        Endif
        before=traffic()
        Call gpu_tau_group_pass(w(lo:hi),first)
        bytes=int(width,int64)*s%nstm*N_FL_eff*(3*12*Ndim+2*(4+32)+9*8)
        Call require(traffic()-before==bytes,'unexpected transfer')
        Call require(.not.any(w(lo:hi)%device%tau_active) .and. all(w(lo:hi)%device%tau_interval==0),'active workspace')
        Call require(.not.w(lo)%measure%g00_same,'stale G00')
        Call Dev_resident_end(w(lo:hi)%device%range)
        Do i=lo,hi
           Call Dev_resident_fetch(w(i)%device%range,w(i)%logical_id,s%parameter_group)
           Call check_after(i)
        Enddo
     Enddo
     Call require(all(seen==Ltrot+1),'sample count')
  Enddo
  stats=gpu_tau_group_stats()
  passes=2*owners/width
  blocks=passes*s%nstm*N_FL_eff
  Call require(stats%width==width .and. stats%passes==passes .and. stats%slices==passes*Ltrot,'pass count')
  Call require(stats%samples==samples .and. samples==passes*(Ltrot+1),'sample count')
  Call require(stats%cgr==blocks .and. stats%lu==blocks .and. stats%inverse==blocks .and. stats%trsm==blocks,'batch count')
  Call require(stats%method==merge(LA_BATCH_SINGLE,merge(LA_BATCH_HOST,LA_BATCH_GROUP,initial),width==1),'batch method')
  Call require(sum(stats%branches)==blocks*width,'branch count')
  If (mode=='mixed-four') Call require(all(stats%branches==blocks*width/2),'mixed branches')
  Call require(stats%bytes==blocks*width*(3*12*Ndim+2*(4+32)+9*8)+Sync_bytes(SYNC_RUN,'batch address lists')+ &
       & Sync_bytes(SYNC_RUN,'batch factor status'),'counted traffic')
#ifdef ALF_LA_ONEMKL
  ! Each member sends just its LU and inverse statuses. No device pointer lists.
  Call require(Sync_bytes(SYNC_RUN,'batch factor status')==8_int64*blocks*width,'LU and inverse status bytes')
  Call require(Sync_bytes(SYNC_RUN,'batch address lists')==0,'unexpected pointer list')
#endif
  Call require(imaginary>1.d-4 .and. gap<tol,'precision or complex test')
  Write(*,'(a,6i8)') 'width nfe samples CGR branches ',width,N_FL_eff,samples,blocks,stats%branches
  Write(*,'(a,5es12.4)') 'host GT0 G0T G00 GTT precision ',diff,gap
  Write(*,'(a,4es12.4)') 'dense residuals ',residual
  Call gpu_tau_group_finalize()
  Call gpu_stab_group_finalize()
  Call gpu_resident_finish(w%device%range)
  Do i=1,owners
     Call Walker_dealloc(w(i))
     Call Walker_dealloc(h(i))
  Enddo
  Call Clear_Ham_state()
  Call la_device_finalize()
  Call comm_finalize()
  Write(*,'(a)') 'group tau PASS'

Contains
  Integer(int64) Function traffic()
    traffic=Sync_bytes(SYNC_RUN,'')-Sync_bytes(SYNC_RUN,'test tau oracle')-Sync_bytes(SYNC_RUN,'batch address lists')- &
         & Sync_bytes(SYNC_RUN,'batch factor status')
  End Function

  Subroutine check_after(index)
    Integer, intent(in) :: index
    Integer :: j,z,ef,p
    Complex(dp) :: eye(Ndim,Ndim)
    eye=0
    Do j=1,Ndim
       eye(j,j)=1
    Enddo
    Do ef=1,N_FL_eff
       p=Calc_Fl_map(ef)
       z=(index-1)*N_FL_eff+ef
       Call require(all(udw_U(:,:,2,z)==eye) .and. all(udw_V(:,:,2,z)==eye) .and. all(udw_D(:,2,z)==1),'right reset')
       Call require(all(G_d(:,:,(index-1)*N_FL+p)==h(index)%GR(:,:,p)),'G overwritten')
    Enddo
    Call require(all(nsigma_d(:,1+(index-1)*Ltrot:index*Ltrot)==h(index)%sigma%f),'field changed')
    Call require(phase_d(N_FL+1,index)==w(index)%Phase,'phase changed')
    Call require(w(index)%rng%position()==position(index) .and. w(index)%rng%idle(),'stream changed')
    Associate(x=>w(index)%report%stats,y=>h(index)%report%stats)
      Call require(x%NCG_tau==visit*4*s%nstm*N_FL_eff .and. x%NCG_tau==y%NCG_tau,'precision count')
      gap=max(gap,abs(x%XMAX_tau-y%XMAX_tau),abs(x%XMEAN_tau-y%XMEAN_tau))
    End Associate
  End Subroutine

  Subroutine model()
    Integer :: u,k
    Logical :: mz
    mz=index(mode,'su2')==0
    Open(newunit=u,file='parameters',status='replace',action='write')
    Write(u,'(a)') '&VAR_lattice L1=4, L2=4, Lattice_type="Square", Model="Hubbard" /'
    Write(u,'(a,i0,a,l1)') '&VAR_Model_Generic N_SUN=2, N_FL=',merge(2,1,mz),', Checkerboard=',index(mode,'dense')==0
    Write(u,'(a)') 'Symm=.true., Phi_X=0.17, Dtau=0.1, Beta=0.7, Projector=.false. /'
    Write(u,'(a,l1)') '&VAR_Hubbard Mz=',mz
    Write(u,'(a)') 'Continuous=.false., ham_T=1.0, ham_U=2.0, ham_chem=0.2 /'
    Close(u)
    Open(newunit=u,file='seeds',status='replace',action='write')
    Do k=1,12
       Write(u,'(i10)') 1000003*k+17
    Enddo
    Close(u)
    Call set_QMC_runtime_default_var()
    Call Test_debug_from_env()
    Call Test_accel_from_env()
    Call Setup_accel()
    Call set_ham_name('Hubbard')
    Call set_Nwrap(interval)
    Call set_NSweep(1)
    Call set_NBin(1)
    Call set_Ltau(1)
    Call Setup_model(nop)
    Call Setup_walker_fields(w,nop)
    Call Setup_update_schemes(w(1)%sigma,nop,'info')
  End Subroutine model

  Subroutine start(x)
    Type(qmc_walker_t), intent(inout) :: x
    Call Walker_layout(x,Ltrot,interval)
    Call Walker_alloc(x)
    Call Walker_init_stack(x)
    Call Walker_init_GR(x)
  End Subroutine start

End Program test_group_tau
