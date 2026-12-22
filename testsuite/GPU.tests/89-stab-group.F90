! Exercise the real slot in both directions. Each interval flips one field
! so a stale but well-conditioned stack entry is different on the next visit.
! The independent stack oracle applies all slices directly without QR.
Program test_group_stabilisation
  Use, intrinsic :: iso_fortran_env, only: int64,error_unit
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Hamiltonian_main, only: Clear_Ham_state, Set_Group_Comm, Ltrot, Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_ham_name, set_Nwrap, set_Ltau, set_NSweep, set_NBin
  Use qmc_setup_mod, only: Setup_model, Setup_walker_fields, Setup_update_schemes, Setup_accel
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR
  Use gpu_state_mod, only: gpu_resident_prepare, gpu_resident_start, gpu_resident_finish
  Use gpu_wrap_mod, only: gpu_group_hop_init
  Use gpu_stab_mod, only: gpu_tpup_entry, gpu_column_norm
  Use stabilisation_mod, only: Stab_pick, Stab_begin, Stabilise, Stab_resident_begin, Stabilise_resident
  Use gpu_stab_group_mod, only: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_pack, &
       & gpu_stab_group_tau_reset, gpu_stab_group_tau_wrap, gpu_stab_group_finalize, gpu_stab_group_stats, group_stab_stats_t
  Use resident_layout_mod, only: resident_shape_t, Resident_error
  Use device_memory_mod, only: Dev_resident_publish, Dev_resident_begin, Dev_resident_end, Dev_resident_fetch, &
       & G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udv_det, udw_U, udw_V, udw_D, udw_det, &
       & Sync_to_device, Sync_to_host, Sync_sweep, Sync_bytes, SYNC_RUN
  Use Hop_mod, only: Hop_mod_mmthr, Hop_mod_mmthlc
  Use Operator_mod, only: Op_mmultR, Op_phase
  Use Control, only: Control_init, Control_All_Finite_Mat, Control_Is_Finite
  Use linalg_mod, only: la_device_finalize, la_zgetrf, LA_BATCH_GROUP, LA_BATCH_HOST, LA_BATCH_SINGLE
  Implicit none
  Integer, parameter :: dp=kind(0.d0), owners=4
  Real(dp), parameter :: tol=1.d-12
  Type(qmc_walker_t) :: w(owners), h(owners)
  Type(resident_shape_t) :: s
  Type(group_stab_stats_t) :: stats
  Character(32) :: mode
  Integer(int64) :: member_calls
  Integer :: width,interval,nop,lo,hi,first,part,dir,pass,i,nst,f,fe,e,nf,nsteps,nwrap_tau
  Real(dp) :: green,phase,stack,unitary,det,guard,imaginary,residual,complex_phase
  Logical :: initial,with_tau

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
  with_tau=index(mode,'tau')/=0
  interval=merge(9,3,mode=='single-wrap')
  Call model()
  Call Control_init(comm_world())
  Do i=1,owners
     h(i)%sigma=w(i)%sigma
     Call start(w(i))
     Call start(h(i))
  Enddo
  Call require(w(1)%Stab_nt(w(1)%NSTM)==7,'short interval')
  Call require(N_FL_eff==merge(1,2,index(mode,'su2')/=0),'effective flavour count')
  Call gpu_resident_prepare(w(1),'info',s)
  s%owners=owners
  s%width=width
  If (mode=='reject-host') Call Stab_pick('householder_qr','host')
  Call gpu_stab_group_plan(s)
  Call gpu_resident_start(s)
  Call gpu_group_hop_init()
  Call gpu_stab_group_setup()
  If (mode=='one') Call check_scales()
  prepared_d=0
  Do i=1,owners
     f=1+(i-1)*N_FL
     G_d(:,:,f:f+N_FL-1)=w(i)%GR
     phase_d(:N_FL,i)=w(i)%Phase_array
     phase_d(N_FL+1,i)=w(i)%Phase
     nsigma_d(:,1+(i-1)*Ltrot:i*Ltrot)=w(i)%sigma%f
     If (mode=='reject-guard' .and. i==2) G_d(1,1,f+N_FL-1)=1000
     If (mode=='reject-nonfinite' .and. i==2) G_d(1,1,f+N_FL-1)=transfer([0_int64,int(z'7ff8000000000000',int64)],w(i)%Phase)
     If (mode=='reject-pack' .and. i==2) w(i)%udvst(1,1)%det_ok=.false.
     Call gpu_stab_group_pack(w(i),i)
     If (mode=='scaled-four') Call split_scales(i)
     If (i==2) Then
        e=2*N_FL_eff
        If (mode=='reject-check') udv_det(1,e)=-udv_det(1,e)
        If (mode=='reject-factor') udv_U(:,:,1,e)=0
        If (mode=='reject-h2') Then
           udv_D(1,1,e)=1.d220
           udv_V(:,1,1,e)=1.d100
        Endif
     Endif
     Call Dev_resident_publish(w(i)%device%range,w(i)%logical_id,w(i)%parameter_group)
     ! No production reader may trust the host copies once the range is live.
     w(i)%GR=(-91.d0,31.d0)
     w(i)%udvst(1,1)%U=0
  Enddo
  green=0
  phase=0
  stack=0
  unitary=0
  det=0
  guard=0
  imaginary=0
  complex_phase=0
  residual=0
  nsteps=0
  nwrap_tau=0
  Call Sync_sweep()
  Do pass=1,2
     Do dir=1,-1,-2
        Do part=1,owners/width
           lo=1+(part-1)*width
           If (dir<0) lo=owners+1-part*width
           hi=lo+width-1
           Call Dev_resident_begin(w(lo:hi)%device%range,w(lo:hi)%logical_id,0,first)
           Call require(first==lo,'wrong active group')
           Call Stab_pick('householder_qr','host')
           Call require(.not.associated(Stab_resident_begin) .and. .not.associated(Stabilise_resident),'host group dispatch')
           Do i=lo,hi
              Call Stab_begin(h(i),dir)
           Enddo
           Call Stab_pick('householder_qr','openmp_offload')
           Call require(associated(Stab_resident_begin) .and. associated(Stabilise_resident),'group dispatch')
           If (mode=='reject-capability') w(lo)%device%range=w(hi)%device%range
           If (mode=='reject-lane') Call Stab_resident_begin(w(3:4),first,dir)
           Call Stab_resident_begin(w(lo:hi),first,dir)
           If (mode=='reject-step') Call Stabilise_resident(w(lo:hi),first,2,dir)
           If (mode=='reject-stale') w(hi)%device%st_det_ok(1,N_FL_eff)=.false.
           If (mode=='reject-tau') Call gpu_stab_group_tau_reset(w(lo:hi),first)
           Do nst=merge(1,s%nstm-1,dir>0),merge(s%nstm,0,dir>0),dir
              Call step()
           Enddo
           If (with_tau .and. dir<0) Call tau_pass()
           Call Dev_resident_end(w(lo:hi)%device%range)
           Do i=lo,hi
              Call Dev_resident_fetch(w(i)%device%range,w(i)%logical_id,0)
              Call check_owner(i)
           Enddo
        Enddo
     Enddo
  Enddo
  stats=gpu_stab_group_stats()
  Call require(stats%width==width,'width')
  Call require(stats%method==merge(LA_BATCH_SINGLE,merge(LA_BATCH_HOST,LA_BATCH_GROUP,initial),width==1),'batch method')
  Call require(stats%steps==nsteps .and. stats%cgr==nsteps*N_FL_eff,'CGR count')
  Call require(stats%decompose==(nsteps+nwrap_tau)*N_FL_eff,'decomposition count')
#ifdef ALF_LA_ONEMKL
  member_calls=stats%decompose*width
#else
  member_calls=0
#endif
  Call require(stats%member_q==member_calls,'individual device Q count')
  Call require(stats%qr==(2*nsteps+nwrap_tau)*N_FL_eff .and. stats%apply_q==stats%qr-member_calls/width,'QR count')
  Call require(stats%gemm==4*stats%decompose+6*stats%cgr-3*(member_calls/width) .and. &
       & stats%trsm==stats%decompose+2*stats%cgr-member_calls/width,'solve counts')
  Call require(stats%exchange==nsteps-2*owners/width,'stack exchanges')
  Call require(stats%lu==merge(nsteps*N_FL_eff,0,mode=='two-lu' .or. mode=='check'),'LU count')
  Call require(stats%phase_checks==merge(nsteps*N_FL_eff*width,0,mode=='check'),'phase comparison count')
  Call require(stats%phase_max<tol,'tracked and LU phase agreement')
  Call require(stats%tau_wrap==nwrap_tau,'tau count')
  Call require(imaginary>1.d-4,'test lacks complex entries')
  If (index(mode,'su2')/=0) Call require(complex_phase>1.d-4,'test lacks complex phases')
  Write(*,'(a,6i8)') 'width nfe QR GEMM TRSM CGR ',width,N_FL_eff,stats%qr,stats%gemm,stats%trsm,stats%cgr
  Write(*,'(a,6es12.4)') 'G phase stack orthogonality det guard ',green,phase,stack,unitary,det,guard
  Write(*,'(a,2es12.4)') 'independent inverse residual and phase imaginary part ',residual,complex_phase
  Call require(max(green,phase,stack,unitary,det,guard,residual)<tol,'numerical agreement')
  Call gpu_stab_group_finalize()
  Call gpu_resident_finish(w%device%range)
  Do i=1,owners
     Call Walker_dealloc(w(i))
     Call Walker_dealloc(h(i))
  Enddo
  Call Clear_Ham_state()
  Call la_device_finalize()
  Call comm_finalize()
  Write(*,'(a)') 'group stabilisation PASS'

Contains
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,*) 'group stabilisation failure ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine require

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
    Call set_Ltau(merge(1,0,with_tau))
    Call Setup_model(nop)
    Call Setup_walker_fields(w,nop)
    Call Setup_update_schemes(w(1)%sigma,nop,'info')
  End Subroutine model

  ! Exact powers of two straddle the binary64 limit. Finite products
  ! at both ends must survive, even when D_R * D_L alone would overflow.
  Subroutine check_scales()
    Complex(dp) :: r(5),v(5),l(5),t(5),column(2)
    Real(dp) :: norm,half
    Integer :: j
    half=huge(1.d0)*0.5d0
    r=[2.d0,1.d0,4.d0,2.d0**700,1.d0]
    v=[cmplx(half,-half,dp),cmplx(0.d0,half,dp),cmplx(half,0.d0,dp), &
         & cmplx(2.d0**(-1000),0.d0,dp),cmplx(half,0.d0,dp)]
    l=[1.d0,nearest(2.d0,1.d0),0.25d0,2.d0**700,2.d0]
    column=huge(1.d0)
    !$omp target map(to:r,v,l,column) map(from:t,norm) private(j)
    Do j=1,5
       t(j)=gpu_tpup_entry(r(j),v(j),l(j),(0.d0,0.d0))
    Enddo
    norm=gpu_column_norm(2,column)
    !$omp end target
    Call require(t(1)==cmplx(huge(half),-huge(half),dp) .and. t(5)==huge(half),'finite boundary scale')
    Call require(t(4)==2.d0**400,'compensating scales')
    Call require(.not.Control_Is_Finite(real(t(2))) .or. .not.Control_Is_Finite(aimag(t(2))),'left scale overflow')
    Call require(.not.Control_Is_Finite(real(t(3))) .or. .not.Control_Is_Finite(aimag(t(3))),'right scale overflow')
    Call require(.not.Control_Is_Finite(norm),'column norm overflow')
  End Subroutine check_scales

  Subroutine start(x)
    Type(qmc_walker_t), intent(inout) :: x
    Call Walker_layout(x,Ltrot,interval)
    Call Walker_alloc(x)
    Call Walker_init_stack(x)
    Call Walker_init_GR(x)
  End Subroutine start

  ! D and V on the left carry inverse powers of two. This preserves
  ! each product exactly but gives the reconstruction a wide scale range.
  Subroutine split_scales(k)
    Integer, intent(in) :: k
    Real(dp) :: a
    Integer :: j,m
    Do m=1+(k-1)*N_FL_eff,k*N_FL_eff
       Do j=1,Ndim
          a=scale(1.d0,merge(350,-350,mod(j+m+k,2)==0))
          udv_D(j,:,m)=udv_D(j,:,m)*a
          udv_V(:,j,:,m)=udv_V(:,j,:,m)/a
       Enddo
    Enddo
  End Subroutine split_scales

  ! Only helper, output and slot-specific diagnostics may cross the boundary.
  Integer(int64) Function traffic()
    traffic=Sync_bytes(SYNC_RUN,'')-Sync_bytes(SYNC_RUN,'batch address lists')-Sync_bytes(SYNC_RUN,'batch factor status')
  End Function traffic

  Subroutine step()
    Integer :: k,t,v,m
    Integer(int64) :: before,expected
    Call Stab_pick('householder_qr','host')
    Do k=lo,hi
       t=h(k)%Stab_nt(nst)+merge(0,1,dir>0)
       v=1+mod(nst+3*k+pass,nop)
       h(k)%sigma%f(v,t)=-h(k)%sigma%f(v,t)
       w(k)%sigma%f(v,t)=h(k)%sigma%f(v,t)
       nsigma_d(v,(k-1)*Ltrot+t)=h(k)%sigma%f(v,t)
       Call Sync_to_device('unit test field',1,nsigma_d(v,(k-1)*Ltrot+t))
       Call Stabilise(h(k),nst,dir)
    Enddo
    Call Stab_pick('householder_qr','openmp_offload')
    before=traffic()
    Call Stabilise_resident(w(lo:hi),first,nst,dir)
    expected=width*(N_FL_eff*(2*(12*Ndim+4+32)+16+32)+16*(N_FL+1))
    If (mode=='two-lu' .or. mode=='check') expected=expected+48*width*N_FL_eff
    Call require(traffic()-before==expected,'unexpected step traffic')
    nsteps=nsteps+1
    Do k=lo,hi
       Do m=1,N_FL_eff
          Call check_inverse(k,Calc_Fl_map(m),w(k)%Stab_nt(nst))
       Enddo
       phase=max(phase,abs(w(k)%Phase-h(k)%Phase),maxval(abs(w(k)%Phase_array-h(k)%Phase_array)))
       Call require(w(k)%report%stats%NCG==h(k)%report%stats%NCG,'precision sample count')
       guard=max(guard,abs(w(k)%report%stats%XMAXG-h(k)%report%stats%XMAXG), &
            & abs(w(k)%report%stats%XMEANG-h(k)%report%stats%XMEANG),abs(w(k)%report%stats%XMAXP-h(k)%report%stats%XMAXP))
    Enddo
  End Subroutine step

  Subroutine tau_pass()
    Integer :: j,k,t0,t1
    Integer(int64) :: before
    Call gpu_stab_group_tau_reset(w(lo:hi),first)
    If (mode=='reject-incomplete-tau') Call gpu_stab_group_tau_reset(w(lo:hi),first)
    Do j=1,s%nstm
       t0=w(lo)%Stab_nt(j-1)
       t1=w(lo)%Stab_nt(j)
       If (mode=='reject-interval-tau') t1=t1-1
       before=traffic()
       Call gpu_stab_group_tau_wrap(w(lo:hi),first,t0,t1)
       Call require(traffic()-before==width*N_FL_eff*(12*Ndim+4+32),'unexpected tau traffic')
       nwrap_tau=nwrap_tau+1
       Do k=lo,hi
          Do fe=1,N_FL_eff
             e=(k-1)*N_FL_eff+fe
             Call Sync_to_host('test right U',Ndim*Ndim,udw_U(1,1,2,e))
             Call Sync_to_host('test right V',Ndim*Ndim,udw_V(1,1,2,e))
             Call Sync_to_host('test right D',Ndim,udw_D(1,2,e))
             Call Sync_to_host('test right det',1,udw_det(2,e))
             Call check_product(k,Calc_Fl_map(fe),t1,.true.,udw_U(:,:,2,e),udw_V(:,:,2,e),udw_D(:,2,e),udw_det(2,e))
          Enddo
       Enddo
    Enddo
    Call gpu_stab_group_tau_reset(w(lo:hi),first)
  End Subroutine tau_pass

  Subroutine check_owner(k)
    Integer, intent(in) :: k
    Integer :: j
    f=(k-1)*N_FL
    Call require(all(phase_d(:,k)==[w(k)%Phase_array,w(k)%Phase]),'published phases')
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       e=(k-1)*N_FL_eff+fe
       Call require(Control_All_Finite_Mat(G_d(:,:,f+nf),Ndim),'non-finite G')
       green=max(green,maxval(abs(G_d(:,:,f+nf)-h(k)%GR(:,:,nf))))
       imaginary=max(imaginary,maxval(abs(aimag(G_d(:,:,f+nf)))))
       Call check_product(k,nf,merge(Ltrot,0,dir>0),.false.,udw_U(:,:,1,e),udw_V(:,:,1,e),udw_D(:,1,e),udw_det(1,e))
       Call check_product(k,nf,merge(Ltrot,0,dir>0),.true.,udw_U(:,:,2,e),udw_V(:,:,2,e),udw_D(:,2,e),udw_det(2,e))
       Do j=1,s%nstm
          ! Negative controls for the oracle itself. A wrong scale still
          ! gives an orthonormal U and a perfectly valid determinant.
          If (mode=='reject-swap' .and. k==2 .and. j==1) udv_D(:,j,e)=udv_D(:,j,e-N_FL_eff)
          If (mode=='reject-restore' .and. dir<0 .and. j==s%nstm) udv_U(:,:,j,e)=udv_U(:,:,1,e)
          Call check_product(k,nf,w(k)%Stab_nt(j),dir>0,udv_U(:,:,j,e),udv_V(:,:,j,e),udv_D(:,j,e),udv_det(j,e))
       Enddo
    Enddo
  End Subroutine check_owner

  Subroutine direct_product(k,fl,t,right,want)
    Integer, intent(in) :: k,fl,t
    Logical, intent(in) :: right
    Complex(dp), intent(out) :: want(:,:)
    Integer :: j,l,op,inc
    want=0
    Do j=1,Ndim
       want(j,j)=1
    Enddo
    inc=merge(1,-1,right)
    Do l=merge(1,Ltrot,right),merge(t,t+1,right),inc
       If (right) Call Hop_mod_mmthr(want,fl,l)
       Do op=merge(1,nop,right),merge(nop,1,right),inc
          Call Op_mmultR(want,Op_V(op,fl),h(k)%sigma%f(op,l),merge('n','c',right),l)
       Enddo
       If (.not.right) Call Hop_mod_mmthlc(want,fl,l)
    Enddo
  End Subroutine direct_product

  Function det_phase(U) Result(p)
    Complex(dp), intent(in) :: U(:,:)
    Complex(dp) :: lu(Ndim,Ndim),p
    Integer :: j,ipiv(Ndim),info
    lu=U
    Call la_zgetrf(Ndim,Ndim,lu,Ndim,ipiv,info)
    Call require(info==0,'independent LU')
    p=1
    Do j=1,Ndim
       p=p*(lu(j,j)/abs(lu(j,j)))
       If (ipiv(j)/=j) p=-p
    Enddo
  End Function det_phase

  ! Independent of the Householder solve and pivots, on each interval.
  Subroutine check_inverse(k,fl,t)
    Integer, intent(in) :: k,fl,t
    Integer :: j,m
    Complex(dp) :: bl(Ndim,Ndim),br(Ndim,Ndim),id(Ndim,Ndim),a(Ndim,Ndim),p
    m=(k-1)*N_FL+fl
    Call Sync_to_host('test grouped G',Ndim*Ndim,G_d(1,1,m))
    Call require(Control_All_Finite_Mat(G_d(:,:,m),Ndim),'invalid recomputed G')
    green=max(green,maxval(abs(G_d(:,:,m)-h(k)%GR(:,:,fl))))
    Call direct_product(k,fl,t,.false.,bl)
    Call direct_product(k,fl,t,.true.,br)
    id=0
    Do j=1,Ndim
       id(j,j)=1
    Enddo
    a=id+matmul(br,conjg(transpose(bl)))
    residual=max(residual,maxval(abs(matmul(a,G_d(:,:,m))-id))/max(1.d0,maxval(abs(a))*maxval(abs(G_d(:,:,m)))))
    p=det_phase(a)
    Call Op_phase(p,Op_V,h(k)%sigma,fl)
    complex_phase=max(complex_phase,abs(aimag(p)))
    phase=max(phase,abs(p-w(k)%Phase_array(fl)))
  End Subroutine check_inverse

  Subroutine check_product(k,fl,t,right,U,V,D,tracked)
    Integer, intent(in) :: k,fl,t
    Logical, intent(in) :: right
    Complex(dp), intent(in) :: U(:,:),V(:,:),D(:),tracked
    Complex(dp) :: want(Ndim,Ndim),got(Ndim,Ndim),eye(Ndim,Ndim)
    Real(dp) :: diff
    Integer :: j
    eye=0
    Do j=1,Ndim
       eye(j,j)=1
    Enddo
    Call direct_product(k,fl,t,right,want)
    Do j=1,Ndim
       got(:,j)=U(:,j)*D(j)
    Enddo
    If (right) Then
       got=matmul(got,V)
    Else
       got=matmul(got,conjg(transpose(V)))
    Endif
    Call require(Control_All_Finite_Mat(got,Ndim),'non-finite product')
    diff=maxval(abs(got-want))/max(1.d0,maxval(abs(want)))
    If (diff>tol) Call Resident_error('stack product mismatch')
    stack=max(stack,diff)
    unitary=max(unitary,maxval(abs(matmul(conjg(transpose(U)),U)-eye)))
    det=max(det,abs(det_phase(U)-tracked))
  End Subroutine check_product
End Program
