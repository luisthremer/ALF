! Pre-pivoted Householder QR and all UNMQR forms used by stabilisation and tau.
! LAPACK receives only unmapped host matrices in the reference checks.
Program test_group_qr
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use Control, only: Control_All_Finite_Mat
  Use Hamiltonian_main, only: Set_model_for_testing
  Use Operator_mod, only: Operator
  Use comm_mod, only: comm_init, comm_finalize
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use QMC_runtime_var, only: set_QMC_runtime_default_var
  Use qmc_setup_mod, only: Setup_accel
  Use gpu_test_debug_mod, only: Test_debug_from_env, Test_accel_from_env
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan
  Use device_memory_mod, only: resident_range_t, Dev_resident_map, Dev_resident_begin, Dev_resident_publish, &
       & Dev_resident_end, Dev_resident_unmap, G_d, nsigma_d, phase_d, prepared_d, &
       & udv_U, udv_V, udv_D, udv_det, udw_U, udw_V, udw_D, udw_det, Sync_sweep, Sync_bytes, SYNC_RUN
  Use gpu_stab_group_mod, only: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_finalize, &
       & gpu_qrpp_group, gpu_apply_q_group
  Use linalg_mod, only: la_device_finalize, la_device_sync, la_batch_reserve, la_batch_workspace, la_zunmqr
  Implicit none
  Integer, parameter :: dp=kind(0.d0), nw=4, order=35, ids(nw)=[100,101,102,103]
  Type(resident_shape_t) :: s
  Type(Operator), allocatable :: op_t(:,:),op_v(:,:)
  Type(resident_plan_t) :: before,after
  Type(resident_range_t) :: owner(nw)
  Character(32) :: mode
  Integer :: i,first,m
  Integer(int64) :: bytes
  Logical :: initial

  Call comm_init()
  Call set_QMC_runtime_default_var()
  Call Test_debug_from_env()
  Call Test_accel_from_env()
  Call Setup_accel()
  Call get_command_argument(1,mode)
  !$omp target map(from:initial)
  initial=omp_is_initial_device()
  !$omp end target
  Write(*,'(a,l1)') 'initial device=',initial
  s%n=order
  s%nfl=2
  s%nfe=2
  s%nop=1
  s%ltrot=7
  s%nstm=3
  s%owners=nw
  s%width=nw
  s%first_id=ids(1)
  s%parameter_group=8
  s%with_tau=mode=='tau'
  If (mode=='reject-qr-size') Then
     ! The N*N arrays and both working factors fit an LP64 index,
     ! while a single 2N by 2N scratch array does not.
     s%n=24000
     s%nstm=1
     s%nfe=1
     s%nfl=1
     s%width=1
     s%owners=1
     s%with_tau=.true.
  Endif
  Call Set_model_for_testing(s%n,s%nfl,1,s%ltrot,0,mode=='reject-projector',.false.,op_t,op_v)
  Call Resident_plan(s,before)
  Call gpu_stab_group_plan(s)
  Call Resident_plan(s,after)
  Call require(mode/='reject-qr-size','large QR array accepted')
  m=merge(2*order,order,s%with_tau)
  bytes=16_int64*(3*order**2+3*m**2+2*order+8+1)+4*(order+1)+8*(m+4)
  Call require(after%total_bytes-before%total_bytes==nw*bytes+la_batch_workspace(nw,order,s%with_tau),'scratch reservation')
  Call Dev_resident_map(s)
  Call la_batch_reserve(nw,order,s%with_tau)
  Call gpu_stab_group_setup()
  G_d=0
  nsigma_d=0
  phase_d=1
  prepared_d=0
  udv_U=0
  udv_V=0
  udv_D=1
  udv_det=1
  udw_U=0
  udw_V=0
  udw_D=1
  udw_det=1
  Do i=1,nw
     Call Dev_resident_publish(owner(i),ids(i),8)
  Enddo
  Call Dev_resident_begin(owner,ids,8,first)
  Call Sync_sweep()
  Call test_qr(order)
  If (s%with_tau) Call test_qr(2*order)
  Call require(Sync_bytes(SYNC_RUN,'resident QR column norms')==8*nw*order*merge(3,1,s%with_tau),'norm count')
  Call require(Sync_bytes(SYNC_RUN,'resident QR pivot order')==4*nw*order*merge(3,1,s%with_tau),'pivot count')
  Call require(Sync_bytes(SYNC_RUN,'resident QR permutation sign')==4*nw*merge(2,1,s%with_tau),'sign count')
  Call require(Sync_bytes(SYNC_RUN,'resident QR scale checks')==32*nw*merge(2,1,s%with_tau),'scale count')
  Call Dev_resident_end(owner)
  Call gpu_stab_group_finalize()
  Call Dev_resident_unmap(owner)
  Call la_device_finalize()
  Call comm_finalize()
  Write(*,'(a)') 'group QR PASS'

Contains
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,*) 'group QR failure ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine

  Subroutine test_qr(n)
    Integer, intent(in) :: n
    Complex(dp) :: a(n,n,nw), tmp(n,n,nw), input(n,n,nw), rhs(n,n,nw), initial_rhs(n,n,nw), &
         & tau(n,nw), d(n,nw), q(n,n), r(n,n), eye(n,n), work(64*n), want(n,n)
    Real(dp) :: mag,err,err_apply,err_orth,norm,last
    Integer :: perm(n,nw), w,j,k,p,info
    Character, parameter :: side(3)=['L','L','R'], trans(3)=['N','C','N']

    eye=0
    Do j=1,n
       eye(j,j)=1
    Enddo
    Do w=1,nw
       Do j=1,n
          Do k=1,n
             input(k,j,w)=cmplx(sin(real(k-j*w,dp)),cos(real(3*k+j*w,dp)),dp)/n
             initial_rhs(k,j,w)=cmplx(cos(real(k+w*j,dp)),sin(real(j-k*w,dp)),dp)
          Enddo
          input(j,j,w)=input(j,j,w)+1+real(j,dp)/n
       Enddo
    Enddo
    ! A 240-decade spread and non-real diagonal entries. The third member
    ! has an exactly tied pair and tau=0. The fourth is nearly singular.
    input(:,:,2)=0
    input(:,:,3)=0
    Do j=1,n
       mag=10.d0**(-120.d0+240.d0*(j-1)/(n-1))
       input(j,j,2)=mag*cmplx(0.6d0,-0.8d0,dp)
       ! Finite real diagonals whose squares do not fit a double.
       If (mode=='large') input(j,j,2)=10.d0**(220.d0-440.d0*(j-1)/(n-1))
       input(j,j,3)=n+1-j
    Enddo
    input(1,1,3)=input(2,2,3)
    input(:,2,4)=input(:,1,4)+1.d-11*input(:,2,4)
    If (mode=='reject-zero') input(:,3,4)=0
    If (mode=='reject-nan') input(8,3,4)=transfer([0_int64,int(z'7ff8000000000000',int64)],input(8,3,4))
    a=input
    rhs=initial_rhs
    !$omp target data map(tofrom:a,tau,perm,d,rhs) map(alloc:tmp)
    Call gpu_qrpp_group(n,nw,first,2,a,tmp,tau,perm,d)
    Call gpu_apply_q_group('L','N',n,nw,a,tau,rhs)
    Call la_device_sync()
    !$omp end target data
    Call require(all(perm(:,3)==[(j,j=1,n)]),'unstable pivot tie')
    err=0
    err_apply=0
    err_orth=0
    Do w=1,nw
       Call require(Control_All_Finite_Mat(a(:,:,w),n),'non-finite QR')
       r=0
       last=huge(last)
       Do j=1,n
          Call require(count(perm(:,w)==j)==1,'permutation')
          If (mode=='large' .and. w==2) Then
             norm=real(input(j,j,w))
             Call require(perm(j,w)==j .and. abs(real(d(j,w))/norm-1.d0)<1.d-13,'extreme diagonal')
          Else
             norm=sqrt(sum(abs(input(:,perm(j,w),w))**2))
          Endif
          Call require(norm<=last,'descending norms')
          last=norm
          r(1:j,j)=a(1:j,j,w)*d(1:j,w)
          Call require(abs(abs(a(j,j,w))-1.d0)<1.d-13,'R diagonal')
       Enddo
       q=eye
       Call la_zunmqr('L','N',n,n,n,a(1,1,w),n,tau(1,w),q,n,work,size(work),info)
       Call require(info==0,'independent Q')
       err_orth=max(err_orth,maxval(abs(matmul(conjg(transpose(q)),q)-eye)))
       want=matmul(q,r)
       Do j=1,n
          If (mode=='large' .and. w==2) Then
             norm=real(input(j,j,w))
             err=max(err,maxval(abs((want(:,j)-input(:,j,w))/norm)))
          Else
             norm=maxval(abs(input(:,perm(j,w),w)))
             err=max(err,maxval(abs(want(:,j)-input(:,perm(j,w),w)))/norm)
          Endif
       Enddo
    Enddo
    Do p=1,size(side)
       If (p>1) Then
          ! Exercise exact identity reflectors even on a backend which
          ! chooses a sign reversal on a positive scalar pivot.
          tau(:,3)=0
          rhs=initial_rhs
          !$omp target data map(to:a,tau) map(tofrom:rhs)
          Call gpu_apply_q_group(side(p),trans(p),n,nw,a,tau,rhs)
          Call la_device_sync()
          !$omp end target data
       Endif
       Do w=1,nw
          Call require(Control_All_Finite_Mat(rhs(:,:,w),n),'non-finite Q application')
          want=initial_rhs(:,:,w)
          Call la_zunmqr(side(p),trans(p),n,n,n,a(1,1,w),n,tau(1,w),want,n,work,size(work),info)
          Call require(info==0,'independent UNMQR')
          err_apply=max(err_apply,maxval(abs(want-rhs(:,:,w))))
       Enddo
    Enddo
    Write(*,'(a,i0,a,3es12.4)') 'n=',n,' QR residual, Q orthogonality, apply Q error ',err,err_orth,err_apply
    Call require(err<1.d-12 .and. err_orth<1.d-12 .and. err_apply<1.d-12,'Householder residual')
  End Subroutine
End Program
