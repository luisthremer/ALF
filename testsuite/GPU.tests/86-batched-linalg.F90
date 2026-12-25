! Grouped calls on distinct matrices with padded columns and matrix pitch.
! References remain unmapped. Verify QR by reconstructing Q R and LU by A inv(A).
!> @brief Negative control for the grouped backend interface.
!> @details Installing a solver alone must not permit execution.
Module incomplete_backend
  Use iso_fortran_env, only: int64
  Implicit none
Contains
  !> @brief An installed solver without a completion callback must remain unreachable.
  !> @details Simulate a backend that loses all numerical failures.
  Subroutine lost_status(n,a,lda,sa,ipiv,count,info,method)
    Integer, intent(in) :: n,lda,count
    Integer(int64), intent(in) :: sa
    Complex(kind=kind(0.d0)), target, intent(inout) :: a(*)
    Integer, target, intent(out) :: ipiv(*)
    Integer, intent(out) :: info(*),method
    info(1:count)=0
    method=999
  End Subroutine
End Module

Program batched_linalg
  Use incomplete_backend, only: lost_status
  Use linalg_mod, only: la_device_t, la_set_device, la_batch_available, LA_BATCH_UNAVAILABLE
  Use iso_fortran_env, only: int64, error_unit
  Use omp_lib, only: omp_is_initial_device
  Use device_memory_mod, only: Sync_bytes, SYNC_SETUP
  Use comm_mod, only: comm_init, comm_finalize
  Use accelerate_mod, only: Accel_init, Accel_backend
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use linalg_mod, only: la_zgemm, la_zunmqr, la_ztrsm, la_device_sync, la_device_finalize, &
       & la_zgemm_batch, la_ztrsm_batch, la_zgeqrf_batch, la_zgetrf_batch, la_zgetri_batch, &
       & la_batch_reserve, la_batch_workspace, LA_BATCH_GROUP, LA_BATCH_HOST, LA_BATCH_SINGLE, &
       & LA_BATCH_EMPTY, LA_BATCH_INVALID
  Implicit none
  Integer, parameter :: dp=kind(0.d0), ld=6, cols=7, nw=4, n=3
  Integer(int64), parameter :: pitch=ld*cols, step=ld
  Complex(dp), parameter :: alpha=(0.7d0,-0.5d0), beta=(-0.1d0,0.3d0), one=(1.d0,0.d0), pad=(-7.d0,32.d0)
  Complex(dp) :: a(ld,cols,nw), b(ld,cols,nw), c(ld,cols,nw), expected(ld,cols,nw)
  Complex(dp) :: original(ld,cols,nw), tau(ld,nw), work(256), q(n,n), u(n,n), eye(n,n)
  Integer :: i,j,l,method,info(nw),ipiv(n,nw),ios,grouped,pivots(n,nw)
  Logical :: initial,vendor_free
  Type(la_device_t) :: incomplete
  Call comm_init()
  Call Accel_init()
  !$omp target map(from:initial)
  initial=omp_is_initial_device()
  !$omp end target
  vendor_free=Accel_backend()=='openmp_offload'
  grouped=merge(LA_BATCH_HOST,LA_BATCH_GROUP,initial)
  Write(*,'(a,l1)') 'initial device=',initial
  If (.not.initial) Call require(la_batch_available(),'incomplete device batch interface')
  Call require(la_batch_workspace(-1,n,.false.)<0,'negative count')
  Call require(la_batch_workspace(nw,-1,.true.)<0,'negative matrix order')
  Call require(la_batch_workspace(0,n,.true.)==0,'zero workspace')
#ifdef ALF_LA_ONEMKL
  Call require(la_batch_workspace(nw,n,.false.)>=8_int64*n*nw+4*nw+16,'packed pivots, statuses and scratch')
  Call require(la_batch_workspace(nw,n,.true.)>=la_batch_workspace(nw,n,.false.),'larger QR reservation')
#else
  If (vendor_free) Then
     Call require(la_batch_workspace(nw,n,.false.)>=16_int64*3*n*n*nw+4*n*nw+4*nw,'reflector, permutation and statuses')
     Call require(la_batch_workspace(nw,n,.true.)>la_batch_workspace(nw,n,.false.),'larger QR reservation')
  Else
     Call require(la_batch_workspace(nw,n,.false.)==merge(0,80,initial),'workspace')
  Endif
#endif
  Call la_batch_reserve(nw,n,.false.)
  Call products(1,'N','N')
  Call products(nw,'C','N')
  Call products(nw,'T','C')
  Call products(2,'N','T')
  Call invalid()
  If (.not.initial) Then
     !$omp target data map(to:a(:,:,1),b) map(alloc:c)
     Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,pitch,nw,method)
     !$omp end target data
     Call require(method==LA_BATCH_UNAVAILABLE,'partially mapped batch')
  Endif
  Call system_data()
  original=a
  tau=pad
  !$omp target data map(tofrom:a,tau)
  Call la_zgeqrf_batch(n,a,ld,pitch,tau,step,nw,info,method)
  Call la_device_sync()
  !$omp end target data
  Call require(method==grouped .and. all(info==0),'batch QR')
  Call require(all(a(n+1:,:,:)==pad) .and. all(a(:,n+1:,:)==pad) .and. all(tau(n+1:,:)==pad),'QR padding')
  eye=0
  Do i=1,n
     eye(i,i)=one
  Enddo
  Do l=1,nw
     q=eye
     u=0
     Do j=1,n
        u(1:j,j)=a(1:j,j,l)
     Enddo
     Call la_zunmqr('L','N',n,n,n,a(1,1,l),ld,tau(1,l),q,n,work,size(work),ios)
     Call require(ios==0,'scalar UNMQR')
     Call require(maxval(abs(matmul(q,u)-original(1:n,1:n,l)))<1.d-12,'QR residual')
     Call require(maxval(abs(matmul(transpose(conjg(q)),q)-eye))<1.d-12,'orthogonality')
  Enddo
  Call triangular('L','N')
  Call triangular('R','C')
  Call triangular('L','C')
  Call system_data()
  original=a
  c=pad
  !$omp target data map(tofrom:a,ipiv,c)
  Call la_zgetrf_batch(n,a,ld,pitch,ipiv,nw,info,method)
  Call require(method==grouped .and. all(info==0),'LU status')
  Call la_device_sync()
  !$omp end target data
  expected=a
  pivots=ipiv
  !$omp target data map(tofrom:a,ipiv,c)
  Call la_zgetri_batch(n,a,ld,pitch,ipiv,c,ld,pitch,nw,info,method)
  Call require(method==grouped .and. all(info==0),'inverse status')
  Call la_device_sync()
  !$omp end target data
  Call require(all(a==expected).and.all(ipiv==pivots),'inverse changed its LU input or pivots')
  Do l=1,nw
     Call require(maxval(abs(matmul(original(1:n,1:n,l),c(1:n,1:n,l))-eye))<1.d-12,'inverse residual')
     Call require(all(ipiv(:,l)>=[1,2,3]).and.all(ipiv(:,l)<=n),'packed pivot range')
  Enddo
  Call require(all(c(n+1:,:,:)==pad) .and. all(c(:,n+1:,:)==pad),'inverse padding')
  a=original
  a(1:n,2,3)=0
  !$omp target data map(tofrom:a,ipiv)
  Call la_zgetrf_batch(n,a,ld,pitch,ipiv,nw,info,method)
  !$omp end target data
  Call require(method==grouped .and. all(info==[0,0,2,0]),'isolated singular member')
  Write(*,'(a,4i3)') 'LU INFO=',info
  If (.not.initial) Then
#ifdef ALF_LA_ONEMKL
     Call require(Sync_bytes(SYNC_SETUP,'batch address lists')==0,'strided calls must not copy pointer lists')
#else
     Call require(Sync_bytes(SYNC_SETUP,'batch address lists')==merge(0,384,vendor_free),'address list bytes')
#endif
     Call require(Sync_bytes(SYNC_SETUP,'batch factor status')==48,'factor status bytes')
  Endif
  Call la_device_finalize()
  incomplete%batch_getrf=>lost_status
  Call la_set_device(incomplete)
  Call la_zgetrf_batch(n,a,ld,pitch,ipiv,nw,info,method)
  Call require(method==LA_BATCH_UNAVAILABLE,'missing completion')
  Call la_set_device(la_device_t())
  Call comm_finalize()
  Write(*,'(a)') 'batch PASS'
Contains
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,*) 'batch error ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine

  Subroutine system_data()
    a=pad
    b=pad
    Do l=1,nw
       Do j=1,n
          Do i=1,n
             a(i,j,l)=cmplx((i-2*j)*l,2*i+j*l,dp)/13
             b(i,j,l)=cmplx(2*j+l,i-3*l,dp)/9
          Enddo
          a(j,j,l)=a(j,j,l)+n+1
       Enddo
       If (mod(l,2)==0) a(1:n,1:n,l)=a([2,1,3],1:n,l)
    Enddo
  End Subroutine

  Subroutine products(count,ta,tb)
    Integer, intent(in) :: count
    Character, intent(in) :: ta,tb
    Do l=1,nw
       Do j=1,cols
          Do i=1,ld
             a(i,j,l)=cmplx(i+j*l,3*i-2*j+l,dp)/6
             b(i,j,l)=cmplx(3*l-j,i+j*l,dp)/7
          Enddo
       Enddo
    Enddo
    c=pad
    expected=c
    Do l=1,count
       Call la_zgemm(ta,tb,4,3,2,alpha,a(1,1,l),ld,b(1,1,l),ld,beta,expected(1,1,l),ld)
    Enddo
    !$omp target data map(to:a,b) map(tofrom:c)
    Call la_zgemm_batch(ta,tb,4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,pitch,count,method)
    Call la_device_sync()
    !$omp end target data
    Call require(method==merge(LA_BATCH_SINGLE,grouped,count==1),'product method')
    Call require(maxval(abs(c-expected))<1.d-12,'padded product '//ta//tb)
  End Subroutine

  Subroutine triangular(side,trans)
    Character, intent(in) :: side,trans
    c=b
    expected=b
    Do l=1,nw
       Call la_ztrsm(side,'U',trans,'N',n,n,one,a(1,1,l),ld,expected(1,1,l),ld)
    Enddo
    !$omp target data map(to:a) map(tofrom:c)
    Call la_ztrsm_batch(side,trans,n,a,ld,pitch,c,ld,pitch,nw,method)
    Call la_device_sync()
    !$omp end target data
    Call require(method==grouped .and. maxval(abs(c-expected))<1.d-12,'triangular solve')
  End Subroutine

  Subroutine invalid()
    expected=c
    Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,pitch,0,method)
    Call require(method==LA_BATCH_EMPTY,'empty batch')
    Call la_zgemm_batch('N','N',-1,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'negative dimension')
    Call la_zgemm_batch('C','N',4,3,2,alpha,a,ld,12_int64,b,ld,pitch,beta,c,ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'transposed pitch')
    Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,15_int64,nw,method)
    Call require(method==LA_BATCH_INVALID,'crossed output')
    Call la_zgemm_batch('N','T',4,3,2,alpha,a,ld,pitch,b,2,pitch,beta,c,ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'leading dimension')
    Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c,ld,pitch,huge(0),method)
    Call require(method==LA_BATCH_INVALID,'count overflow')
    Call la_zgeqrf_batch(n,a,ld,pitch,tau,huge(step),nw,info,method)
    Call require(method==LA_BATCH_INVALID,'tau overflow')
    Call la_zgetrf_batch(n,a,ld,1_int64,ipiv,nw,info,method)
    Call require(method==LA_BATCH_INVALID,'crossed factors')
    Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,pitch,b,ld,pitch,beta,c(:,:,:3),ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'short destination')
    Call la_zgemm_batch('N','N',4,3,2,alpha,a,ld,56_int64,b,ld,pitch,beta,c,ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'overlong pitch')
    Call la_zgeqrf_batch(n,a,ld,pitch,tau(:,1:3),step,nw,info,method)
    Call require(method==LA_BATCH_INVALID,'short reflector storage')
    Call la_zgetrf_batch(n,a,ld,pitch,ipiv(:,1:3),nw,info,method)
    Call require(method==LA_BATCH_INVALID,'short pivots')
    Call la_zgetrf_batch(n,a,ld,pitch,ipiv,nw,info(:3),method)
    Call require(method==LA_BATCH_INVALID,'short status vector')
    Call la_ztrsm_batch('L','C',n,a,ld,pitch,b(:,:,1:3),ld,pitch,nw,method)
    Call require(method==LA_BATCH_INVALID,'short rhs')
    Call la_zgetri_batch(n,a,ld,pitch,ipiv,c(:,:,1:3),ld,pitch,nw,info,method)
    Call require(method==LA_BATCH_INVALID,'short inverse')
    Call require(all(c==expected),'invalid request wrote output')
  End Subroutine
End Program
