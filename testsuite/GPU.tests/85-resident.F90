! Exercise actual mapped storage. A queued write touches every persistent family
! at a different offset for each owner. The reference uses only the logical ID.
#include "omp_capabilities.inc"
Program resident_test
  Use iso_fortran_env, only: int64, error_unit
  Use comm_mod, only: comm_init, comm_finalize
  Use accelerate_mod, only: Accel_init
  Use linalg_mod, only: la_device_finalize
  Use gpu_test_debug_mod, only: Test_debug_from_env
  Use device_memory_mod, only: Dev_map_g, Dev_resident_host_valid
  Use omp_lib, only: omp_is_initial_device
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use resident_layout_mod, only: resident_shape_t, resident_plan_t, Resident_plan
  Use device_memory_mod, only: Device_workspace, Dev_resident_map, Dev_resident_publish, Dev_resident_begin, &
       & Dev_resident_end, Dev_resident_fetch, Dev_resident_unmap, Dev_resident_check, &
       & G_d, nsigma_d, phase_d, prepared_d, udv_U, udv_V, udv_D, udv_det, udw_U, udw_V, udw_D, udw_det, &
       & acc, acc0, ob_vacc, tacc, tacc0, GT0_d, GTT_d, G0T_d, G00_d, Sync_bytes, Sync_reset, Sync_sweep, &
       & SYNC_SETUP, SYNC_RUN
  Implicit none
  Type(resident_shape_t) :: s
  Type(resident_plan_t) :: plan
  Type(Device_workspace) :: owner(4), stale
  Character(32) :: mode
  Integer :: ids(4), i, j, lo, hi, first, direction, width, count, f, cycle_no
  Integer(int64) :: matrices, expected, elements
  Logical :: initial
  Call comm_init()
  Call Accel_init()
  Call Test_debug_from_env()
  Call get_command_argument(1,mode)
  !$omp target map(from:initial)
  initial = omp_is_initial_device()
  !$omp end target
  Write(*,'(a,l1)') 'initial device=', initial
  width = 2
  count = 4
  If (mode == 'one') Then
     width = 1
     count = 1
  Endif
  If (mode == 'four') width = 4
  ids = [31,32,33,34]
  s%n=3
  s%nfl=2
  s%nfe=2
  s%nop=5
  s%ltrot=7
  s%nstm=3
  s%owners=count
  s%width=width
  s%first_id=ids(1)
  s%parameter_group=8
  s%sites=3
  s%bands=2
  s%eq_slots=2
  s%tau_slots=3
  s%times=4
  s%local_values=5
  s%with_tau=.true.
  s%shared_bytes=733
  s%backend_bytes=257
  s%scratch_bytes=137
  If (mode == 'overflow') s%n = huge(0)
  If (mode == 'nofields-size') Then
     s%nop=0
     s%ltrot=huge(0)
  Endif
  If (mode == 'negative-fields') s%nop=-1
  If (mode == 'sum') s%backend_bytes = huge(0_int64)
  If (mode == 'short') s%owners=3
  Call Resident_plan(s,plan)
  ! One G, the field history, phases, two draw values and five UDV blocks per flavour.
  matrices = 3*3*2 + 5*7 + 3 + 2*(3+2)*(2*3*3+3+1)
  elements = matrices + 2*(3*2*2+2) + 3*(3*4*2*2+2) + 5
  expected = count*(16*elements+2*8) + width*(4*3*3*2*16+137) + 733 + 257
  Call require(plan%total_bytes == expected, 'byte plan')
  If (mode == 'capacity') Call Dev_resident_map(s,free_limit=(5*expected-1)/4)
  If (mode == 'minimum') Then
     Call minimum()
  Else
     Call exercise()
  Endif
  Call la_device_finalize()
  Call comm_finalize()
Contains
  Subroutine exercise()
    Do cycle_no=1,2
       Call Sync_reset()
       Call Dev_resident_map(s,free_limit=(5*expected+3)/4)
       If (mode=='mixed') Then
          Call Dev_map_g(owner(1)%g)
          Call require(.false.,'double mapping succeeded')
       Endif
       Call Sync_reset()  ! backend initialisation is counted separately
       If (mode == 'setup') Call Dev_resident_begin(owner(1:width)%range, ids(:width),8,first)
       Do i=1,count
          f = 2*i-1
          G_d(:,:,f:f+1)=ids(i)
          nsigma_d(:,7*i-6:7*i)=ids(i)+10
          phase_d(:,i)=ids(i)+20
          prepared_d(:,i)=ids(i)+30
          udv_U(:,:,:,f:f+1)=ids(i)+40
          udv_V(:,:,:,f:f+1)=ids(i)+50
          udv_D(:,:,f:f+1)=ids(i)+60
          udv_det(:,f:f+1)=ids(i)+70
          udw_U(:,:,:,f:f+1)=ids(i)+80
          udw_V(:,:,:,f:f+1)=ids(i)+90
          udw_D(:,:,f:f+1)=ids(i)+100
          udw_det(:,f:f+1)=ids(i)+110
          Call Dev_resident_publish(owner(i)%range,ids(i),8)
          Call require(Dev_resident_host_valid(owner(i)%range,ids(i),8),'published')
          If (mode == 'partial' .and. i == width) Call Dev_resident_begin(owner(:width)%range, ids(:width),8,first)
       Enddo
       Call require(Sync_bytes(SYNC_SETUP,'') == count*(16*elements+16), 'initial upload')
       Call require(size(GT0_d,3)==2*width .and. size(G0T_d,3)==2*width .and. &
            & size(GTT_d,3)==2*width .and. size(G00_d,3)==2*width, 'concurrent tau scratch')
       If (mode == 'flavour') Call Dev_resident_check(owner(1)%range,31,8,2)
       If (mode == 'namespace') Call Dev_resident_check(owner(1)%range,31,7,1)
       If (mode == 'duplicate') Call Dev_resident_begin(owner(:2)%range,[31,31],8,first)
       If (mode == 'crossed') Call Dev_resident_begin(owner(2:3)%range,ids(2:3),8,first)
       If (mode == 'shrink') Call Dev_resident_begin(owner(:1)%range,ids(:1),8,first)
       If (mode == 'reuse' .and. cycle_no==2) Call Dev_resident_check(stale%range,31,8,1)
       stale%range=owner(1)%range
       Call Sync_sweep()
       Do direction=1,-1,-2
          Do j=1,count/width
             lo=1+(j-1)*width
             If (direction == -1) lo=count+1-j*width
             hi=lo+width-1
             Call Dev_resident_begin(owner(lo:hi)%range, ids(lo:hi),8,first)
             Call require(first==lo,'active group')
             Call enqueue(first,width,merge(1,2,direction==1))
             If (mode == 'pending') Call Dev_resident_fetch(owner(lo)%range,ids(lo),8)
             If (mode == 'teardown') Call Dev_resident_unmap(owner(:count)%range)
             Call Dev_resident_end(owner(lo:hi)%range)
             If (mode == 'stale') Call Dev_resident_check(stale%range,31,8,1)
          Enddo
       Enddo
       Call require(Sync_bytes(SYNC_RUN,'')==0,'slice traffic')
       Do i=count,1,-1
          Call require(.not.Dev_resident_host_valid(owner(i)%range,ids(i),8),'invalidated')
          Call Dev_resident_fetch(owner(i)%range,ids(i),8)
          Call require(Dev_resident_host_valid(owner(i)%range,ids(i),8),'checkpoint')
          f=2*i
          Call require(G_d(3,3,f)==ids(i)+3 .and. G_d(1,1,f-1)==ids(i),'G')
          Call require(nsigma_d(5,7*i)==ids(i)+13 .and. phase_d(3,i)==ids(i)+23 .and. &
               & prepared_d(2,i)==ids(i)+33, 'fields, phase and prepared draws')
          Call require(udv_U(3,3,3,f)==ids(i)+43 .and. udv_V(3,3,3,f)==ids(i)+53 .and. &
               & udv_D(3,3,f)==ids(i)+63 .and. udv_det(3,f)==ids(i)+73,'stack')
          Call require(udw_U(3,3,2,f)==ids(i)+83 .and. udw_V(3,3,2,f)==ids(i)+93 .and. &
               & udw_D(3,2,f)==ids(i)+103 .and. udw_det(2,f)==ids(i)+113,'working factors')
          Call require(acc(3,1,2,2,2*i)==3*i .and. acc0(2,2*i)==3*i .and. ob_vacc(5*i)==3*i .and. &
               & tacc(3,4,2,2,3*i)==3*i .and. tacc0(2,3*i)==3*i, 'observable owners')
       Enddo
       Call require(Sync_bytes(SYNC_RUN,'')==count*(16*elements+16),'checkpoint transfer')
       Call Dev_resident_unmap(owner(:count)%range)
       Call require(.not.allocated(G_d) .and. .not.allocated(udv_U) .and. .not.allocated(tacc),'teardown')
    Enddo
    Call require(mode=='one' .or. mode=='two' .or. mode=='four','missed negative control')
    Write(*,'(a,i0,a,i0,a,i0)') 'resident PASS width=',width,' owners=',count,' bytes=',expected
  End Subroutine
  Subroutine minimum()
    s=resident_shape_t(n=1,nfl=2,nfe=1,nop=1,ltrot=1,nstm=1,owners=2,width=2)
    Call Resident_plan(s,plan)
    ! Two owners with one effective flavour, no tau and one padding
    ! element in each empty observable array.
    Call require(plan%total_bytes==2*(16*(2+1+3+3*4)+16)+3*16,'empty slots')
    Call Dev_resident_map(s)
    Call require(.not.allocated(GT0_d) .and. .not.allocated(tacc),'tau off')
    G_d=1
    phase_d=1
    nsigma_d=1
    prepared_d=0
    udv_U=1
    udv_V=1
    udv_D=1
    udv_det=1
    udw_U=1
    udw_V=1
    udw_D=1
    udw_det=1
    Call Dev_resident_publish(owner(1)%range,0,0)
    Call Dev_resident_publish(owner(2)%range,1,0)
    Call Dev_resident_begin(owner(:2)%range,[0,1],0,first)
    Call Dev_resident_end(owner(:2)%range)
    Call Dev_resident_unmap(owner(:2)%range)
    Write(*,'(a)') 'resident PASS minimum'
  End Subroutine
  Subroutine require(ok,where)
    Logical, intent(in) :: ok
    Character(*), intent(in) :: where
    If (ok) Return
    Write(error_unit,*) 'Wrong result ',where
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine
  Subroutine enqueue(start,nw,delta)
    Integer, intent(in) :: start,nw,delta
    Integer :: k,u
    !$omp target teams distribute parallel do OMP_TARGET_TL nowait firstprivate(start,nw,delta) private(u)
    Do k=start,start+nw-1
       u=2*k
       G_d(3,3,u)=G_d(3,3,u)+delta
       nsigma_d(5,7*k)=nsigma_d(5,7*k)+delta
       phase_d(3,k)=phase_d(3,k)+delta
       prepared_d(2,k)=prepared_d(2,k)+delta
       udv_U(3,3,3,u)=udv_U(3,3,3,u)+delta
       udv_V(3,3,3,u)=udv_V(3,3,3,u)+delta
       udv_D(3,3,u)=udv_D(3,3,u)+delta
       udv_det(3,u)=udv_det(3,u)+delta
       udw_U(3,3,2,u)=udw_U(3,3,2,u)+delta
       udw_V(3,3,2,u)=udw_V(3,3,2,u)+delta
       udw_D(3,2,u)=udw_D(3,2,u)+delta
       udw_det(2,u)=udw_det(2,u)+delta
       acc(3,1,2,2,u)=acc(3,1,2,2,u)+delta*k
       acc0(2,u)=acc0(2,u)+delta*k
       ob_vacc(5*k)=ob_vacc(5*k)+delta*k
       tacc(3,4,2,2,3*k)=tacc(3,4,2,2,3*k)+delta*k
       tacc0(2,3*k)=tacc0(2,3*k)+delta*k
    Enddo
  End Subroutine
End Program
