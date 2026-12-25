! Unit test for qmc_walker_mod: Walker_layout, Walker_alloc and Walker_dealloc
! on a small model set with Set_model_for_testing (Ndim = 4, N_FL = 2,
! Ltrot = 10, Nwrap = 3; finite temperature, no projector).
! This program should exit successfully (return code 0).
Program Test_walker
#ifdef MPI
  Use mpi
#endif
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, N_FL_eff
  Use QMC_runtime_var, only: set_N_walkers
  Use field_state_mod, only: Fields_define_layout, field_view_t, Fields_views_valid
  Use Operator_mod, only: Operator
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, &
       &                    Walker_view
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none

  Type (qmc_walker_t), target :: walker, w1, w2
  Integer, allocatable :: seed1(:), seed2(:)
  Real (Kind=Kind(0.d0)) :: x, x_ref(2), y_ref(2)
  Type(field_view_t) :: left, right
  Integer :: k
  Type (Operator), dimension(:,:), allocatable :: Op_T, Op_V
  Integer :: n_fail, nf_eff, n
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  n_fail = 0

  allocate(Op_T(0,2), Op_V(0,2))
  Call Set_model_for_testing(4, 2, 1, 10, 0, .false., .false., Op_T, Op_V)
  Call Setup_flavor_map()

  ! Layout: 10 time slices in intervals of 3 -> NSTM = 4, Stab_nt = 0 3 6 9 10
  Call Walker_layout(walker, 10, 3)
  Call check(walker%NSTM == 4, "NSTM")
  Call check(all(walker%Stab_nt == [0, 3, 6, 9, 10]), "Stab_nt")
  Call check(lbound(walker%Stab_nt,1) == 0, "lbound Stab_nt")

  Call Walker_alloc(walker)
  Call check(all(shape(walker%GR) == [4, 4, 2]), "shape GR")
  Call walker%cgr%reset(4)
  Call walker%cgr%complete()
  Call check(all(shape(walker%Test) == [4, 4]), "shape Test")
  Call check(size(walker%Phase_array) == 2, "size Phase_array")
  Call check(N_FL_eff == 2, "N_FL_eff")
  Call check(size(walker%udvl) == N_FL_eff .and. size(walker%udvr) == N_FL_eff, "size udvl, udvr")
  Call check(all(shape(walker%udvst) == [4, N_FL_eff]), "shape udvst")
  do nf_eff = 1, N_FL_eff
     Call check(walker%udvl(nf_eff)%side == 'L' .or. walker%udvl(nf_eff)%side == 'l', "side udvl")
     Call check(walker%udvr(nf_eff)%side == 'R' .or. walker%udvr(nf_eff)%side == 'r', "side udvr")
     do n = 1, walker%NSTM
        Call check(allocated(walker%udvst(n,nf_eff)%U), "udvst allocated")
     enddo
  enddo

  walker%updates%pending%counts%accepted = 7
  walker%updates%gpu_counts%site_proposals = 19
  allocate(walker%updates%decisions(3))
  Call Walker_dealloc(walker)
  Call check(walker%updates%pending%counts%accepted == 0 .and. walker%updates%gpu_counts%site_proposals == 0 &
       & .and. .not.allocated(walker%updates%decisions), "released update storage and counters")
  Call check(.not. associated(walker%GR) .and. .not. allocated(walker%udvst) .and. &
       &     .not. allocated(walker%Stab_nt) .and. .not. allocated(walker%Phase_array), "deallocated")

  ! Both views stay live. Each stream has an uninterrupted intrinsic reference.
  Call set_N_walkers(2)
  Call random_seed(size=k)
  allocate(seed1(k), seed2(k))
  seed1 = [(12345 + 7*n, n = 1, k)]
  seed2 = [(54321 + 3*n, n = 1, k)]
  Call random_seed(put=seed1)
  Call random_number(x_ref(1))
  Call random_number(x_ref(2))
  Call random_seed(put=seed2)
  Call random_number(y_ref(1))
  Call random_number(y_ref(2))

  Call Fields_define_layout([1,4], [1,3])
  Call w1%sigma%make(2, 3, shared=.true.)
  w1%sigma%f = cmplx(1.d0, 0.d0, kind(0.d0))
  w1%sigma%restart_cache = [1.d0, 3.d0]
  Call w1%rng%restore(seed1,0,0)
  w1%report%parameter_group = 0
  w1%report%logical_id = 0
  left = Walker_view(w1)
  x = left%rng%uniform()
  Call check(x == x_ref(1), "first draw of walker 1")
  Call check(allocated(w1%sigma%f) .and. .not. allocated(w1%sigma%local_type), "walker retains its fields")

  Call w2%sigma%make_like(w1%sigma)
  Call check(w2%sigma%t(2) == 4 .and. w1%sigma%flip_protocol(2) == 3, "common layout")
  Call check(.not. allocated(w2%sigma%local_protocol), "no per-walker layout copy")
  Call check(.not. Fields_views_valid([field_view_t(w1%sigma),field_view_t(w2%sigma)], 2, .true.), "missing streams")
  Call check(.not. Fields_views_valid([field_view_t()], 1), "missing fields")
  w2%sigma%restart_cache = [2.d0, 4.d0]
  w2%sigma%f = cmplx(-1.d0, 0.d0, kind(0.d0))
  w2%logical_id = 1
  Call w2%rng%restore(seed2,0,1)
  w2%report%parameter_group = 0
  w2%report%logical_id = 1
  right = Walker_view(w2)
  x = right%rng%uniform()
  Call check(x == y_ref(1), "first draw of walker 2")
  Call check(Fields_views_valid([right,left], 2, .true.), "reversed views")
  Call check(associated(left%report,w1%report) .and. associated(right%report,w2%report), "report owners")
  Call check(associated(left%updates,w1%updates) .and. associated(right%updates,w2%updates), "work owners")
  Call check(all(left%sigma%f == cmplx(1.d0, 0.d0, kind(0.d0))), "fields of walker 1")
  x = left%rng%uniform()
  Call check(x == x_ref(2), "random stream of walker 1 continues bitwise")
  x = right%rng%uniform()
  Call check(x == y_ref(2), "random stream of walker 2 continues bitwise")
  Call check(all(right%sigma%f == cmplx(-1.d0, 0.d0, kind(0.d0))), "fields of walker 2")
  Call check(all(w1%sigma%restart_cache == [1.d0,3.d0]), "walker 1 cache")
  Call w1%sigma%clear()
  Call check(.not. allocated(w1%sigma%restart_cache), "cache released")
  Call check(all(w2%sigma%restart_cache == [2.d0,4.d0]), "walker 2 cache")
  Call w2%sigma%clear()
  Call set_N_walkers(1)

  Call Clear_Ham_state()

  If (n_fail > 0) then
     Write(error_unit,*) "walker test: ", n_fail, " failure(s)"
     Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) "walker test passed"

contains

  Subroutine check(ok, label)
    Logical, intent(in) :: ok
    Character(len=*), intent(in) :: label
    If (.not. ok) then
       Write(error_unit,*) "FAIL ", label
       n_fail = n_fail + 1
    endif
  end Subroutine check

End Program Test_walker
