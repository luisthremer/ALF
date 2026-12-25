! The equal-time measurement shell (luisthremer/ALF#505); usage and expectation: at the program below.
Module measure_shell_faults
  !> Two planted faults of the slot measure, for groups of any width; every other lane is measured as it should be.
  Use field_state_mod, only: field_view_t
  Use slot_measure_mod, only: Measure_workspace
  Use measure_mod, only: Measure_eq_host, Measure_tau_host
  Use accelerate_mod, only: Measure_add
  Use accel_config_mod, only: ACCEL_STABLE
  Use Hamiltonian_main, only: ham, Observable_destination, reconstruction_needed
  Use Observables, only: observable_set
  Implicit none
  Integer, parameter, private :: dp = Kind(0.d0)
  Integer, parameter :: VICTIM = 2           !< logical ID of walker 3
  Complex (dp) :: wrong_phase                !< the phase of walker 2
Contains
  Subroutine Faults_offer()
    Call Measure_add('fault-weight', weight_eq, Measure_tau_host, ACCEL_STABLE, .false., takes_group=.true.)
    Call Measure_add('fault-half-step', half_step_eq, Measure_tau_host, ACCEL_STABLE, .false., takes_group=.true.)
  End Subroutine Faults_offer

  Subroutine weight_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Complex (dp), allocatable :: planted(:)     ! a named copy, see "Named copies" at the program
    Integer :: w
    Allocate (planted(nw))
    Do w = 1, nw
       planted(w) = phase(w)
       If (lanes(w)%logical_id == VICTIM) planted(w) = wrong_phase
    Enddo
    Call Measure_eq_host(measure, lanes, G, n, nfl, nw, planted, ntau, weight)
  End Subroutine weight_eq

  Subroutine half_step_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Type (observable_set), pointer :: dest
    Complex (dp), allocatable :: raw(:,:,:)
    Integer :: w
    Do w = 1, nw
       If (lanes(w)%logical_id /= VICTIM) then
          Call Measure_eq_host(measure, lanes(w:w), G(:,:,:,w:w), n, nfl, 1, phase(w:w), ntau, weight)
          Cycle
       Endif
       raw = G(:,:,:,w)
       If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, raw)
       dest => Observable_destination(lanes(w)%logical_id)
       Call ham%Obser(lanes(w)%sigma, dest%scal, dest%local, dest%eq, raw, phase(w), ntau, weight)
    Enddo
  End Subroutine half_step_eq
End Module measure_shell_faults

!> The equal-time measurement step of the sweep (Measure_slice) on real models: four walkers in groups of 1, 2 and 4, and
!> one walker alone, against the route a single walker had before the shell (Measure_as_before: half step, reconstruction,
!> ham%Obser, one walker at a time into a set of the test). Every number of every set is compared bit for bit.
!> A difference is reported with the walker, the part, the first index, both values and the largest difference, and once
!> more read element by element: if the second reading finds none, the arrays agree and the first reading of the test was
!> wrong. The report changes no verdict. All widths run before the test fails.
!> Named copies: no array constructor, array-valued function result or array expression is passed directly as an actual
!> argument in this file; each goes into a local array first (flat1, flat3, flat4, flat_count). nvfortran 24.9 can hand
!> the callee a wrong array descriptor for such a temporary (docs/KNOWN_ISSUES.md MG8; suspected in pull request #541).
!> Usage: measure_shell vanilla|tv|hubbard|kondo  symm|plain  compare|fault-weight|fault-half-step|no-owner
Program measure_shell
  Use, intrinsic :: iso_fortran_env, only: error_unit, int64
  Use measure_shell_faults, only: Faults_offer, VICTIM, wrong_phase
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use QMC_runtime_var, only: set_QMC_runtime_default_var
  Use Control, only: Control_init
  Use Fields_mod, only: Fields_init
  Use field_state_mod, only: Fields_define_layout
  Use Hop_mod, only: Hop_mod_init, Hop_mod_Symm
  Use Observables, only: observable_set
  Use Hamiltonian_main, only: Set_Group_Comm, Alloc_Ham, ham, Validate_Ham_Variables, Setup_flavor_map, Op_V, Ndim, N_FL, &
       &                      Ltrot, Symm, reconstruction_needed, Obs_scal, Obs_local, Obs_eq, Obs_tau, &
       &                      Setup_observable_owners, Clear_observable_owners, Pool_observables
  Use measure_mod, only: Measure_declare_settings
  Use program_variant_mod, only: Tempering_folder
  Use accelerate_mod, only: Measure_pick
  Use slot_walker_sync_mod, only: Walker_sync_declare_settings, Walker_sync_pick
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc
  Use qmc_group_mod, only: walker_group_t, Group_make, Group_free
  Use slice_measure_mod, only: Measure_slice
  Implicit none

  Integer, parameter :: dp = Kind(0.d0)
  Character (len=16) :: model, form, mode
  Character (len=40) :: route          ! the grouping that runs, for the report
  Logical :: failed = .false.
  Integer :: bad(4)

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, model)
  Call get_command_argument(2, form)
  Call get_command_argument(3, mode)
  Call setup()
  Select Case (trim(mode))
  Case ('compare')
     route = 'one walker alone'
     Call run(1, 1, .true., bad(1:1))
     Call verdict(bad(1:1))
     route = 'groups of one walker'
     Call run(4, 1, .true., bad)
     Call verdict(bad)
     route = 'groups of one walker, loop'
     Call run(4, 1, .false., bad)
     Call verdict(bad)
     route = 'groups of two walkers'
     Call run(4, 2, .true., bad)
     Call verdict(bad)
     route = 'one group of four walkers'
     Call run(4, 4, .true., bad)
     Call verdict(bad)
     If (failed) Call fail('the shell and the older route differ')
  Case ('fault-weight', 'fault-half-step')
     Call Measure_pick(trim(mode))
     route = 'one group of four walkers'
     Call run(4, 4, .true., bad)
     If (bad(VICTIM+1) == 0) Call fail('the planted fault was not seen')
     bad(VICTIM+1) = 0
     If (maxval(bad) > 0) Call fail('the planted fault reached another walker')
  Case ('no-owner')
     Call run(1, 1, .true., bad(1:1))
     Call fail('NOT STOPPED')
  Case default
     Call fail('usage: measure_shell <model> symm|plain compare|fault-weight|fault-half-step|no-owner')
  End Select
  Write (*,'(6A)') 'measure_shell ', trim(model), ' ', trim(form), ' ', trim(mode)//': OK'
  Call comm_finalize()

Contains

  Subroutine fail(reason)
    Character (len=*), intent(in) :: reason
    Write (error_unit,'(2A)') 'measure_shell rejected: ', reason
    Error stop 1
  End Subroutine fail

  Subroutine verdict(bad)
    Integer, intent(in) :: bad(:)
    If (maxval(bad) == 0) return           ! counts, never negative
    failed = .true.
    Write (error_unit,'(3A,4(1X,I0))') 'measure_shell: ', trim(route), ': differing numbers per walker', bad
  End Subroutine verdict

  Subroutine setup()
    Character (len=128) :: own, grid
    Character (len=64) :: ham_name
    Integer :: io, nfl_want
    Logical :: recon_want

    recon_want = .false.
    grid = 'Symm = '//merge('.T.', '.F.', form == 'symm')//', Dtau = 0.1d0, Beta = 0.6d0'
    nfl_want = 1
    Select Case (trim(model))
    Case ('vanilla')
       ham_name = 'Hubbard_Plain_Vanilla'; nfl_want = 2; recon_want = .true.
       own = 'Ham_chem = 0.d0, Ham_U = 4.d0, '//grid        ! this model reads the time grid from its own block
    Case ('tv')
       ham_name = 'tV'; own = 'ham_V = -1.d0'
    Case ('hubbard')
       ham_name = 'Hubbard'; own = 'Mz = .T., Ham_U = 4.d0, Ham_chem = 0.3d0'; nfl_want = 2
    Case ('kondo')
       ham_name = 'Kondo'; own = 'ham_Uf = 1.d0'
    Case default
       Call fail('unknown model')
    End Select
    Open (newunit=io, file=Tempering_folder(0)//'parameters', status='replace', action='write')
    Write (io,'(A)') '&VAR_lattice'
    Write (io,'(3A)') ' Lattice_type = "', trim(merge('Bilayer_square', 'Square        ', model == 'kondo')), '", L1 = 2, L2 = 2'
    Write (io,'(A)') '/', '&VAR_Model_Generic'
    Write (io,'(2A)') ' Checkerboard = .F., ', trim(grid)
    Write (io,'(A)') '/', '&VAR_'//trim(ham_name), ' '//trim(own), '/'
    Close (io)
    Call set_QMC_runtime_default_var()
    Call Control_init(comm_world())
    Call Alloc_Ham(ham_name)
    Call ham%Ham_set()
    Call Validate_Ham_Variables()
    Call Setup_flavor_map()
    Call Fields_init(1.d0)
    Call Fields_define_layout(Op_V(:,1)%type, Op_V(:,1)%flip_protocol)
    Call Hop_mod_init()
    Call Walker_sync_declare_settings()
    Call Walker_sync_pick('host')
    Call Measure_declare_settings()
    Call Faults_offer()
    Call Measure_pick('host')
    If (N_FL /= nfl_want .or. (reconstruction_needed .neqv. recon_want) .or. (Symm .neqv. form == 'symm')) &
         & Call fail('control: not the model this case is meant for')
  End Subroutine setup

  !> A Green function of walker w that no symmetry relates to another one: the comparison is on numbers, not on physics.
  Subroutine fill(G, w, step)
    Complex (dp), intent(out) :: G(:,:,:)
    Integer, intent(in) :: w, step
    Integer :: i, j, nf
    Do nf = 1, size(G,3)
       Do j = 1, size(G,2)
          Do i = 1, size(G,1)
             G(i,j,nf) = cmplx(sin(1.3d0*i+0.7d0*j+1.9d0*w+0.11d0*step+nf), cos(0.9d0*i*j+0.6d0*w+0.13d0*step-nf), dp)
          Enddo
       Enddo
    Enddo
  End Subroutine fill

  !> Phases with a sign and an imaginary part, different for every walker.
  Pure Complex (dp) Function phase_of(w)
    Integer, intent(in) :: w
    Real (dp), parameter :: angle(4) = [0.4d0, 2.6d0, -0.9d0, 3.5d0]
    phase_of = exp(cmplx(0.d0, angle(w), dp))
  End Function phase_of

  !> The measurement of one walker before the shell (8092b01e, measure_mod, one lane): the independent expectation.
  Subroutine Measure_as_before(walker, set, G, ntau)
    Type (qmc_walker_t), intent(in) :: walker
    Type (observable_set), intent(inout) :: set
    Complex (dp), intent(inout) :: G(Ndim,Ndim,N_FL)
    Integer, intent(in) :: ntau
    Complex (dp), allocatable :: half(:,:,:)
    If (Symm) then
       Allocate (half(Ndim,Ndim,N_FL))
       Call Hop_mod_Symm(half, G, ntau)
       If (reconstruction_needed) Call ham%GR_reconstruction(walker%sigma, half)
       Call ham%Obser(walker%sigma, set%scal, set%local, set%eq, half, walker%Phase, ntau, 1.d0)
    Else
       If (reconstruction_needed) Call ham%GR_reconstruction(walker%sigma, G)
       Call ham%Obser(walker%sigma, set%scal, set%local, set%eq, G, walker%Phase, ntau, 1.d0)
    Endif
  End Subroutine Measure_as_before

  !> Three measurements of nw walkers in groups of the given width. bad(w): numbers of walker w that differ.
  Subroutine run(nw, width, one_call, bad)
    Integer, intent(in) :: nw, width
    Logical, intent(in) :: one_call
    Integer, intent(out) :: bad(nw)
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t), allocatable :: groups(:)
    Type (observable_set), allocatable :: ref(:)
    Complex (dp), allocatable :: G(:,:,:,:), got(:), want(:)
    Integer, parameter :: slices(3) = [1, 4, 0]
    Integer :: w, ig, step, words

    bad = 0
    wrong_phase = phase_of(2)
    Allocate (walkers(nw), groups(nw/width), ref(nw), G(Ndim,Ndim,N_FL,nw))
    Do w = 1, nw
       walkers(w)%logical_id = w-1
       walkers(w)%report%logical_id = w-1
       walkers(w)%report%parameter_group = 0
       Call walkers(w)%rng%fresh(4711+13*w, 0, w-1)
       Call walkers(w)%sigma%make(size(Op_V,1), Ltrot)
       walkers(w)%sigma%local_type = Op_V(:,1)%type
       walkers(w)%sigma%local_protocol = Op_V(:,1)%flip_protocol
       walkers(w)%sigma%f = cmplx(merge(1,-1,mod(w,2)==0), 0, dp)
       Call Walker_layout(walkers(w), Ltrot, 2)
    Enddo
    Do ig = 1, size(groups)
       Call Group_make(groups(ig), (ig-1)*width+1, walkers((ig-1)*width+1:ig*width))
    Enddo
    Do w = 1, nw
       Call Walker_alloc(walkers(w))
       walkers(w)%Phase = phase_of(w)
    Enddo
    Call ham%Alloc_obs(0)
    Do w = 1, nw
       Call ref(w)%copy_layout(Obs_scal, Obs_local, Obs_eq, Obs_tau, w)
       Call ref(w)%reset()
    Enddo
    If (mode /= 'no-owner') Call Setup_observable_owners(walkers%obs, walkers%logical_id)
    Call ham%Init_obs(0)

    Do step = 1, size(slices)
       Do w = 1, nw
          Call fill(G(:,:,:,w), w, step)
          walkers(w)%GR = G(:,:,:,w)
          Call Measure_as_before(walkers(w), ref(w), G(:,:,:,w), slices(step))
       Enddo
       Do ig = 1, size(groups)
          Call Measure_slice(groups(ig), slices(step), one_call)
       Enddo
       Do w = 1, nw
          ig = (w-1)/width+1
          Call flat3(walkers(w)%GR, got)
          Call flat3(G(:,:,:,w), want)
          words = differ(got, want, w, 'G', step)
          bad(w) = bad(w) + words
          If (words > 0) Call look_green(walkers(w), groups(ig), w-(ig-1)*width, G(:,:,:,w), w)
       Enddo
    Enddo

    Do w = 1, nw
       If (.not. associated(walkers(w)%obs%data)) Call fail('a walker without its own observable set')
       bad(w) = bad(w) + compare(walkers(w)%obs%data, ref(w), w)
       If (w > 1) then
          If (compare(ref(w), ref(1), 0) == 0) Call fail('control: two walkers measure the same')
       Endif
    Enddo
    If (nw == 1) then
       ! the sum over one set is that set, also in the sign of a zero
       Call Pool_observables()
       Associate (own => walkers(1)%obs%data)
          Do ig = 1, size(own%scal)
             Call flat1(Obs_scal(ig)%Obs_vec, got)
             Call flat1(own%scal(ig)%Obs_vec, want)
             bad(1) = bad(1) + differ(got, want, 1, 'sum of scalar', ig)
             If (Obs_scal(ig)%N /= size(slices)) Call fail('count of a scalar observable')
          Enddo
          Do ig = 1, size(own%eq)
             Call flat4(Obs_eq(ig)%Obs_Latt, got)
             Call flat4(own%eq(ig)%Obs_Latt, want)
             bad(1) = bad(1) + differ(got, want, 1, 'sum of eq', ig)
             Call flat1(Obs_eq(ig)%Obs_Latt0, got)
             Call flat1(own%eq(ig)%Obs_Latt0, want)
             bad(1) = bad(1) + differ(got, want, 1, 'sum of eq background', ig)
             If (Obs_eq(ig)%N /= size(slices)) Call fail('count of an equal-time observable')
          Enddo
       End Associate
    Endif

    Do w = 1, nw
       Call ref(w)%release()
       Call Walker_dealloc(walkers(w))
    Enddo
    Do ig = 1, size(groups)
       Call Group_free(groups(ig))
    Enddo
    Call Clear_observable_owners(walkers%obs)
  End Subroutine run

  Pure Logical Function same(x, y)
    Complex (dp), intent(in) :: x, y
    Integer (int64) :: ix(2), iy(2)
    ix = transfer(x, ix)
    iy = transfer(y, iy)
    same = ix(1) == iy(1) .and. ix(2) == iy(2)
  End Function same

  !> Copies of an array in one dimension, element order, for differ.
  Subroutine flat1(a, x)
    Complex (dp), intent(in) :: a(:)
    Complex (dp), allocatable, intent(out) :: x(:)
    Integer :: i
    Allocate (x(size(a)))
    Do i = 1, size(a)
       x(i) = a(i)
    Enddo
  End Subroutine flat1

  Subroutine flat3(a, x)
    Complex (dp), intent(in) :: a(:,:,:)
    Complex (dp), allocatable, intent(out) :: x(:)
    Integer :: i, j, k, n
    Allocate (x(size(a)))
    n = 0
    Do k = 1, size(a,3)
       Do j = 1, size(a,2)
          Do i = 1, size(a,1)
             n = n + 1
             x(n) = a(i,j,k)
          Enddo
       Enddo
    Enddo
  End Subroutine flat3

  Subroutine flat4(a, x)
    Complex (dp), intent(in) :: a(:,:,:,:)
    Complex (dp), allocatable, intent(out) :: x(:)
    Integer :: i, j, k, l, n
    Allocate (x(size(a)))
    n = 0
    Do l = 1, size(a,4)
       Do k = 1, size(a,3)
          Do j = 1, size(a,2)
             Do i = 1, size(a,1)
                n = n + 1
                x(n) = a(i,j,k,l)
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine flat4

  !> Sign and count of a channel.
  Subroutine flat_count(sign, n, x)
    Real (dp), intent(in) :: sign
    Integer, intent(in) :: n
    Complex (dp), allocatable, intent(out) :: x(:)
    Allocate (x(1))
    x(1) = cmplx(sign, n, dp)
  End Subroutine flat_count

  !> Number of 8-byte words that differ. Reports the first and the largest difference of walker w; w = 0: no report.
  Integer Function differ(a, b, w, part, channel)
    Complex (dp), intent(in) :: a(:), b(:)
    Integer, intent(in) :: w, channel
    Character (len=*), intent(in) :: part
    Integer (int64) :: ia(2), ib(2)
    Real (dp) :: largest
    Integer :: i
    differ = size(a)
    If (size(a) == size(b)) then
       differ = 0
       largest = 0.d0
       Do i = 1, size(a)
          ia = transfer(a(i), ia)
          ib = transfer(b(i), ib)
          If (ia(1) /= ib(1)) differ = differ + 1
          If (ia(2) /= ib(2)) differ = differ + 1
          largest = max(largest, abs(a(i)-b(i)))
       Enddo
    Endif
    If (differ == 0 .or. w == 0) return
    Write (error_unit,'(4A,I0,3A,I0,A,I0,A,2(1X,I0))') 'measure_shell: ', trim(route), ', ', 'walker ', w, ', ', part, ' ', &
         & channel, ': ', differ, ' words differ, sizes', size(a), size(b)
    If (size(a) /= size(b)) return
    Do i = 1, size(a)
       If (same(a(i), b(i))) cycle
       Write (error_unit,'(A,I0,2(A,2ES25.16E3),A,ES10.2E3)') '   first at ', i, ': shell', a(i), ' older route', b(i), &
            & ' largest difference', largest
       return
    Enddo
  End Function differ

  !> The Green function of a walker once more, read by its indices: through the walker, through the array of the group,
  !> and from a copy made by assignment.
  Subroutine look_green(walker, group, lane, want, w)
    Type (qmc_walker_t), intent(in) :: walker
    Type (walker_group_t), intent(in) :: group
    Integer, intent(in) :: lane, w
    Complex (dp), intent(in) :: want(Ndim,Ndim,N_FL)
    Complex (dp), allocatable :: copy(:,:,:)
    Integer :: i, j, nf, n(3)
    Allocate (copy(Ndim,Ndim,N_FL))
    copy = walker%GR
    n = 0
    Do nf = 1, N_FL
       Do j = 1, Ndim
          Do i = 1, Ndim
             If (.not. same(walker%GR(i,j,nf), want(i,j,nf))) n(1) = n(1) + 1
             If (.not. same(group%ctx%G(i,j,nf,lane), want(i,j,nf))) n(2) = n(2) + 1
             If (.not. same(copy(i,j,nf), want(i,j,nf))) n(3) = n(3) + 1
          Enddo
       Enddo
    Enddo
    Write (error_unit,'(A,I0,A,3(1X,I0))') '   element by element, G of walker ', w, &
         & ': differing through the walker, the group, a copy:', n
  End Subroutine look_green

  !> The observables once more, read by their indices.
  Subroutine look_sets(a, b, w)
    Type (observable_set), intent(in) :: a, b
    Integer, intent(in) :: w
    Integer :: i, j, k1, k2, k3, k4, n(4)
    n = 0
    Do i = 1, size(a%scal)
       Do j = 1, size(a%scal(i)%Obs_vec)
          If (.not. same(a%scal(i)%Obs_vec(j), b%scal(i)%Obs_vec(j))) n(1) = n(1) + 1
       Enddo
       If (a%scal(i)%N /= b%scal(i)%N .or. a%scal(i)%Ave_Sign /= b%scal(i)%Ave_Sign) n(4) = n(4) + 1
    Enddo
    Do i = 1, size(a%eq)
       Do k4 = 1, size(a%eq(i)%Obs_Latt,4)
          Do k3 = 1, size(a%eq(i)%Obs_Latt,3)
             Do k2 = 1, size(a%eq(i)%Obs_Latt,2)
                Do k1 = 1, size(a%eq(i)%Obs_Latt,1)
                   If (.not. same(a%eq(i)%Obs_Latt(k1,k2,k3,k4), b%eq(i)%Obs_Latt(k1,k2,k3,k4))) n(2) = n(2) + 1
                Enddo
             Enddo
          Enddo
       Enddo
       Do j = 1, size(a%eq(i)%Obs_Latt0)
          If (.not. same(a%eq(i)%Obs_Latt0(j), b%eq(i)%Obs_Latt0(j))) n(3) = n(3) + 1
       Enddo
       If (a%eq(i)%N /= b%eq(i)%N .or. a%eq(i)%Ave_Sign /= b%eq(i)%Ave_Sign) n(4) = n(4) + 1
    Enddo
    Write (error_unit,'(A,I0,A,4(1X,I0))') '   element by element, observables of walker ', w, &
         & ': differing scalar, eq, eq background, counts and signs:', n
  End Subroutine look_sets

  !> Differing words of two sets, reported for walker w; w = 0: no report.
  Integer Function compare(a, b, w) result(bad)
    Type (observable_set), intent(in) :: a, b
    Integer, intent(in) :: w
    Complex (dp), allocatable :: got(:), want(:)
    Integer :: i
    bad = 0
    If ((allocated(a%scal) .neqv. allocated(b%scal)) .or. (allocated(a%local) .neqv. allocated(b%local)) .or. &
         & (allocated(a%eq) .neqv. allocated(b%eq))) Call fail('layout of a set')
    If (.not. allocated(a%scal) .or. .not. allocated(a%eq)) Call fail('control: a model without observables')
    Do i = 1, size(a%scal)
       Call flat1(a%scal(i)%Obs_vec, got)
       Call flat1(b%scal(i)%Obs_vec, want)
       bad = bad + differ(got, want, w, 'scalar', i)
       Call flat_count(a%scal(i)%Ave_Sign, a%scal(i)%N, got)
       Call flat_count(b%scal(i)%Ave_Sign, b%scal(i)%N, want)
       bad = bad + differ(got, want, w, 'scalar sign and count', i)
    Enddo
    Do i = 1, size(a%eq)
       Call flat4(a%eq(i)%Obs_Latt, got)
       Call flat4(b%eq(i)%Obs_Latt, want)
       bad = bad + differ(got, want, w, 'eq', i)
       Call flat1(a%eq(i)%Obs_Latt0, got)
       Call flat1(b%eq(i)%Obs_Latt0, want)
       bad = bad + differ(got, want, w, 'eq background', i)
       Call flat_count(a%eq(i)%Ave_Sign, a%eq(i)%N, got)
       Call flat_count(b%eq(i)%Ave_Sign, b%eq(i)%N, want)
       bad = bad + differ(got, want, w, 'eq sign and count', i)
    Enddo
    If (allocated(a%local)) then
       Do i = 1, size(a%local)
          Call flat3(a%local(i)%Obs_Latt, got)
          Call flat3(b%local(i)%Obs_Latt, want)
          bad = bad + differ(got, want, w, 'local', i)
          Call flat_count(a%local(i)%Ave_Sign, a%local(i)%N, got)
          Call flat_count(b%local(i)%Ave_Sign, b%local(i)%N, want)
          bad = bad + differ(got, want, w, 'local sign and count', i)
       Enddo
    Endif
    If (bad > 0 .and. w > 0) Call look_sets(a, b, w)
  End Function compare
End Program measure_shell
