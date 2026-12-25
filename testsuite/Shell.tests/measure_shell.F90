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
    Call Measure_eq_host(measure, lanes, G, n, nfl, nw, merge(wrong_phase, phase, lanes(1:nw)%logical_id == VICTIM), &
         &               ntau, weight)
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
  Integer :: bad(4)

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, model)
  Call get_command_argument(2, form)
  Call get_command_argument(3, mode)
  Call setup()
  Select Case (trim(mode))
  Case ('compare')
     Call run(1, 1, .true., bad(1:1))
     If (any(bad(1:1) /= 0)) Call fail('one walker alone')
     Call run(4, 1, .true., bad)
     If (any(bad /= 0)) Call fail('groups of one walker')
     Call run(4, 1, .false., bad)
     If (any(bad /= 0)) Call fail('groups of one walker, loop over the walkers')
     Call run(4, 2, .true., bad)
     If (any(bad /= 0)) Call fail('groups of two walkers')
     Call run(4, 4, .true., bad)
     If (any(bad /= 0)) Call fail('one group of four walkers')
  Case ('fault-weight', 'fault-half-step')
     Call Measure_pick(trim(mode))
     Call run(4, 4, .true., bad)
     If (bad(VICTIM+1) == 0) Call fail('the planted fault was not seen')
     bad(VICTIM+1) = 0
     If (any(bad /= 0)) Call fail('the planted fault reached another walker')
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
    Complex (dp), allocatable :: G(:,:,:,:)
    Integer, parameter :: slices(3) = [1, 4, 0]
    Integer :: w, ig, step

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
          bad(w) = bad(w) + differ([walkers(w)%GR], [G(:,:,:,w)])
       Enddo
    Enddo

    Do w = 1, nw
       If (.not. associated(walkers(w)%obs%data)) Call fail('a walker without its own observable set')
       bad(w) = bad(w) + compare(walkers(w)%obs%data, ref(w))
       If (w > 1) then
          If (compare(ref(w), ref(1)) == 0) Call fail('control: two walkers measure the same')
       Endif
    Enddo
    If (nw == 1) then
       ! the sum over one set is that set, also in the sign of a zero
       Call Pool_observables()
       Associate (own => walkers(1)%obs%data)
          Do ig = 1, size(own%scal)
             bad(1) = bad(1) + differ([Obs_scal(ig)%Obs_vec], [own%scal(ig)%Obs_vec])
             If (Obs_scal(ig)%N /= size(slices)) Call fail('count of a scalar observable')
          Enddo
          Do ig = 1, size(own%eq)
             bad(1) = bad(1) + differ([Obs_eq(ig)%Obs_Latt], [own%eq(ig)%Obs_Latt]) &
                  &          + differ([Obs_eq(ig)%Obs_Latt0], [own%eq(ig)%Obs_Latt0])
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

  !> Number of entries whose bits differ.
  Integer Function differ(a, b)
    Complex (dp), intent(in) :: a(:), b(:)
    differ = size(a)
    If (size(a) == size(b)) differ = count(transfer(a, [0_int64]) /= transfer(b, [0_int64]))
  End Function differ

  Integer Function compare(a, b) result(bad)
    Type (observable_set), intent(in) :: a, b
    Integer :: i
    bad = 0
    If ((allocated(a%scal) .neqv. allocated(b%scal)) .or. (allocated(a%local) .neqv. allocated(b%local)) .or. &
         & (allocated(a%eq) .neqv. allocated(b%eq))) Call fail('layout of a set')
    If (.not. allocated(a%scal) .or. .not. allocated(a%eq)) Call fail('control: a model without observables')
    Do i = 1, size(a%scal)
       bad = bad + differ([a%scal(i)%Obs_vec, cmplx(a%scal(i)%Ave_Sign, a%scal(i)%N, dp)], &
            &             [b%scal(i)%Obs_vec, cmplx(b%scal(i)%Ave_Sign, b%scal(i)%N, dp)])
    Enddo
    Do i = 1, size(a%eq)
       bad = bad + differ([a%eq(i)%Obs_Latt], [b%eq(i)%Obs_Latt]) + differ([a%eq(i)%Obs_Latt0], [b%eq(i)%Obs_Latt0]) &
            &    + differ([cmplx(a%eq(i)%Ave_Sign, a%eq(i)%N, dp)], [cmplx(b%eq(i)%Ave_Sign, b%eq(i)%N, dp)])
    Enddo
    If (.not. allocated(a%local)) return
    Do i = 1, size(a%local)
       bad = bad + differ([a%local(i)%Obs_Latt], [b%local(i)%Obs_Latt]) &
            &    + differ([cmplx(a%local(i)%Ave_Sign, a%local(i)%N, dp)], [cmplx(b%local(i)%Ave_Sign, b%local(i)%N, dp)])
    Enddo
  End Function compare
End Program measure_shell
