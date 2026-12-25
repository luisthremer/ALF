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

!> @brief Decide on the generator before any walker starts.
!> @details The policy consumes a validated inventory summary. It has no access to live
!> streams or files. Versioned inputs are test cases until complete checkpoint support.
Module rng_selection_mod
  Use, intrinsic :: iso_fortran_env, only: error_unit
  Use Random_Wrap, only: RNG_FORTRAN, RNG_PHILOX, RNG_FORTRAN_VERSION, RNG_PHILOX_VERSION, RNG_STATE_VERSION
  Use accel_config_mod, only: Accel_declare_text, Accel_get_text, ACCEL_STABLE
  Use comm_mod, only: comm_world, comm_world_size, comm_world_rank, comm_barrier, comm_bcast, comm_allreduce_sum_i4
  Use fs_mod, only: Remove_path
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Private
  Public :: Rng_declare_settings, Rng_requests_philox, Rng_startup, Rng_write_info
  Public :: rng_inventory_t, rng_support_t, rng_selection_t, Rng_select, Rng_agree, RNG_START, RNG_RESUME

  Integer, parameter :: RNG_START=1, RNG_RESUME=2

  ! Format zero means no stored state. For legacy inputs the native versions
  ! describe the current reader. They cannot identify the original runtime.
  Type rng_inventory_t
     Integer :: format_version=0, algorithm=0, stream_version=0, state_version=0
     Logical :: validated=.false.
  End Type rng_inventory_t

  Type rng_support_t
     Logical :: fortran=.true., philox=.false., versioned=.false.
     Character(256) :: philox_reason=''   ! why this configuration does not run with Philox
  End Type rng_support_t

  Type rng_selection_t
     Logical :: allowed=.false., input_hdf5=.false.
     Integer :: algorithm=0, stream_version=0, state_version=0, mode=0, format_version=0
     Character(7) :: requested=''
     Character(256) :: reason=''
     Integer :: imported_format=0   ! 0, or the format of the files of a configuration-only import
  End Type rng_selection_t

Contains

  !> @brief Declare the acceleration setting without changing the existing seed input.
  Subroutine Rng_declare_settings()
    Call Accel_declare_text('rng','auto',ACCEL_STABLE)
  End Subroutine Rng_declare_settings

  !> @brief Resolve a request from the complete inventory, intent and execution capabilities.
  !> @details A refusal never returns a usable generator. Only explicit start and continuation
  !> are implemented. An explicit generator alone never permits discarding stored state.
  Pure Subroutine Rng_select(request,inventory,mode,support,choice)
    Character(*), intent(in) :: request
    Type(rng_inventory_t), intent(in) :: inventory
    Integer, intent(in) :: mode
    Type(rng_support_t), intent(in) :: support
    Type(rng_selection_t), intent(out) :: choice
    Integer :: wanted, effective, version
    Character(32) :: reason

    choice = rng_selection_t()
    Select case (request)
    Case ('auto')
       wanted = 0
    Case ('fortran')
       wanted = RNG_FORTRAN
    Case ('philox')
       wanted = RNG_PHILOX
    Case default
       choice%reason = 'rng must be auto, fortran or philox'
       return
    End select

    choice%reason = 'invalid or incomplete RNG inventory'
    If (.not.inventory%validated) return
    Select case (mode)
    Case (RNG_START)
       If (inventory%format_version/=0 .or. inventory%algorithm/=0 .or. &
            & inventory%stream_version/=0 .or. inventory%state_version/=0) return
       effective = wanted
       reason = 'explicit request'
       If (wanted==0) then
          effective = RNG_FORTRAN
          reason = 'initial policy'
       Endif
    Case (RNG_RESUME)
       Select case (inventory%format_version)
       Case (1)
          If (inventory%algorithm/=RNG_FORTRAN) return
       Case (2)
          If (.not.support%versioned) then
             choice%reason = 'versioned checkpoint metadata is unsupported'
             return
          Endif
       Case default
          return
       End select
       effective = inventory%algorithm
       reason = 'stored generator'
    Case default
       choice%reason = 'unsupported RNG run intent'
       return
    End select

    Select case (effective)
    Case (RNG_FORTRAN)
       version = RNG_FORTRAN_VERSION
    Case (RNG_PHILOX)
       version = RNG_PHILOX_VERSION
    Case default
       choice%reason = 'unknown saved RNG'
       return
    End select
    If (mode==RNG_RESUME) then
       If (inventory%state_version/=RNG_STATE_VERSION .or. inventory%stream_version/=version) then
          choice%reason = 'unsupported RNG state or stream version'
          return
       Endif
       If (wanted/=0 .and. wanted/=effective) then
          choice%reason = 'rng conflicts with the saved RNG. Use auto or that generator, '// &
               & 'or set Restart_import_configuration=.true.'
          return
       Endif
    Endif

    If (effective==RNG_PHILOX .and. .not.support%versioned) then
       choice%reason = 'Philox requires complete checkpoint support and is disabled for public runs'
       return
    Endif
    If ((effective==RNG_FORTRAN .and. .not.support%fortran) .or. &
         & (effective==RNG_PHILOX .and. .not.support%philox)) then
       choice%reason = 'the selected RNG is unsupported for this execution'
       If (effective==RNG_PHILOX .and. support%philox_reason/='') choice%reason = support%philox_reason
       return
    Endif
    choice%requested = request
    choice%algorithm = effective
    choice%stream_version = version
    choice%state_version = RNG_STATE_VERSION
    choice%format_version = inventory%format_version
    choice%mode = mode
    choice%reason = reason
    choice%allowed = .true.
  End Subroutine Rng_select

  !> @brief Require every participating rank to make a compatible decision before any seed distribution.
  !> @details Different parameter folders may explicitly pin the same effective generator.
  Subroutine Rng_agree(choice)
    Type(rng_selection_t), intent(inout) :: choice
    Integer :: local(6), reference(6), mismatches

    If (comm_world_size()==1) return
    local = [merge(1,0,choice%allowed), choice%algorithm, choice%stream_version, &
         & choice%state_version, choice%mode, choice%format_version]
    reference = local
    Call comm_bcast(reference,comm_world())
    Call comm_allreduce_sum_i4(merge(1,0,any(local/=reference)),mismatches,comm_world())
    If (mismatches/=0) then
       choice = rng_selection_t()
       choice%reason = 'inconsistent RNG decisions across ranks'
    Endif
  End Subroutine Rng_agree

  !> @brief Whether the acceleration file asks for Philox.
  Logical Function Rng_requests_philox()
    Rng_requests_philox = Accel_get_text('rng')=='philox'
  End Function Rng_requests_philox

  !> @brief The generator of a public run.
  !> @details Call only after validating all local records. A continuation from legacy files is Fortran.
  !> stored: the generator of a restart set. philox_refusal: empty if this build and configuration run
  !> with Philox, else the reason they do not.
  Subroutine Rng_startup(continuation,binary,choice,stored,philox_refusal)
    Logical, intent(in) :: continuation,binary
    Type(rng_selection_t), intent(out) :: choice
    Integer, intent(in), optional :: stored
    Character(*), intent(in), optional :: philox_refusal
    Type(rng_inventory_t) :: inventory
    Type(rng_support_t) :: support
    Integer :: mode
    Logical :: removed

    If (continuation) then
       mode = RNG_RESUME
       inventory = rng_inventory_t(1,RNG_FORTRAN,RNG_FORTRAN_VERSION,RNG_STATE_VERSION,.true.)
    Else
       mode = RNG_START
       inventory = rng_inventory_t(0,0,0,0,.true.)
    Endif
    If (continuation .and. present(stored)) then
       inventory = rng_inventory_t(2,stored,merge(RNG_FORTRAN_VERSION,RNG_PHILOX_VERSION,stored==RNG_FORTRAN), &
            & RNG_STATE_VERSION,.true.)
       support%versioned = .true.
    Endif
    If (present(philox_refusal)) then
       ! Philox runs write restart sets, which carry the stream.
       support%versioned = .true.
       support%philox = philox_refusal==''
       support%philox_reason = philox_refusal
    Endif
    Call Rng_select(Accel_get_text('rng'),inventory,mode,support,choice)
    Call Rng_agree(choice)
    If (.not.choice%allowed) then
       Write(error_unit,'(a)') 'ERROR: '//trim(choice%reason)
       Flush(error_unit)
       ! As the refusals of the restart inventory: nothing was run, so the corrected run must not find RUNNING.
       ! Every rank takes this branch (Rng_agree).
       If (comm_world_rank()==0) removed = Remove_path('RUNNING')
       Call comm_barrier(comm_world())
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    choice%input_hdf5 = binary
  End Subroutine Rng_startup

  !> @brief Write the selected stream versions and input provenance beside the acceleration settings.
  Subroutine Rng_write_info(unit,choice,binary_output)
    Integer, intent(in) :: unit
    Type(rng_selection_t), intent(in) :: choice
    Logical, intent(in) :: binary_output
    Character(16) :: source, action
    Character(7) :: effective

    If (.not.choice%allowed) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    effective = merge('fortran','philox ',choice%algorithm==RNG_FORTRAN)
    action = 'fresh'
    source = 'none'
    If (choice%mode==RNG_RESUME) then
       action = 'continue'
       source = trim(merge('legacy','v2    ',choice%format_version==1))//merge('-hdf5','-text',choice%input_hdf5)
    Endif
    If (choice%imported_format>0) then
       action = 'import'
       source = trim(merge('legacy','v2    ',choice%imported_format==1))//merge('-hdf5','-text',choice%input_hdf5)
    Endif
    Write(unit,'(a,i0,a,i0)') ' RNG requested='//trim(choice%requested)//' effective='//trim(effective)// &
         & ' stream=',choice%stream_version,' state=',choice%state_version
    Write(unit,'(a)') ' RNG mode='//trim(action)//' input='//trim(source)//' reason='//trim(choice%reason)
    Write(unit,'(a)') ' RNG owner=parameter group and logical walker'
    If (choice%format_version<2 .and. choice%algorithm==RNG_FORTRAN) then
       Write(unit,'(a)') ' RNG output=legacy-'//merge('hdf5','text',binary_output)// &
            & ', legacy files cannot verify runtime or remapped IDs'
    Endif
  End Subroutine Rng_write_info
End Module rng_selection_mod
