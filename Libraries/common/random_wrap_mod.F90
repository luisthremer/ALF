!  Copyright (C) 2016 - 2018 The ALF project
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


Module Random_Wrap
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief Per-owner random streams and the handle-free Analysis generator.
!> @details Live handles own their draw queues. Only completed streams can be
!> copied to or installed from versioned in-memory records.
!
!--------------------------------------------------------------------
   Use, intrinsic :: iso_fortran_env, only: int32, int64, compiler_version
   Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
   Use philox_mod, only: philox_t, philox_state_t, PHILOX_ROUNDS
   Implicit none
   Private
   Public :: legacy_rng_t, legacy_draw_t, Get_seed_Len, Ranset, Ranget, lcg, ranf_wrap, rang_wrap, nranf
   Public :: rng_state_t, RNG_FORTRAN, RNG_STATE_VERSION, RNG_FORTRAN_VERSION
   Public :: RNG_PHILOX, RNG_PHILOX_VERSION, Seed_philox
   Public :: Philox_uniform, Philox_index, Philox_pair

   Integer, parameter :: RNG_FORTRAN = 1, RNG_STATE_VERSION = 1, RNG_FORTRAN_VERSION = 1
   Integer, parameter :: RNG_PHILOX = 2, RNG_PHILOX_VERSION = 1

   ! Process-wide issuance of distinct ticket generations, serialized only at
   ! install. A new handle may resume the same owner with ordinal one again.
   ! This number has no part in the stream or its exported state.
   Integer(int64) :: last_generation = 0

   ! Numbers that an intrinsic stream draws at once: one PUT and one GET of the state for all of them.
   Integer, parameter :: BATCH = 64

   ! A staging record, never live state. The native vector carries its own
   ! exact length. State and stream versions are independent of file formats.
   Type :: rng_state_t
      Integer :: state_version = 0, algorithm = 0, stream_version = 0
      Integer :: parameter_group = -1, logical_id = -1
      Integer(int64) :: position = -1
      Character(:), allocatable :: runtime
      Integer :: word_bits = 0
      Integer, allocatable :: words(:)
      Type(philox_state_t), allocatable :: philox
   Contains
      Procedure :: valid => State_valid
   End Type rng_state_t

   ! A prepared decision has already advanced the stream. Its owner retires
   ! it once, in order, even when replay forces a different outcome.
   Type :: legacy_draw_t
      Private
      Integer :: parameter_group = -1, logical_id = -1
      Integer(int64) :: generation = 0, ordinal = 0, position = 0
      Real(Kind=Kind(0.d0)) :: draw = 0.d0
   Contains
      Procedure :: value => Draw_value
      Procedure :: offset => Draw_offset
   End Type legacy_draw_t

   ! Keep the original handle name for models and field views. Position counts
   ! scalar uniforms. Only the legacy vector interface resets it on restore.
   Type :: legacy_rng_t
      Private
      Integer :: algorithm = 0
      Integer, allocatable :: words(:)                  !< intrinsic state behind the batch
      Integer, allocatable :: first(:)                  !< intrinsic state before the batch
      Real(Kind=Kind(0.d0)) :: batch(BATCH) = 0.d0      !< numbers drawn ahead, 1..used are given out
      Integer :: used = BATCH
      Type(philox_t) :: philox
      ! One confirmed vertex demand. Only the ordinary scalar API
      ! consumes these draws and advances the event offset.
      Real(Kind=Kind(0.d0)) :: queued(4) = 0.d0
      Integer :: remaining = 0
      Integer :: parameter_group = -1, logical_id = -1
      Integer(int64) :: generation = 0, offset = 0, issued = 0, retired = 0
   Contains
      Procedure :: seed => Stream_seed
      Procedure :: raw => Stream_raw
      Procedure :: snapshot => Stream_snapshot
      Procedure :: install => Stream_install
      Procedure :: fresh => Stream_fresh
      Procedure :: restore => Stream_restore
      Procedure :: export => Stream_export
      Procedure :: owns => Stream_owns
      Procedure :: position => Stream_position
      Procedure :: idle => Stream_idle
      Procedure :: uses_philox => Stream_uses_philox
      Procedure :: request => Stream_request
      Procedure :: stage => Stream_stage
      Procedure :: uniform => Stream_uniform
      Procedure :: gaussian => Stream_gaussian
      Procedure :: choose => Stream_choose
      Procedure :: prepare => Stream_prepare
      Procedure :: next => Stream_next
      Procedure :: consume => Stream_consume
   End Type legacy_rng_t
   Contains

     !> @brief Form a fresh legacy vector, retaining the historical meaning of a zero seed.
     Subroutine Expand_seed(input, words)
       Integer, intent(in) :: input(:)
       Integer, intent(out) :: words(:)
       Integer :: n, i, seed
       Real(Kind=Kind(0.d0)) :: unused

       n = size(input)
       If (n < 1) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       seed = input(1)
       If (seed == 0) then
          seed = 8752143
          n = 0
       Endif
       Do i=1,size(words)
          If (i <= n) then
             words(i) = input(i)
          else
             unused = lcg(seed)
             words(i) = seed
          Endif
       Enddo
     End Subroutine Expand_seed

     Logical Function Valid_owner(parameter_group, logical_id)
       Integer, intent(in) :: parameter_group, logical_id
       Valid_owner = min(parameter_group,logical_id)>=0 .and. max(parameter_group,logical_id)<=huge(0_int32)
     End Function Valid_owner

     !> @brief Validate a staged state against its intended owner, without installing it.
     !> @details The intrinsic words are opaque. Check the compiler identity, word width
     !> and native length before passing any vector to the runtime. These fields
     !> cannot identify a replacement runtime with the same compiler and layout.
     Logical Function State_valid(this, parameter_group, logical_id)
       Class(rng_state_t), intent(in) :: this
       Integer, intent(in) :: parameter_group, logical_id
       Integer :: k
       State_valid = .false.
       If (this%state_version/=RNG_STATE_VERSION .or. this%position<0) return
       If (.not.Valid_owner(parameter_group,logical_id)) return
       If (this%parameter_group/=parameter_group .or. this%logical_id/=logical_id) return
       Select case (this%algorithm)
       Case (RNG_FORTRAN)
          If (allocated(this%philox)) return
          If (this%stream_version/=RNG_FORTRAN_VERSION .or. this%word_bits/=storage_size(0)) return
          If (.not.allocated(this%runtime) .or. .not.allocated(this%words)) return
          If (len(this%runtime)/=len(compiler_version()) .or. this%runtime/=compiler_version()) return
          Call Get_seed_Len(k)
          If (size(this%words,kind=int64)/=k) return
       Case (RNG_PHILOX)
          If (this%stream_version/=RNG_PHILOX_VERSION .or. .not.allocated(this%philox)) return
          If (allocated(this%words) .or. allocated(this%runtime) .or. this%word_bits/=0) return
          If (.not.this%philox%valid()) return
          If (this%philox%key(2)/=0 .or. this%philox%counter(3)/=logical_id .or. &
               & this%philox%counter(4)/=parameter_group) return
       Case default
          return
       End select
       State_valid = .true.
     End Function State_valid

     ! Version 1 maps a seed value and a persistent pair, never a lane.
     ! Check the full input before conversion to the handle's integer kind.
     Subroutine Fresh_cursor(cursor, seed, parameter_group, logical_id, ok)
       Type(philox_t), intent(out) :: cursor
       Integer(int64), intent(in) :: seed, parameter_group, logical_id
       Logical, intent(out) :: ok
       Type(philox_state_t) :: initial

       ok = .false.
       If (seed < -2147483648_int64 .or. seed > huge(0_int32)) return
       If (min(parameter_group,logical_id)<0 .or. max(parameter_group,logical_id)>huge(0_int32)) return
       initial%rounds = PHILOX_ROUNDS
       initial%key = [modulo(seed,4294967296_int64),0_int64]
       initial%counter = [0_int64,0_int64,logical_id,parameter_group]
       Call cursor%install(initial,ok)
     End Subroutine Fresh_cursor

     ! Sort the 62-bit prefixes in eight stable byte passes. Work and
     ! storage are linear in the inventory size, even for sparse IDs.
     Logical Function Unique_prefixes(prefixes)
       Integer(int64), intent(inout) :: prefixes(:)
       Integer(int64), allocatable :: work(:)
       Integer(int64) :: counts(0:255), i, n, slot
       Integer :: shift, status
       Character(160) :: message

       Unique_prefixes = .false.
       n = size(prefixes,kind=int64)
       Allocate(work(n),stat=status,errmsg=message)
       If (status/=0) return
       Do shift=0,56,8
          counts = 0
          Do i=1,n
             slot = ibits(prefixes(i),shift,8)
             counts(slot) = counts(slot)+1
          Enddo
          Do slot=1,255
             counts(slot) = counts(slot)+counts(slot-1)
          Enddo
          Do i=n,1,-1
             slot = ibits(prefixes(i),shift,8)
             work(counts(slot)) = prefixes(i)
             counts(slot) = counts(slot)-1
          Enddo
          prefixes(:) = work
       Enddo
       Unique_prefixes = all(prefixes(2:)/=prefixes(:n-1))
     End Function Unique_prefixes

     !> @brief Bind a complete inventory of fresh Philox streams before placement.
     !> @details Supply one seed value per persistent owner, in the same order as
     !> the unbound destinations. For a dense set, resolve line N-ID first.
     !> Only a single-owner job may use the scalar seed call instead. Continue
     !> existing owners with snapshot/install, never by repeating this operation.
     Subroutine Seed_philox(streams, seeds, parameter_groups, logical_ids, ok)
       Type(legacy_rng_t), intent(inout) :: streams(:)
       Integer(int64), intent(in) :: seeds(:), parameter_groups(:), logical_ids(:)
       Logical, intent(out) :: ok
       Type(philox_t), allocatable :: staged(:)
       Integer(int64), allocatable :: prefixes(:)
       Integer(int64) :: i, n, prior
       Integer :: status
       Character(160) :: message
       Logical :: valid

       ok = .false.
       n = size(streams,kind=int64)
       If (n==0 .or. size(seeds,kind=int64)/=n .or. size(parameter_groups,kind=int64)/=n .or. &
            & size(logical_ids,kind=int64)/=n) return
       Allocate(staged(n),prefixes(n),stat=status,errmsg=message)
       If (status/=0) return
       Do i=1,n
          If (streams(i)%algorithm/=0) return
          Call Fresh_cursor(staged(i),seeds(i),parameter_groups(i),logical_ids(i),valid)
          If (.not.valid) return
          ! Two checked 31-bit components fit without overlap. Ignore the
          ! seed so even different keys cannot mask a duplicate owner.
          prefixes(i) = ishft(parameter_groups(i),31) + logical_ids(i)
       Enddo
       If (n>1) then
          If (.not.Unique_prefixes(prefixes)) return
       Endif

       !$omp critical(alf_legacy_random)
       Call Reserve_generations(n,prior,ok)
       !$omp end critical(alf_legacy_random)
       If (.not.ok) return
       Do i=1,n
          streams(i)%generation = prior+i
          Call Bind_philox(streams(i),staged(i),int(parameter_groups(i)),int(logical_ids(i)),0_int64)
       Enddo
     End Subroutine Seed_philox

     !> @brief Bind a standalone owner or perform the historical native second start.
     !> @details A live handle cannot switch generators or rewind a Philox stream.
     Subroutine Stream_seed(this, algorithm, seed, parameter_group, logical_id, ok)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: algorithm, seed, parameter_group, logical_id
       Logical, intent(out) :: ok
       Integer, allocatable :: words(:)
       Type(philox_t) :: cursor
       Integer :: k
       ok = .false.
       If (.not.this%idle() .or. .not.Valid_owner(parameter_group,logical_id)) return
       If (this%algorithm==RNG_PHILOX) return
       Select case (algorithm)
       Case (RNG_FORTRAN)
          Call Get_seed_Len(k)
          Allocate(words(k))
          Call Expand_seed([seed],words)
          Call Install_native(this,words,parameter_group,logical_id,0_int64,ok)
       Case (RNG_PHILOX)
          If (this%algorithm/=0) return
          Call Fresh_cursor(cursor,int(seed,int64),int(parameter_group,int64),int(logical_id,int64),ok)
          If (ok) Call Install_one_philox(this,cursor,parameter_group,logical_id,0_int64,ok)
       Case default
          return
       End select
     End Subroutine Stream_seed

     !> @brief Copy a complete stream at a completed decision boundary.
     !> @details No draw, pending ticket or process-local generation crosses the boundary.
     Subroutine Stream_snapshot(this, state, ok)
       Class(legacy_rng_t), intent(in) :: this
       Type(rng_state_t), intent(inout) :: state
       Logical, intent(out) :: ok
       ok = .false.
       If (.not.this%idle()) return
       Select case (this%algorithm)
       Case (RNG_FORTRAN)
          If (allocated(state%philox)) Deallocate(state%philox)
          state%stream_version = RNG_FORTRAN_VERSION
          state%runtime = compiler_version()
          state%word_bits = storage_size(0)
          state%words = Present_words(this)
       Case (RNG_PHILOX)
          If (.not.allocated(state%philox)) Allocate(state%philox)
          Call this%philox%snapshot(state%philox,ok)
          If (.not.ok) return
          state%stream_version = RNG_PHILOX_VERSION
          If (allocated(state%words)) Deallocate(state%words)
          If (allocated(state%runtime)) Deallocate(state%runtime)
          state%word_bits = 0
       Case default
          return
       End select
       state%state_version = RNG_STATE_VERSION
       state%algorithm = this%algorithm
       state%parameter_group = this%parameter_group
       state%logical_id = this%logical_id
       state%position = this%offset
       ok = .true.
     End Subroutine Stream_snapshot

     !> @brief Resume a validated stream on an unbound handle or its existing owner.
     !> @details Recheck the staged record at commit. A refusal leaves the live handle intact.
     Subroutine Stream_install(this, state, parameter_group, logical_id, ok)
       Class(legacy_rng_t), intent(inout) :: this
       Type(rng_state_t), intent(in) :: state
       Integer, intent(in) :: parameter_group, logical_id
       Logical, intent(out) :: ok
       ok = .false.
       If (.not.this%idle()) return
       If (this%algorithm/=0 .and. .not.this%owns(parameter_group,logical_id)) return
       If (this%algorithm/=0 .and. this%algorithm/=state%algorithm) return
       If (.not.state%valid(parameter_group,logical_id)) return
       Select case (state%algorithm)
       Case (RNG_FORTRAN)
          Call Install_native(this,state%words,parameter_group,logical_id,state%position,ok)
       Case (RNG_PHILOX)
          Call Install_philox(this,state,ok)
       Case default
          return
       End select
     End Subroutine Stream_install

     !> @brief Initialise one stream from its fresh seed line.
     !> @details algorithm: RNG_FORTRAN if absent. A Philox stream that was already drawn from starts again
     !> at its first block, as the native generator does when its seed line is restarted.
     Subroutine Stream_fresh(this, seed, parameter_group, logical_id, algorithm)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: seed, parameter_group, logical_id
       Integer, intent(in), optional :: algorithm
       Integer :: code
       Logical :: ok
       code = RNG_FORTRAN
       If (present(algorithm)) code = algorithm
       If (code==RNG_PHILOX .and. this%algorithm==RNG_PHILOX .and. this%idle()) this%algorithm = 0
       Call this%seed(code,seed,parameter_group,logical_id,ok)
       If (.not.ok) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
     End Subroutine Stream_fresh

     !> @brief Install a complete state from the same Fortran runtime, including a leading zero.
     !> @details Legacy vectors have no saved event count or originating runtime identity.
     Subroutine Stream_restore(this, words, parameter_group, logical_id)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: words(:), parameter_group, logical_id
       Integer :: k
       Logical :: ok
       Call Get_seed_Len(k)
       If (this%algorithm==RNG_PHILOX .or. size(words,kind=int64)/=k .or. &
            & .not.Valid_owner(parameter_group,logical_id) .or. .not.this%idle()) &
            & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Call Install_native(this,words,parameter_group,logical_id,0_int64,ok)
       If (.not.ok) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
     End Subroutine Stream_restore

     ! Called only within the installation lock. This counter identifies
     ! tickets across handle lifetimes, independently of the random sequence.
     Subroutine Reserve_generations(count,prior,ok)
       Integer(int64), intent(in) :: count
       Integer(int64), intent(out) :: prior
       Logical, intent(out) :: ok
       prior = last_generation
       ok = count<=huge(prior)-prior
       If (ok) last_generation = prior+count
     End Subroutine Reserve_generations

     Subroutine New_generation(this,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Logical, intent(out) :: ok
       Integer(int64) :: prior
       Call Reserve_generations(1_int64,prior,ok)
       If (.not.ok) return
       this%generation = prior+1
       this%issued = 0
       this%retired = 0
     End Subroutine New_generation

     Subroutine Install_philox(this,state,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Type(rng_state_t), intent(in) :: state
       Logical, intent(out) :: ok
       Type(philox_t) :: staged
       Call staged%install(state%philox,ok)
       If (ok) Call Install_one_philox(this,staged,state%parameter_group,state%logical_id,state%position,ok)
     End Subroutine Install_philox

     Subroutine Install_one_philox(this,staged,parameter_group,logical_id,position,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Type(philox_t), intent(in) :: staged
       Integer, intent(in) :: parameter_group, logical_id
       Integer(int64), intent(in) :: position
       Logical, intent(out) :: ok
       !$omp critical(alf_legacy_random)
       Call New_generation(this,ok)
       !$omp end critical(alf_legacy_random)
       If (ok) Call Bind_philox(this,staged,parameter_group,logical_id,position)
     End Subroutine Install_one_philox

     ! The cursor and ticket generation are both ready. Nothing can fail here.
     Subroutine Bind_philox(this,staged,parameter_group,logical_id,position)
       Class(legacy_rng_t), intent(inout) :: this
       Type(philox_t), intent(in) :: staged
       Integer, intent(in) :: parameter_group, logical_id
       Integer(int64), intent(in) :: position
       this%philox = staged
       this%algorithm = RNG_PHILOX
       this%parameter_group = parameter_group
       this%logical_id = logical_id
       this%offset = position
     End Subroutine Bind_philox

     !> @brief Read raw Philox words at an idle decision boundary.
     !> @details Raw probes advance the block cursor only. Event offsets
     !> count scalar uniforms, independently of this lower-level interface.
     Subroutine Stream_raw(this,words,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Integer(int64), intent(inout) :: words(:)
       Logical, intent(out) :: ok
       ok = .false.
       If (this%algorithm/=RNG_PHILOX .or. .not.this%idle()) return
       Call this%philox%take(words,ok)
     End Subroutine Stream_raw

     ! Inputs are already validated. Capture native PUT/GET canonicalisation
     ! even before the first draw. Never recycle a generation on exhaustion.
     Subroutine Install_native(this, words, parameter_group, logical_id, position, ok)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: words(:), parameter_group, logical_id
       Integer(int64), intent(in) :: position
       Logical, intent(out) :: ok
       Integer, allocatable :: staged(:)
       Allocate(staged(size(words)))
       !$omp critical(alf_legacy_random)
       Call New_generation(this,ok)
       If (ok) then
          Call random_seed(put=words)
          Call random_seed(get=staged)
       Endif
       !$omp end critical(alf_legacy_random)
       If (.not.ok) return
       Call move_alloc(staged,this%words)
       this%used = BATCH
       this%algorithm = RNG_FORTRAN
       this%parameter_group = parameter_group
       this%logical_id = logical_id
       this%offset = position
     End Subroutine Install_native

     !> @brief Export every word only at a completed decision boundary.
     Subroutine Stream_export(this, words)
       Class(legacy_rng_t), intent(in) :: this
       Integer, intent(out) :: words(:)
       If (this%algorithm/=RNG_FORTRAN) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       If (size(words,kind=int64)/=size(this%words) .or. .not.this%idle()) &
            & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       words = Present_words(this)
     End Subroutine Stream_export

     !> The intrinsic state behind the last number given out: the batch once more up to there.
     Function Present_words(this) result(words)
       Class(legacy_rng_t), intent(in) :: this
       Integer, allocatable :: words(:)
       Real(Kind=Kind(0.d0)) :: x
       Integer :: i
       words = this%words
       If (this%used==BATCH) return
       !$omp critical(alf_legacy_random)
       Call random_seed(put=this%first)
       Do i=1,this%used
          Call random_number(x)
       Enddo
       Call random_seed(get=words)
       !$omp end critical(alf_legacy_random)
     End Function Present_words

     Subroutine Refill(this)
       Class(legacy_rng_t), intent(inout) :: this
       Integer :: i
       this%first = this%words
       !$omp critical(alf_legacy_random)
       Call random_seed(put=this%words)
       Do i=1,BATCH
          Call random_number(this%batch(i))
       Enddo
       Call random_seed(get=this%words)
       !$omp end critical(alf_legacy_random)
       this%used = 0
     End Subroutine Refill

     !> @brief Check the parameter group and persistent ID, independent of lane position.
     Logical Function Stream_owns(this, parameter_group, logical_id)
       Class(legacy_rng_t), intent(in) :: this
       Integer, intent(in) :: parameter_group, logical_id
       Stream_owns = this%algorithm/=0 .and. this%parameter_group==parameter_group .and. this%logical_id==logical_id
     End Function Stream_owns

     !> @brief Count scalar uniforms, including prepared decisions and both Gaussian draws.
     Integer(int64) Function Stream_position(this)
       Class(legacy_rng_t), intent(in) :: this
       Stream_position = this%offset
     End Function Stream_position

     !> @brief Identify the bound generator without copying or changing it.
     Logical Function Stream_uses_philox(this)
       Class(legacy_rng_t), intent(in) :: this
       Stream_uses_philox = this%algorithm==RNG_PHILOX
     End Function Stream_uses_philox

     !> @brief Describe the exact demand for one local vertex without drawing.
     !> @details A request encodes key, counter (including the owner), cursor
     !> and uniform count. A pending decision or previous window prevents reuse.
     Subroutine Stream_request(this,count,request,ok)
       Class(legacy_rng_t), intent(in) :: this
       Integer, intent(in) :: count
       Integer(int64), intent(out) :: request(8)
       Logical, intent(out) :: ok
       Type(philox_state_t) :: state
       ok = .false.
       If (.not.this%uses_philox().or..not.this%idle()) return
       If (count<0.or.count>size(this%queued)) return
       If (this%offset>huge(this%offset)-count) return
       If (.not.this%philox%available(2_int64*count)) return
       Call this%philox%snapshot(state,ok)
       If (ok) request = [state%key,state%counter,int(state%p,int64),int(count,int64)]
     End Subroutine Stream_request

     !> @brief Reserve a completed device window until its last draw is used.
     !> @details Recheck the owner, cursor and demand. Snapshot and restore are
     !> refused while a window or a prepared decision remains outstanding.
     Subroutine Stream_stage(this,request,draws,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Integer(int64), intent(in) :: request(8)
       Real(Kind=Kind(0.d0)), intent(in) :: draws(:)
       Logical, intent(out) :: ok
       Integer(int64) :: current(8)
       Integer :: n,i
       Logical :: valid
       ok = .false.
       If (size(draws,kind=int64)>size(this%queued)) return
       n = size(draws)
       Call this%request(n,current,valid)
       If (.not.valid) return
       If (any(current/=request)) return
       Do i=1,n
          If (.not.Is_finite(draws(i))) return
          If (draws(i)<=0.d0.or.draws(i)>=1.d0) return
       Enddo
       Call this%philox%advance(2*n,ok)
       If (.not.ok) return
       this%remaining = n
       this%queued(1:n) = draws(n:1:-1)
     End Subroutine Stream_stage

     !> @brief Report whether every completed window and prepared acceptance has been consumed.
     Logical Function Stream_idle(this)
       Class(legacy_rng_t), intent(in) :: this
       Stream_idle = this%issued==this%retired .and. this%remaining==0
     End Function Stream_idle

     ! New callers can inspect a refusal. Existing callers must still stop.
     Subroutine Refuse_draw(ok)
       Logical, optional, intent(out) :: ok
       If (present(ok)) then
          ok = .false.
       Else
          Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Endif
     End Subroutine Refuse_draw

     !> @brief Convert two unsigned 32-bit words to the midpoint of a binary64 bin.
     !> @details The largest odd numerator is 2**53-1. Conversion and scaling
     !> are exact, and both endpoints of the unit interval are excluded.
     Pure Real(Kind=Kind(0.d0)) Function Philox_uniform(words)
       !$omp declare target
       Integer(int64), intent(in) :: words(2)
       Integer(int64) :: j
       j = ishft(words(1),20) + ishft(words(2),-12)
       Philox_uniform = dble(2*j+1) * 2.d0**(-53)
     End Function Philox_uniform

     !> @brief Convert a Philox uniform to an index for 1 <= n <= 2**31-1.
     !> @details Round the product to binary64 before the wide conversion.
     Pure Integer Function Philox_index(draw,n)
       Real(Kind=Kind(0.d0)), intent(in) :: draw
       Integer, intent(in) :: n
       Philox_index = 1 + int(min(int(n,int64)-1,floor(dble(n)*draw,kind=int64)))
     End Function Philox_index

     !> @brief Convert four consecutive unsigned 32-bit words to two normal variates.
     !> @details Stream version one fixes the binary64 angle constant and returns cosine first.
     Pure Subroutine Philox_pair(words,cosine,sine)
       Integer(int64), intent(in) :: words(4)
       Real(Kind=Kind(0.d0)), intent(out) :: cosine,sine
       Real(Kind=Kind(0.d0)) :: radius,angle
       radius = sqrt(-2.d0 * log(Philox_uniform(words(:2))))
       angle = 6.283185307179586d0 * Philox_uniform(words(3:))
       cosine = radius * cos(angle)
       sine = radius * sin(angle)
     End Subroutine Philox_pair

     !> @brief Draw one scalar from the owning stream, including when a worker changes thread.
     !> @details An optional status reports an invalid or exhausted stream without advancing it.
     Real(Kind=Kind(0.d0)) Function Stream_uniform(this,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Logical, optional, intent(out) :: ok
       Integer(int64) :: words(2)
       Logical :: success
       If (this%algorithm/=RNG_PHILOX) then
          Call Draw_intrinsic(Stream_uniform,rng=this,ok=ok)
          return
       Endif
       If (this%remaining>0) then
          Stream_uniform = this%queued(this%remaining)
          this%remaining = this%remaining-1
          this%offset = this%offset+1
          If (present(ok)) ok = .true.
          return
       Endif
       success = this%offset<huge(this%offset)
       If (success) Call this%philox%take(words,success)
       If (.not.success) then
          Stream_uniform = 0.d0
          Call Refuse_draw(ok)
          return
       Endif
       Stream_uniform = Philox_uniform(words)
       this%offset = this%offset+1
       If (present(ok)) ok = .true.
     End Function Stream_uniform

     !> @brief Return a standard normal variate in stream order.
     !> @details Only Philox retains the sine component of each Box-Muller pair.
     Real(Kind=Kind(0.d0)) Function Stream_gaussian(this,ok)
       Use Natural_Constants, only: twopi
       Class(legacy_rng_t), intent(inout) :: this
       Logical, optional, intent(out) :: ok
       Real(Kind=Kind(0.d0)) :: x,y,ranmod,theta
       If (this%algorithm==RNG_PHILOX) then
          Call Draw_philox_gaussian(this,Stream_gaussian,ok)
          return
       Endif
       Call Draw_intrinsic(x,y,this,ok)
       If (present(ok)) then
          If (.not.ok) then
             Stream_gaussian = 0.d0
             return
          Endif
       Endif
       ranmod = sqrt(-2.d0 * log(x))
       theta = twopi*y
       Stream_gaussian = ranmod*cos(theta)
     End Function Stream_gaussian

     ! A spare consumes no events. For a fresh pair commit the staged cursor
     ! only after both variates are finite, even on a block boundary.
     Subroutine Draw_philox_gaussian(this,value,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Real(Kind=Kind(0.d0)), intent(out) :: value
       Logical, optional, intent(out) :: ok
       Type(philox_t) :: staged
       Integer(int64) :: words(4)
       Real(Kind=Kind(0.d0)) :: spare
       Logical :: success
       If (this%remaining/=0) then
          value = 0.d0
          Call Refuse_draw(ok)
          return
       Endif
       Call this%philox%take_spare(value,success)
       If (.not.success .and. this%offset<=huge(this%offset)-2) then
          staged = this%philox
          Call staged%take(words,success)
          If (success) then
             Call Philox_pair(words,value,spare)
             success = Is_finite(value)
             If (success) Call staged%save_spare(spare,success)
          Endif
          If (success) then
             this%philox = staged
             this%offset = this%offset+2
          Endif
       Endif
       If (.not.success) then
          value = 0.d0
          Call Refuse_draw(ok)
          return
       Endif
       If (present(ok)) ok = .true.
     End Subroutine Draw_philox_gaussian

     !> @brief Pick an integer in 1..n with the selected stream's rounding rule.
     !> @details Invalid bounds consume no uniform.
     Integer Function Stream_choose(this,n,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: n
       Logical, optional, intent(out) :: ok
       Real(Kind=Kind(0.d0)) :: draw
       Stream_choose = 0
       If (n<1 .or. n>huge(0_int32)) then
          Call Refuse_draw(ok)
          return
       Endif
       draw = this%uniform(ok)
       If (present(ok)) then
          If (.not.ok) return
       Endif
       If (this%algorithm==RNG_PHILOX) then
          Stream_choose = Philox_index(draw,n)
       Else
          Stream_choose = max(1,min(n,nint(draw*dble(n)+0.5d0)))
       Endif
     End Function Stream_choose

     ! One owner uses a handle at a time. A stream takes its numbers from its batch, in the order of single draws. Analysis retains
     ! its original handle-free entry points: there the lock is held for every scalar draw in this variate.
     Subroutine Draw_intrinsic(x,y,rng,ok)
       Real(Kind=Kind(0.d0)), intent(out) :: x
       Real(Kind=Kind(0.d0)), intent(out), optional :: y
       Class(legacy_rng_t), intent(inout), optional :: rng
       Logical, optional, intent(out) :: ok
       Integer :: count
       If (present(rng)) then
          count = merge(2,1,present(y))
          If (rng%algorithm/=RNG_FORTRAN .or. rng%offset>huge(rng%offset)-count) then
             Call Refuse_draw(ok)
             x = 0.d0
             return
          Endif
          If (rng%used==BATCH) Call Refill(rng)
          rng%used = rng%used+1
          x = rng%batch(rng%used)
          If (present(y)) then
             If (rng%used==BATCH) Call Refill(rng)
             rng%used = rng%used+1
             y = rng%batch(rng%used)
          Endif
          rng%offset = rng%offset+count
          If (present(ok)) ok = .true.
          return
       Endif
       If (present(ok)) ok = .true.
       !$omp critical(alf_legacy_random)
       Call random_number(x)
       If (present(y)) Call random_number(y)
       !$omp end critical(alf_legacy_random)
     End Subroutine Draw_intrinsic

     !> @brief Reserve a draw after the proposal gate, before grouped or device decisions.
     !> @details A refusal preserves the supplied ticket and consumes no variate.
     Subroutine Stream_prepare(this,ticket,ok)
       Class(legacy_rng_t), intent(inout) :: this
       Type(legacy_draw_t), intent(inout) :: ticket
       Logical, optional, intent(out) :: ok
       Real(Kind=Kind(0.d0)) :: draw
       If (this%issued==huge(this%issued)) then
          Call Refuse_draw(ok)
          return
       Endif
       draw = this%uniform(ok)
       If (present(ok)) then
          If (.not.ok) return
       Endif
       ticket%draw = draw
       this%issued = this%issued+1
       ticket%parameter_group = this%parameter_group
       ticket%logical_id = this%logical_id
       ticket%generation = this%generation
       ticket%ordinal = this%issued
       ticket%position = this%offset
     End Subroutine Stream_prepare

     !> @brief Check a pending decision before assigning its outcome to an owner.
     Logical Function Stream_next(this,ticket)
       Class(legacy_rng_t), intent(in) :: this
       Type(legacy_draw_t), intent(in) :: ticket
       Stream_next = .false.
       If (this%retired>=this%issued) return
       Stream_next = this%owns(ticket%parameter_group,ticket%logical_id) .and. ticket%generation==this%generation &
            & .and. ticket%ordinal==this%retired+1 .and. ticket%ordinal<=this%issued .and. ticket%position<=this%offset
     End Function Stream_next

     !> @brief Retire a prepared decision exactly once. Never draw again on replay or rejection.
     Subroutine Stream_consume(this,ticket,value)
       Class(legacy_rng_t), intent(inout) :: this
       Type(legacy_draw_t), intent(in) :: ticket
       Real(Kind=Kind(0.d0)), optional, intent(out) :: value
       If (.not.this%next(ticket)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       If (present(value)) value = ticket%draw
       this%retired = ticket%ordinal
     End Subroutine Stream_consume

     !> @brief Return the original variate for a deferred decision, before replay forcing.
     Real(Kind=Kind(0.d0)) Function Draw_value(this)
       Class(legacy_draw_t), intent(in) :: this
       Draw_value = this%draw
     End Function Draw_value

     !> @brief Return the scalar draw position at which this decision was prepared.
     Integer(int64) Function Draw_offset(this)
       Class(legacy_draw_t), intent(in) :: this
       Draw_offset = this%position
     End Function Draw_offset

     !> @brief Number of words in the current runtime's intrinsic state.
     Subroutine Get_seed_Len(k)
       Integer :: k
       !$omp critical(alf_legacy_random)
       Call random_seed(size=k)
       !$omp end critical(alf_legacy_random)
     End Subroutine Get_seed_Len

     !> @brief Set the shared Analysis generator using the original expansion convention.
     Subroutine Ranset(Iseed_vec)
       Integer, intent(in) :: Iseed_vec(:)
       Integer :: k
       Integer, allocatable :: words(:)
       Call Get_seed_Len(k)
       Allocate(words(k))
       Call Expand_seed(Iseed_vec,words)
       !$omp critical(alf_legacy_random)
       Call random_seed(put=words)
       !$omp end critical(alf_legacy_random)
     End Subroutine Ranset

     !> @brief Read the shared Analysis generator in the original seed-vector format.
     Subroutine Ranget(Iseed_vec)
       Implicit none
       Integer, Dimension(:) :: Iseed_vec

       Integer :: K, N, i, Iseed
       Integer, allocatable :: Seed_end(:)
       Real (Kind=Kind(0.d0)) :: X

       N = size(Iseed_vec) 
       Call Get_seed_Len(K)
       Allocate         (SEED_end(K) ) 
       !$omp critical(alf_legacy_random)
       CALL RANDOM_SEED (GET = SEED_end(1:K))
       !$omp end critical(alf_legacy_random)
       ! Setup SEED_start
       If (N > K) Iseed = Iseed_vec(1)
       do i = 1,N
          if (i <= K) then 
             Iseed_vec(i)  =  SEED_end(i)
          else
             X = lcg(Iseed)
             Iseed_vec(i) = Iseed
          endif
       enddo
       !Write(6,*) 'End seeds ', SEED_end

     end Subroutine Ranget

!--------------------------------------------------------------------
!> @author
!> Florian Goth
!
!> @brief 
!> This function returns a real Pseudo-Random Number using a Linear congrential
!> Random number generator. The range of the returned values is [0.0, 1.0).
!> Note that the value 1.0 will not be returned.
!
!> @param[in] seed An integer to seed the LCG.
!-------------------------------------------------------------------- 

     real (Kind=Kind(0.D0)) function lcg(seed)
       use, intrinsic :: iso_fortran_env
       implicit none
       integer :: seed
       integer(INT64) :: res, norm
       
       res = seed ! convert type
       res = 62089911*res + 4349
       norm = 2147483648_INT64 !specify 8 byte integer
       lcg = DBLE(MODULO(res, norm))/DBLE(norm)
       seed = Int(res,kind(0)) ! convert back
     end function lcg



     !> @brief Draw one uniform for Analysis.
     real (Kind=Kind(0.D0))  function  ranf_wrap(iq)
       implicit none
       integer, optional ::  iq
       Real (Kind=Kind(0.D0)) :: X
       Call Draw_intrinsic(X)
       ranf_wrap = X
     end function ranf_wrap
     

     !> @brief Draw one normal variate for Analysis.
     real (kind=kind(0.D0))  function  rang_wrap(iq)
        
       ! Random variable according to the distribution:  exp(-x**2/2)/(sqrt(2*3.1415927))
       Use Natural_Constants, only: twopi
       Implicit none
     
       integer, optional :: iq
       real (Kind=kind(0.D0)) ::  ranmod, theta, x, y
       
       Call Draw_intrinsic(x,y)
       RANMOD = SQRT(-2.D0 * log(x))
       THETA  = twopi * y
       rang_wrap = RANMOD * COS(THETA)
       
     end function rang_wrap
     
     !> @brief Pick a legacy integer for Analysis.
     integer function nranf(N)
       implicit none
       integer :: N
       
       nranf  = nint(ranf_wrap()*dble(N) + 0.5D0)
       
       if (nranf .lt. 1 ) nranf = 1
       if (nranf .gt. N ) nranf = N 
       
     end function nranf
     
   end Module Random_Wrap
