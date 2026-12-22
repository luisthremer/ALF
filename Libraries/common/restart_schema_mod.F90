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

!> @brief Staging contract for versioned walker checkpoints (ADR 0014).
!> @details Both readers decode to owned data. Validation never takes a live
!> walker or a stream handle and can report failure before collective agreement.
Module restart_schema_mod
  Use, intrinsic :: iso_fortran_env, only: int32, int64
  Use Random_Wrap, only: rng_state_t, RNG_FORTRAN, RNG_PHILOX, RNG_STATE_VERSION, RNG_FORTRAN_VERSION
  Use runtime_error_mod, only: Is_finite
  Implicit none
  Private
  Public :: restart_record_t, restart_target_t, Restart_extents, Restart_inventory
  Public :: Restart_legacy_valid, Restart_legacy_importable, Restart_matches, Restart_payload_matches
  Public :: RESTART_VERSION, RESTART_TEXT, RESTART_HDF5, Restart_saved_nwrap

  Integer, parameter :: RESTART_VERSION = 2, RESTART_TEXT = 1, RESTART_HDF5 = 2

  ! Expected metadata comes from the requested simulation, never from a file.
  Type :: restart_target_t
     Integer :: parameter_group = -1, walker_id = -1, ntime = -1
     Integer, allocatable :: vertex_type(:)
     Character(:), allocatable :: model_id, cache_id
     Integer(int64) :: cache_length = -1
     Logical :: allow_nwrap_change = .false.  ! Only when continuing a published set, never on readback.
  End Type restart_target_t

  ! The owner pair occurs once, inside rng. The encoding is supplied by the
  ! reader. No pointers to model state or pending device work are permitted.
  Type :: restart_record_t
     Integer :: format_version = 0, encoding = 0
     Integer(int64) :: generation = -1, bins = -1, sweeps = -1, equal_count = -1, tau_count = -1
     Character(:), allocatable :: model_id, cache_id
     Type(rng_state_t) :: rng
     Complex(Kind=Kind(0.d0)), allocatable :: field(:,:)
     Real(Kind=Kind(0.d0)), allocatable :: cache(:)
   Contains
     Procedure :: valid => Record_valid
     Procedure :: importable => Record_importable
  End Type restart_record_t

Contains

  !> @brief Check external extents against setup before narrowing or allocation.
  !> @details The pair array and the cache must each fit in signed 64-bit byte
  !> counts. The two field dimensions also fit the simulation's loop indices.
  Logical Function Restart_extents(target,n_op,n_time,cache_length)
    Type(restart_target_t), intent(in) :: target
    Integer(int64), intent(in) :: n_op,n_time,cache_length

    Restart_extents = .false.
    If (.not.allocated(target%vertex_type)) return
    If (n_op/=size(target%vertex_type,kind=int64) .or. n_time/=target%ntime) return
    If (n_time<=0 .or. max(n_op,n_time)>=huge(0_int32)) return
    If (n_op>huge(0_int64)/16/n_time) return
    If (cache_length/=target%cache_length .or. cache_length<0 .or. cache_length>huge(0_int64)/8) return
    Restart_extents = .true.
  End Function Restart_extents

  !> @brief May the field of this record seed a new run? (configuration-only import, #373)
  !> @details Model, cache and runtime identity and the cache length may differ; the walker, the field
  !> extents and values and the version numbers may not. A Philox state is checked completely, a
  !> Fortran state of a foreign runtime only for its shape: it is not restored.
  Logical Function Record_importable(this,target)
    Class(restart_record_t), intent(in) :: this
    Type(restart_target_t), intent(in) :: target
    Integer(int64) :: n

    Record_importable = .false.
    If (this%format_version/=RESTART_VERSION) return
    If (this%encoding/=RESTART_TEXT .and. this%encoding/=RESTART_HDF5) return
    If (this%generation<=0 .or. min(this%bins,this%sweeps,this%equal_count,this%tau_count)<0) return
    If (.not.allocated(this%model_id)) return
    If (len(this%model_id)==0) return
    Associate(r=>this%rng)
      If (r%parameter_group/=target%parameter_group .or. r%logical_id/=target%walker_id) return
      Select case (r%algorithm)
      Case (RNG_PHILOX)
         If (.not.r%valid(target%parameter_group,target%walker_id)) return
      Case (RNG_FORTRAN)
         If (r%state_version/=RNG_STATE_VERSION .or. r%position<0) return
         If (r%stream_version/=RNG_FORTRAN_VERSION .or. r%word_bits/=32 .or. allocated(r%philox)) return
         If (.not.allocated(r%runtime) .or. .not.allocated(r%words)) return
         If (size(r%words)<1 .or. size(r%words)>1024) return
      Case default
         return
      End select
    End associate
    If (.not.allocated(this%field) .or. .not.allocated(target%vertex_type)) return
    If (size(this%field,1)/=size(target%vertex_type) .or. size(this%field,2)/=target%ntime) return
    n = 0
    If (allocated(this%cache)) n = size(this%cache,kind=int64)
    If ((n==0) .neqv. (.not.allocated(this%cache_id))) return
    If (n>0) then
       If (.not.all(Is_finite(this%cache))) return
    Endif
    Record_importable = Fields_valid(this,target)
  End Function Record_importable

  ! Fortran compares character operands after padding the shorter one.
  Logical Function Same_identity(saved,expected)
    Character(:), allocatable, intent(in) :: saved,expected

    Same_identity = .false.
    If (.not.allocated(saved) .or. .not.allocated(expected)) return
    If (len(saved,kind=int64)/=len(expected,kind=int64) .or. len(saved,kind=int64)==0) return
    Same_identity = saved==expected
  End Function Same_identity

  !> @brief Return the saved Nwrap if only its decimal digits differ, zero for an incompatible identity.
  !> @details Locate the update entry in the identity from setup. Compare both surrounding byte strings,
  !> including the line ending and the length. The writer emits a positive integer without leading zeros.
  Integer Function Restart_saved_nwrap(saved,expected) result(interval)
    Character(*), intent(in) :: saved,expected
    Character(*), parameter :: key = new_line('a')//'q:nwrap=i:'
    Integer :: first, old_end, new_end, i, digit, value

    interval = 0
    first = index(expected,key,back=.true.)
    If (first==0) return
    first = first+len(key)
    If (len(saved)<first) return
    If (saved(:first-1)/=expected(:first-1)) return
    new_end = index(expected(first:),new_line('a'))+first-1
    old_end = index(saved(first:),new_line('a'))+first-1
    If (old_end<=first .or. new_end<=first) return
    If (len(saved)-old_end/=len(expected)-new_end) return
    If (saved(old_end:)/=expected(new_end:)) return
    If (saved(first:first)=='0') return
    value = 0
    Do i = first, old_end-1
       digit = iachar(saved(i:i))-iachar('0')
       If (digit<0 .or. digit>9) return
       If (value>(huge(value)-digit)/10) return
       value = 10*value+digit
    Enddo
    interval = value
  End Function Restart_saved_nwrap

  ! Exact binary64 encodings allow no lossy text rounding for discrete fields.
  ! Masking the sign bit accepts both signs of zero even with fast math.
  Logical Function Valid_field(value,vertex_type)
    Complex(Kind=Kind(0.d0)), intent(in) :: value
    Integer, intent(in) :: vertex_type
    Integer(int64) :: magnitude,imaginary
    Integer(int64), parameter :: one = transfer(1.d0,0_int64), two = transfer(2.d0,0_int64)

    Valid_field = .false.
    If (.not.Is_finite(real(value)) .or. .not.Is_finite(aimag(value))) return
    magnitude = ibclr(transfer(real(value),0_int64),63)
    imaginary = ibclr(transfer(aimag(value),0_int64),63)
    Select case(vertex_type)
    Case(1)
       Valid_field = magnitude==one .and. imaginary==0
    Case(2)
       Valid_field = (magnitude==one .or. magnitude==two) .and. imaginary==0
    Case(3)
       Valid_field = imaginary==0
    Case(4)
       Valid_field = magnitude==one .or. magnitude==two
    Case default
       return
    End select
  End Function Valid_field

  ! Only compare two records already validated against the same target. This
  ! fixes identity, dimensions, layout, native runtime and version numbers.
  !> @brief Check readback including signs of zero and the exact stream cursor.
  !> @details Legacy files have neither event position nor bin provenance.
  Logical Function Restart_matches(record,readback)
    Type(restart_record_t), intent(in) :: record,readback

    Restart_matches = .false.
    If (record%format_version/=readback%format_version .or. record%encoding/=readback%encoding) return
    If (record%format_version==RESTART_VERSION) then
       If (record%generation/=readback%generation .or. record%bins/=readback%bins .or. &
            & record%sweeps/=readback%sweeps .or. record%equal_count/=readback%equal_count .or. &
            & record%tau_count/=readback%tau_count .or. record%rng%position/=readback%rng%position) return
    Endif
    If (record%rng%algorithm/=readback%rng%algorithm) return
    If (record%rng%algorithm==RNG_FORTRAN) then
       If (any(record%rng%words/=readback%rng%words)) return
    Else
       Associate(a=>record%rng%philox,b=>readback%rng%philox)
         If (any(a%key/=b%key) .or. any(a%counter/=b%counter) .or. a%p/=b%p) return
         If (a%has_spare .neqv. b%has_spare) return
         If (transfer(a%spare,0_int64)/=transfer(b%spare,0_int64)) return
       End associate
    Endif
    Restart_matches = Restart_payload_matches(record%field,record%cache,readback)
  End Function Restart_matches

  !> @brief Compare a decoded field array and optional cache to their sources.
  !> @details Only legacy text omits the imaginary zero of real-valued fields.
  !> The sign of every stored zero remains significant.
  Logical Function Restart_payload_matches(field,cache,readback,legacy_types)
    Complex(Kind=Kind(0.d0)), intent(in) :: field(:,:)
    Real(Kind=Kind(0.d0)), allocatable, intent(in) :: cache(:)
    Type(restart_record_t), intent(in) :: readback
    Integer, intent(in), optional :: legacy_types(:)
    Integer :: op,t
    Integer(int64) :: i,x,y

    Restart_payload_matches = .false.
    If (allocated(cache) .neqv. allocated(readback%cache)) return
    If (allocated(cache)) then
       If (size(cache,kind=int64)/=size(readback%cache,kind=int64)) return
       If (lbound(cache,1)/=1 .or. lbound(readback%cache,1)/=1) return
       Do i=1,size(cache,kind=int64)
          If (transfer(cache(i),0_int64)/=transfer(readback%cache(i),0_int64)) return
       Enddo
    Endif
    If (.not.allocated(readback%field)) return
    If (any(shape(field)/=shape(readback%field)) .or. any(lbound(readback%field)/=1)) return
    If (present(legacy_types)) then
       If (size(legacy_types)/=size(field,1)) return
    Endif
    Do t=1,size(field,2)
       Do op=1,size(field,1)
          If (transfer(real(field(op,t)),0_int64)/=transfer(real(readback%field(op,t)),0_int64)) return
          x = transfer(aimag(field(op,t)),0_int64)
          y = transfer(aimag(readback%field(op,t)),0_int64)
          If (present(legacy_types)) then
             If (legacy_types(op)/=4 .and. ibclr(x,63)==0) x = 0
          Endif
          If (x/=y) return
       Enddo
    Enddo
    Restart_payload_matches = .true.
  End Function Restart_payload_matches

  !> @brief Legacy record of a configuration-only import: a finite cache of any length is dropped,
  !> everything else as in Restart_legacy_valid.
  Logical Function Restart_legacy_importable(record,target)
    Type(restart_record_t), intent(inout) :: record
    Type(restart_target_t), intent(in) :: target
    Type(restart_target_t) :: without

    Restart_legacy_importable = .false.
    If (allocated(record%cache)) then
       If (.not.all(Is_finite(record%cache))) return
       Deallocate(record%cache)
    Endif
    without = target
    without%cache_length = 0
    If (allocated(without%cache_id)) Deallocate(without%cache_id)
    Restart_legacy_importable = Restart_legacy_valid(record,without)
  End Function Restart_legacy_importable

  !> @brief Validate the representable parts of a legacy record.
  !> @details The owner and runtime are inferred. Missing caches require a
  !> separate reconstruction decision. No legacy record can attest model identity.
  Logical Function Restart_legacy_valid(record,target)
    Type(restart_record_t), intent(in) :: record
    Type(restart_target_t), intent(in) :: target
    Integer(int64) :: n

    Restart_legacy_valid = .false.
    If (record%format_version/=1 .or. record%rng%algorithm/=RNG_FORTRAN) return
    If (record%encoding/=RESTART_TEXT .and. record%encoding/=RESTART_HDF5) return
    If (allocated(record%model_id) .or. allocated(record%cache_id)) return
    If (.not.record%rng%valid(target%parameter_group,target%walker_id)) return
    If (.not.allocated(record%field)) return
    If (.not.Restart_extents(target,size(record%field,1,kind=int64),size(record%field,2,kind=int64), &
         & target%cache_length)) return
    If (allocated(record%cache)) then
       n = size(record%cache,kind=int64)
       If (n/=0 .and. n/=target%cache_length) return
       If (n>=huge(0) .or. lbound(record%cache,1)/=1) return
       If (.not.all(Is_finite(record%cache))) return
    Endif
    Restart_legacy_valid = Fields_valid(record,target)
  End Function Restart_legacy_valid

  Logical Function Fields_valid(this,target)
    Type(restart_record_t), intent(in) :: this
    Type(restart_target_t), intent(in) :: target
    Integer :: op,t

    Fields_valid = .false.
    If (any(lbound(this%field)/=1) .or. lbound(target%vertex_type,1)/=1) return
    Do t=1,target%ntime
       Do op=1,size(target%vertex_type)
          If (.not.Valid_field(this%field(op,t),target%vertex_type(op))) return
       Enddo
    Enddo
    Fields_valid = .true.
  End Function Fields_valid

  !> @brief Validate one decoded v2 record for continuation by its expected owner.
  !> @details Checks representation and identity. The caller must additionally
  !> verify any model-specific cache invariants before agreeing to install.
  Logical Function Record_valid(this,target)
    Class(restart_record_t), intent(in) :: this
    Type(restart_target_t), intent(in) :: target
    Integer(int64) :: n

    Record_valid = .false.
    If (this%format_version/=RESTART_VERSION) return
    If (this%encoding/=RESTART_TEXT .and. this%encoding/=RESTART_HDF5) return
    If (this%generation<=0 .or. min(this%bins,this%sweeps,this%equal_count,this%tau_count)<0) return
    If (.not.Same_identity(this%model_id,target%model_id)) then
       If (.not.target%allow_nwrap_change) return
       If (.not.allocated(this%model_id) .or. .not.allocated(target%model_id)) return
       If (Restart_saved_nwrap(this%model_id,target%model_id)==0) return
    Endif
    If (.not.this%rng%valid(target%parameter_group,target%walker_id)) return
    If (.not.allocated(this%field)) return
    n = 0
    If (allocated(this%cache)) n = size(this%cache,kind=int64)
    If (.not.Restart_extents(target,size(this%field,1,kind=int64),size(this%field,2,kind=int64),n)) return
    If (n==0) then
       If (allocated(this%cache) .or. allocated(this%cache_id) .or. allocated(target%cache_id)) return
    Else
       If (lbound(this%cache,1)/=1) return
       If (.not.Same_identity(this%cache_id,target%cache_id)) return
       If (.not.all(Is_finite(this%cache))) return
    Endif
    Record_valid = Fields_valid(this,target)
  End Function Record_valid

  !> @brief Check a complete staged inventory in canonical (group, ID) order.
  !> @details Resolve placement separately. Strict order makes duplicate checks
  !> linear even with sparse IDs. A failure at the last owner changes no state.
  Logical Function Restart_inventory(records,targets)
    Type(restart_record_t), intent(in) :: records(:)
    Type(restart_target_t), intent(in) :: targets(:)
    Integer(int64) :: i,previous,owner,first

    Restart_inventory = .false.
    If (size(records,kind=int64)/=size(targets,kind=int64) .or. size(records,kind=int64)==0) return
    previous = -1
    first = 1
    Do i=1,size(records,kind=int64)
       If (.not.records(i)%valid(targets(i))) return
       owner = ishft(int(targets(i)%parameter_group,int64),31) + targets(i)%walker_id
       If (owner<=previous) return
       previous = owner
       If (records(i)%rng%algorithm/=records(1)%rng%algorithm .or. records(i)%encoding/=records(1)%encoding) return
       If (records(i)%generation/=records(1)%generation .or. records(i)%bins/=records(1)%bins) return
       ! Each parameter group has one sweep and measurement schedule. Other
       ! groups may use different windows or turn off time-displaced measurements.
       If (targets(i)%parameter_group/=targets(first)%parameter_group) first = i
       If (records(i)%sweeps/=records(first)%sweeps .or. records(i)%equal_count/=records(first)%equal_count .or. &
            & records(i)%tau_count/=records(first)%tau_count) return
    Enddo
    Restart_inventory = .true.
  End Function Restart_inventory

End Module restart_schema_mod
