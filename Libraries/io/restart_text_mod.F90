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

!> @brief Staged text checkpoints for one expected owner (ADR 0014).
!> @details Legacy field I/O shares the decimal grammar and writer. Only the
!> staged interface accepts v2. Neither interface installs a random stream.
Module restart_text_mod
  Use, intrinsic :: iso_fortran_env, only: int64, compiler_version
  Use, intrinsic :: ieee_arithmetic, only: ieee_support_underflow_control, ieee_get_underflow_mode, ieee_set_underflow_mode
  Use, intrinsic :: ieee_exceptions, only: ieee_all, ieee_get_flag, ieee_set_flag
  Use Random_Wrap, only: Get_seed_Len, RNG_FORTRAN, RNG_PHILOX, RNG_FORTRAN_VERSION, RNG_STATE_VERSION
  Use restart_schema_mod, only: restart_record_t, restart_target_t, Restart_extents, &
       & Restart_matches, Restart_payload_matches, Restart_legacy_valid, Restart_legacy_importable, RESTART_VERSION, RESTART_TEXT
  Use runtime_error_mod, only: Is_finite
  Implicit none
  Private
  Public :: Restart_header_text, Restart_read_text, Restart_import_text, Restart_write_text, Legacy_read_text, Legacy_write_text

  Character(*), parameter :: magic = '#ALF_RESTART 2', hex = '0123456789ABCDEF'
  Integer, parameter :: dp = Kind(0.d0)
  ! Read bytes in bounded chunks. A formatted read can silently discard
  ! excess columns, pad a short record or treat CR within a token as EOR.
  Type :: text_input_t
     Integer :: unit,first = 1,last = 0
     Integer(int64) :: bytes,remaining
     Character(8192) :: buffer
     Logical :: ok = .false., require_eol = .true.
     Logical :: import = .false.   ! configuration-only import: foreign identity and cache are accepted
  End Type text_input_t

Contains

  Subroutine Open_input(path,s)
    Character(*), intent(in) :: path
    Type(text_input_t), intent(out) :: s
    Character(256) :: detail
    Integer :: ios

    If (len_trim(path)==0 .or. index(path,achar(0))/=0) return
    Open(newunit=s%unit,file=path,status='old',access='stream',form='unformatted',action='read', &
         & iostat=ios,iomsg=detail)
    If (ios/=0) return
    Inquire(unit=s%unit,size=s%bytes,iostat=ios,iomsg=detail)
    If (ios==0) then
       If (s%bytes>0) then
          s%remaining=s%bytes
          s%ok=.true.
          return
       Endif
    Endif
    Close(s%unit,iostat=ios,iomsg=detail)
    If (ios/=0) s%ok=.false.
  End Subroutine Open_input

  Subroutine Close_input(s,ok)
    Type(text_input_t), intent(inout) :: s
    Logical, intent(inout) :: ok
    Integer :: ios
    Integer(int64) :: bytes
    Character(256) :: detail

    Inquire(unit=s%unit,size=bytes,iostat=ios,iomsg=detail)
    If (ios/=0) then
       ok=.false.
    Else
       ok=ok .and. s%ok .and. bytes==s%bytes .and. s%remaining==0
    Endif
    Close(s%unit,iostat=ios,iomsg=detail)
    If (ios/=0) ok=.false.
  End Subroutine Close_input

  Subroutine Fill(s)
    Type(text_input_t), intent(inout) :: s
    Integer :: ios
    Character(256) :: detail

    s%first=1
    s%last=int(min(s%remaining,len(s%buffer,kind=int64)))
    Read(s%unit,iostat=ios,iomsg=detail) s%buffer(:s%last)
    If (ios/=0) s%ok=.false.
  End Subroutine Fill

  ! Only legacy input permits a final unterminated record. Accept CRLF
  ! as a single record delimiter. The caller never uses a stale row.
  Subroutine Read_row(s,row,n)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(out) :: row
    Integer, intent(out) :: n
    Integer :: nl,take

    n=0
    If (.not.s%ok) return
    Do while (s%remaining>0)
       If (s%first>s%last) Call Fill(s)
       If (.not.s%ok) return
       nl=index(s%buffer(s%first:s%last),achar(10))
       take=s%last-s%first+1
       If (nl>0) take=nl-1
       If (take>len(row)-n) then
          s%ok=.false.
          return
       Endif
       If (take>0) row(n+1:n+take)=s%buffer(s%first:s%first+take-1)
       n=n+take
       s%first=s%first+take
       s%remaining=s%remaining-take
       If (nl>0) then
          s%first=s%first+1
          s%remaining=s%remaining-1
          If (n>0) then
             If (row(n:n)==achar(13)) n=n-1
          Endif
          return
       Endif
    Enddo
    s%ok=.not.s%require_eol .and. n>0
  End Subroutine Read_row

  ! Decimal tokens have no list-directed separators or repetitions.
  ! Test the range before conversion, even on runtimes that truncate.
  Logical Function Decimal(token,value,canonical)
    Character(*), intent(in) :: token
    Integer(int64), intent(out) :: value
    Logical, intent(in) :: canonical
    Integer :: first,ios
    Character(256) :: detail
    Logical :: negative

    Decimal=.false.
    If (len(token)==0) return
    negative=token(1:1)=='-'
    first=1
    If (scan(token(1:1),'+-')/=0) first=2
    If (first>len(token)) return
    If (verify(token(first:),'0123456789')/=0) return
    If (canonical) then
       If (token(1:1)=='+') return
       If (token(first:first)=='0' .and. len(token)>1) return
    Endif
    Do while (first<len(token))
       If (token(first:first)/='0') exit
       first=first+1
    Enddo
    If (len(token(first:))>19) return
    If (len(token(first:))==19) then
       If (negative .and. token(first:)=='9223372036854775808') then
          value=int(z'8000000000000000',int64)
          Decimal=.true.
          return
       Endif
       If (token(first:)>'9223372036854775807') return
    Endif
    Read(token(first:),*,iostat=ios,iomsg=detail) value
    If (ios/=0) return
    If (negative) value=-value
    Decimal=.true.
  End Function Decimal

  Logical Function Native_integer(token,value,canonical)
    Character(*), intent(in) :: token
    Integer, intent(out) :: value
    Logical, intent(in) :: canonical
    Integer(int64) :: wide

    Native_integer=.false.
    If (.not.Decimal(token,wide,canonical)) return
    If (wide>huge(0) .or. wide<(-int(huge(0),int64)-1)) return
    value=int(wide)
    Native_integer=.true.
  End Function Native_integer

  !> @brief Decode one text record from a legacy or versioned file.
  !> @details Replace the caller's stage only after consuming the entire
  !> file, validating every field and stream component, and checking close.
  Subroutine Restart_read_text(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok

    Call Read_record(path,target,record,.false.,ok)
  End Subroutine Restart_read_text

  !> @brief Read a checkpoint for a configuration-only import (#373).
  !> @details Model, cache and runtime identity may differ and are returned as stored (legacy files
  !> have none). A restart cache is parsed and dropped. Never use the result to continue a run.
  Subroutine Restart_import_text(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok

    Call Read_record(path,target,record,.true.,ok)
  End Subroutine Restart_import_text

  Subroutine Read_record(path,target,record,import,ok)
    Character(*), intent(in) :: path
    Logical, intent(in) :: import
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), allocatable, intent(inout) :: record
    Logical, intent(out) :: ok
    Type(restart_record_t), allocatable :: staged
    Type(text_input_t) :: s
    Integer :: ios
    Character(256) :: detail

    ok=.false.
    If (.not.allocated(target%vertex_type)) return
    If (.not.Restart_extents(target,size(target%vertex_type,kind=int64),int(target%ntime,int64), &
         & target%cache_length)) return
    If (lbound(target%vertex_type,1)/=1) return
    Allocate(staged,stat=ios,errmsg=detail)
    If (ios/=0) return
    Call Open_input(path,s)
    If (.not.s%ok) return
    s%import=import
    Call Fill(s)
    staged%encoding=RESTART_TEXT
    If (s%ok) then
       If (s%buffer(1:1)=='#') then
          Call Read_v2(s,target,staged,ok)
       Else
          ! The full legacy grammar admits no marker anywhere.
          Call Read_v1(s,target,staged,ok)
       Endif
    Endif
    Call Close_input(s,ok)
    ! Move the whole record, including the deferred lengths and allocation
    ! state of all nested components, without any further allocations.
    If (.not.ok) return
    If (import) then
       If (allocated(staged%cache)) Deallocate(staged%cache)
       If (allocated(staged%cache_id)) Deallocate(staged%cache_id)
    Endif
    Call move_alloc(staged,record)
  End Subroutine Read_record

  Subroutine Read_label(s,label)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Character(64) :: row
    Integer :: n

    Call Read_row(s,row,n)
    If (.not.s%ok) return
    If (n/=len(label) .or. row(:n)/=label) s%ok=.false.
  End Subroutine Read_label

  Subroutine Named_row(s,label,row,n)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Character(*), intent(out) :: row
    Integer, intent(out) :: n
    Integer :: j

    Call Read_row(s,row,n)
    If (.not.s%ok) return
    j=len(label)+1
    If (n<=j) then
       s%ok=.false.
       return
    Endif
    s%ok=row(:j)==label//' '
  End Subroutine Named_row

  Integer(int64) Function Number(s,label)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Character(64) :: row
    Integer :: n
    Integer(int64) :: value

    Number=-1
    Call Named_row(s,label,row,n)
    If (.not.s%ok) return
    s%ok=Decimal(row(len(label)+2:n),value,.true.)
    If (.not.s%ok) return
    s%ok=value>=0
    If (s%ok) Number=value
  End Function Number

  Integer Function Small(s,label)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Integer(int64) :: value

    Small=-1
    value=Number(s,label)
    If (value>huge(0)) s%ok=.false.
    If (s%ok) Small=int(value)
  End Function Small

  Subroutine Read_vector(s,label,values)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Integer(int64), intent(out) :: values(:)
    Character(:), allocatable :: row
    Character(256) :: detail
    Integer :: n,i,first,last,ios

    If (.not.s%ok) return
    s%ok=size(values,kind=int64)<(int(huge(0),int64)-len(label)-1)/21
    If (.not.s%ok) return
    Allocate(character(len(label)+21*size(values)) :: row,stat=ios,errmsg=detail)
    If (ios/=0) then
       s%ok=.false.
       return
    Endif
    Call Named_row(s,label,row,n)
    If (.not.s%ok) return
    first=len(label)+2
    Do i=1,size(values)
       last=index(row(first:n),' ')+first-2
       If (last<first-1) last=n
       s%ok=Decimal(row(first:last),values(i),.true.)
       If (.not.s%ok) return
       first=last+2
       If (i<size(values) .and. first>n) then
          s%ok=.false.
          return
       Endif
    Enddo
    s%ok=last==n
  End Subroutine Read_vector

  ! Each expected byte has exactly two hex digits. Compare in place to
  ! avoid accepting padded strings, then retain a checked owned copy.
  Subroutine Read_identity(s,label,expected,saved)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label,expected
    Character(:), allocatable, intent(out) :: saved
    Character(:), allocatable :: row
    Character(256) :: detail
    Integer :: n,i,j,ios,b

    If (.not.s%ok) return
    s%ok=len(expected,kind=int64)>0 .and. len(expected,kind=int64)<(int(huge(0),int64)-len(label)-2)/2
    If (.not.s%ok) return
    j=len(label)+2*len(expected)+1
    s%ok=s%remaining>j
    If (.not.s%ok) return
    Allocate(character(j+1) :: row,stat=ios,errmsg=detail)
    If (ios/=0) then
       s%ok=.false.
       return
    Endif
    Call Named_row(s,label,row,n)
    If (.not.s%ok) return
    s%ok=n==j
    If (.not.s%ok) return
    Do i=1,len(expected)
       j=len(label)+2*i
       b=iachar(expected(i:i))
       s%ok=index(hex,row(j:j))==b/16+1 .and. index(hex,row(j+1:j+1))==mod(b,16)+1
       If (.not.s%ok) return
    Enddo
    Allocate(character(len(expected)) :: saved,stat=ios,errmsg=detail)
    s%ok=ios==0
    If (s%ok) saved(:)=expected
  End Subroutine Read_identity

  Logical Function Decode_bits(token,value)
    Character(*), intent(in) :: token
    Real(dp), intent(out) :: value
    Integer(int64) :: bits
    Character(256) :: detail
    Integer :: ios

    Decode_bits=.false.
    If (len(token)/=16 .or. verify(token,hex)/=0) return
    Read(token,'(z16)',iostat=ios,iomsg=detail) bits
    If (ios/=0) return
    value=transfer(bits,0.d0)
    Decode_bits=.true.
  End Function Decode_bits

  ! Decode the stored identity when its length can differ. Bound a set read by the target.
  Subroutine Read_stored(s,label,saved,max_bytes)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(in) :: label
    Character(:), allocatable, intent(out) :: saved
    Character(:), allocatable :: row
    Character(256) :: detail
    Integer :: n,i,j,ios,high,low,first
    Integer(int64), intent(in), optional :: max_bytes
    Integer(int64) :: capacity

    If (.not.s%ok) return
    capacity=s%remaining
    If (present(max_bytes)) capacity=min(capacity,len(label)+1+2*max_bytes)
    s%ok=capacity<huge(0)-1
    If (.not.s%ok) return
    Allocate(character(int(capacity)+1) :: row,stat=ios,errmsg=detail)
    If (ios/=0) then
       s%ok=.false.
       return
    Endif
    Call Named_row(s,label,row,n)
    If (.not.s%ok) return
    first=len(label)+2
    s%ok=n>=first+1 .and. mod(n-first+1,2)==0
    If (.not.s%ok) return
    Allocate(character((n-first+1)/2) :: saved,stat=ios,errmsg=detail)
    s%ok=ios==0
    If (.not.s%ok) return
    Do i=1,len(saved)
       j=first+2*(i-1)
       high=index(hex,row(j:j))
       low=index(hex,row(j+1:j+1))
       s%ok=high>0 .and. low>0
       If (.not.s%ok) return
       saved(i:i)=achar(16*(high-1)+low-1)
    Enddo
  End Subroutine Read_stored

  Subroutine Read_rng(s,record)
    Type(text_input_t), intent(inout) :: s
    Type(restart_record_t), intent(inout) :: record
    Character(64) :: row
    Character(256) :: detail
    Integer(int64), allocatable :: words(:)
    Integer(int64) :: count
    Integer :: ios,flag,n,k

    Associate(r=>record%rng)
      r%algorithm=Small(s,'rng/algorithm')
      r%state_version=Small(s,'rng/state_version')
      r%stream_version=Small(s,'rng/stream_version')
      r%position=Number(s,'rng/position')
      If (.not.s%ok) return
      Select case(r%algorithm)
      Case(RNG_PHILOX)
         Allocate(r%philox,stat=ios,errmsg=detail)
         If (ios/=0) then
            s%ok=.false.
            return
         Endif
         r%philox%rounds=Small(s,'rng/rounds')
         Call Read_vector(s,'rng/key',r%philox%key)
         Call Read_vector(s,'rng/counter',r%philox%counter)
         r%philox%p=Small(s,'rng/p')
         flag=Small(s,'rng/has_spare')
         If (flag/=0 .and. flag/=1) s%ok=.false.
         r%philox%has_spare=flag==1
         Call Named_row(s,'rng/spare',row,n)
         If (s%ok) s%ok=Decode_bits(row(len('rng/spare')+2:n),r%philox%spare)
      Case(RNG_FORTRAN)
         If (s%import) then
            Call Read_stored(s,'rng/runtime',r%runtime)
            r%word_bits=Small(s,'rng/word_bits')
            count=Number(s,'rng/word_count')
            If (count<1 .or. count>1024) s%ok=.false.
            k=0
            If (s%ok) k=int(count)
         Else
            Call Read_identity(s,'rng/runtime',compiler_version(),r%runtime)
            r%word_bits=Small(s,'rng/word_bits')
            Call Get_seed_Len(k)
            If (Number(s,'rng/word_count')/=k) s%ok=.false.
         Endif
         If (k<=0 .or. k>(huge(0)-32)/32 .or. k>s%remaining/2) s%ok=.false.
         If (.not.s%ok) return
         Allocate(words(k),r%words(k),stat=ios,errmsg=detail)
         If (ios/=0) then
            s%ok=.false.
            return
         Endif
         Call Read_vector(s,'rng/words',words)
         If (.not.s%ok) return
         s%ok=all(words>=(-int(huge(0),int64)-1) .and. words<=huge(0))
         If (s%ok) r%words(:)=int(words)
      Case default
         s%ok=.false.
      End select
    End associate
  End Subroutine Read_rng

  Subroutine Read_header(s,record)
    Type(text_input_t), intent(inout) :: s
    Type(restart_record_t), intent(inout) :: record
    Call Read_label(s,magic)
    If (.not.s%ok) return
    record%format_version=RESTART_VERSION
    record%rng%logical_id=Small(s,'walker_id')
    record%rng%parameter_group=Small(s,'parameter_group')
    record%generation=Number(s,'generation')
    record%bins=Number(s,'bins')
    record%sweeps=Number(s,'sweeps')
    record%equal_count=Number(s,'equal_count')
    record%tau_count=Number(s,'tau_count')
  End Subroutine Read_header

  !> @brief Read owner, progress and generator before the model supplies the field layout.
  !> @details Skip the variable-length identities. The full decoder validates them after setup.
  Subroutine Restart_header_text(path,record,ok)
    Character(*), intent(in) :: path
    Type(restart_record_t), intent(out) :: record
    Logical, intent(out) :: ok
    Type(text_input_t) :: s
    Integer(int64) :: cache_size
    Integer :: ios, i, nl, take

    ok=.false.
    Call Open_input(path,s)
    If (.not.s%ok) return
    Call Read_header(s,record)
    If (Number(s,'n_op')<0) s%ok=.false.
    If (Number(s,'n_time')<0) s%ok=.false.
    cache_size=Number(s,'cache_length')
    Do i=1,merge(2,1,cache_size>0)
       Do while (s%ok .and. s%remaining>0)
          If (s%first>s%last) Call Fill(s)
          If (.not.s%ok) exit
          nl=index(s%buffer(s%first:s%last),achar(10))
          take=merge(nl,s%last-s%first+1,nl>0)
          s%first=s%first+take
          s%remaining=s%remaining-take
          If (nl>0) exit
       Enddo
    Enddo
    record%rng%algorithm=Small(s,'rng/algorithm')
    Close(s%unit,iostat=ios)
    ok=s%ok .and. ios==0
  End Subroutine Restart_header_text

  Subroutine Read_v2(s,target,record,ok)
    Type(text_input_t), intent(inout) :: s
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(inout) :: record
    Logical, intent(out) :: ok
    Integer(int64) :: ops,times,cache_length,i
    Integer :: ios,n,op,t
    Character(34) :: row
    Character(256) :: detail
    Real(dp) :: x,y
    Type(restart_target_t) :: extents

    ok=.false.
    Call Read_header(s,record)
    ops=Number(s,'n_op')
    times=Number(s,'n_time')
    cache_length=Number(s,'cache_length')
    If (.not.s%ok) return
    ! An import drops the cache, so the file may hold any length.
    extents=target
    If (s%import) extents%cache_length=cache_length
    If (.not.Restart_extents(extents,ops,times,cache_length)) return
    If (s%import) then
       Call Read_stored(s,'model_id',record%model_id)
       If (cache_length>0) Call Read_stored(s,'cache_id',record%cache_id)
    Else
       If (.not.allocated(target%model_id)) return
       If (target%allow_nwrap_change) then
          ! Nwrap can gain at most range(0) decimal places. Record_valid checks the decoded bytes.
          Call Read_stored(s,'model_id',record%model_id,len(target%model_id,kind=int64)+range(0))
       Else
          Call Read_identity(s,'model_id',target%model_id,record%model_id)
       Endif
       If (cache_length>0) then
          If (.not.allocated(target%cache_id)) return
          Call Read_identity(s,'cache_id',target%cache_id,record%cache_id)
       Endif
    Endif
    Call Read_rng(s,record)
    Call Read_label(s,'configuration')
    If (.not.s%ok) return
    If (.not.s%import) then
       If (.not.record%rng%valid(target%parameter_group,target%walker_id)) return
    Endif
    ! B8 bounds the in-memory product. Check the larger text payload against
    ! bytes remaining before allocating, including every required newline.
    If (ops*times>s%remaining/34) return
    If (cache_length>(s%remaining-34*ops*times)/17) return
    Allocate(record%field(ops,times),stat=ios,errmsg=detail)
    If (ios/=0) return
    Do t=1,int(times)
       Do op=1,int(ops)
          Call Read_row(s,row,n)
          If (.not.s%ok .or. n/=33) return
          If (row(17:17)/=' ') return
          If (.not.Decode_bits(row(:16),x)) return
          If (.not.Decode_bits(row(18:33),y)) return
          record%field(op,t)=cmplx(x,y,dp)
       Enddo
    Enddo
    If (cache_length>0) then
       Call Read_label(s,'restart_cache')
       If (.not.s%ok .or. cache_length>s%remaining/17) return
       Allocate(record%cache(cache_length),stat=ios,errmsg=detail)
       If (ios/=0) return
       Do i=1,cache_length
          Call Read_row(s,row,n)
          If (.not.s%ok) return
          If (.not.Decode_bits(row(:n),record%cache(i))) return
       Enddo
    Endif
    ok=s%remaining==0
    If (.not.ok) return
    If (s%import) then
       ok=record%importable(target)
    Else
       ok=record%valid(target)
    Endif
  End Subroutine Read_v2

  ! Decimal I/O can flush subnormals to zero and raise sticky flags. Set
  ! and restore both in the scope doing the I/O. A helper returning to
  ! its caller can implicitly restore that caller's stale flags or mode.
  Logical Function Abrupt_underflow()
    Logical :: gradual

    gradual=.true.
    If (ieee_support_underflow_control(1.d0)) Call ieee_get_underflow_mode(gradual)
    Abrupt_underflow=.not.gradual
  End Function Abrupt_underflow

  !> @brief Read only the original sequential layout for Fields_mod.
  !> @details Keep the old optional cache policy and field diagnostics. The
  !> production path cannot select v2 or install a Philox state here.
  Subroutine Legacy_read_text(path,types,field,words,cache,problem,expected_cache)
    Character(*), intent(in) :: path
    Integer, intent(in) :: types(:)
    Complex(dp), intent(out) :: field(:,:)
    Integer, allocatable, intent(out) :: words(:)
    Real(dp), allocatable, intent(out) :: cache(:)
    Character(*), intent(out) :: problem
    Integer(int64), intent(in), optional :: expected_cache
    Type(text_input_t) :: s
    Logical :: flags(size(ieee_all)),abrupt
    Logical :: ok

    problem='input'
    Call Open_input(path,s)
    If (.not.s%ok) return
    ! A truncated final exponent can still decode to the same value.
    ! On readback require the newline written by every complete record.
    s%require_eol=present(expected_cache)
    Call ieee_get_flag(ieee_all,flags)
    abrupt=Abrupt_underflow()
    If (abrupt) Call ieee_set_underflow_mode(.true.)
    Call Legacy_payload(s,types,field,words,cache,problem,expected_cache)
    If (abrupt) Call ieee_set_underflow_mode(.false.)
    Call ieee_set_flag(ieee_all,flags)
    ok=problem==''
    Call Close_input(s,ok)
    If (.not.ok .and. problem=='') problem='close'
  End Subroutine Legacy_read_text

  Subroutine Read_v1(s,target,record,ok)
    Type(text_input_t), intent(inout) :: s
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(inout) :: record
    Logical, intent(out) :: ok
    Integer :: ios,ops
    Character(256) :: detail
    Character(16) :: problem
    Logical :: flags(size(ieee_all)),abrupt

    ok=.false.
    ops=size(target%vertex_type)
    If (int(ops,int64)*target%ntime>s%remaining/2) return
    Allocate(record%field(ops,target%ntime),stat=ios,errmsg=detail)
    If (ios/=0) return
    s%require_eol=.false.
    Call ieee_get_flag(ieee_all,flags)
    abrupt=Abrupt_underflow()
    If (abrupt) Call ieee_set_underflow_mode(.true.)
    If (s%import) then
       Call Legacy_payload(s,target%vertex_type,record%field,record%rng%words,record%cache,problem)
    Else
       Call Legacy_payload(s,target%vertex_type,record%field,record%rng%words,record%cache,problem,target%cache_length)
    Endif
    If (abrupt) Call ieee_set_underflow_mode(.false.)
    Call ieee_set_flag(ieee_all,flags)
    If (problem/='') return
    ! Legacy metadata is inferred, never proof of a matching source runtime.
    record%format_version=1
    Associate(r=>record%rng)
      r%logical_id=target%walker_id
      r%parameter_group=target%parameter_group
      r%algorithm=RNG_FORTRAN
      r%state_version=RNG_STATE_VERSION
      r%stream_version=RNG_FORTRAN_VERSION
      r%position=0
      r%word_bits=storage_size(0)
      Allocate(character(len(compiler_version())) :: r%runtime,stat=ios,errmsg=detail)
      If (ios/=0) return
      r%runtime(:)=compiler_version()
    End associate
    If (s%import) then
       ok=Restart_legacy_importable(record,target)
    Else
       ok=Restart_legacy_valid(record,target)
    Endif
  End Subroutine Read_v1

  ! Empty records never supply another copy of the preceding word or field.
  Logical Function Legacy_row(s,row)
    Type(text_input_t), intent(inout) :: s
    Character(*), intent(out) :: row
    Integer :: n,j

    Legacy_row=.false.
    Do while (s%remaining>0)
       Call Read_row(s,row,n)
       If (.not.s%ok .or. n==len(row)) then
          s%ok=.false.
          return
       Endif
       If (n==0) cycle
       Do j=1,n
          If (row(j:j)==achar(9)) row(j:j)=' '
       Enddo
       row(n+1:)=' '
       If (len_trim(row)==0) cycle
       row=adjustl(row)
       Legacy_row=.true.
       return
    Enddo
  End Function Legacy_row

  ! A seed can wrap. Even the record with the last word must be consumed
  ! completely, including any delimiters following a repetition.
  Logical Function Read_words(s,words)
    Type(text_input_t), intent(inout) :: s
    Integer, allocatable, intent(out) :: words(:)
    Character(:), allocatable :: row
    Character(256) :: detail
    Integer :: k,ios,filled,first,j,copies,star,value
    Logical :: need_word

    Read_words=.false.
    Call Get_seed_Len(k)
    If (k<=0 .or. k>(huge(0)-32)/32) return
    Allocate(words(k),stat=ios,errmsg=detail)
    If (ios/=0) return
    Allocate(character(max(256,32*k)) :: row,stat=ios,errmsg=detail)
    If (ios/=0) return
    filled=0
    need_word=.true.
    Do while (filled<k)
       If (.not.Legacy_row(s,row)) return
       first=1
       Do j=1,len_trim(row)+1
          If (row(j:j)==' ' .or. row(j:j)==',') then
             If (first<j) then
                copies=1
                star=index(row(first:j-1),'*')
                If (star/=0) then
                   If (scan(row(first:first),'+-')/=0) return
                   If (.not.Native_integer(row(first:first+star-2),copies,.false.)) return
                   first=first+star
                Endif
                If (copies<1 .or. copies>k-filled) return
                If (.not.Native_integer(row(first:j-1),value,.false.)) return
                words(filled+1:filled+copies)=value
                filled=filled+copies
                need_word=.false.
             Endif
             If (row(j:j)==',') then
                If (need_word) return
                need_word=.true.
             Endif
             first=j+1
          Endif
       Enddo
    Enddo
    Read_words=.not.need_word
  End Function Read_words

  ! Validate each component separately. The legacy grammar includes D and
  ! signed exponents without E, and permits long runs of leading zeros.
  Logical Function Legacy_real(token,value)
    Use, intrinsic :: iso_c_binding, only: c_char, c_ptr, c_double, c_loc, c_associated, c_null_char
    Character(*), intent(in) :: token
    Real(dp), intent(out) :: value
    Interface
       Function Convert(text,tail) Bind(C,name='strtod') Result(number)
         Import :: c_char, c_ptr, c_double
         Character(kind=c_char), intent(in) :: text(*)
         Type(c_ptr), intent(out) :: tail
         Real(c_double) :: number
       End Function Convert
    End Interface
    Character(*), parameter :: digits='0123456789'
    ! First decimal magnitude rounding to infinity in binary64, exactly
    ! 2**1024 - 2**970. A list read of that magnitude can trap before IOSTAT.
    Character(*), parameter :: limit= &
         & '17976931348623158079372897140530341507993413271003782693617377898044496829276475'// &
         & '09466490179775872070963302864166928879109465555478519404026306574886715058206819'// &
         & '08902000708383676273854845817711531764475730270069855571366959622842914819860834'// &
         & '936475292719074168444365510704342711559699508093042880177904174497792'
    Character(kind=c_char,len=len(token)+6), target :: significant
    Type(c_ptr) :: tail
    Integer :: j,last,n,fractional,power,digit
    Logical :: point,have_digit,negative,minus
    Legacy_real=.false.
    j=verify(token,' ')
    If (j==0) return
    last=len_trim(token)
    minus=token(j:j)=='-'
    If (scan(token(j:j),'+-')/=0) j=j+1
    point=.false.
    have_digit=.false.
    n=0
    fractional=0
    Do while (j<=last)
       If (scan(token(j:j),digits)/=0) then
          have_digit=.true.
          If (point) fractional=fractional+1
          If (n>0 .or. token(j:j)/='0') then
             n=n+1
             significant(n:n)=token(j:j)
          Endif
       Elseif (token(j:j)=='.' .and. .not.point) then
          point=.true.
       Else
          exit
       Endif
       j=j+1
    Enddo
    If (.not.have_digit) return
    power=0
    If (j<=last) then
       If (scan(token(j:j),'EeDd')/=0) j=j+1
       If (j>last) return
       negative=token(j:j)=='-'
       If (scan(token(j:j),'+-')/=0) j=j+1
       If (j>last) return
       ! The entire legacy row has at most 255 characters. Larger exponent
       ! magnitudes cannot bring any nonzero mantissa back into range.
       Do while (j<=last)
          digit=index(digits,token(j:j))-1
          If (digit<0) return
          power=min(1000,10*power+digit)
          j=j+1
       Enddo
       If (negative) power=-power
    Endif
    power=power+n-fractional
    If (n==0 .or. power< -323) then
       ! Magnitudes below 1e-324 round to zero even with gradual underflow.
       value=0.d0
    Else
       If (power>len(limit)) return
       If (power==len(limit)) then
          ! At equal scale compare all significant digits, including those
          ! beyond normal output precision. Shorter equal prefixes are safe.
          If (significant(:n)>limit(:n)) return
       Endif
       ! Use only integer digits and a bounded exponent. This needs no locale
       ! changes and bypasses processor limits on list-directed exponents.
       ! With at most 255 digits, -578 <= power - n <= 308.
       significant(n+1:n+2)='e+'
       If (power<n) significant(n+2:n+2)='-'
       power=abs(power-n)
       Do j=n+5,n+3,-1
          digit=mod(power,10)+1
          significant(j:j)=digits(digit:digit)
          power=power/10
       Enddo
       significant(n+6:n+6)=c_null_char
       value=Convert(significant,tail)
       If (.not.c_associated(tail,c_loc(significant(n+6:n+6)))) return
       If (.not.Is_finite(value)) return
    Endif
    If (minus) value=transfer(ibset(transfer(value,0_int64),63),0.d0)
    Legacy_real=.true.
  End Function Legacy_real

  ! A complete nonfinite cache value still triggers the existing
  ! Langevin/HMC rebuild. A missing value or a second item is invalid.
  Pure Logical Function Special_cache_value(row)
    Character(*), intent(in) :: row
    Character(8) :: name
    Integer :: j, code
    Special_cache_value=.false.
    j=1
    If (scan(row(1:1),'+-')/=0) j=2
    If (len_trim(row)-j+1>len(name)) return
    name=row(j:)
    Do j=1,len_trim(name)
       code=iachar(name(j:j))
       If (code>=iachar('A') .and. code<=iachar('Z')) name(j:j)=achar(code+iachar('a')-iachar('A'))
    Enddo
    Special_cache_value=name=='nan' .or. name=='inf' .or. name=='infinity'
  End Function Special_cache_value

  Subroutine Legacy_payload(s,types,field,words,cache,problem,expected_cache)
    Type(text_input_t), intent(inout) :: s
    Integer, intent(in) :: types(:)
    Complex(dp), intent(out) :: field(:,:)
    Integer, allocatable, intent(out) :: words(:)
    Real(dp), allocatable, intent(out) :: cache(:)
    Character(*), intent(out) :: problem
    Integer(int64), intent(in), optional :: expected_cache
    Integer :: i,t,v,n,comma,k,ios
    Character(256) :: row,detail
    Real(dp) :: x,y

    problem='seed'
    If (.not.Read_words(s,words)) return
    problem='field'
    If (size(types)/=size(field,1)) return
    Do t=1,size(field,2)
       Do i=1,size(types)
          If (.not.Legacy_row(s,row)) return
          Select case(types(i))
          Case(1,2)
             If (.not.Native_integer(trim(row),v,.false.)) return
             field(i,t)=cmplx(real(v,dp),0.d0,dp)
          Case(3)
             If (.not.Legacy_real(row,x)) return
             field(i,t)=cmplx(x,0.d0,dp)
          Case(4)
             n=len_trim(row)
             comma=index(row,',')
             If (row(1:1)/='(' .or. row(n:n)/=')' .or. comma<=2 .or. comma>=n-1) return
             If (.not.Legacy_real(row(2:comma-1),x)) return
             If (.not.Legacy_real(row(comma+1:n-1),y)) return
             field(i,t)=cmplx(x,y,dp)
          Case default
             return
          End select
       Enddo
    Enddo
    problem='trailer'
    Do while (Legacy_row(s,row))
       If (row/='#restart_cache') then
          problem='extra'
          return
       Endif
       problem='cache'
       If (allocated(cache)) return
       If (.not.Legacy_row(s,row)) return
       If (.not.Native_integer(trim(row),k,.false.)) return
       If (k<0 .or. k==huge(k) .or. k>s%remaining/2+1) return
       If (present(expected_cache)) then
          If (k/=0 .and. k/=expected_cache) return
       Endif
       Allocate(cache(k),stat=ios,errmsg=detail)
       If (ios/=0) return
       Do i=1,k
          If (.not.Legacy_row(s,row)) return
          If (.not.Legacy_real(row,cache(i))) then
             If (.not.Special_cache_value(row)) return
             Read(row,*,iostat=ios,iomsg=detail) cache(i)
             If (ios/=0) return
          Endif
       Enddo
       problem='trailer'
    Enddo
    If (s%ok) problem=''
  End Subroutine Legacy_payload

  !> @brief Stage an exclusive new checkpoint for a later publication vote.
  !> @details No rename or replacement here. Treat write, flush, close or
  !> readback failure as an unusable stage, even after a silent short write.
  Subroutine Restart_write_text(path,target,record,ok)
    Character(*), intent(in) :: path
    Type(restart_target_t), intent(in) :: target
    Type(restart_record_t), intent(in) :: record
    Logical, intent(out) :: ok
    Type(restart_record_t), allocatable :: readback
    Character(256) :: detail
    Integer :: u,ios

    ok=.false.
    If (len_trim(path)==0 .or. index(path,achar(0))/=0) return
    If (record%encoding/=RESTART_TEXT) return
    If (record%format_version==1) then
       If (.not.Restart_legacy_valid(record,target)) return
       Call Legacy_write_text(path,target%vertex_type,record%field,record%rng%words,record%cache,ok)
       return
    Endif
    If (.not.record%valid(target)) return
    Open(newunit=u,file=path,status='new',action='write',iostat=ios,iomsg=detail)
    If (ios/=0) return
    Call Write_v2(u,record,ok)
    Call Finish_output(u,ok)
    If (.not.ok) return
    Call Restart_read_text(path,target,readback,ok)
    If (ok) ok=Restart_matches(record,readback)
  End Subroutine Restart_write_text

  Subroutine Finish_output(u,ok)
    Integer, intent(in) :: u
    Logical, intent(inout) :: ok
    Integer :: ios
    Character(256) :: detail

    Flush(u,iostat=ios,iomsg=detail)
    If (ios/=0) ok=.false.
    Close(u,iostat=ios,iomsg=detail)
    If (ios/=0) ok=.false.
  End Subroutine Finish_output

  !> @brief Stage an exclusive legacy file, still without any rename.
  !> @details Keep the compatible writer's precision probes and compare
  !> every stored component and native word after a successful close.
  Subroutine Legacy_write_text(path,types,field,words,cache,ok)
    Character(*), intent(in) :: path
    Integer, intent(in) :: types(:),words(:)
    Complex(dp), intent(in) :: field(:,:)
    Real(dp), allocatable, intent(in) :: cache(:)
    Logical, intent(out) :: ok
    Type(restart_record_t) :: readback
    Integer :: u,ios
    Integer(int64) :: n
    Character(256) :: detail
    Character(16) :: problem
    Logical :: flags(size(ieee_all)),abrupt

    ok=.false.
    If (len_trim(path)==0 .or. index(path,achar(0))/=0) return
    If (size(types)/=size(field,1)) return
    n=0
    If (allocated(cache)) then
       n=size(cache,kind=int64)
       If (n>=huge(0) .or. lbound(cache,1)/=1) return
    Endif
#ifdef __INTEL_COMPILER
    ! This file is compiled without -no-wrap-margin (Libraries/Modules/Makefile): the record length keeps the words on one line.
    Open(newunit=u,file=path,status='new',action='write',recl=4096+32*size(words),iostat=ios,iomsg=detail)
#else
    Open(newunit=u,file=path,status='new',action='write',iostat=ios,iomsg=detail)
#endif
    If (ios/=0) return
    Call ieee_get_flag(ieee_all,flags)
    abrupt=Abrupt_underflow()
    If (abrupt) Call ieee_set_underflow_mode(.true.)
    Call Write_legacy_payload(u,types,field,words,cache,ok)
    If (abrupt) Call ieee_set_underflow_mode(.false.)
    Call ieee_set_flag(ieee_all,flags)
    Call Finish_output(u,ok)
    If (.not.ok) return
    ok=.false.
    Allocate(readback%field(size(field,1),size(field,2)),stat=ios,errmsg=detail)
    If (ios/=0) return
    Call Legacy_read_text(path,types,readback%field,readback%rng%words,readback%cache,problem,n)
    If (problem/='') return
    If (size(words)/=size(readback%rng%words)) return
    If (any(words/=readback%rng%words)) return
    ok=Restart_payload_matches(field,cache,readback,types)
  End Subroutine Legacy_write_text

  Subroutine Write_legacy_payload(u,types,field,words,cache,ok)
    Integer, intent(in) :: u,types(:),words(:)
    Complex(dp), intent(in) :: field(:,:)
    Real(dp), allocatable, intent(in) :: cache(:)
    Logical, intent(out) :: ok
    Integer :: i,t,ios
    Character(128) :: probe
    Character(256) :: detail
    Real(dp) :: decoded
    Complex(dp) :: pair
    Logical :: short_output,short_complex
    Integer(int64), parameter :: sign_bit=ibset(0_int64,63)
    Real(dp), parameter :: minus_zero=transfer(sign_bit,0.d0)
    Character(*), parameter :: signed_zero='-0.00000000000000000E+000'
    Logical :: unsigned_real,unsigned_pair,unsigned_cache

    ok=.false.
    If (size(field,1)/=size(types)) return
    Write(u,*,iostat=ios,iomsg=detail) words
    If (ios/=0) return
    Write(probe,*,iostat=ios,iomsg=detail) nearest(1.d0,1.d0)
    If (ios/=0) return
    Read(probe,*,iostat=ios,iomsg=detail) decoded
    If (ios/=0) return
    short_output=decoded/=nearest(1.d0,1.d0)
    Write(probe,*,iostat=ios,iomsg=detail) cmplx(1.d0,nearest(1.d0,1.d0),dp)
    If (ios/=0) return
    Read(probe,*,iostat=ios,iomsg=detail) pair
    If (ios/=0) return
    short_complex=aimag(pair)/=nearest(1.d0,1.d0)
    ! Some processors suppress the sign even on explicit ES output. Only
    ! override a lost zero sign, keeping the usual legacy formatting intact.
    Write(probe,'(ES25.17E3)',iostat=ios,iomsg=detail) minus_zero
    If (ios/=0) return
    unsigned_cache=index(probe,'-')==0
    unsigned_real=unsigned_cache
    unsigned_pair=unsigned_cache
    If (.not.short_output) then
       Write(probe,*,iostat=ios,iomsg=detail) minus_zero
       If (ios/=0) return
       unsigned_real=index(probe,'-')==0
    Endif
    If (.not.short_complex) then
       Write(probe,*,iostat=ios,iomsg=detail) cmplx(1.d0,minus_zero,dp)
       If (ios/=0) return
       unsigned_pair=index(probe,'-')==0
    Endif
    Do t=1,size(field,2)
       Do i=1,size(types)
          Select case(types(i))
          Case(1,2)
             Write(u,*,iostat=ios,iomsg=detail) nint(real(field(i,t)))
          Case(3)
             If (unsigned_real .and. transfer(real(field(i,t)),0_int64)==sign_bit) then
                Write(u,'(a)',iostat=ios,iomsg=detail) signed_zero
             Elseif (short_output) then
                Write(u,'(ES25.17E3)',iostat=ios,iomsg=detail) real(field(i,t))
             Else
                Write(u,*,iostat=ios,iomsg=detail) real(field(i,t))
             Endif
          Case(4)
             If (unsigned_pair .and. transfer(aimag(field(i,t)),0_int64)==sign_bit) then
                Write(u,'("(",ES25.17E3,",",a,")")',iostat=ios,iomsg=detail) real(field(i,t)),signed_zero
             Elseif (short_complex) then
                Write(u,'("(",ES25.17E3,",",ES25.17E3,")")',iostat=ios,iomsg=detail) field(i,t)
             Else
                Write(u,*,iostat=ios,iomsg=detail) field(i,t)
             Endif
          Case default
             return
          End select
          If (ios/=0) return
       Enddo
    Enddo
    If (allocated(cache)) then
       Write(u,'(a)',iostat=ios,iomsg=detail) '#restart_cache'
       If (ios/=0) return
       Write(u,*,iostat=ios,iomsg=detail) size(cache)
       If (ios/=0) return
       Do i=1,size(cache)
          If (unsigned_cache .and. transfer(cache(i),0_int64)==sign_bit) then
             Write(u,'(a)',iostat=ios,iomsg=detail) signed_zero
          Else
             Write(u,'(ES25.17E3)',iostat=ios,iomsg=detail) cache(i)
          Endif
          If (ios/=0) return
       Enddo
    Endif
    ok=.true.
  End Subroutine Write_legacy_payload

  Subroutine Write_v2(u,record,ok)
    Integer, intent(in) :: u
    Type(restart_record_t), intent(in) :: record
    Logical, intent(out) :: ok
    Integer :: ios,op,t
    Integer(int64) :: i,n
    Character(256) :: detail

    ok=.false.
    n=0
    If (allocated(record%cache)) n=size(record%cache,kind=int64)
    Write(u,'(a)',iostat=ios,iomsg=detail) magic
    If (ios/=0) return
    Call Put('walker_id',int(record%rng%logical_id,int64))
    Call Put('parameter_group',int(record%rng%parameter_group,int64))
    Call Put('generation',record%generation)
    Call Put('bins',record%bins)
    Call Put('sweeps',record%sweeps)
    Call Put('equal_count',record%equal_count)
    Call Put('tau_count',record%tau_count)
    Call Put('n_op',size(record%field,1,kind=int64))
    Call Put('n_time',size(record%field,2,kind=int64))
    Call Put('cache_length',n)
    Call Put_identity('model_id',record%model_id)
    If (n>0) Call Put_identity('cache_id',record%cache_id)
    Associate(r=>record%rng)
      Call Put('rng/algorithm',int(r%algorithm,int64))
      Call Put('rng/state_version',int(r%state_version,int64))
      Call Put('rng/stream_version',int(r%stream_version,int64))
      Call Put('rng/position',r%position)
      If (ios/=0) return
      Select case(r%algorithm)
      Case(RNG_PHILOX)
         Call Put('rng/rounds',int(r%philox%rounds,int64))
         If (ios/=0) return
         Write(u,'(ss,a,2(1x,i0))',iostat=ios,iomsg=detail) 'rng/key',r%philox%key
         If (ios/=0) return
         Write(u,'(ss,a,4(1x,i0))',iostat=ios,iomsg=detail) 'rng/counter',r%philox%counter
         If (ios/=0) return
         Call Put('rng/p',int(r%philox%p,int64))
         Call Put('rng/has_spare',merge(1_int64,0_int64,r%philox%has_spare))
         If (ios/=0) return
         Write(u,'(a,1x,z16.16)',iostat=ios,iomsg=detail) 'rng/spare',transfer(r%philox%spare,0_int64)
      Case(RNG_FORTRAN)
         Call Put_identity('rng/runtime',r%runtime)
         Call Put('rng/word_bits',int(r%word_bits,int64))
         Call Put('rng/word_count',size(r%words,kind=int64))
         If (ios/=0 .or. size(r%words,kind=int64)>(huge(0)-32)/32) return
         Write(u,'(ss,a,*(1x,i0))',iostat=ios,iomsg=detail) 'rng/words',r%words
      Case default
         return
      End select
      If (ios/=0) return
    End associate
    Write(u,'(a)',iostat=ios,iomsg=detail) 'configuration'
    If (ios/=0) return
    Do t=1,size(record%field,2)
       Do op=1,size(record%field,1)
          Write(u,'(z16.16,1x,z16.16)',iostat=ios,iomsg=detail) &
               & transfer(real(record%field(op,t)),0_int64),transfer(aimag(record%field(op,t)),0_int64)
          If (ios/=0) return
       Enddo
    Enddo
    If (n>0) then
       Write(u,'(a)',iostat=ios,iomsg=detail) 'restart_cache'
       If (ios/=0) return
       Do i=1,n
          Write(u,'(z16.16)',iostat=ios,iomsg=detail) transfer(record%cache(i),0_int64)
          If (ios/=0) return
       Enddo
    Endif
    ok=.true.
  Contains
    Subroutine Put(label,value)
      Character(*), intent(in) :: label
      Integer(int64), intent(in) :: value
      Integer :: status

      If (ios/=0) return
      Write(u,'(ss,a,1x,i0)',iostat=status,iomsg=detail) label,value
      If (status/=0) ios=status
    End Subroutine Put

    Subroutine Put_identity(label,value)
      Character(*), intent(in) :: label,value
      Integer :: j,status

      If (ios/=0) return
      If (len(value,kind=int64)>=(int(huge(0),int64)-len(label)-2)/2) then
         ios=1
         return
      Endif
      Write(u,'(a,1x,*(z2.2))',iostat=status,iomsg=detail) label,(iachar(value(j:j)),j=1,len(value))
      If (status/=0) ios=status
    End Subroutine Put_identity
  End Subroutine Write_v2

End Module restart_text_mod
