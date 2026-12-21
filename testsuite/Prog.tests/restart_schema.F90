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

! B8. Construct a candidate directly from the independent two-format example.
Program restart_schema
  Use, intrinsic :: iso_fortran_env, only: int64, compiler_version, error_unit
  Use Random_Wrap, only: legacy_rng_t, Get_seed_Len, Ranset, Ranget
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use restart_schema_mod, only: restart_record_t, restart_target_t, Restart_inventory, Restart_extents
  Implicit none
  Type(restart_target_t) :: target(2)
  Type(restart_record_t) :: saved(2), trial
  Type(legacy_rng_t) :: probe
  Integer :: i, k, checks
  Integer, allocatable :: prior(:), after(:)
  Real(Kind=Kind(0.d0)) :: draw, nan
  Logical :: ok

  checks = 0
  nan = transfer(int(z'7ff8000000000000',int64),0.d0)
  Do i=1,2
     target(i)%parameter_group = 0
     target(i)%walker_id = i-1
     target(i)%vertex_type = [1,4,2]
     target(i)%ntime = 4
     target(i)%model_id = 'fixture-A'
     target(i)%cache_id = 'L4-A'
     target(i)%cache_length = 2
     saved(i)%format_version = 2
     saved(i)%encoding = 1
     saved(i)%generation = 7
     saved(i)%bins = 3
     saved(i)%sweeps = 9
     saved(i)%equal_count = 18
     saved(i)%tau_count = 9
     saved(i)%model_id = 'fixture-A'
     saved(i)%cache_id = 'L4-A'
     saved(i)%cache = [1.25d0,-0.5d0]
     saved(i)%field = reshape([(1.d0,0.d0),(2.d0,-0.5d0),(-1.d0,0.d0), &
          & (-1.d0,0.d0),(-2.d0,0.25d0),(1.d0,0.d0), &
          & (1.d0,0.d0),(-1.d0,-0.75d0),(1.d0,0.d0), &
          & (-1.d0,0.d0),(1.d0,0.375d0),(-1.d0,0.d0)], [3,4])
     saved(i)%rng%parameter_group = 0
     saved(i)%rng%logical_id = i-1
     saved(i)%rng%algorithm = 2
     saved(i)%rng%state_version = 1
     saved(i)%rng%stream_version = 1
     saved(i)%rng%position = 1
     Allocate(saved(i)%rng%philox)
     saved(i)%rng%philox%rounds = 10
     saved(i)%rng%philox%counter(3) = i-1
     saved(i)%rng%philox%p = 2
  Enddo
  Call require(Restart_inventory(saved,target),'complete')
  Call require(.not.Restart_inventory(saved(2:),target),'orphan')
  Call require(Restart_inventory(saved(2:),target(2:)),'nonzero singleton')
  Call require(.not.Restart_inventory(saved(2:),target(:1)),'wrong singleton')
  Call require(.not.Restart_inventory(saved,target(:1)),'extra')
  Call require(.not.Restart_inventory(saved(:0),target(:0)),'empty')
  Call require(Restart_extents(target(1),3_int64,4_int64,2_int64),'sizes')
  Call require(.not.Restart_extents(target(1),4_int64,3_int64,2_int64),'transpose')
  Call require(.not.Restart_extents(target(1),3_int64,4_int64,huge(0_int64)),'oversize')
  Call require(.not.Restart_extents(target(1),3_int64,4_int64,-1_int64),'negative')
  Call probe%install(saved(1)%rng,0,0,ok)
  Call require(ok,'independent state')
  draw = probe%uniform()
  Call require(transfer(draw,0_int64)==int(z'3fe78af58993601b',int64),'next pair')
  trial = saved(2)
  trial%rng%philox%has_spare = .true.
  trial%rng%philox%spare = -0.75d0
  Call require(trial%valid(target(2)),'spare')
  trial%rng%philox%spare = nan
  Call reject('nan spare')
  trial%rng%philox%spare = 1.d0
  Call reject('missing spare flag')
  trial%rng%philox%p = 4
  Call reject('cursor')
  trial%rng%philox%counter(3) = 0
  Call reject('counter prefix')
  trial%rng%state_version = 2
  Call reject('state version')
  trial%rng%stream_version = 2
  Call reject('stream version')
  trial%rng%position = -1
  Call reject('position')
  trial%rng%parameter_group = 1
  trial%rng%philox%counter(4) = 1
  Call reject('group')
  trial = saved(1)
  Call reject('duplicate ID')
  trial%format_version = 3
  Call reject('file version')
  trial%model_id = 'fixture-A '
  Call reject('padded identity')
  trial%model_id = 'fixture-B'
  Call reject('wrong model')
  trial%cache_id = 'L4-B'
  Call reject('stale cache')
  Deallocate(trial%cache)
  Call reject('missing cache')
  trial%cache = [1.d0]
  Call reject('short cache')
  trial%cache(2) = nan
  Call reject('nan cache')
  trial%field(2,1) = cmplx(2.d0,nan,kind(0.d0))
  Call reject('nan field')
  trial%field(1,1) = 2.d0
  Call reject('type one')
  trial%field(2,1) = 1.5d0
  Call reject('type four')
  trial%field(3,1) = (2.d0,0.1d0)
  Call reject('type two')
  trial%field = saved(2)%field(:,:3)
  Call reject('shape')
  trial%equal_count = -1
  Call reject('measurement count')
  saved(2)%encoding = 2
  Call require(.not.Restart_inventory(saved,target),'mixed text and HDF5')
  saved(1)%encoding = 2
  Call require(Restart_inventory(saved,target),'both HDF5')
  saved(2)%generation = 8
  Call require(.not.Restart_inventory(saved,target),'torn generation')
  saved(2)%generation = 7
  saved(2)%bins = 2
  Call require(.not.Restart_inventory(saved,target),'torn bin')
  saved(2)%bins = 3

  saved(2)%sweeps = 8
  Call require(.not.Restart_inventory(saved,target),'torn sweep')
  saved(2)%sweeps = 9
  saved(2)%equal_count = 17
  Call require(.not.Restart_inventory(saved,target),'missing equal-time event')
  saved(2)%equal_count = 18
  saved(2)%tau_count = 8
  Call require(.not.Restart_inventory(saved,target),'missing time-displaced event')
  saved(2)%rng%parameter_group = 1
  saved(2)%rng%philox%counter(4) = 1
  target(2)%parameter_group = 1
  Call require(Restart_inventory(saved,target),'independent schedules across groups')
  saved(2)%rng%parameter_group = 0
  saved(2)%rng%philox%counter(4) = 0
  target(2)%parameter_group = 0
  saved(2)%tau_count = 9
  Call Get_seed_Len(k)
  Allocate(prior(k),after(k))
  Call Ranset([77])
  Call Ranget(prior)
  Do i=1,2
     Deallocate(saved(i)%rng%philox)
     saved(i)%rng%algorithm = 1
     saved(i)%rng%word_bits = storage_size(0)
     saved(i)%rng%runtime = compiler_version()
     saved(i)%rng%words = prior
     saved(i)%rng%words(1) = 0
     If (i==1) Call require(.not.Restart_inventory(saved,target),'mixed streams')
  Enddo
  Call require(Restart_inventory(saved,target),'native leading zero')
  trial = saved(2)
  trial%rng%runtime = compiler_version()//' '
  Call reject('runtime')
  trial%rng%word_bits = 1
  Call reject('word size')
  saved(2)%rng%words = prior(:k-1)
  Call require(.not.Restart_inventory(saved,target),'late short vector')
  Call Ranget(after)
  Call require(all(after==prior),'changed intrinsic generator')
  Call require(saved(1)%rng%words(1)==0,'mutated staged vector')
  saved(2) = saved(1)
  target(2) = target(1)
  Call require(.not.Restart_inventory(saved,target),'duplicate expected owner')
  target(1)%vertex_type = [3]
  saved(1)%field = reshape([(1.d0,0.d0)],[1,4],pad=[(0.d0,0.d0)])
  Call require(saved(1)%valid(target(1)),'continuous')
  saved(1)%field(1,4) = (0.d0,1.d0)
  Call require(.not.saved(1)%valid(target(1)),'imaginary continuous')
  Deallocate(target(1)%vertex_type,saved(1)%field,saved(1)%cache,saved(1)%cache_id,target(1)%cache_id)
  target(1)%cache_length = 0
  Allocate(target(1)%vertex_type(0),saved(1)%field(0,4))
  Call require(saved(1)%valid(target(1)),'empty layout')
  saved(1)%cache = [1.d0]
  Call require(.not.saved(1)%valid(target(1)),'unexpected cache')
  Write(*,'(a,i0)') 'restart schema checks passed ',checks
Contains
  Subroutine require(valid,label)
    Logical, intent(in) :: valid
    Character(*), intent(in) :: label
    If (.not.valid) then
       Write(error_unit,*) 'restart schema: ',label
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
    checks = checks+1
  End Subroutine require

  Subroutine reject(label)
    Character(*), intent(in) :: label
    Call require(.not.trial%valid(target(2)),label)
    trial = saved(2)
  End Subroutine reject
End Program restart_schema
