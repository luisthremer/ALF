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

! Exercise the staged codec without starting ALF, including in MPI builds.
Program restart_text_driver
  Use, intrinsic :: iso_fortran_env, only: int64, compiler_version, error_unit
  Use Random_Wrap, only: legacy_rng_t, RNG_FORTRAN, RNG_PHILOX
  Use restart_schema_mod, only: restart_record_t, restart_target_t, RESTART_TEXT
  Use restart_text_mod, only: Restart_read_text, Restart_write_text
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Interface
     Function Limit_text_file(bytes) Bind(C,name='limit_text_file')
       Use, intrinsic :: iso_c_binding, only: c_int
       Integer(c_int), value, intent(in) :: bytes
       Integer(c_int) :: Limit_text_file
     End Function Limit_text_file
  End Interface
  Type(restart_target_t) :: target
  Type(restart_record_t) :: record
  Type(legacy_rng_t) :: probe
  Integer :: i,k
  Integer, allocatable :: before(:),after(:),words(:)
  Character(32) :: mode
  Character(*), parameter :: runtime = compiler_version()
  Logical :: ok
  Real(Kind=Kind(0.d0)) :: draw,expected

  Call get_command_argument(1,mode)
  Call random_seed(size=k)
  If (mode=='layout') then
     Write(*,'(i0,1x,i0,1x,*(z2.2))') k,storage_size(0),(iachar(runtime(i:i)),i=1,len(runtime))
  Else
     Call exercise()
  Endif
Contains
  Subroutine exercise()
    Allocate(before(k),after(k),words(k))
    words = [(i-1,i=1,k)]
    If (k>1) words(2) = -17
    Call random_seed(put=words)
    Call random_number(expected)
    Call random_seed(get=before)

    target%walker_id=0
    target%parameter_group=0
    target%model_id='fixture-A'
    target%vertex_type=[1,4,2]
    target%ntime=4
    target%cache_length=2
    target%cache_id='L4-A'
    If (mode=='start') then
       target%vertex_type=[(2,i=1,36)]
       target%ntime=50
       target%cache_length=0
       Deallocate(target%cache_id)
    Elseif (mode=='empty') then
       Deallocate(target%vertex_type,target%cache_id)
       Allocate(target%vertex_type(0))
       target%cache_length=0
    Elseif (mode=='continuous') then
       target%vertex_type=[3]
    Endif

    ! Even refusal on the final line must leave the entire caller's stage intact.
    record%format_version=47
    record%rng%position=819
    record%rng%words=[17,31]
    record%field=reshape([(0.25d0,-0.5d0)],[1,1])
    record%cache=[-9.d0]
    Call Restart_read_text('input',target,record,ok)
    Call random_seed(get=after)
    Call require(all(after==before),'read changed native generator')
    If (mode=='reject') then
       Call require(.not.ok,'accepted invalid input')
       Call require(record%format_version==47 .and. record%rng%position==819,'overwrote header')
       Call require(all(record%rng%words==[17,31]),'overwrote words')
       Call require(all(record%field==(0.25d0,-0.5d0)) .and. all(record%cache==-9.d0),'overwrote payload')
       Write(*,'(a)') 'REFUSED'
       return
    Endif
    Call require(ok,'refused valid input')
    Call require(record%encoding==RESTART_TEXT,'encoding')
    Call require(record%rng%logical_id==0 .and. record%rng%parameter_group==0,'owner')
    If (mode=='bad-write') record%rng%logical_id=1
    If (mode=='flip') then
       record%field(1,1)=-record%field(1,1)
       Call require(btest(transfer(aimag(record%field(1,1)),0_int64),63),'flipped imaginary zero')
    Endif
    If (mode=='limit-write') Call require(Limit_text_file(64)==0,'set file limit')
    Call Restart_write_text('stage',target,record,ok)
    Call random_seed(get=after)
    Call require(all(after==before),'write changed native generator')
    If (mode=='bad-write' .or. mode=='fail-write' .or. mode=='limit-write') then
       Call require(.not.ok,'failed write reported success')
       Write(*,'(a)') 'REFUSED'
       return
    Endif
    Call require(ok,'failed to stage')
    If (mode=='start') then
       Call require(record%format_version==1 .and. record%rng%algorithm==RNG_FORTRAN,'legacy layout')
       Write(*,'(a)') 'COPIED'
       return
    Endif
    Call probe%install(record%rng,0,0,ok)
    Call require(ok,'install')
    Select case(record%rng%algorithm)
    Case(RNG_FORTRAN)
       Call require(all(record%rng%words==words),'native words')
       draw=probe%uniform()
       Call require(transfer(draw,0_int64)==transfer(expected,0_int64),'native draw')
       Write(*,'(ss,a,1x,i0,1x,i0)') 'NATIVE',record%format_version,record%rng%position
    Case(RNG_PHILOX)
       Call require(record%format_version==2,'Philox format')
       If (record%rng%philox%has_spare) then
          draw=probe%gaussian(ok)
          Call require(ok .and. probe%position()==record%rng%position,'cached draw')
          Write(*,'(a,1x,z16.16)') 'SPARE',transfer(draw,0_int64)
       Endif
       draw=probe%uniform(ok)
       If (ok) then
          Write(*,'(a,1x,z16.16)') 'UNIFORM',transfer(draw,0_int64)
       Else
          Write(*,'(a)') 'EXHAUSTED'
       Endif
    Case default
       Call require(.false.,'algorithm')
    End select
  End Subroutine exercise

  Subroutine require(valid,label)
    Logical, intent(in) :: valid
    Character(*), intent(in) :: label
    If (.not.valid) then
       Write(error_unit,*) 'restart text: ',label
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    Endif
  End Subroutine require
End Program restart_text_driver
