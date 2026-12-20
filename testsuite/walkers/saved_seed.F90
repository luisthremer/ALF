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

! Continuation is an intrinsic state transfer. Only a fresh seed of zero expands from 8752143.
Program saved_seed
#ifdef MPI
  Use mpi
#endif
  Use iso_fortran_env, only: int64, error_unit
  Use Fields_mod, only: Fields, Fields_in
  Use comm_mod, only: comm_world
  Use program_variant_mod, only: Tempering_folder
  Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, io_conf_write_h5
  Use Random_Wrap, only: legacy_rng_t
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Integer :: k, i, u, seed
  Integer, allocatable :: words(:), before(:), after(:), actual(:)
  Real(dp) :: draws(12), observed(12)
  Logical :: mismatch
  Type(Fields) :: a
  Type(legacy_rng_t) :: rng
  Character(:), allocatable :: filename
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  Call seed_lines()
  Call random_seed(size=k)
  Allocate(words(k),before(k),after(k),actual(k))
  seed = 8752143
  Do i=1,k
     seed = int(62089911_int64*seed + 4349_int64)
     words(i) = seed
  Enddo
  Call random_seed(put=words)
  Call random_seed(get=before)
  Write(*,*) 'fresh seed words normalized by intrinsic PUT/GET', count(words /= before), 'of', k
  ! Put the intrinsic in a distinguishable state so a missing seed call must fail.
  Call random_number(draws(1))
  Call random_seed(get=actual)
  If (all(actual == before)) Call fail('fresh control did not advance')
  Call rng%restore(actual,0,0)
  Call rng%fresh(0,0,0)
  Call rng%export(actual)
  If (any(actual /= before)) Call fail('fresh zero expansion changed')
  If (rng%position()/=0) Call fail('seed advanced generator')
  observed(1) = rng%uniform()
  If (observed(1)/=draws(1)) Call fail('fresh zero first uniform changed')
  Write(*,*) 'fresh zero expansion OK'

  Call a%make(1,2)
  a%local_type = 1
  a%f(1,:) = [(1.d0,0.d0),(-1.d0,0.d0)]
  filename = Tempering_folder(0)//'confin_0'
  If (hdf5_enabled) then
     Call io_hdf5_open()
     filename = filename//'.h5'
  Endif
  Do seed=1,0,-1
     words(1) = seed
     Call random_seed(put=words)
     Call random_seed(get=before)
     Write(*,*) 'saved seed words normalized by intrinsic PUT/GET', count(words /= before), 'of', k
     Do i=1,size(draws)
        Call random_number(draws(i))
     Enddo
     Call random_seed(get=after)
     If (hdf5_enabled) then
        Call io_conf_write_h5(filename,words,a%f)
     else
        Open(newunit=u,file=filename,status='replace',action='write')
        Write(u,*) words
        Write(u,*) 1
        Write(u,*) -1
        Close(u)
     Endif
     a%f = (0.d0,0.d0)
     Call Fields_in(a,comm_world(),rng)
     If (any(real(a%f(1,:),dp) /= [1.d0,-1.d0])) Call fail('fields lost')
     Call rng%export(actual)
     mismatch = any(actual /= before)
     If (mismatch) then
        Write(error_unit,*) 'state differs before next draw, first word',seed,' mismatches',count(actual /= before)
     Endif
     Do i=1,size(draws)
        observed(i) = rng%uniform()
     Enddo
     Call rng%export(actual)
     If (mismatch .or. any(actual /= after) .or. any(draws /= observed)) then
        Write(error_unit,*) 'wrong next draws',count(draws /= observed),' wrong state words',count(actual /= after)
        Call fail('checkpoint reseeded')
     Endif
     Write(*,*) 'saved first word',seed,' OK'
  Enddo
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif
  Write(*,*) 'PASS saved_seed'
Contains
  ! Resolve the legacy dense association before placement. Compare both
  ! readers and the Philox value for a permuted list of the same owners.
  Subroutine seed_lines()
    Use Fields_mod, only: Chain_seed
    Use set_random, only: Set_Random_number_Generator
    Use Random_Wrap, only: Seed_philox, rng_state_t
    Character(64), parameter :: path = 'owner-seeds'
    Integer, parameter :: lines(4) = [43,0,-1,1287]
    Integer(int64), parameter :: ids(4) = [2_int64,0_int64,3_int64,1_int64], groups(4) = 0
    Integer(int64) :: values(4)
    Integer :: unit, j, id, actual_seed
    Type(legacy_rng_t) :: native, streams(4)
    Type(rng_state_t) :: state
    Logical :: ok
    Open(newunit=unit,file=path,status='replace',action='write')
    Write(unit,'(i0)') lines
    Close(unit)
    Do j=1,4
       id = int(ids(j))
       values(j) = Chain_seed(path,id,4)
       Call Set_Random_number_Generator(path,actual_seed,native,0,id,id,4)
       If (values(j)/=lines(4-id) .or. actual_seed/=lines(4-id)) Call fail('seed line')
       If (.not.native%owns(0,id)) Call fail('native identity')
    Enddo
    Call Seed_philox(streams,values,groups,ids,ok)
    If (.not.ok) Call fail('permuted seed lines')
    Do j=1,4
       Call streams(j)%snapshot(state,ok)
       If (.not.ok .or. .not.streams(j)%owns(0,int(ids(j)))) Call fail('mapped identity')
       If (state%philox%key(1)/=modulo(int(lines(4-int(ids(j))),int64),4294967296_int64)) Call fail('mapped line')
    Enddo
  End Subroutine seed_lines

  Subroutine fail(reason)
    Use iso_fortran_env, only: error_unit
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Character(*), intent(in) :: reason
    Write(error_unit,*) reason
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program saved_seed
