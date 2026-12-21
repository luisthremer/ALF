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

!> @brief Selection from synthetic, already validated inventories, without checkpoint I/O.
!> @details The table uses fixed version-one expectations from the stream contract.
Program rng_selection
  Use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
  Use comm_mod, only: comm_init, comm_finalize, comm_world_rank, comm_world_size
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Random_Wrap, only: RNG_FORTRAN, RNG_PHILOX, legacy_rng_t, rng_state_t
  Use rng_selection_mod, only: rng_inventory_t, rng_support_t, rng_selection_t, RNG_START, RNG_RESUME, &
       & Rng_select, Rng_agree, Rng_write_info
  Implicit none
  Type(rng_inventory_t) :: fresh, legacy, native, philox, bad
  Type(rng_support_t) :: both, rollout, unsupported
  Type(rng_selection_t) :: answer
  Type(legacy_rng_t) :: sentinel
  Type(rng_state_t) :: before, after
  Integer :: rank, count, n, unit, ios, ranks
  Logical :: ok
  Character(16) :: argument
  Character(256) :: line

  count = 0
  Call comm_init()
  rank = comm_world_rank()
  ranks = comm_world_size()
  Call get_command_argument(1,argument)
  Read(argument,*,iostat=ios) n
  If (ios/=0) Call fail('expected rank count')
  If (n/=ranks) Call fail('wrong rank count')
  Call sentinel%fresh(822,0,rank)
  Call sentinel%snapshot(before,ok)
  If (.not.ok) Call fail('native snapshot')

  fresh = rng_inventory_t(0,0,0,0,.true.)
  legacy = rng_inventory_t(1,RNG_FORTRAN,1,1,.true.)
  native = rng_inventory_t(2,RNG_FORTRAN,1,1,.true.)
  philox = rng_inventory_t(2,RNG_PHILOX,1,1,.true.)
  both = rng_support_t(.true.,.true.,.true.)
  unsupported = rng_support_t(.false.,.false.,.true.)
  rollout = rng_support_t()
  ! Zero denotes refusal in this table. It cannot be an effective algorithm.
  Call check(fresh,RNG_START,both,    [RNG_FORTRAN,RNG_FORTRAN,RNG_PHILOX])
  Call check(legacy,RNG_RESUME,both,  [RNG_FORTRAN,RNG_FORTRAN,0])
  Call check(native,RNG_RESUME,both,  [RNG_FORTRAN,RNG_FORTRAN,0])
  Call check(philox,RNG_RESUME,both,  [RNG_PHILOX,0,RNG_PHILOX])
  Call check(fresh,RNG_START,rollout, [RNG_FORTRAN,RNG_FORTRAN,0])
  Call check(legacy,RNG_RESUME,rollout,[RNG_FORTRAN,RNG_FORTRAN,0])
  Call check(fresh,RNG_START,rng_support_t(.true.,.true.,.false.),[RNG_FORTRAN,RNG_FORTRAN,0])
  Call refused(philox,RNG_RESUME,rng_support_t(.true.,.true.,.false.))
  Call refused(native,RNG_RESUME,rollout)
  Call refused(philox,RNG_RESUME,rollout)
  Call refused(fresh,RNG_START,unsupported)
  Call refused(native,RNG_RESUME,unsupported)
  Call refused(philox,RNG_RESUME,rng_support_t(.true.,.false.,.true.))
  Call check(fresh,RNG_START,rng_support_t(.false.,.true.,.true.),[0,0,RNG_PHILOX])
  Call refused(fresh,RNG_RESUME,both)
  Call refused(legacy,RNG_START,both)
  Call refused(philox,RNG_START,both)
  Call refused(native,99,both)
  Call refused(legacy,99,both)
  bad = philox
  bad%format_version = 1
  Call refused(bad,RNG_RESUME,both)
  bad = native
  bad%format_version = 3
  Call refused(bad,RNG_RESUME,both)
  bad = philox
  bad%algorithm = 17
  Call refused(bad,RNG_RESUME,both)
  bad = legacy
  bad%stream_version = 0
  Call refused(bad,RNG_RESUME,both)
  bad = philox
  bad%stream_version = 2
  Call refused(bad,RNG_RESUME,both)
  bad = native
  bad%state_version = 2
  Call refused(bad,RNG_RESUME,both)
  bad = philox
  bad%validated = .false.
  Call refused(bad,RNG_RESUME,both)
  bad = fresh
  bad%algorithm = RNG_FORTRAN
  Call refused(bad,RNG_START,both)
  bad = fresh
  bad%validated = .false.
  Call refused(bad,RNG_START,both)

  ! Synthetic v2 selection reports the stored algorithm without opening any file.
  Call Rng_select('auto',philox,RNG_RESUME,both,answer)
  Open(newunit=unit,status='scratch',action='readwrite')
  Call Rng_write_info(unit,answer,.false.)
  Rewind(unit)
  Read(unit,'(a)') line
  If (trim(line)/=' RNG requested=auto effective=philox stream=1 state=1') Call fail('info selection')
  Read(unit,'(a)') line
  If (trim(line)/=' RNG mode=continue input=v2-text reason=stored generator') Call fail('info reason')
  Close(unit)

  ! All ranks must return the same refusal, including the rank with a valid input.
  If (ranks>1) then
     Do n=1,5
        Call Rng_select('auto',native,RNG_RESUME,both,answer)
        If (rank==ranks-1) then
           Select case (n)
           Case (1)
              Call Rng_select('auto',philox,RNG_RESUME,both,answer)
           Case (2)
              Call Rng_select('auto',legacy,RNG_RESUME,both,answer)
           Case (3)
              Call Rng_select('auto',fresh,RNG_START,both,answer)
           Case (4)
              Call Rng_select('philox',native,RNG_RESUME,both,answer)
           Case (5)
              Call Rng_select('auto',native,RNG_RESUME,unsupported,answer)
           End select
        Endif
        Call Rng_agree(answer)
        If (answer%allowed .or. answer%algorithm/=0) Call fail('divergent rank inventory')
        If (answer%reason/='inconsistent RNG decisions across ranks') Call fail('rank diagnostics')
     Enddo
  Endif
  Call sentinel%snapshot(after,ok)
  If (.not.ok .or. sentinel%position()/=0) Call fail('advanced on selection')
  If (any(before%words/=after%words)) Call fail('changed native state')
  Write(output_unit,'(a,3(1x,i0))') 'PASS selection cases, rank, ranks',count,rank,ranks
  Call comm_finalize()

Contains
  Subroutine check(inventory,intent_code,cap,expected)
    Type(rng_inventory_t), intent(in) :: inventory
    Integer, intent(in) :: intent_code,expected(3)
    Type(rng_support_t), intent(in) :: cap
    Character(16), parameter :: names(6) = [character(16)::'auto','fortran','philox','unknown','','fortran-suffix']
    Integer :: i,want, reference(size(names))
    reference = [expected,0,0,0]
    Do i=1,size(names)
       want = reference(i)
       Call Rng_select(names(i),inventory,intent_code,cap,answer)
       Call Rng_agree(answer)
       count = count+1
       If (answer%allowed .neqv. (want/=0)) Call fail('wrong decision '//names(i))
       If (answer%algorithm/=want .or. len_trim(answer%reason)==0) Call fail('algorithm or reason '//names(i))
       If (want/=0) then
          If (answer%stream_version/=1 .or. answer%state_version/=1) Call fail('versions')
          If (answer%format_version/=inventory%format_version .or. answer%mode/=intent_code) Call fail('provenance')
       Endif
    Enddo
  End Subroutine check

  Subroutine refused(inventory,intent_code,cap)
    Type(rng_inventory_t), intent(in) :: inventory
    Integer, intent(in) :: intent_code
    Type(rng_support_t), intent(in) :: cap
    Call check(inventory,intent_code,cap,[0,0,0])
  End Subroutine refused

  Subroutine fail(reason)
    Character(*), intent(in) :: reason
    Write(error_unit,*) 'RNG selection case ',count+1,' on rank ',rank,' failed ',trim(reason)
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine fail
End Program rng_selection
