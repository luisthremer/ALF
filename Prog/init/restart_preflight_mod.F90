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

!> @brief Legacy restart preflight (#373): the names in every participating folder and one decision of all ranks.
!> @details A rank collects its first fault as text and never stops by itself. Restart_refuse_unless_agreed
!> then refuses on every rank with the message of the lowest failing one, before any draw or output.
Module restart_preflight_mod
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use fs_mod, only: List_directory
  Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_size, comm_bcast, comm_barrier, &
       & comm_allreduce_sum_i4
  Use program_variant_mod, only: tempering_enabled, Tempering_folder
  Use runtime_error_mod, only: Terminate_on_error, ERROR_FIELDS, Is_finite
  Implicit none
  Private
  Public :: Restart_check_inventory, Restart_check_step_history, Restart_refuse_unless_agreed, &
       & Restart_check_import_folder, Restart_check_import_names

  Integer, parameter :: name_length = 256

Contains

  !> @brief Check the restart names of this parameter set against its owners 0 .. n_owners-1.
  !> @details The names are read from the folder, not derived from the owners, so that surplus,
  !> orphan and aliased records are seen. Only confin_<digits> and confin_<digits>.h5 are records.
  !> In tempering builds world rank 0 also checks the Temp_<n> folders no rank uses.
  !> No communication. problem is left empty if the names are consistent.
  Subroutine Restart_check_inventory(Group_Comm, parameter_group, n_owners, problem)
    Integer, intent(in) :: Group_Comm, parameter_group, n_owners
    Character(*), intent(inout) :: problem
    Character(name_length), allocatable :: names(:), inner(:)
    Character(:), allocatable :: folder
    Logical, allocatable :: found(:,:)
    Logical :: ok, binary, canonical, record
    Integer(int64) :: id, i, j
    Integer :: n_sets

    If (problem/='') return
    folder = Tempering_folder(parameter_group)
    If (folder=='') folder = './'
    Call List_directory(folder,names,ok)
    If (.not.ok) then
       problem = 'cannot list the folder '//folder
       return
    Endif
    Allocate(found(0:n_owners-1,2))
    found = .false.
    Do i = 1, size(names)
       Call Record_name(names(i),record,canonical,binary,id)
       If (.not.record) cycle
       If (.not.canonical) then
          Call First(problem,'aliased record '//folder//trim(names(i))//': the walker ID has a leading zero')
       Elseif (id>=n_owners) then
          Call First(problem,'surplus record '//folder//trim(names(i))//': this run has no such walker')
       Else
          found(int(id),merge(2,1,binary)) = .true.
       Endif
    Enddo
    ! Validate_field_input reports these two first; kept so that this inventory is complete on its own.
    Do j = 0, n_owners-1
       If (all(found(int(j),:))) Call First(problem,'incomplete restart inventory or inconsistent formats, both '//folder//'confin_' &
            & //Number(j)//' and confin_'//Number(j)//'.h5 exist')
    Enddo
    If (any(found)) then
       Do j = 0, n_owners-1
          If (.not.any(found(int(j),:))) Call First(problem,'incomplete restart inventory, record '//folder//'confin_'//Number(j) &
               & //' is missing')
       Enddo
    Endif

    If (.not.tempering_enabled .or. comm_world_rank()/=0) return
    n_sets = comm_world_size()/comm_size(Group_Comm)
    Call List_directory('.',names,ok)
    If (.not.ok) then
       Call First(problem,'cannot list the run folder')
       return
    Endif
    Do i = 1, size(names)
       If (names(i)(1:5)/='Temp_' .or. Participating(names(i),n_sets)) cycle
       ! Not a folder, or unreadable: it cannot hold a record of this run.
       Call List_directory(trim(names(i)),inner,ok)
       If (.not.ok) cycle
       If (.not.All_digits(trim(names(i)(6:)))) cycle
       Do j = 1, size(inner)
          Call Record_name(inner(j),record,canonical,binary,id)
          If (record) Call First(problem,'record '//trim(names(i))//'/'//trim(inner(j)) &
               & //' in a parameter-set folder this run does not use')
       Enddo
    Enddo
  End Subroutine Restart_check_inventory

  !> @brief A set import must not inherit plain checkpoints. On a later plain continuation
  !> all outputs must have been moved, even if an older complete input still exists.
  Subroutine Restart_check_import_names(group, importing, published, retained, partial, problem)
    Integer, intent(in) :: group
    Logical, intent(in) :: importing, published, retained, partial
    Character(*), intent(inout) :: problem
    Character(name_length), allocatable :: names(:)
    Character(:), allocatable :: folder
    Integer :: i
    Integer(int64) :: id
    Logical :: ok, record, canonical, binary, have_text, have_h5
    Character(*), parameter :: retry_import = 'Interrupted write (confout.import.partial). To retry the original import, ' &
         & //'move all plain checkpoints and measurements away in every participating folder.'

    If (problem/='') return
    folder = Tempering_folder(group)
    If (folder=='') folder = './'
    Call List_directory(folder,names,ok)
    If (.not.ok) then
       problem = 'cannot list the folder '//folder
       return
    Endif
    Do i = 1, size(names)
       If (names(i)(1:8)=='confout_') then
          Call Record_name('confin_'//names(i)(9:),record,canonical,binary,id)
       Else
          If (.not.importing .and. .not.published) cycle
          Call Record_name(names(i),record,canonical,binary,id)
       Endif
       If (.not.record) cycle
       If (published .and. retained) then
          problem = 'Unexpected plain checkpoint '//folder//trim(names(i))//' beside both manifests. ' &
               & //'Verify the published set and archive the unrelated confout.manifest.import with its files.'
       Else If (retained .and. importing .and. partial) then
          problem = 'Possible newer plain checkpoint '//folder//trim(names(i))//'. '//retry_import
       Else If (retained .and. importing) then
          problem = 'Possible newer plain checkpoint '//folder//trim(names(i))//'. Check the bin and finish out_to_in. ' &
               & //'Set Restart_import_configuration=.false. to continue, or import the plain inputs in a new folder.'
       Else If (importing) then
          problem = 'Move away '//folder//trim(names(i))//' and all plain confin and confout files before import. ' &
               & //'Set Restart_import_configuration=.false. to continue, or import in a new folder.'
       Else
          problem = 'confout.manifest.import: unmoved '//folder//trim(names(i))//'. Check the bin and finish out_to_in.'
       Endif
       return
    Enddo
    If (importing) then
       Call Restart_check_import_folder(group,.true.,problem)
       If (partial .and. problem/='') problem = retry_import
    Else If (.not.published) then
       Inquire(file=folder//'confin_0',exist=have_text)
       Inquire(file=folder//'confin_0.h5',exist=have_h5)
       If (.not.have_text .and. .not.have_h5) problem = 'No plain input. Check plain output and run out_to_in first. ' &
            & //'To retry, move measurements away and set Restart_import_configuration=.true. ' &
            & //'To go back, restore old parameters and measurements and run mv confout.manifest.import confout.manifest'
    Endif
  End Subroutine Restart_check_import_names

  !> @brief An import needs files to import and a run folder without measurement output, which it would
  !> extend with statistics of a new run. Measurement output: data.h5 and every name ending in _scal,
  !> _eq or _tau in the folder of this parameter set. No communication.
  Subroutine Restart_check_import_folder(parameter_group, input_present, problem)
    Integer, intent(in) :: parameter_group
    Logical, intent(in) :: input_present
    Character(*), intent(inout) :: problem
    Character(name_length), allocatable :: names(:)
    Character(:), allocatable :: folder
    Integer :: i, n
    Logical :: ok

    If (problem/='') return
    If (.not.input_present) then
       problem = 'Restart_import_configuration=.true. but there is no confin_ file to import'
       return
    Endif
    folder = Tempering_folder(parameter_group)
    If (folder=='') folder = './'
    Call List_directory(folder,names,ok)
    If (.not.ok) then
       problem = 'cannot list the folder '//folder
       return
    Endif
    Do i = 1, size(names)
       n = len_trim(names(i))
       ok = names(i)=='data.h5'
       If (n>5) ok = ok .or. names(i)(n-4:n)=='_scal' .or. names(i)(n-3:n)=='_tau'
       If (n>3) ok = ok .or. names(i)(n-2:n)=='_eq'
       If (ok) call First(problem,'measurement output '//folder//trim(names(i))//' exists. A configuration' &
            & //' import starts new statistics: use a folder without output, or set Restart_import_configuration=.false.')
    Enddo
  End Subroutine Restart_check_import_folder

  !> @brief A Langevin continuation needs the adaptive step of every rank from Langevin_time_steps.
  !> @details Exactly one finite positive value per line and world rank; only blank lines may follow.
  !> No communication.
  Subroutine Restart_check_step_history(problem)
    Character(*), intent(inout) :: problem
    Character(name_length) :: line
    Real(Kind=Kind(0.d0)) :: step
    Integer :: unit, ios, n
    Logical :: present, good

    If (problem/='') return
    Inquire(file='Langevin_time_steps', exist=present)
    good = present
    If (good) then
       Open(newunit=unit, file='Langevin_time_steps', status='old', action='read', iostat=ios)
       good = ios==0
    Endif
    If (good) then
       n = 0
       Do
          Read(unit,'(a)',iostat=ios) line
          If (ios/=0) exit
          If (line=='') then
             If (n<comm_world_size()) good = .false.
          Else
             n = n+1
             line = adjustl(line)
             ! One token: no second value, separator or repeat count.
             good = good .and. len_trim(line)<len(line) .and. scan(trim(line),' ,;/*'//achar(9))==0
             If (good) then
                Read(line,*,iostat=ios) step
                good = ios==0
                If (good) good = Is_finite(step)
                If (good) good = step>0.d0
             Endif
          Endif
          If (.not.good) exit
       Enddo
       good = good .and. n==comm_world_size()
       Close(unit)
    Endif
    If (.not.good) problem = 'Langevin_time_steps is missing, incomplete or malformed: continuing a Langevin run' &
         & //' needs exactly one finite positive step per MPI rank. After a warm-up with another scheme or a' &
         & //' killed run, set Restart_import_configuration=.true.; do not write the file.'
  End Subroutine Restart_check_step_history

  !> @brief Collective over all ranks: refuse the start on every rank if any rank has a problem.
  !> @details World rank 0 prints the problem of the lowest failing rank. Release only our own lock.
  Subroutine Restart_refuse_unless_agreed(problem, before_lock)
    Logical, optional, intent(in) :: before_lock
    Character(*), intent(in) :: problem
    Character(name_length) :: message
    Integer :: n, rank, unit, ios
    Logical :: running, have_previous, have_start, locked, have_import

    Call comm_allreduce_sum_i4(merge(1,0,problem/=''), n, comm_world())
    If (n==0) return
    Do rank = 0, comm_world_size()-1
       Call comm_allreduce_sum_i4(merge(1,0,comm_world_rank()==rank .and. problem/=''), n, comm_world())
       If (n/=0) exit
    Enddo
    message = problem
    Call comm_bcast(message, comm_world(), rank)
    If (comm_world_rank()==0) then
       Write(error_unit,'(2a)') 'ERROR: restart inventory: ', trim(message)
       Inquire(file='confout.manifest.previous', exist=have_previous)
       Inquire(file='confout.manifest.start', exist=have_start)
       Inquire(file='confout.manifest.import', exist=have_import)
       If (.not.have_import .and. (have_previous .or. have_start)) then
          Write(error_unit,'(a)') 'To go back, verify the backup and set aside later measurement bins first.'
          If (have_previous) Write(error_unit,'(a)') 'For the previous checkpoint, if complete:', &
               & 'mv confout.manifest.previous confout.manifest'
          If (have_start) Write(error_unit,'(a)') 'For the saved start instead, if complete:', &
               & 'mv confout.manifest.start confout.manifest'
       Endif
       Flush(error_unit)
       locked = .true.
       If (present(before_lock)) locked = .not.before_lock
       running = .false.
       If (locked) Inquire(file='RUNNING', exist=running)
       If (running) then
          Open(newunit=unit, file='RUNNING', status='old', iostat=ios)
          If (ios==0) Close(unit, status='delete')
       Endif
    Endif
    Call comm_barrier(comm_world())
    Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
  End Subroutine Restart_refuse_unless_agreed

  Subroutine First(problem,text)
    Character(*), intent(inout) :: problem
    Character(*), intent(in) :: text
    If (problem=='') problem = text
  End Subroutine First

  ! confin_<digits> with an optional .h5. id is huge for digits beyond int64.
  Subroutine Record_name(name,record,canonical,binary,id)
    Character(*), intent(in) :: name
    Logical, intent(out) :: record, canonical, binary
    Integer(int64), intent(out) :: id
    Integer :: n, i

    record = .false.
    canonical = .false.
    binary = .false.
    id = huge(id)
    n = len_trim(name)
    If (n<8) return
    If (name(1:7)/='confin_') return
    If (n>10) then
       If (name(n-2:n)=='.h5') then
          binary = .true.
          n = n-3
       Endif
    Endif
    If (.not.All_digits(name(8:n))) return
    record = .true.
    canonical = n==8 .or. name(8:8)/='0'
    If (n-7>18) return
    id = 0
    Do i = 8, n
       id = 10*id + index('0123456789',name(i:i))-1
    Enddo
  End Subroutine Record_name

  Logical Function All_digits(text)
    Character(*), intent(in) :: text
    All_digits = len(text)>0 .and. verify(text,'0123456789')==0
  End Function All_digits

  ! Temp_0 .. Temp_<n_sets-1>, written without leading zeros.
  Logical Function Participating(name,n_sets)
    Character(*), intent(in) :: name
    Integer, intent(in) :: n_sets
    Integer :: g
    Participating = .false.
    Do g = 0, n_sets-1
       If (trim(name)//'/'==Tempering_folder(g)) Participating = .true.
    Enddo
  End Function Participating

  Function Number(value) result(text)
    Integer(int64), intent(in) :: value
    Character(:), allocatable :: text
    Character(20) :: buffer
    Write(buffer,'(i0)') value
    text = trim(buffer)
  End Function Number

End Module restart_preflight_mod
