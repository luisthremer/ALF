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

!--------------------------------------------------------------------
!> @brief The adaptive Langevin step of one walker, stored beside its checkpoints (#373).
!> @details Langevin_time_steps is written at the end of a run only. A run that was killed needs the
!> step of the file it is restarted from, so every Langevin walker keeps Langevin_step_<n> next to
!> confout_<n>: the digest of the confin the run started from with the step used then, and the digest
!> of the last checkpoint with its step. The digests are over the file bytes, so they survive the
!> renaming of confout to confin. No communication.
!>
!> The record is written before the first checkpoint and again after each one, each time through a
!> temporary file and a rename. An interruption leaves a record that names the file on disk, or one
!> that names neither digest, which is refused.
!--------------------------------------------------------------------
Module langevin_step_mod
  Use iso_fortran_env, only: int64, error_unit
  Use fs_mod, only: Rename_path, File_digest, Write_file
  Use io_adapter_mod, only: hdf5_enabled
  Use program_variant_mod, only: Tempering_folder
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
  Implicit none
  Private
  Public :: Step_record_step, Step_record_given, Step_record_resolve, Step_record_import, Step_record_begin, Step_record_checkpoint

  Character(*), parameter :: magic = 'ALF-Langevin-step 1'

  Type :: entry_t
     Character(16) :: digest = 'none'
     Real(Kind=Kind(0.d0)) :: step = 0.d0
  End Type entry_t

  !> The record of one walker of this process.
  Type :: book_t
     Integer :: walker = -1
     Character(:), allocatable :: record, output
     Type(entry_t) :: start, last
     Logical :: write_start = .true.
     Logical :: found = .false.              !< the record holds the step of the present input file
     Real(Kind=Kind(0.d0)) :: step = 0.d0
  End Type book_t

  Type(book_t), allocatable, target :: books(:)

Contains

  !> @brief The book of a walker, a new one if it has none.
  Function Book_of(walker) Result(book)
    Integer, intent(in) :: walker
    Type(book_t), pointer :: book
    Type(book_t), allocatable :: more(:)
    Integer :: i

    If (.not.allocated(books)) Allocate(books(0))
    Do i = 1, size(books)
       If (books(i)%walker==walker) then
          book => books(i)
          return
       Endif
    Enddo
    Allocate(more(size(books)+1))
    more(:size(books)) = books
    more(size(more))%walker = walker
    Call move_alloc(more,books)
    book => books(size(books))
  End Function Book_of

  !> @brief Whether the record of the walker holds its step, and that step.
  Logical Function Step_record_step(walker, step)
    Integer, intent(in) :: walker
    Real(Kind=Kind(0.d0)), intent(out) :: step
    Type(book_t), pointer :: book

    book => Book_of(walker)
    Step_record_step = book%found
    step = book%step
  End Function Step_record_step

  !> @brief The step of the walker comes from the record of a checkpoint set.
  Subroutine Step_record_given(walker, step)
    Integer, intent(in) :: walker
    Real(Kind=Kind(0.d0)), intent(in) :: step
    Type(book_t), pointer :: book

    book => Book_of(walker)
    book%found = .true.
    book%step = step
  End Subroutine Step_record_given

  !> @brief Preflight of one walker: names its files and, for a continuation, looks up the step.
  !> @details found: the record holds the step of the present confin_<walker>. Without a record it is
  !> .false. and the caller falls back to Langevin_time_steps. A record of another file is a problem.
  Subroutine Step_record_resolve(parameter_group, walker, continuation, found, step, problem)
    Integer, intent(in) :: parameter_group, walker
    Logical, intent(in) :: continuation
    Logical, intent(out) :: found
    Real(Kind=Kind(0.d0)), intent(out) :: step
    Character(*), intent(inout) :: problem
    Character(:), allocatable :: input
    Type(entry_t) :: saved(2)
    Character(16) :: digest
    Integer(int64) :: length
    Logical :: present, ok
    Type(book_t), pointer :: book

    book => Book_of(walker)
    book%found = .false.
    found = .false.
    step = 0.d0
    Call Name_files(book,parameter_group,walker,input)
    book%start = entry_t()
    book%last = entry_t()
    book%write_start = .true.
    If (problem/='') return
    If (continuation) then
       Call File_digest(input,digest,length,ok)
       If (.not.ok) then
          problem = 'cannot read '//input
          return
       Endif
       book%start%digest = digest
    Endif
    Call Read_entries(book%record,saved,present,ok)
    If (.not.present) return
    ! The entry of the last checkpoint stays valid for that file until the next one replaces it.
    If (ok) book%last = saved(2)
    If (.not.continuation) return
    If (ok .and. saved(2)%digest==book%start%digest) then
       step = saved(2)%step
       found = .true.
       book%found = .true.
       book%step = step
    Else If (ok .and. saved(1)%digest==book%start%digest) then
       step = saved(1)%step
       found = .true.
       book%found = .true.
       book%step = step
    Else
       problem = book%record//' is damaged or does not belong to '//input//'. Before out_to_in.sh use the old confin ' &
            & //'if available. After replacement only import into a clean run with Restart_import_configuration=.true.'
    Endif
  End Subroutine Step_record_resolve

  !> @brief Configuration-only import: the record is not read and nothing of it is kept. It is replaced
  !> with the first new checkpoint, not before.
  Subroutine Step_record_import(parameter_group, walker)
    Integer, intent(in) :: parameter_group, walker
    Character(:), allocatable :: input
    Type(book_t), pointer :: book

    book => Book_of(walker)
    book%found = .false.
    Call Name_files(book,parameter_group,walker,input)
    book%start = entry_t()
    book%last = entry_t()
    book%write_start = .false.
  End Subroutine Step_record_import

  !> @brief Before the first bin: record the step the run starts with beside the digest of its input.
  Subroutine Step_record_begin(walker, step)
    Integer, intent(in) :: walker
    Real(Kind=Kind(0.d0)), intent(in) :: step
    Type(book_t), pointer :: book

    book => Book_of(walker)
    book%start%step = step
    If (book%write_start) Call Write_record(book)
  End Subroutine Step_record_begin

  !> @brief After a checkpoint is in place: record its digest and the step that belongs to it.
  Subroutine Step_record_checkpoint(walker, step)
    Integer, intent(in) :: walker
    Real(Kind=Kind(0.d0)), intent(in) :: step
    Integer(int64) :: length
    Logical :: ok
    Type(book_t), pointer :: book

    book => Book_of(walker)
    Call File_digest(book%output,book%last%digest,length,ok)
    If (.not.ok) Call Stop_record('cannot read '//book%output)
    book%last%step = step
    Call Write_record(book)
  End Subroutine Step_record_checkpoint

  Subroutine Name_files(book, parameter_group, walker, input)
    Integer, intent(in) :: parameter_group, walker
    Character(:), allocatable, intent(out) :: input
    Character(16) :: number
    Character(:), allocatable :: folder, suffix
    Logical :: found
    Type(book_t), intent(inout) :: book

    Write(number,'(i0)') walker
    folder = Tempering_folder(parameter_group)
    suffix = ''
    If (hdf5_enabled) suffix = '.h5'
    book%record = folder//'Langevin_step_'//trim(number)
    book%output = folder//'confout_'//trim(number)//suffix
    ! An HDF5 build may still start from a plain text record.
    input = folder//'confin_'//trim(number)
    If (hdf5_enabled) then
       Inquire(file=input//'.h5', exist=found)
       If (found) input = input//'.h5'
    Endif
  End Subroutine Name_files

  !> @brief Parse a record: entries(1) the start of a run, entries(2) its last checkpoint.
  !> @details ok is .false. for anything but the exact bytes Write_record writes: a copy that was cut
  !> short or edited must not give another step.
  Subroutine Read_entries(path, entries, present, ok)
    Character(*), intent(in) :: path
    Type(entry_t), intent(out) :: entries(2)
    Logical, intent(out) :: present, ok
    Character(11), parameter :: label(2) = [Character(11) :: 'start ', 'checkpoint ']
    Integer, parameter :: width(2) = [6, 11]
    ! magic, then label, digest, blank and step of 25 characters for each entry, then end
    Integer, parameter :: length = len(magic)+1 + (6+42+1) + (11+42+1) + 4
    Character(length) :: text
    Character(25) :: field
    Integer :: unit, ios, i, k, at, bytes

    ok = .false.
    Inquire(file=path, exist=present)
    If (.not.present) return
    Open(newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    If (ios/=0) return
    Inquire(unit=unit, size=bytes)
    If (bytes==length) Read(unit,iostat=ios) text
    Close(unit)
    If (bytes/=length .or. ios/=0) return
    ok = text(1:len(magic)+1)==magic//new_line('a') .and. text(length-3:length)=='end'//new_line('a')
    at = len(magic)+2
    Do i = 1, 2
       If (.not.ok) exit
       k = width(i)
       ok = text(at:at+k-1)==label(i)(1:k) .and. text(at+k+16:at+k+16)==' ' .and. text(at+k+42:at+k+42)==new_line('a')
       If (.not.ok) exit
       entries(i)%digest = text(at+k:at+k+15)
       field = text(at+k+17:at+k+41)
       ! d.ddddddddddddddddde+ddd, as es25.17e3 writes a step that is not negative
       ok = field(1:1)==' ' .and. verify(field(2:2),'0123456789')==0 .and. field(3:3)=='.' .and. &
            & verify(field(4:20),'0123456789')==0 .and. field(21:21)=='E' .and. scan(field(22:22),'+-')==1 .and. &
            & verify(field(23:25),'0123456789')==0
       If (ok) then
          Read(field,*,iostat=ios) entries(i)%step
          ok = ios==0
       Endif
       If (ok .and. entries(i)%digest/='none') ok = Is_finite(entries(i)%step) .and. entries(i)%step>0.d0 &
            & .and. verify(entries(i)%digest,'0123456789ABCDEF')==0
       at = at+k+43
    Enddo
  End Subroutine Read_entries

  Subroutine Write_record(book)
    Character(25) :: first_step, last_step
    Logical :: ok
    Type(book_t), intent(in) :: book

    Write(first_step,'(es25.17e3)') book%start%step
    Write(last_step,'(es25.17e3)') book%last%step
    ! No fsync requirement: runs with plain checkpoints went through without it before; a restart set has its own.
    Call Write_file(book%record//'.tmp', magic//new_line('a')//'start '//book%start%digest//' '//first_step//new_line('a') &
         & //'checkpoint '//book%last%digest//' '//last_step//new_line('a')//'end'//new_line('a'), ok, sync_needed=.false.)
    If (.not.ok) Call Stop_record('cannot write '//book%record//'.tmp')
    If (.not.Rename_path(book%record//'.tmp',book%record)) Call Stop_record('cannot rename '//book%record//'.tmp to '//book%record)
  End Subroutine Write_record

  Subroutine Stop_record(message)
    Character(*), intent(in) :: message

    Write(error_unit,'(a)') 'ERROR: Langevin step record: '//message
    Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  End Subroutine Stop_record

End Module langevin_step_mod
