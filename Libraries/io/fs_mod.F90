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

!> @brief Folder listing, sync, append and digest for the restart preflight and publication (C side: alf_fs.c).
Module fs_mod
  Use, intrinsic :: iso_c_binding, only: c_char, c_int, c_long, c_int64_t, c_null_char
  Use, intrinsic :: iso_fortran_env, only: int64
  Implicit none
  Private
  Public :: List_directory, Sync_path, Rename_path, Remove_path, Digest_start, Digest_add, File_digest
  Public :: Read_file, Write_file, Append_path, Truncate_path

  Interface
     Function alf_dir_list(path,buf,cap) Bind(C,name='alf_dir_list') Result(used)
       Import :: c_char, c_long
       Character(kind=c_char), Intent(in) :: path(*)
       Character(kind=c_char), Intent(inout) :: buf(*)
       Integer(c_long), value :: cap
       Integer(c_long) :: used
     End Function alf_dir_list
     Function c_rename(old,new) Bind(C,name='rename') Result(rc)
       Import :: c_char, c_int
       Character(kind=c_char), Intent(in) :: old(*), new(*)
       Integer(c_int) :: rc
     End Function c_rename
     Function c_remove(path) Bind(C,name='remove') Result(rc)
       Import :: c_char, c_int
       Character(kind=c_char), Intent(in) :: path(*)
       Integer(c_int) :: rc
     End Function c_remove
     Function alf_fsync(path) Bind(C,name='alf_fsync') Result(rc)
       Import :: c_char, c_int
       Character(kind=c_char), Intent(in) :: path(*)
       Integer(c_int) :: rc
     End Function alf_fsync
     Function alf_append(path,data,n,old) Bind(C,name='alf_append') Result(rc)
       Import :: c_char, c_int, c_int64_t
       Character(kind=c_char), Intent(in) :: path(*), data(*)
       Integer(c_int64_t), value :: n
       Integer(c_int64_t), Intent(out) :: old
       Integer(c_int) :: rc
     End Function alf_append
     Function alf_truncate(path,n) Bind(C,name='alf_truncate') Result(rc)
       Import :: c_char, c_int, c_int64_t
       Character(kind=c_char), Intent(in) :: path(*)
       Integer(c_int64_t), value :: n
       Integer(c_int) :: rc
     End Function alf_truncate
     ! The C side works on uint64_t; int64 carries the same bits.
     Function alf_fnv1a64(hash,data,n) Bind(C,name='alf_fnv1a64') Result(next)
       Import :: c_char, c_long, c_int64_t
       Integer(c_int64_t), value :: hash
       Character(kind=c_char), Intent(in) :: data(*)
       Integer(c_long), value :: n
       Integer(c_int64_t) :: next
     End Function alf_fnv1a64
  End Interface

Contains

  !> @brief Entry names of a folder, hidden ones included, without "." and "..".
  !> @details ok is false, and names empty, if the folder cannot be read completely or a name
  !> does not fit into names.
  Subroutine List_directory(path,names,ok)
    Character(*), intent(in) :: path
    Character(*), allocatable, intent(out) :: names(:)
    Logical, intent(out) :: ok
    Character(kind=c_char), allocatable :: buf(:)
    Character(kind=c_char) :: none(1)
    Integer(c_long) :: used, cap, i
    Integer :: n, l

    ok = .false.
    cap = alf_dir_list(trim(path)//c_null_char,none,0_c_long)
    If (cap < 0) then
       Allocate(names(0))
       return
    Endif
    Allocate(buf(max(cap,1_c_long)))
    used = alf_dir_list(trim(path)//c_null_char,buf,cap)
    If (used < 0 .or. used > cap) then
       Allocate(names(0))
       return
    Endif
    n = 0
    Do i = 1, used
       If (buf(i) == c_null_char) n = n+1
    Enddo
    Allocate(names(n))
    n = 1
    l = 0
    If (size(names) > 0) names(1) = ''
    Do i = 1, used
       If (buf(i) == c_null_char) then
          n = n+1
          l = 0
          If (n <= size(names)) names(n) = ''
       Else
          l = l+1
          If (l > len(names)) then
             Deallocate(names)
             Allocate(names(0))
             return
          Endif
          names(n)(l:l) = buf(i)
       Endif
    Enddo
    ok = .true.
  End Subroutine List_directory

  !> @brief Rename old to new, replacing a file new. Atomic on one file system.
  Logical Function Rename_path(old,new)
    Character(*), intent(in) :: old, new
    Rename_path = c_rename(trim(old)//c_null_char, trim(new)//c_null_char) == 0
  End Function Rename_path

  !> @brief Remove a file. True if it is gone afterwards, also if another process removed it.
  Logical Function Remove_path(path)
    Character(*), intent(in) :: path
    Logical :: there

    Remove_path = c_remove(trim(path)//c_null_char) == 0
    If (Remove_path) return
    Inquire(file=trim(path), exist=there)
    Remove_path = .not.there
  End Function Remove_path

  !> @brief fsync of a file or folder.
  Logical Function Sync_path(path)
    Character(*), intent(in) :: path
    Sync_path = alf_fsync(trim(path)//c_null_char) == 0
  End Function Sync_path

  !> @brief Append text to a file, creating it if needed, and bring it to the disk.
  !> @param old  Length before; -1 if the file is new, -2 if it could not be opened and nothing changed.
  !> @param ok   .false. if any byte may be missing. Part of the text may then be in the file.
  Subroutine Append_path(path, text, old, ok)
    Character(*), intent(in) :: path, text
    Integer(int64), intent(out) :: old
    Logical, intent(out) :: ok
    Integer(c_int64_t) :: length
    ok = alf_append(trim(path)//c_null_char, text, len(text,c_int64_t), length) == 0
    old = length
  End Subroutine Append_path

  !> @brief Cut a file to a length.
  Logical Function Truncate_path(path, length)
    Character(*), intent(in) :: path
    Integer(int64), intent(in) :: length
    Truncate_path = alf_truncate(trim(path)//c_null_char, int(length,c_int64_t)) == 0
  End Function Truncate_path

  !> @brief Start value of the FNV-1a 64 digest.
  Pure Integer(int64) Function Digest_start()
    Digest_start = ior(ishft(int(z'CBF29CE4',int64),32),int(z'84222325',int64))
  End Function Digest_start

  !> @brief Continue a digest with all characters of bytes.
  Integer(int64) Function Digest_add(digest,bytes)
    Integer(int64), intent(in) :: digest
    Character(*), intent(in) :: bytes
    Digest_add = alf_fnv1a64(digest,bytes,int(len(bytes),c_long))
  End Function Digest_add

  !> @brief FNV-1a 64 of the file bytes as 16 hexadecimal digits, and the number of bytes.
  Subroutine File_digest(path, digest, length, ok)
    Character(*), intent(in) :: path
    Character(16), intent(out) :: digest
    Integer(int64), intent(out) :: length
    Logical, intent(out) :: ok
    Character(65536) :: chunk
    Integer(int64) :: hash, left
    Integer :: unit, ios, n

    digest = 'none'
    length = -1
    ok = .false.
    Open(newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    If (ios/=0) return
    Inquire(unit=unit, size=left)
    length = left
    hash = Digest_start()
    Do While (left>0 .and. ios==0)
       n = int(min(left,int(len(chunk),int64)))
       Read(unit,iostat=ios) chunk(1:n)
       If (ios==0) hash = Digest_add(hash,chunk(1:n))
       left = left-n
    Enddo
    Close(unit)
    ok = ios==0 .and. left==0
    If (ok) Write(digest,'(z16.16)') hash
  End Subroutine File_digest

  !> @brief All bytes of a small file.
  Subroutine Read_file(path, text, ok)
    Character(*), intent(in) :: path
    Character(:), allocatable, intent(out) :: text
    Logical, intent(out) :: ok
    Integer :: unit, ios, bytes

    ok = .false.
    text = ''
    Open(newunit=unit, file=path, access='stream', form='unformatted', status='old', action='read', iostat=ios)
    If (ios/=0) return
    Inquire(unit=unit, size=bytes)
    If (bytes>=0) then
       Deallocate(text)
       Allocate(character(bytes) :: text)
       If (bytes>0) Read(unit,iostat=ios) text
    Endif
    Close(unit)
    ok = bytes>=0 .and. ios==0
  End Subroutine Read_file

  !> @brief Write a small file, sync it and compare what it holds with what was meant to be written.
  !> @details On a full disk the write, flush and close of gfortran may all report success.
  !> With sync_needed false, a file system on which fsync fails does not make the write fail.
  Subroutine Write_file(path, text, ok, sync_needed)
    Character(*), intent(in) :: path, text
    Logical, intent(out) :: ok
    Logical, intent(in), optional :: sync_needed
    Character(:), allocatable :: written
    Integer :: unit, ios

    ok = .false.
    Open(newunit=unit, file=path, access='stream', form='unformatted', status='replace', action='write', iostat=ios)
    If (ios/=0) return
    Write(unit,iostat=ios) text
    If (ios==0) Flush(unit,iostat=ios)
    If (ios==0) Close(unit,iostat=ios)
    If (ios/=0) return
    If (.not.Sync_path(path)) then
       If (.not.present(sync_needed)) return
       If (sync_needed) return
    Endif
    Call Read_file(path,written,ok)
    If (ok) ok = len(written)==len(text)
    If (ok) ok = written==text
  End Subroutine Write_file

End Module fs_mod
