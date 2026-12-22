!> @brief Unit test of fs_mod and its C file alf_fs.c (#373): directory listing, sync and digest.
!> @details The digest expectations are the published FNV-1a 64 test vectors. Creates the folder dl in the
!> working directory.
Program restart_dirlist
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use fs_mod, only: List_directory, Sync_path, Digest_start, Digest_add
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Character(256), allocatable :: names(:)
  Logical :: ok
  Integer :: bad, u, i
  Integer(int64) :: h
  Character(*), parameter :: created(4) = [Character(12) :: 'confin_0', 'confin_00', '.hidden', 'a name']

  bad = 0
  Call Check(.not.exists('dl/confin_0'), 'start in a clean folder')
  Call execute_command_line('mkdir -p dl/sub')
  Do i = 1, size(created)
     Open(newunit=u,file='dl/'//trim(created(i)),status='replace')
     Close(u)
  Enddo
  Call List_directory('dl',names,ok)
  Call Check(ok,'listing')
  Call Check(size(names)==size(created)+1,'count without . and ..')
  Do i = 1, size(created)
     Call Check(any(names==created(i)),'listed '//trim(created(i)))
  Enddo
  Call Check(any(names=='sub'),'folder listed')
  Call List_directory('dl/absent',names,ok)
  Call Check(.not.ok,'missing folder')
  Call Check(size(names)==0,'no names after a failure')
  Call List_directory('dl/confin_0',names,ok)
  Call Check(.not.ok,'a file is no folder')
  Call Check(Sync_path('dl/confin_0'),'sync file')
  Call Check(Sync_path('dl'),'sync folder')
  Call Check(.not.Sync_path('dl/absent'),'sync missing')

  Call Check(Digest_start()==word(int(z'CBF29CE4',int64),int(z'84222325',int64)),'digest of nothing')
  h = Digest_add(Digest_start(),'a')
  Call Check(h==word(int(z'AF63DC4C',int64),int(z'8601EC8C',int64)),'digest of a')
  h = Digest_add(Digest_start(),'foobar')
  Call Check(h==word(int(z'85944171',int64),int(z'F73967E8',int64)),'digest of foobar')
  Call Check(Digest_add(Digest_add(Digest_start(),'foo'),'bar')==h,'digest chained')

  If (bad/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  Write(*,'(a)') 'PASS'
Contains
  ! A 64-bit pattern from two halves; a boz with the top bit set is not portable.
  Integer(int64) Function word(high,low)
    Integer(int64), intent(in) :: high,low
    word = ior(ishft(high,32),low)
  End Function word
  Logical Function exists(path)
    Character(*), intent(in) :: path
    Inquire(file=path,exist=exists)
  End Function exists
  Subroutine Check(good,what)
    Logical, intent(in) :: good
    Character(*), intent(in) :: what
    If (good) return
    Write(error_unit,'(2a)') 'FAIL ',what
    bad = bad+1
  End Subroutine Check
End Program restart_dirlist
