!> @brief
!> Test helper: the debug namelist of a unit-test executable (ticket #17).
!> @details
!> The unit tests of the GPU code path have no parameters file, so the environment variable ALF_TEST_DEBUG
!> ("key=value,key=value", keys of the debug namelist) stands in for the file named by Debug_file: it is turned into a debug
!> namelist and stored with Debug_load. Only a debug build takes one (Debug_load stops otherwise). Test code only.
module gpu_test_debug_mod
  Use debug_config_mod, only: Debug_load
  Implicit none
  private
  public :: Test_debug_from_env
contains
  !> Loads the debug namelist given by ALF_TEST_DEBUG (nothing if the variable is unset).
  Subroutine Test_debug_from_env()
    Character (len=512) :: v
    Character (len=:), allocatable :: text
    Integer :: l, st, i, j
    Call get_environment_variable('ALF_TEST_DEBUG', v, l, st)
    If (st /= 0 .or. l < 1) Return
    text = '&DEBUG'//new_line('a')
    i = 1
    Do while (i <= l)
       j = index(v(i:l), ',')
       If (j == 0) then
          j = l + 1
       Else
          j = i + j - 1
       Endif
       text = text//v(i:j-1)//new_line('a')
       i = j + 1
    Enddo
    text = text//'/'//new_line('a')
    Call Debug_load(text, 'ALF_TEST_DEBUG')
  End Subroutine Test_debug_from_env
end module gpu_test_debug_mod
