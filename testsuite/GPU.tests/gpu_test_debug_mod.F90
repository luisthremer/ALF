!> @brief
!> Test helper: the debug namelist and the acceleration file of a unit-test executable (tickets #17, #18).
!> @details
!> The unit tests of the GPU code path have no parameters file, so the environment variable ALF_TEST_DEBUG
!> ("key=value,key=value", keys of the debug namelist) stands in for the file named by Debug_file: it is turned into a debug
!> namelist and stored with Debug_load. Only a debug build takes one (Debug_load stops otherwise). ALF_TEST_ACCEL (same
!> format, keys of the acceleration file) stands in for the file named by Accel_file (Accel_load; Setup_accel checks it).
!> Test code only.
module gpu_test_debug_mod
  Use debug_config_mod, only: Debug_load
  Use accel_config_mod, only: Accel_load
  Implicit none
  private
  public :: Test_debug_from_env, Test_accel_from_env
contains
  !> Loads the acceleration file given by ALF_TEST_ACCEL (nothing, i.e. the built-in defaults, if the variable is unset).
  Subroutine Test_accel_from_env()
    Character (len=512) :: v
    Character (len=:), allocatable :: text
    Integer :: l, st, i, j
    Call get_environment_variable('ALF_TEST_ACCEL', v, l, st)
    If (st /= 0 .or. l < 1) Return
    text = '&ACCEL'//new_line('a')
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
    Call Accel_load(text, 'ALF_TEST_ACCEL')
  End Subroutine Test_accel_from_env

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
