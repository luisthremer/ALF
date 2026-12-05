!> @brief
!> Start-up decision of accel_config_mod on given acceleration files (seam S4, ticket luisthremer/ALF#15) for the cases no
!> real slot has yet: an experimental variant, allow_experimental, a setting shared by two variants.
!> @details
!> A test slot `test_slot` with the variants `base` (stable, default) and `trial` (experimental); `trial` and `base`
!> both use the integer setting `test_n` (default 3, range 1..10). Usage: accel-config <case>; the stop cases must end
!> with their message (ctest PASS_REGULAR_EXPRESSION), the run cases print "accel-config <case>: OK".
program accel_config_test
  Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, Accel_declare_int, Accel_load, Accel_check, &
       &                      Accel_get_str, Accel_get_int, Accel_write_info, ACCEL_STABLE, ACCEL_EXPERIMENTAL
  Use iso_fortran_env, only: output_unit
  Implicit none
  Character (len=64) :: mode
  Character (len=1) :: nl

  nl = new_line('a')
  Call get_command_argument(1, mode)
  Call Accel_declare_slot('test_slot', 'base')
  Call Accel_declare_variant('test_slot', 'base', ACCEL_STABLE)
  Call Accel_declare_variant('test_slot', 'trial', ACCEL_EXPERIMENTAL)
  Call Accel_declare_int('test_slot', 'base', 'test_n', 3, 1, 10)
  Call Accel_declare_int('test_slot', 'trial', 'test_n', 3, 1, 10)

  Select case (trim(mode))
  Case ('experimental')          ! must stop: experimental variant without permission
     Call Accel_load('&ACCEL'//nl//'test_slot = "trial"'//nl//'/'//nl, 'f')
     Call Accel_check()
  Case ('allow-bad')             ! must stop: allow_experimental is a logical
     Call Accel_load('&ACCEL'//nl//'allow_experimental = yes'//nl//'/', 'f')
     Call Accel_check()
  Case ('allowed')               ! runs: permission given; the box marks the variant experimental
     Call Accel_load('&ACCEL'//nl//'allow_experimental = .true.'//nl//'test_slot = "Trial"'//nl//'test_n = 7'//nl//'/', 'f')
     Call Accel_check()
     If (trim(Accel_get_str('test_slot')) /= 'trial' .or. Accel_get_int('test_n') /= 7) Call fail('values')
     Call Accel_write_info(output_unit)
  Case ('defaults')              ! runs: no file, the declared defaults
     Call Accel_load('', '')
     Call Accel_check()
     If (trim(Accel_get_str('test_slot')) /= 'base' .or. Accel_get_int('test_n') /= 3) Call fail('defaults')
     Call Accel_write_info(output_unit)
  Case default
     Call fail('unknown case '//trim(mode))
  End select
  Write(output_unit,'(A)') 'accel-config '//trim(mode)//': OK'

contains

  Subroutine fail(what)
    Character (len=*), intent(in) :: what
    Write(output_unit,'(A)') 'accel-config '//trim(mode)//': FAILED '//what
    error stop 1
  end Subroutine fail

end program accel_config_test
