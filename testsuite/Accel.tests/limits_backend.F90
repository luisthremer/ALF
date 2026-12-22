!> @brief
!> Test-only backend for a GPU=host build: the host backend plus the limits named in ALF_TEST_LIMITS.
!> @details
!> Provides accel_backend_mod in place of the build's own file; limit_scope.py links it ahead of the archive into a
!> second ALF executable. Each comma-separated name of ALF_TEST_LIMITS is declared with the reason
!> `test backend limit <name>`, so the test sees what general code does with a limit a backend declares
!> (philox, philox_builds, philox_individual, walkers, walkers_builds, walkers_plain). Never part of a production build.
module accel_backend_mod
  use accel_config_mod, only: Accel_declare_limit
  implicit none
  private
  public :: Backend_install, Backend_start, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'host'
contains

  !> @brief Declares the limits the test names; installs no device variant (as the host backend).
  subroutine Backend_install()
    character(len=256) :: names
    integer :: first, comma, rc
    call get_environment_variable('ALF_TEST_LIMITS', names, status=rc)
    if (rc /= 0) return
    first = 1
    do while (first <= len_trim(names))
       comma = index(names(first:), ',')
       if (comma == 0) comma = len_trim(names) - first + 2
       if (comma > 1) call Accel_declare_limit(names(first:first+comma-2), 'test backend limit '//names(first:first+comma-2))
       first = first + comma
    enddo
  end subroutine Backend_install

  !> @brief No kernels of its own (as the host backend).
  subroutine Backend_start()
  end subroutine Backend_start

end module accel_backend_mod
