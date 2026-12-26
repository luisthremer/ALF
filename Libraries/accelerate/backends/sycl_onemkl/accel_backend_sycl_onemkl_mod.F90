include "mkl_blas_omp_offload.f90"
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
!> @author
!> ALF-project
!
!> @brief
!> Backend sycl_onemkl: the vendor-free table of linalg_offload_mod with the matrix product of oneMKL for large products.
!> @details
!> The product waits until the result is there. Every host thread has its own queue, so several groups may use it at a time.
!--------------------------------------------------------------------
module accel_backend_mod
  use onemkl_blas_omp_offload_lp64, only: zgemm_batch_strided
  use iso_fortran_env, only: int64, error_unit
  use linalg_mod, only: la_set_device, la_device_t
  use linalg_offload_mod, only: Offload_table, Offload_use_product
  use accel_config_mod, only: Accel_set_backend_label
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  implicit none
  private
  public :: Backend_install, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'sycl_onemkl'
  integer, parameter :: dp = kind(0.d0)
contains

  !> @brief Installs the la_* variants.
  subroutine Backend_install()
    type(la_device_t) :: t
    t = Offload_table()
    t%concurrent = .true.
    call Offload_use_product(product)
    t%gemm_grid => grid
    t%grid_min = 32.d0**3                  ! Max 1550, lines of 32 sites: hopping 20 %, stack 50 % less time than with the loop nest
    call la_set_device(t)
    call Accel_set_backend_label('OpenMP offload, matrix product of oneMKL', 'ONEMKL')
  end subroutine Backend_install

  subroutine product(ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, count)
    character(len=1), intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count
    integer(int64), intent(in) :: sa, sb, sc
    complex(dp), intent(in) :: alpha, beta
    complex(dp), intent(in), target :: a(*), b(*)
    complex(dp), intent(inout), target :: c(*)
    integer :: la, lb, lc
    if (max(sa, sb, sc) > huge(la)) then
      write (error_unit,*) 'Error: the distance of two matrices does not fit into the integers of oneMKL (LP64)'
      call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    la = int(sa)
    lb = int(sb)
    lc = int(sc)
    !$omp target data use_device_addr(a, b, c)
    !$omp dispatch
    call zgemm_batch_strided(ta, tb, m, n, k, alpha, a, lda, la, b, ldb, lb, beta, c, ldc, lc, count)
    !$omp end target data
  end subroutine product

  !> la_zgemm_grid: count members a call.
  subroutine grid(ta, tb, m, n, k, a, lda, sa, sa2, b, ldb, sb, sb2, c, ldc, sc, sc2, count, count2)
    character, intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count, count2
    integer(int64), intent(in) :: sa, sa2, sb, sb2, sc, sc2
    complex(dp), intent(in), target :: a(*), b(*)
    complex(dp), intent(inout), target :: c(*)
    integer :: j
    do j = 0, count2-1
      call product(ta, tb, m, n, k, (1.d0,0.d0), a(1+j*sa2), lda, sa, b(1+j*sb2), ldb, sb, (0.d0,0.d0), c(1+j*sc2), ldc, sc, count)
    enddo
  end subroutine grid

end module accel_backend_mod
