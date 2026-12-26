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
!> Backend hip: the vendor-free table of linalg_offload_mod with the matrix product of rocBLAS for large products.
!> @details
!> The product waits until the result is there. Every host thread has its own queue, so several groups may use it at a time.
!--------------------------------------------------------------------
module accel_backend_mod
  use iso_c_binding, only: c_ptr, c_int, c_int64_t, c_null_ptr, c_loc, c_associated
  use iso_fortran_env, only: int64, error_unit
  use linalg_mod, only: la_set_device, la_device_t
  use linalg_offload_mod, only: Offload_table, Offload_use_product
  use accel_config_mod, only: Accel_set_backend_label
  use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  implicit none
  private
  public :: Backend_install, BACKEND_NAME

  character(len=*), parameter :: BACKEND_NAME = 'hip'
  integer, parameter :: dp = kind(0.d0)
  type(c_ptr), save :: handle = c_null_ptr, stream = c_null_ptr
  !$omp threadprivate(handle, stream)

  interface
    integer(c_int) function rocblas_create_handle(h) bind(C, name='rocblas_create_handle')
      import :: c_ptr, c_int
      type(c_ptr) :: h
    end function rocblas_create_handle
    integer(c_int) function hipStreamCreate(s) bind(C, name='hipStreamCreate')
      import :: c_ptr, c_int
      type(c_ptr) :: s
    end function hipStreamCreate
    integer(c_int) function rocblas_set_stream(h, s) bind(C, name='rocblas_set_stream')
      import :: c_ptr, c_int
      type(c_ptr), value :: h, s
    end function rocblas_set_stream
    integer(c_int) function hipStreamSynchronize(s) bind(C, name='hipStreamSynchronize')
      import :: c_ptr, c_int
      type(c_ptr), value :: s
    end function hipStreamSynchronize
    integer(c_int) function rocblas_zgemm_strided_batched(h, ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, count) &
         & bind(C, name='rocblas_zgemm_strided_batched')
      import :: c_ptr, c_int, c_int64_t
      type(c_ptr), value :: h, alpha, a, b, beta, c
      integer(c_int), value :: ta, tb, m, n, k, lda, ldb, ldc, count
      integer(c_int64_t), value :: sa, sb, sc
    end function rocblas_zgemm_strided_batched
  end interface
contains

  !> @brief Installs the la_* variants.
  subroutine Backend_install()
    type(la_device_t) :: t
    t = Offload_table()
    t%concurrent = .true.
    call Offload_use_product(product)
    t%gemm_grid => grid
    t%grid_min = 32.d0**3                  ! MI210: lines of 32 and 44 sites 2 to 4 times as fast as the loop nest
    call la_set_device(t)
    call Accel_set_backend_label('OpenMP offload, matrix product of rocBLAS', 'ROCBLAS')
  end subroutine Backend_install

  subroutine product(ta, tb, m, n, k, alpha, a, lda, sa, b, ldb, sb, beta, c, ldc, sc, count)
    character(len=1), intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count
    integer(int64), intent(in) :: sa, sb, sc
    complex(dp), intent(in) :: alpha, beta
    complex(dp), intent(in), target :: a(*), b(*)
    complex(dp), intent(inout), target :: c(*)
    real(dp), target :: al(2), be(2)
    call open_queue()
    al = [real(alpha,dp), aimag(alpha)]
    be = [real(beta,dp), aimag(beta)]
    !$omp target data use_device_addr(a, b, c)
    call check(rocblas_zgemm_strided_batched(handle, op(ta), op(tb), m, n, k, c_loc(al), c_loc(a), lda, sa, c_loc(b), ldb, sb, &
         & c_loc(be), c_loc(c), ldc, sc, count), 'rocblas_zgemm_strided_batched')
    !$omp end target data
    call check(hipStreamSynchronize(stream), 'hipStreamSynchronize')
  end subroutine product

  !> la_zgemm_grid: count members a call; one wait for all.
  subroutine grid(ta, tb, m, n, k, a, lda, sa, sa2, b, ldb, sb, sb2, c, ldc, sc, sc2, count, count2)
    character, intent(in) :: ta, tb
    integer, intent(in) :: m, n, k, lda, ldb, ldc, count, count2
    integer(int64), intent(in) :: sa, sa2, sb, sb2, sc, sc2
    complex(dp), intent(in), target :: a(*), b(*)
    complex(dp), intent(inout), target :: c(*)
    real(dp), target :: al(2), be(2)
    integer :: j
    call open_queue()
    al = [1.d0, 0.d0]
    be = 0.d0
    !$omp target data use_device_addr(a, b, c)
    do j = 0, count2-1
      call check(rocblas_zgemm_strided_batched(handle, op(ta), op(tb), m, n, k, c_loc(al), c_loc(a(1+j*sa2)), lda, sa, &
           & c_loc(b(1+j*sb2)), ldb, sb, c_loc(be), c_loc(c(1+j*sc2)), ldc, sc, count), 'rocblas_zgemm_strided_batched')
    enddo
    !$omp end target data
    call check(hipStreamSynchronize(stream), 'hipStreamSynchronize')
  end subroutine grid

  subroutine open_queue()
    if (c_associated(handle)) return
    call check(rocblas_create_handle(handle), 'rocblas_create_handle')
    call check(hipStreamCreate(stream), 'hipStreamCreate')
    call check(rocblas_set_stream(handle, stream), 'rocblas_set_stream')
  end subroutine open_queue

  integer(c_int) function op(t)
    character(len=1), intent(in) :: t
    op = 110+index('NTC', t)
  end function op

  subroutine check(rc, what)
    integer(c_int), intent(in) :: rc
    character(len=*), intent(in) :: what
    if (rc == 0) return
    write (error_unit,*) 'Error: ', what, ' returned ', rc
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end subroutine check

end module accel_backend_mod
