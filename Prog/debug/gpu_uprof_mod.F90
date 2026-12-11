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

!--------------------------------------------------------------------
!> @brief
!> P2.13: phase timers of the device update path (debug build only: gpu_uprof = 1 in the debug namelist).
!> @details
!> Off by default: every entry point returns at once and nothing is synchronised.  With ALF_GPU_UPROF=1 the callers
!> synchronise the device (la_device_sync) where a phase ends on the device, so the timed run is slower than a normal
!> one; host-only phases (block Metropolis steps of the submatrix path) are timed without extra waits.  The totals per
!> phase are written to the info file at the end of the run.
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_uprof_mod
  Use omp_lib, only: omp_get_wtime
  Use linalg_mod, only: la_device_sync
  Use gpu_state_mod, only: gpu_env_is, info_line
  Implicit none
  Private
  Public :: up_on, up_tic, up_toc, up_sync_toc, up_report
  Integer, Parameter, Public :: UP_HOP = 1, UP_SEQ = 2, UP_VX_HOST = 3, UP_VX_WMATS = 4, UP_VX_GATHER = 5, &
       & UP_VX_VERT = 6, UP_VX_BLKEND = 7, UP_VX_GEMM = 8, UP_VX_SCATTER = 9, UP_VX_RES = 10, UP_SB_BEGIN = 11, &
       & UP_SB_END = 12, UP_SB_FLUSH = 13, UP_SB_GPP = 14, UP_F_G1 = 15, UP_F_G2 = 16, UP_F_G3 = 17, UP_F_SC1 = 18, &
       & UP_F_SC2 = 19, UP_F_D2H = 20, UP_F_H2D = 21, UP_NT = 21
  Character (len=24), Parameter :: up_name(UP_NT) = [ Character(len=24) :: 'hopping+place wraps', 'sequential updates', &
       & 'vxb host proposals', 'vxb k_wmats', 'vxb k_gather', 'vxb k_vertices', 'vxb k_blkend', 'vxb flush GEMMs', &
       & 'vxb k_scatter', 'vxb results D->H', 'sub blk_begin (gather)', 'sub blk_end (submit)', 'sub slice-end flush', &
       & '(unused)', 'F gemm1 TC=C[K|A]', 'F gemm2 G+=TC Rr', 'F gemm3 BR=B Rr', 'F scatter cols', 'F scatter rows', &
       & 'F copy D->H G0(S,S)', 'F copy H->D packed' ]
  Integer, Save :: state = -1
  Real (Kind=Kind(0.d0)), Save :: t0(UP_NT) = 0.d0, tsum(UP_NT) = 0.d0
  Integer (Kind=8), Save :: ncall(UP_NT) = 0
Contains

!> @brief .true. iff the update timers are on (read once from ALF_GPU_UPROF)
  Logical function up_on()
    Implicit none
    if (state < 0) then
       state = 0
       if (gpu_env_is('ALF_GPU_UPROF', '1')) state = 1
       if (state == 1) call info_line('GPU update timers (P2.13, ALF_GPU_UPROF=1): ON, device synchronised at phase ends')
    endif
    up_on = (state == 1)
  end function up_on

!> @brief start phase i
  Subroutine up_tic(i)
    Implicit none
    Integer, intent(in) :: i
    if (state /= 1) return
    t0(i) = omp_get_wtime()
  end subroutine up_tic

!> @brief end phase i (host time only)
  Subroutine up_toc(i)
    Implicit none
    Integer, intent(in) :: i
    if (state /= 1) return
    tsum(i) = tsum(i) + (omp_get_wtime() - t0(i))
    ncall(i) = ncall(i) + 1
  end subroutine up_toc

!> @brief end phase i after the queued device work has finished
  Subroutine up_sync_toc(i)
    Implicit none
    Integer, intent(in) :: i
    if (state /= 1) return
    call la_device_sync()
    call up_toc(i)
  end subroutine up_sync_toc

!> @brief totals per phase to the info file
  Subroutine up_report()
    Implicit none
    Integer :: i
    Character (len=160) :: line
    if (state /= 1) return
    do i = 1, UP_NT
       if (ncall(i) == 0) cycle
       write(line,'(A,A24,A,F12.4,A,I0,A,F10.3)') 'GPU update timer: ', up_name(i), ' total s ', tsum(i), ' calls ', ncall(i), &
            & ' us/call ', 1.d6*tsum(i)/real(ncall(i),kind(0.d0))
       call info_line(line)
    enddo
  end subroutine up_report

end Module gpu_uprof_mod
#endif
