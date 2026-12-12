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
!> Timers of the sweep (debug build only: gpu_uprof = "1" in the debug namelist).
!> @details
!> Two sets, both written to the info file at the end of the run:
!> * slot timers (st_tic / st_toc, ticket #42): exclusive wall time of each slot of the sweep (wrap + update, stabilisation
!>   parts, measurement, tau pass). They nest: a child pauses its parent, so the slot times add up to the sweep. The tau
!>   pass holds its own stabilisation calls (they count to the tau pass). The device is synchronised at every st_toc.
!> * phase timers (up_tic / up_toc, P2.13): inclusive times of phases inside a slot (update path, tau pass parts).
!> Off by default: every entry point returns after one test and nothing is synchronised. On, the device waits at the end of
!> every timed piece, so a timed run is slower than a normal one: use the timers for shares, untimed runs for s/sweep.
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_uprof_mod
  Use omp_lib, only: omp_get_wtime
  Use linalg_mod, only: la_device_sync
  Use gpu_state_mod, only: info_line
  Use debug_config_mod, only: Debug_is
  Implicit none
  Private
  Public :: up_on, up_tic, up_toc, up_sync_toc, up_report, st_tic, st_toc
  Integer, Parameter, Public :: UP_HOP = 1, UP_SEQ = 2, UP_VX_HOST = 3, UP_VX_WMATS = 4, UP_VX_GATHER = 5, &
       & UP_VX_VERT = 6, UP_VX_BLKEND = 7, UP_VX_GEMM = 8, UP_VX_SCATTER = 9, UP_VX_RES = 10, UP_SB_BEGIN = 11, &
       & UP_SB_END = 12, UP_SB_FLUSH = 13, UP_SB_GPP = 14, UP_TAU_HOP = 15, UP_TAU_OPV = 16, UP_TAU_CGR = 17, UP_NT = 17
  Character (len=24), Parameter :: up_name(UP_NT) = [ Character(len=24) :: 'hopping+place wraps', 'sequential updates', &
       & 'vxb host proposals', 'vxb k_wmats', 'vxb k_gather', 'vxb k_vertices', 'vxb k_blkend', 'vxb flush GEMMs', &
       & 'vxb k_scatter', 'vxb results D->H', 'sub blk_begin (gather)', 'sub blk_end (submit)', 'sub slice-end flush', &
       & '(unused)', 'tau hopping (mmthr/l)', 'tau op segments Vslice', 'tau CGR2_2 (dev_cgr22)' ]
  ! slot timers of the sweep (exclusive, see the header)
  Integer, Parameter, Public :: ST_SWEEP = 1, ST_BEGIN = 2, ST_WRAP = 3, ST_PROP = 4, ST_DEC = 5, ST_EXCH = 6, ST_CGR = 7, &
       & ST_STAB = 8, ST_SYNCG = 9, ST_MEAS = 10, ST_TAUM = 11, ST_TAUP = 12, ST_NT = 12
  Character (len=36), Parameter :: st_name(ST_NT) = [ Character(len=36) :: 'sweep total (Sweep_up/down)', 'stab_begin', &
       & 'wrap+update (Wrap_slice, excl.)', 'stab B-propagation (excl. decompose)', 'stab decompose', 'stab exchange', &
       & 'stab CGR', 'stabilise other (guard, phase)', 'walker_sync_g', 'measure (excl. sync)', 'tau_m pass (all inside)', &
       & 'tau_p pass (all inside)' ]
  Real (Kind=Kind(0.d0)), Save :: st_t0(ST_NT) = 0.d0, st_sum(ST_NT) = 0.d0
  Integer (Kind=8), Save :: st_n(ST_NT) = 0
  Integer, Save :: st_stack(32) = 0, st_depth = 0, st_hold = 0
  Integer, Save :: state = -1
  Real (Kind=Kind(0.d0)), Save :: t0(UP_NT) = 0.d0, tsum(UP_NT) = 0.d0
  Integer (Kind=8), Save :: ncall(UP_NT) = 0
Contains

!> @brief .true. iff the timers are on (read once from gpu_uprof of the debug namelist)
  Logical function up_on()
    Implicit none
    if (state < 0) then
       state = 0
       if (Debug_is('gpu_uprof', '1')) state = 1
       if (state == 1) call info_line('GPU slot and update timers (gpu_uprof = 1): ON, device synchronised at the end of every timed piece')
    endif
    up_on = (state == 1)
  end function up_on

!> @brief start phase i
  Subroutine up_tic(i)
    Implicit none
    Integer, intent(in) :: i
    if (state < 0) then
       if (.not. up_on()) return
    endif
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

!> @brief start exclusive slot timer i (pauses the enclosing one)
  Subroutine st_tic(i)
    Implicit none
    Integer, intent(in) :: i
    Real (Kind=Kind(0.d0)) :: t
    if (state < 0) then
       if (.not. up_on()) return
    endif
    if (state /= 1) return
    if (st_hold /= 0) return
    t = omp_get_wtime()
    if (st_depth > 0) st_sum(st_stack(st_depth)) = st_sum(st_stack(st_depth)) + (t - st_t0(st_stack(st_depth)))
    st_depth = st_depth + 1; st_stack(st_depth) = i; st_t0(i) = t; st_n(i) = st_n(i) + 1
    if (i == ST_TAUM .or. i == ST_TAUP) st_hold = i
  end subroutine st_tic

!> @brief end exclusive slot timer i (device synchronised first), resumes the enclosing one
  Subroutine st_toc(i)
    Implicit none
    Integer, intent(in) :: i
    Real (Kind=Kind(0.d0)) :: t
    if (state /= 1) return
    if (st_hold /= 0 .and. st_hold /= i) return
    if (st_hold == i) st_hold = 0
    call la_device_sync()
    t = omp_get_wtime()
    st_sum(i) = st_sum(i) + (t - st_t0(i))
    st_depth = st_depth - 1
    if (st_depth > 0) st_t0(st_stack(st_depth)) = t
  end subroutine st_toc

!> @brief totals per phase to the info file
  Subroutine up_report()
    Implicit none
    Integer :: i
    Character (len=160) :: line
    if (state /= 1) return
    do i = 1, ST_NT
       if (st_n(i) == 0) cycle
       write(line,'(A,A36,A,F12.4,A,I0,A,F14.1)') 'GPU slot timer: ', st_name(i), ' total s ', st_sum(i), ' calls ', st_n(i), &
            & ' us/call ', 1.d6*st_sum(i)/real(st_n(i),kind(0.d0))
       call info_line(line)
    enddo
    do i = 1, UP_NT
       if (ncall(i) == 0) cycle
       write(line,'(A,A24,A,F12.4,A,I0,A,F14.1)') 'GPU update timer: ', up_name(i), ' total s ', tsum(i), ' calls ', ncall(i), &
            & ' us/call ', 1.d6*tsum(i)/real(ncall(i),kind(0.d0))
       call info_line(line)
    enddo
  end subroutine up_report

end Module gpu_uprof_mod
#endif
