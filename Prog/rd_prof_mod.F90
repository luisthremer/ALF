!--------------------------------------------------------------------
!> @brief
!> RD (production-QCF-pinning-mixedprec): phase timers of the GPU sweep, opt-in with ALFRD_PROF=1.
!> @details
!> rd_mark() waits for the device queue and starts a lap; rd_lap(k) waits again and adds the time since the last
!> mark to bucket k (then marks).  The waits serialise the device, so the total with ALFRD_PROF=1 is a little slower
!> than without; the shares are what counts.  Off (default): every call returns at once, results unchanged.
!> Buckets: 1 hopping wrap of G, 2 local updates (rest of WRAPGRUP/DO), 3 UDV propagation (Nwrap slices),
!> 4 decompose (QR), 5 recompute (CGR, G and phase), 6 observables, 7 mixed-precision conversions.
!--------------------------------------------------------------------
Module rd_prof_mod
  Use iso_fortran_env, only: output_unit
  Use linalg_mod, only: la_device_wait
  Implicit none
  Private
  Public :: rd_prof_on, rd_mark, rd_lap, rd_prof_report, rd_mixed
  Integer, parameter :: NB = 7
  Character (len=10), parameter :: bname(NB) = [Character(len=10) :: 'hopG', 'update', 'udvprop', 'decompose', &
       & 'cgr', 'obs', 'convert']
  Logical, Save :: chk = .false., on = .false.
  Real (Kind=Kind(0.d0)), Save :: t0 = 0.d0, acc(NB) = 0.d0
  Integer, Save :: cnt(NB) = 0
  Integer, Save :: mixed = -1
Contains
  Logical function rd_prof_on()
    Character (len=8) :: s
    if (.not. chk) then
       s = ''
       call get_environment_variable('ALFRD_PROF', s)
       on = (trim(s) == '1')
       chk = .true.
    endif
    rd_prof_on = on
  end function rd_prof_on

  !> ALFRD_MIXED bit mask (default 0 = off): 1 = UDV propagation of the stabilisation interval with complex FP32 storage,
  !> 2 = hopping wraps of G with complex FP32 storage.  Emulated: the FP64 kernels round their output to FP32 (gpu_wrap_mod rd_rnd).
  Integer function rd_mixed()
    Character (len=8) :: s
    Integer :: st
    if (mixed < 0) then
       s = ''
       call get_environment_variable('ALFRD_MIXED', s)
       mixed = 0
       if (len_trim(s) > 0) then
          read(s, *, iostat=st) mixed
          if (st /= 0) mixed = 0
       endif
       if (mixed /= 0) write(output_unit,'(A,I0,A)') 'ALFRD_MIXED=', mixed, &
            & ' (1: UDV propagation FP32 storage, 2: G hopping wraps FP32 storage; emulated by rounding)'
    endif
    rd_mixed = mixed
  end function rd_mixed

  Real (Kind=Kind(0.d0)) function now()
    Integer (Kind=8) :: c, r
    call system_clock(c, r)
    now = dble(c) / dble(r)
  end function now

  Subroutine rd_mark()
    if (.not. rd_prof_on()) return
    call la_device_wait()
    t0 = now()
  end subroutine rd_mark

  Subroutine rd_lap(k)
    Integer, intent(in) :: k
    Real (Kind=Kind(0.d0)) :: t
    if (.not. rd_prof_on()) return
    call la_device_wait()
    t = now()
    acc(k) = acc(k) + (t - t0); cnt(k) = cnt(k) + 1
    t0 = t
  end subroutine rd_lap

  Subroutine rd_prof_report()
    Integer :: k
    Real (Kind=Kind(0.d0)) :: s
    if (.not. rd_prof_on()) return
    s = sum(acc)
    write(output_unit,'(A,F12.3,A)') 'ALFRD_PROF total in buckets ', s, ' s'
    do k = 1, NB
       write(output_unit,'(A,A10,F12.3,A,F6.1,A,I10)') 'ALFRD_PROF ', bname(k), acc(k), ' s ', &
            & 100.d0*acc(k)/max(s,1.d-30), ' %  calls ', cnt(k)
    enddo
  end subroutine rd_prof_report
End Module rd_prof_mod
