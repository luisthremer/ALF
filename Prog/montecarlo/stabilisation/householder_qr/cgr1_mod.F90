!  Copyright (C) 2016 - 2022 The ALF project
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

module cgr1_mod
  Use linalg_mod, only: la_zgemm, la_ztrsm, la_zscal, la_zgetrf, la_zgetrs, la_zunmqr, la_zlapmr, la_zlapmt
  implicit none
  private
  public :: CGR, CGRP, CGR_work_alloc, CGR_work_dealloc, Cgr_declare_settings, Cgr_apply_settings

  Integer, parameter :: empty = 0, idle = 1, active = 2

  !> @brief Reusable, exclusive host storage for one CGR or CGRP at a time.
  !> @details No G, phase or UDV result lives here. The caller keeps those.
  !> The first two matrices double as packed projector work arrays.
  Type, public :: CGR_workspace
     private
     Integer :: state = empty
     Complex(Kind=Kind(0.d0)), allocatable :: tpup(:,:), rhs(:,:), dup(:), tau(:), work(:)
     Real(Kind=Kind(0.d0)), allocatable :: rwork(:)
     Integer, allocatable :: ipvt(:), visited(:)
     ! STAB1 and STAB2 need a third matrix and a temporary UDV instead of QR scratch.
     Complex(Kind=Kind(0.d0)), allocatable :: tpupm1(:,:), u(:,:), v(:,:)
     Integer :: phase_mode, ph_ncmp
     Logical :: fault_det, scale_warning_message
     Real(Kind=Kind(0.d0)) :: ph_maxdiff
   contains
     procedure :: alloc => CGR_alloc
     procedure :: reset => CGR_reset
     procedure :: complete => CGR_complete
     procedure :: dealloc => CGR_dealloc
  End type CGR_workspace

  ! Temporary entry points for the unmigrated callers of #345.
  Type(CGR_workspace) :: serial_work
  interface CGR
     module procedure CGR_serial, CGR_solve
  end interface
  interface CGRP
     module procedure CGRP_serial, CGRP_solve
  end interface

  ! Source of the determinant phase det(UR^dagger UL) in CGR (default, STAB3 and STABLOG builds; STAB1/STAB2 keep
  ! their own LU, which they also need for G).  Setting cgr_phase of the acceleration file (Cgr_apply_settings; the GPU
  ! path reads the same key): tracked = 0, det(U) of the UDV states (udv_state_mod, det_U: no LU); lu = 1, experimental
  ! (ZGETRF of UR^dagger UL).  2 = both: the tracked phase is used and compared with the LU phase at every CGR, a
  ! difference above PH_ABORT stops the run, count and maximum are printed by CGR_work_dealloc; debug namelist key
  ! cgr_phase_check.  Not set: CGR_PHASE_DEFAULT.
  ! cgr_fault = "det" (debug namelist) flips the sign of the tracked phase (negative control for mode 2).
  ! Default 0 (CG-ALF S1 on the CPU line, one commit: "git revert" of it makes the LU the default again).  Why no LU: the
  ! reflectors of the two QRs fix det(UR) and det(UL) exactly, so the ZGETRF of UR^dagger UL at every CGR computes a
  ! known number; the tracked phase never forms a raw product (no underflow for N > ~2950).
  INTEGER, PARAMETER :: CGR_PHASE_DEFAULT = 0
  REAL (Kind=Kind(0.d0)), PARAMETER :: PH_ABORT = 1.d-8
  INTEGER :: cgr_phase_mode = CGR_PHASE_DEFAULT

  contains

      !> Declares the slot cgr_phase of the acceleration file: how the CGR determinant phase is obtained (tracked
      !> det(U), the default; lu: experimental, the LU of UR^dagger UL). The GPU path reads the same slot.
      SUBROUTINE Cgr_declare_settings()
        Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, ACCEL_STABLE, ACCEL_EXPERIMENTAL
        call Accel_declare_slot('cgr_phase', 'tracked')
        call Accel_declare_variant('cgr_phase', 'tracked', ACCEL_STABLE)
        call Accel_declare_variant('cgr_phase', 'lu', ACCEL_EXPERIMENTAL)
      END SUBROUTINE Cgr_declare_settings

      !> Takes the phase source from the acceleration file (after Accel_check); a run that does not call it keeps
      !> CGR_PHASE_DEFAULT.
      SUBROUTINE Cgr_apply_settings()
        Use accel_config_mod, only: Accel_get_str
        cgr_phase_mode = merge(0, 1, trim(Accel_get_str('cgr_phase')) == 'tracked')
      END SUBROUTINE Cgr_apply_settings

      !> @brief Allocate one workspace for the full execution context.
      !> @details The host QR query depends only on the matrix shape. Projector
      !> calls reuse the same capacity for any particle count up to N.
      subroutine CGR_alloc(ctx, N)
        use, intrinsic :: iso_fortran_env, only: int64
        use Control, only: Control_Is_Finite
        use debug_config_mod, only: Debug_is
        use UDV_State_mod, only: UDV_LAYOUT
        use QDRP_mod, only: QR_PP_VARIANT
        use linalg_mod, only: la_zgeqp3
        class(CGR_workspace), intent(inout) :: ctx
        integer, intent(in) :: N
        integer :: stat, info, lwork
        character(len=256) :: msg
        complex(kind=kind(0.d0)) :: query(1)

        call transition(ctx, empty, active, 'already allocated')
        if (N < 1) call workspace_error('invalid dimension')
        ! Check the byte extent before forming either square matrix or 2*N.
        if (int(N,int64) > huge(0_int64)/N/(storage_size(query)/8)) &
             call workspace_error('overflow in matrix allocation')
        allocate(ctx%tpup(N,N),ctx%rhs(N,N),ctx%ipvt(N),ctx%dup(N),stat=stat,errmsg=msg)
        if (stat /= 0) call workspace_error(msg)
        if (UDV_LAYOUT == 'STAB1' .or. UDV_LAYOUT == 'STAB2') then
           allocate(ctx%tpupm1(N,N),ctx%u(N,N),ctx%v(N,N),stat=stat,errmsg=msg)
           if (stat /= 0) call workspace_error(msg)
        else
           allocate(ctx%tau(N),ctx%visited(N),stat=stat,errmsg=msg)
           if (stat /= 0) call workspace_error(msg)
           if (QR_PP_VARIANT == 0) then
              allocate(ctx%rwork(2*N),stat=stat,errmsg=msg)
              if (stat /= 0) call workspace_error(msg)
              ctx%ipvt = 0
              call la_zgeqp3(N,N,ctx%tpup,N,ctx%ipvt,ctx%tau,query,-1,ctx%rwork,info)
              if (info /= 0) call workspace_error('QR workspace query failed')
              if (.not. Control_Is_Finite(dble(query(1)))) call workspace_error('invalid QR workspace query')
              if (dble(query(1)) > huge(lwork) .or. dble(query(1)) < N+1) call workspace_error('invalid QR workspace size')
              lwork = int(dble(query(1)))
              allocate(ctx%work(lwork),stat=stat,errmsg=msg)
              if (stat /= 0) call workspace_error(msg)
           endif
        endif
        ctx%phase_mode = cgr_phase_mode
        if (Debug_is('cgr_phase_check', '.true.')) ctx%phase_mode = 2
        ctx%fault_det = Debug_is('cgr_fault', 'det')
        ctx%scale_warning_message = .true.
        ctx%ph_ncmp = 0
        ctx%ph_maxdiff = 0.d0
        call ctx%complete()
      end subroutine CGR_alloc

      !> @brief Reserve the scratch for one host operation.
      !> @details Every first writer overwrites its output, except the pivot
      !> and cycle markers, which CGR zeros just before their first readers.
      subroutine CGR_reset(ctx, N)
        class(CGR_workspace), intent(inout) :: ctx
        integer, intent(in) :: N
        call transition(ctx, idle, active, 'reuse before completion')
        if (size(ctx%tpup,1) /= N) call workspace_error('size mismatch')
      end subroutine CGR_reset

      !> @brief Invalidate the operands after their final reader.
      !> @details Host BLAS calls on these unmapped arrays are synchronous.
      !> No caller retains a reference to any of the intermediates.
      subroutine CGR_complete(ctx)
        class(CGR_workspace), intent(inout) :: ctx
        call transition(ctx, active, idle, 'completion without reservation')
      end subroutine CGR_complete

      !> @brief Release an idle workspace and report this context's phase checks.
      !> @details Setup may allocate the same context at a different size afterwards.
      subroutine CGR_dealloc(ctx)
        use, intrinsic :: iso_fortran_env, only: output_unit
        class(CGR_workspace), intent(inout) :: ctx
        call transition(ctx, idle, active, 'release before completion')
        deallocate(ctx%tpup,ctx%rhs,ctx%ipvt,ctx%dup)
        if (allocated(ctx%tpupm1)) deallocate(ctx%tpupm1,ctx%u,ctx%v)
        if (allocated(ctx%tau)) deallocate(ctx%tau,ctx%visited)
        if (allocated(ctx%rwork)) deallocate(ctx%rwork,ctx%work)
        if (ctx%phase_mode == 2) write(output_unit,'(A,I0,A,ES10.3)') &
             & ' CGR phase check (cgr_phase_check): CGR calls compared ', ctx%ph_ncmp, &
             & ', max |phase(tracked) - phase(LU)| ', ctx%ph_maxdiff
        call transition(ctx, active, empty, 'release without reservation')
      end subroutine CGR_dealloc

      subroutine transition(ctx, expected, next, reason)
        class(CGR_workspace), intent(inout) :: ctx
        integer, intent(in) :: expected, next
        character(len=*), intent(in) :: reason
        integer :: previous
        !$omp atomic capture seq_cst
        previous = ctx%state
        ctx%state = next
        !$omp end atomic
        if (previous == expected) return
        if (previous == empty) call workspace_error('stale or unallocated storage')
        call workspace_error(reason)
      end subroutine transition

      subroutine workspace_error(reason)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        character(len=*), intent(in) :: reason
        write(error_unit,'(A)') 'CGR workspace: '//trim(reason)
        call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      end subroutine workspace_error

      !> @brief Allocate the run-wide workspace for unmigrated callers.
      !> @details Temporary adapter until #345 threads the explicit context through the walker.
      subroutine CGR_work_alloc(N)
        integer, intent(in) :: N
        call serial_work%alloc(N)
      end subroutine CGR_work_alloc

      !> @brief Release the temporary run-wide workspace.
      !> @details Paired with CGR_work_alloc until the caller migration.
      subroutine CGR_work_dealloc()
        call serial_work%dealloc()
      end subroutine CGR_work_dealloc

      !> @brief Reconstruct G on the existing serial interface.
      !> @details Only the adapter accesses the run-wide workspace.
      subroutine CGR_serial(phase, nvar, grup, udvr, udvl)
        use UDV_State_mod, only: UDV_State
        class(UDV_State), intent(in) :: udvl, udvr
        complex(kind=kind(0.d0)), contiguous, intent(inout) :: grup(:,:)
        complex(kind=kind(0.d0)), intent(inout) :: phase
        integer, intent(in) :: nvar
        call CGR_solve(phase, nvar, grup, udvr, udvl, serial_work)
      end subroutine CGR_serial

      !> @brief Reconstruct projector G on the existing serial interface.
      !> @details Standalone callers may omit the run-wide allocation.
      subroutine CGRP_serial(phase, grup, udvr, udvl)
        use UDV_State_mod, only: UDV_State
        class(UDV_State), intent(in) :: udvl, udvr
        complex(kind=kind(0.d0)), contiguous, intent(out) :: grup(:,:)
        complex(kind=kind(0.d0)), intent(out) :: phase
        logical :: temporary
        ! Standalone callers such as 23-cgrp do not call Walker_alloc.
        temporary = .not. allocated(serial_work%tpup)
        if (temporary) call serial_work%alloc(udvl%ndim)
        call CGRP_solve(phase, grup, udvr, udvl, serial_work)
        if (temporary) call serial_work%dealloc()
      end subroutine CGRP_serial

      !> Check mode: compares the tracked phase zt with the LU phase zl; stops the run above PH_ABORT or if not finite.
      SUBROUTINE CGR_phase_compare(ctx, zt, zl)
        Use iso_fortran_env, only: error_unit
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Use Control, only: Control_Is_Finite
        type(CGR_workspace), intent(inout) :: ctx
        Complex (Kind=Kind(0.d0)), intent(in) :: zt, zl
        Real (Kind=Kind(0.d0)) :: dif
        dif = abs(zt - zl)
        ctx%ph_ncmp = ctx%ph_ncmp + 1
        if (.not. Control_Is_Finite(dif) .or. dif > PH_ABORT) then   ! bit test: -ffast-math drops NaN comparisons
           write(error_unit,'(A,ES10.3,A,I0)') 'CGR phase check (cgr_phase_check): tracked det phase differs from the LU '// &
                & 'phase by ', dif, ' (limit 1e-8) at comparison ', ctx%ph_ncmp
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
        ctx%ph_maxdiff = max(ctx%ph_maxdiff, dif)
      END SUBROUTINE CGR_phase_compare


#if !(defined(STAB3) || defined(STABLOG))
      !> @brief H2: stops with a message about the scales if the scaled matrix T = DR * (VR VL) * DL (+ RHS) of the default and STAB1/STAB2
      !> stabilisation has overflowed.
      !> @details The scaled matrix overflows once its entries pass the range of a double (Beta of order 30 at U = 8 on a 4x4 lattice: DR ~ 1e89, DL ~ 1e66,
      !> V entries up to 1e60 in between); |T| is Inf already above ~1e154 per component, and the QR then gives a NaN phase. This routine names the scales
      !> and the way out (the LOG build keeps log scales and works on such inputs; STAB3 needs the scales themselves to be finite). Entries with a finite |T|
      !> never stop the run: inputs that do not overflow are unchanged.
      !> The bit test of Control_Is_Finite is used because -ffast-math drops NaN comparisons.
      !> @param[in] T the scaled matrix, DR, DL the scale vectors of udvr and udvl
      SUBROUTINE CGR_check_overflow(T, DR, DL)
        Use iso_fortran_env, only: error_unit
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        Use Control, only: Control_Is_Finite
        Complex (Kind=Kind(0.d0)), intent(in) :: T(:,:), DR(:), DL(:)
        Integer :: i, j
        Real (Kind=Kind(0.d0)) :: xr, xl
        Logical :: ok
        ok = .true.
        Do j = 1, size(T,2)
           Do i = 1, size(T,1)
              If (.not. Control_Is_Finite(abs(T(i,j)))) ok = .false.      ! |T| overflows: Inf / NaN entries, or components above ~1e154
           Enddo
        Enddo
        If (ok) return
        xr = 0.d0; xl = 0.d0
        Do i = 1, size(DR)
           If (Control_Is_Finite(abs(DR(i)))) xr = max(xr, abs(DR(i)))
        Enddo
        Do i = 1, size(DL)
           If (Control_Is_Finite(abs(DL(i)))) xl = max(xl, abs(DL(i)))
        Enddo
        write(error_unit,'(A)') 'CGR: the product of the scales of the right and left UDV states overflows (H2).'
        write(error_unit,'(A,ES10.3,A,ES10.3,A)') '     largest finite scales: right ', xr, ', left ', xl, '  (with the V factors in between the scaled matrix is out of'
        write(error_unit,'(A)') '     range; a scale that is not finite is not counted). The inverse temperature is too large for the default'
        write(error_unit,'(A)') '     stabilisation: configure with LOG (log scales, works on such inputs) or reduce Beta, U or Nwrap.'
        CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      END SUBROUTINE CGR_check_overflow
#endif

!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!>    Computes  GRUP = (1 + UR*DR*VR*VL*DL*UL)^-1
!>    and      PHASE = det(1 + UR*DR*VR*VL*DL*UL) / abs(det(1 + UR*DR*VR*VL*DL*UL)) 
!> @details The workspace is exclusive through the phase check.
!>    NVAR = 1 Big scales are in DL
!>    NVAR = 2 Big scales are in DR
!> Implementation note: we calculate the Phase as:
!> NVAR = 1 : Phase = det(URUP * ULUP)/ |det(URUP * ULUP)| * det(P) * det(R) *det(Q)/ |det(R) det(Q)| 
!> NVAR = 2 : Phase = det(URUP * ULUP)/ |det(URUP * ULUP)| * det(P) * det^*(R) *det^*(Q)/ |det(R) det(Q)| 
!> If STAB3 is selected the following tweak is applied
!> We seperate D as D^+ * D^- where D^+ (D^-) contains the scales larger (smaller) then 1.0
!> Also, we use (DR^+^-1 UR^* UL^* DL^+^-1 + DR^- VR VL DL^- )^-1 = UL^* DL^+^-1 GRUP Dr^+^-1 UR^* .
!
!--------------------------------------------------------------------

      SUBROUTINE CGR_solve(PHASE,NVAR, GRUP, udvr, udvl, ctx)
        Use UDV_State_mod, only: UDV_State

#if (defined(STAB2) || defined(STAB1)) && !defined(STABLOG)
        Use UDV_Wrap_mod, only: UDV_WRAP_Pivot
        Use MyMats, only: CT, DET_C_PHASE, LU_PHASE_SAFE, INV, MMULT
        Use Control, only: Control_Check_Phase
        Use iso_fortran_env, only: error_unit

        Implicit None

        !Arguments.
        CLASS(UDV_State), INTENT(IN) :: udvl, udvr
        COMPLEX(Kind=Kind(0.d0)), Dimension(:,:), Contiguous, Intent(INOUT) :: GRUP
        COMPLEX(Kind=Kind(0.d0)), intent(inout) :: PHASE
        INTEGER, intent(in) :: NVAR
        type(CGR_workspace), intent(inout) :: ctx
 
        !Local
        COMPLEX (Kind=Kind(0.d0)) ::  ZDUP1, ZDDO1, ZDUP2, ZDDO2, Z1, ZUP, ZDO, alpha, beta
        Integer :: I,J, N_size, NCON, info
        Real (Kind=Kind(0.D0)) :: X, Xmax, sv
            
        if( .not. allocated(UDVL%V) ) then
          !call projector cgr
          call CGRP_solve(phase, grup, udvr, udvl, ctx)
          return
        endif
        
        if(udvl%side .ne. "L" .and. udvl%side .ne. "l" ) then
          write(*,*) "calling wrong decompose"
        endif
        if(udvr%side .ne. "R" .and. udvr%side .ne. "r" ) then
          write(*,*) "calling wrong decompose"
        endif
        
        N_size = udvl%Ndim
        NCON = 0
        alpha = 1.D0
        beta = 0.D0
        call ctx%reset(N_size)
        associate(TPUP=>ctx%tpup, TPUP1=>ctx%rhs, TPUPM1=>ctx%tpupm1, IPVT=>ctx%ipvt, &
                  Ulocal=>ctx%u, Dlocal=>ctx%dup, Vlocal=>ctx%v, Scale_warning_message=>ctx%scale_warning_message)
        !Write(6,*) 'In CGR', N_size
        CALL MMULT(Vlocal, udvr%V, udvl%V)
        if ( dble(udvr%D(1)*Vlocal(1,1)*udvl%D(1)) > 0.1*huge(1.0d0) .and. Scale_warning_message) then
           write(error_unit,*) 
           write(error_unit,*) "Warning: Large number encountered; Generation of NaN's is imminent"
           write(error_unit,*) "         Switching to LOG stablilization scheme is likely to help"
           Scale_warning_message = .false.
        endif
        DO J = 1,N_size
            TPUP(:,J) = udvr%D(:)*Vlocal(:,J)*udvl%D(J)
        ENDDO
        Call CGR_check_overflow(TPUP, udvr%D, udvl%D)
        CALL la_zgemm('C', 'N', N_size, N_size, N_size, alpha, udvr%U, N_size, udvl%U, N_size, alpha, TPUP, N_size)
        !>  Syntax 
        !>  ZGEMM(TRANSA,TRANSB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
        !>  C := alpha*op( A )*op( B ) + beta*C
        !>  TPUP =  (URUP)^(dagger) ULUP^(dagger) + TPUP
        IF (NVAR.EQ.1) THEN
           !WRITE(6,*) 'UDV of U + DR * V * DL'
           CALL UDV_WRAP_Pivot(TPUP,Ulocal,Dlocal,Vlocal,NCON,N_size,N_Size)
           !CALL UDV(TPUP,UUP,DUP,VUP,NCON)
!            CALL MMULT(TPUP,Vlocal, udvl%U)
           CALL la_zgemm('N', 'C', N_size, N_size, N_size, alpha, Vlocal, N_size, udvl%U, N_size, beta, TPUP, N_size)
           !Do I = 1,N_size
           !   Write(6,*) DLUP(I)
           !enddo
           ! Only the phase of Z1 is used: underflow-safe products (KNOWN_ISSUES.md); ZDDO1 = raw det, unused
           CALL INV  (TPUP,TPUPM1,ZDDO1,DET_PHASE=ZDUP1)
           CALL MMULT(TPUP1, udvr%U, Ulocal)
           CALL la_zgetrf(N_size, N_size, TPUP1, N_size, IPVT, info)
           !>  TPUP1 = P * L * U   LU-decomposition
           Z1 = ZDUP1
           Do i = 1, N_size
              IF (IPVT(i) .ne. i) THEN
                 Z1 = -Z1
              endif
              Z1 = Z1 * TPUP1(I, I) 
              
           enddo
           Z1 = LU_PHASE_SAFE(Z1, TPUP1, IPVT, N_size, start=ZDUP1)
        ELSE
           !WRITE(6,*) 'UDV of (U + DR * V * DL)^{*}'
           TPUP1 = CT(TPUP)
           CALL UDV_WRAP_Pivot(TPUP1, Ulocal, Dlocal, Vlocal, NCON,N_size,N_size)
           !CALL UDV(TPUP1,UUP,DUP,VUP,NCON)
           CALL la_zgemm('N', 'N', N_size, N_size, N_size, alpha, udvl%U, N_size, Ulocal, N_size, beta, TPUPM1, N_size)
           CALL la_zgemm('N', 'C', N_size, N_size, N_size, alpha, udvr%U, N_size, Vlocal, N_size, beta, TPUP1, N_size)
           CALL la_zgetrf(N_size, N_size, TPUP1, N_size, IPVT, info)
           !>  TPUP1 = P * L * U   LU-decomposition
           ZDUP2 = 1.D0
           do i = 1, N_size
              ZDUP2 = ZDUP2 * TPUP1(I,I)
              IF (IPVT(i) .ne. i) THEN
                 ZDUP2 = -ZDUP2
              endif
           enddo
           ! Only the phases of ZDUP2 and ZDUP1 are used: replaced if the raw products under- or
           ! overflowed (KNOWN_ISSUES.md)
           ZDUP2 = LU_PHASE_SAFE(ZDUP2, TPUP1, IPVT, N_size)
           TPUP = TPUPM1
           ZDUP1 = DET_C_PHASE(TPUP, N_size)! Det destroys its argument
           Z1 = ZDUP2/ZDUP1
        ENDIF
        DO J = 1, N_size
           sv = DBLE(Dlocal(J))
           X = ABS(sv)
           if (J == 1)  Xmax = X
           if ( X  < Xmax ) Xmax = X
           sv = 1.D0/sv
           DO I = 1, N_size
              Ulocal(J, I) = TPUPM1(I, J) * sv
           ENDDO
        ENDDO
        call la_zgetrs('T', N_size, N_size, TPUP1, N_size, IPVT, Ulocal, N_size, info)
        !> Syntax
        !> ZGETRS( TRANS, N, NRHS, A, LDA, IPIV, B, LDB, INFO )
        !> Op(A) * X = B 
        !> On output  B = X
        GRUP = TRANSPOSE(Ulocal)
        PHASE = Z1/ABS(Z1)
        end associate

#else

        USE MyMats, only: DET_C_PHASE, MMULT
        Use Control, only: Control_Check_Phase
        USE QDRP_mod, only: QDRP_factor, QR_PP_VARIANT
#if defined(QR_PREPIVOT)
        USE QDRP_mod, only: QDRP_prepivot, QR_PP_NB
#endif
        Use iso_fortran_env, only: error_unit
        Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
        
        Implicit None
        !Arguments.
!         COMPLEX(Kind=Kind(0.d0)), Dimension(:,:), Intent(IN)   ::  URUP, VRUP, ULUP, VLUP
!         COMPLEX(Kind=Kind(0.d0)), Dimension(:),   Intent(IN)   ::  DLUP, DRUP
        CLASS(UDV_State), INTENT(IN) :: udvl, udvr
        COMPLEX(Kind=Kind(0.d0)), Dimension(:,:), Contiguous, Intent(INOUT) :: GRUP
        COMPLEX(Kind=Kind(0.d0)), Intent(INOUT) :: PHASE
        INTEGER, intent(in) :: NVAR
        type(CGR_workspace), intent(inout) :: ctx
 
        !Local
        COMPLEX (Kind=Kind(0.d0)) ::  alpha, beta, Z
#if (defined(STAB3) || defined(STABLOG))
        COMPLEX (Kind=Kind(0.d0)) ::  DLJ
#endif
        Integer :: I, J, N_size, info, LWORK, next, L
        Real (Kind=Kind(0.D0)) :: X, Xmax, sv
        
        LOGICAL :: FORWRD
        
        if(udvl%side .ne. "L" .and. udvl%side .ne. "l" ) then
          write(*,*) "calling wrong decompose"
        endif
        if(udvr%side .ne. "R" .and. udvr%side .ne. "r" ) then
          write(*,*) "calling wrong decompose"
        endif
            
        if( .not. allocated(UDVL%V) ) then
          !call projector cgr
          call CGRP_solve(phase, grup, udvr, udvl, ctx)
          return
        endif
            
        N_size = udvl%ndim
        alpha = 1.D0
        beta = 0.D0
        call ctx%reset(N_size)
        associate(TPUP=>ctx%tpup, RHS=>ctx%rhs, IPVT=>ctx%ipvt, DUP=>ctx%dup, TAU=>ctx%tau, &
                  VISITED=>ctx%visited, Scale_warning_message=>ctx%scale_warning_message)
        !Write(6,*) 'In CGR', N_size
        ! can be inserted again once we are sure that we may assume that UR and UL stem from householder reflectors
!        CALL ZGEMM('C', 'C', N_size, N_size, N_size, alpha, URUP, N_size, ULUP, N_size, alpha, TPUP, N_size)
        CALL la_zgemm('C', 'N', N_size, N_size, N_size, alpha, udvr%U, N_size, udvl%U, N_size, beta, RHS, N_size)
        
        CALL MMULT(TPUP, udvr%V, udvl%V)
#if !(defined(STAB3) || defined(STABLOG))
        if ( dble(udvr%D(1)*TPUP(1,1)*udvl%D(1) + RHS(1,1)) > 0.1*huge(1.0d0) .and. Scale_warning_message) then
           write(error_unit,*) 
           write(error_unit,*) "Warning: Large number encountered; Generation of NaN's is imminent"
           write(error_unit,*) "         Switching to LOG stablilization scheme is likely to help"
           Scale_warning_message = .false.
        endif
        DO J = 1,N_size
            TPUP(:,J) = udvr%D(:) *TPUP(:,J)*udvl%D(J)
        ENDDO
        TPUP = TPUP + RHS
        Call CGR_check_overflow(TPUP, udvr%D, udvl%D)
#else
#if ! defined(STABLOG)
        !missuse DUP(I) as DR(I) for temporary storage
        !scales in D are assumed to be real and positive
        DO I = 1,N_size
          If( dble(udvr%D(I))<=1.d0 ) then
            DUP(I)=udvr%D(I)
          else
            DUP(I)=1.d0/udvr%D(I)
          endif
        ENDDO
        DO J = 1,N_size
          If( dble(udvl%D(J))<=1.d0) then
            DLJ=udvl%D(J)
            DO I = 1,N_size
              If( dble(udvr%D(I))<=1.d0 ) then
                TPUP(I,J) = RHS(I,J)+udvr%D(I)*udvl%D(J)*TPUP(I,J)
              else
                TPUP(I,J) = DUP(I)*RHS(I,J) + DLJ*TPUP(I,J)
              endif
            ENDDO
          else
            DLJ=1.d0/udvl%D(J)
            DO I = 1,N_size
              If( dble(udvr%D(I))<=1.d0 ) then
                TPUP(I,J) = DLJ*RHS(I,J)+DUP(I)*TPUP(I,J)
              else
                TPUP(I,J) = RHS(I,J)/udvr%D(I)/udvl%D(J)+TPUP(I,J)
              endif
            ENDDO
          endif
        ENDDO
#else
        !missuse DUP(I) as DR(I) for temporary storage
        DO I = 1,N_size
          If( udvr%L(I)<=0.d0 ) then
            DUP(I)=cmplx(exp(udvr%L(I)),0.d0,kind(0.d0))
          else
            DUP(I)=cmplx(exp(-udvr%L(I)),0.d0,kind(0.d0))
          endif
        ENDDO
        DO J = 1,N_size
          If(udvl%L(J)<=0.d0) then
            DLJ=cmplx(exp(udvl%L(J)),0.d0,kind(0.d0))
            DO I = 1,N_size
              If( udvr%L(I)<=0.d0 ) then
                TPUP(I,J) = RHS(I,J)+cmplx(exp(udvr%L(I)+udvl%L(J)),0.d0,kind(0.d0))*TPUP(I,J)
              else
                TPUP(I,J) = DUP(I)*RHS(I,J) + DLJ*TPUP(I,J)
              endif
            ENDDO
          else
            DLJ=cmplx(exp(-udvl%L(J)),0.d0,kind(0.d0))
            DO I = 1,N_size
              If( udvr%L(I)<=0.d0 ) then
                TPUP(I,J) = DLJ*RHS(I,J)+DUP(I)*TPUP(I,J)
              else
                TPUP(I,J) = cmplx(exp(-udvr%L(I)-udvl%L(J)),0.d0,kind(0.d0))*RHS(I,J)+TPUP(I,J)
              endif
            ENDDO
          endif
        ENDDO
#endif
#endif
        ! calculate determinant of UR*UL
        ! as the D's are real and positive, they do not contribute the the phase of det so they can be ignored
        ! Underflow-safe for large N_size, equal to DET_C otherwise (KNOWN_ISSUES.md)
        ! Tracked: conj(det(UR^dagger UL)) = det(UR) conj(det(UL)) from the UDV states (cgr_phase_mode, cgr_phase)
        if (ctx%phase_mode /= 1) then
           if (.not. (udvr%det_ok .and. udvl%det_ok)) then
              write(error_unit,*) "CGR: untracked U in CGR (det_U not set by reset/decompose), cgr_phase = lu uses the LU"
              CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           endif
           Z = udvr%det_U*CONJG(udvl%det_U)
           Z = Z/ABS(Z)
           if (ctx%fault_det) Z = -Z
        endif
        if (ctx%phase_mode /= 0) then
           PHASE = CONJG(DET_C_PHASE(RHS, N_size))
           PHASE = PHASE/ABS(PHASE)
        endif
        if (ctx%phase_mode == 2) call CGR_phase_compare(ctx, Z, PHASE)
        if (ctx%phase_mode /= 1) PHASE = Z
        IPVT = 0
        IF (NVAR .NE. 1) THEN
            ! The phase is the last reader of the old RHS. Both solves overwrite it.
            RHS = CONJG(TRANSPOSE(TPUP))
            TPUP = RHS
        ENDIF
#if defined(QR_PREPIVOT)
        ! Test-only (default off): pre-pivoted QR instead of ZGEQP3, see QDRP_prepivot
        call QDRP_prepivot(N_size, udvl%N_part, TPUP, DUP, ctx%ipvt, ctx%tau, ctx%work, LWORK, QR_PP_VARIANT, QR_PP_NB)
#else
        LWORK = size(ctx%work)
        call QDRP_factor(N_size, udvl%N_part, TPUP, DUP, IPVT, TAU, ctx%work, LWORK, ctx%rwork)
#endif
        ! Calculate the sign of the permutation from the pivoting. Somehow the format used by the QR decomposition of lapack
        ! is different from that of the LU decomposition of lapack
        VISITED = 0
        do i = 1, N_size
            if (VISITED(i) .eq. 0) then
                next = i
                L = 0
                do while (VISITED(next) .eq. 0)
                 L = L + 1
                 VISITED(next) = 1
                 next = IPVT(next)
                enddo
                if(MOD(L, 2) .eq. 0) then
                    PHASE = -PHASE
                endif
            endif
        enddo
        !calculate the determinant of the unitary matrix Q and the upper triangular matrix R
        DO i = 1, N_size
            Z = TAU(i)
            IF(NVAR .EQ. 1) THEN
                PHASE = PHASE * TPUP(i,i)/Abs(TPUP(i,i))
            ELSE
                ! the diagonal should be real, but let's be safe....
                PHASE = PHASE * CONJG(TPUP(i,i))/Abs(TPUP(i,i))
                Z = CONJG(Z) ! conjugate the elementary reflector
            ENDIF
            if (Z .ne. CMPLX(0.D0, 0.D0, Kind=Kind(0.D0))) then
            ! here we calculate the determinant of a single householder reflector: det(1 - tau * v v* ) = 1 - tau * v^* v
            ! In lapack the scalar tau and the vector v are scaled such that |tau|^2 |v|^2 = 2 Re(tau)
            ! The complete determinant det(Q) is the product of all reflectors. See http://www.netlib.org/lapack/lug/node128.html
                X = ABS(Z)
                Z = 1.D0 - 2.D0 * (Z/X) * (DBLE(Z)/X)
                PHASE = PHASE * Z/ABS(Z)
            endif
        enddo
        IF(NVAR .EQ. 1) then
            ! This is supposed to solve the system 
            ! URUP U D V P^dagger ULUP G = 1
            ! initialize the rhs with CT(URUP)
            RHS = conjg(transpose(udvr%U))
#if (defined(STAB3) || defined(STABLOG))
            !scale RHS=R_+^-1*RHS
            do J=1,N_size
#if !defined(STABLOG)
              if( dble(UDVR%D(J)) > 1.d0 ) call la_zscal(N_size,1.d0/UDVR%D(J),RHS(J,1),N_size)
#else
              if( UDVR%L(J) > 0.d0 ) call la_zscal(N_size,cmplx(exp(-UDVR%L(J)),0.d0,kind(0.d0)),RHS(J,1),N_size)
#endif
            enddo
#endif
            ! RHS = U^dagger * RHS
            CALL la_zunmqr('L', 'C', N_size, N_size, N_size, TPUP, N_size, TAU, RHS, N_size, ctx%work, LWORK, INFO)
            !apply inverse of D to RHS from the left
            DO J = 1, N_size
                sv = DBLE(DUP(J))
                X = ABS(sv)
                if (J == 1)  Xmax = X
                if ( X  < Xmax ) Xmax = X
                DO I = 1, N_size
                    RHS(I,J) = RHS(I, J) / DUP(I)
                ENDDO
            ENDDO
            ! We solve the equation
            !  A * G = RHS for G with A = R * P^dagger * ULUP
            ! first we solve R *y = RHS. The solution is afterwards in RHS
            CALL la_ztrsm('L', 'U', 'N', 'N', N_size, N_size, alpha, TPUP, N_size, RHS, N_size)
            ! apply permutation matrix
            FORWRD = .false.
            CALL la_zlapmr(FORWRD, N_size, N_size, RHS, N_size, IPVT)
#if (defined(STAB3) || defined(STABLOG))
            !scale RHS=L_+^-1*RHS
            do J=1,N_size
#if !defined(STABLOG)
              if( dble(UDVL%D(J)) > 1.d0 ) call la_zscal(N_size,1.d0/UDVL%D(J),RHS(J,1),N_size)
#else
              if( UDVL%L(J) > 0.d0 ) call la_zscal(N_size,cmplx(exp(-UDVL%L(J)),0.d0,kind(0.d0)),RHS(J,1),N_size)
#endif
            enddo
#endif
            ! perform multiplication with ULUP and store in GRUP
            CALL la_zgemm('N', 'N', N_size, N_size, N_size, alpha, udvl%U, N_size, RHS, N_size, beta, GRUP, N_size)
        ELSE
            ! This solves the system G * URUP * P * R^dagger * D * U^dagger * ULUP = 1
            
            ! RHS = ULUP * UUP
            RHS = udvl%U !CT(udvl%U)
#if (defined(STAB3) || defined(STABLOG))
            !scale RHS=RHS*L_+^-1
            do J=1,N_size
#if !defined(STABLOG)
              if( dble(UDVL%D(J)) > 1.d0 ) call la_zscal(N_size,1.d0/UDVL%D(J),RHS(:,J),1)
#else
              if( UDVL%L(J) > 0.d0 ) call la_zscal(N_size,cmplx(exp(-UDVL%L(J)),0.d0,kind(0.d0)),RHS(:,J),1)
#endif
            enddo
#endif
            CALL la_zunmqr('R', 'N', N_size, N_size, N_size, TPUP, N_size, TAU, RHS, N_size, ctx%work, LWORK, INFO)
            ! apply D^-1 to RHS from the right
            DO J = 1, N_size
                sv = DBLE(DUP(J))
                X = ABS(sv)
                if (J == 1)  Xmax = X
                if ( X  < Xmax ) Xmax = X
                sv = 1.D0/sv
                DO I = 1, N_size
                    RHS(I, J) = RHS(I, J) * sv
                ENDDO
            ENDDO
        
            ! We solve the equation
            ! G * A = RHS for G with A = URUP * P * R^dagger
            ! first we solve y * R^dagger = RHS
            CALL la_ztrsm('R', 'U', 'C', 'N', N_size, N_size, alpha, TPUP, N_size, RHS, N_size)
            ! apply inverse permutation matrix
            FORWRD = .false.
            CALL la_zlapmt(FORWRD, N_size, N_size, RHS, N_size, IPVT)
#if (defined(STAB3) || defined(STABLOG))
            ! first scale RHS=RHS*R_+^-1
            do J=1,N_size
#if !defined(STABLOG)
              if( dble(UDVR%D(J)) > 1.d0 ) call la_zscal(N_size,1.d0/UDVR%D(J),RHS(:,J),1)
#else
              if( UDVR%L(J) > 0.d0 ) call la_zscal(N_size,cmplx(exp(-UDVR%L(J)),0.d0,kind(0.d0)),RHS(:,J),1)
#endif
            enddo
#endif
            ! perform multiplication with URUP
            CALL la_zgemm('N', 'C', N_size, N_size, N_size, alpha, RHS, N_size, udvr%U, N_size, beta, GRUP, N_size)
        ENDIF
        if (QR_PP_VARIANT /= 0) deallocate(ctx%work)
        end associate
#endif
        ! A NaN phase would make every Metropolis weight NaN without any other symptom
        call Control_Check_Phase(PHASE)

        call ctx%complete()
      END SUBROUTINE CGR_solve
      
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> Computes the Green's function in the projective implementation.
!> @details The scratch is reserved until the last matrix product.
!> @param[inout] ctx Host scratch
!
!> @param[out] PHASE
!> @param[out] GRUP
!> @param[in] udvr
!> @param[in] udvl
!
!--------------------------------------------------------------------
      SUBROUTINE CGRP_solve(phase, GRUP, udvr, udvl, ctx)
        Use UDV_State_mod, only: UDV_State
        CLASS(UDV_State), INTENT(IN) :: udvl, udvr
        COMPLEX (Kind=Kind(0.d0)), Dimension(:,:), Contiguous, Intent(OUT) :: GRUP
        COMPLEX (Kind=Kind(0.d0)), Intent(OUT) :: phase
        type(CGR_workspace), intent(inout) :: ctx
        call ctx%reset(udvl%ndim)
        if (udvl%n_part > udvl%ndim .or. udvl%n_part /= udvr%n_part) call workspace_error('size mismatch in projector')
        ! Sequence association packs the two leading blocks with lda=N_part,
        ! including when successive flavours use different particle counts.
        call CGRP_packed(phase, GRUP, udvr, udvl, ctx%tpup, ctx%rhs, ctx%ipvt)
        call ctx%complete()
      END SUBROUTINE CGRP_solve

      SUBROUTINE CGRP_packed(phase, GRUP, udvr, udvl, sMat, rMat, ipiv)
        Use UDV_State_mod, only: UDV_State
        CLASS(UDV_State), INTENT(IN) :: udvl, udvr
        COMPLEX (Kind=Kind(0.d0)), Dimension(:,:), Contiguous, Intent(OUT) :: GRUP
        COMPLEX (Kind=Kind(0.d0)), Intent(OUT) :: phase

        COMPLEX (Kind=Kind(0.d0)), intent(out) :: sMat(udvl%n_part,udvl%n_part), rMat(udvl%n_part,udvl%ndim)
        INTEGER, intent(out) :: ipiv(udvl%n_part)
        COMPLEX (Kind=Kind(0.d0)) :: alpha, beta
        INTEGER :: Ndim, N_part, info, n

        if((udvl%side .ne. "L") .and. (udvl%side .ne. "l") ) then
          write(*,*) "cgrp: udvl is not of type left"
          write(*,*) "cgrp: actual side is ",udvl%side
        endif
        if((udvr%side .ne. "R") .and. (udvr%side .ne. "r") ) then
          write(*,*) "cgrp: udvr is not of type right"
          write(*,*) "cgrp: actual side is ",udvr%side
        endif

        Ndim = udvl%ndim
        N_part = udvl%n_part
        
        ! Gr = Ur (Ul Ur)^-1 Ul
        ! Phase = 1 + Ur (Ul Ur)^-1 Ul
        ! Ul = udvl%U ^dag
        alpha=1.d0
        beta=0.d0
        call la_zgemm('C','N',N_part,N_part,Ndim,alpha,udvl%U,Ndim,udvr%U,Ndim,beta,sMat,N_part)

        ! ZGETRF computes an LU factorization of a general M-by-N matrix A
        ! using partial pivoting with row interchanges.
        call la_zgetrf(N_part, N_part, sMat, N_part, ipiv, info)
        call phase_from_pivots()
        rMat = conjg(transpose(udvl%U))
        call la_zgetrs('N', N_part, Ndim, sMat, N_part, ipiv, rMat, N_part, info)
        alpha=-1.d0
        call la_zgemm('N','N',Ndim,Ndim,N_part,alpha,udvr%U,Ndim,rMat,N_part,beta,GRUP,Ndim)
        do n=1,Ndim
          GRUP(n,n)=GRUP(n,n)+cmplx(1.d0, 0.d0, kind(0.d0))
        enddo
      contains
        ! With the packed views, inlining this loop in the source changed the
        ! multiply-add contraction in GNU 16 on arm64 (A1 projector phase).
        subroutine phase_from_pivots()
          phase=1.d0
          do n=1,N_part
            if (ipiv(n) /= n) then
              phase = -phase * sMat(n,n)/abs(sMat(n,n))
            else
              phase =  phase * sMat(n,n)/abs(sMat(n,n))
            endif
          enddo
        end subroutine phase_from_pivots
      END SUBROUTINE CGRP_packed
end module cgr1_mod
