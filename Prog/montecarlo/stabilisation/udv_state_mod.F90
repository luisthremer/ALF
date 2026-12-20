!  Copyright (C) 2017, 2018 The ALF project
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
!       https://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage https://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.


!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Handles UDV decompositions
!>
!>
!--------------------------------------------------------------------


MODULE UDV_State_mod
  Use linalg_mod, only: la_ztrmm, la_zscal, la_zlacpy, la_zungqr, la_zlaset, la_zlapmr, la_zlapmt
    use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    use iso_fortran_env, only: output_unit, error_unit, int64

    IMPLICIT NONE
    PRIVATE
    PUBLIC :: UDV_State, Householder_det_phase

    !> Storage layout of the UDV states in this build (configure.sh STAB argument, compile time): a stabilisation scheme
    !> names the layouts it supports, the dispatcher (stabilisation_mod) stops the run on a mismatch.
#if defined(STABLOG)
    CHARACTER (len=*), PARAMETER, PUBLIC :: UDV_LAYOUT = 'LOG'
#elif defined(STAB3)
    CHARACTER (len=*), PARAMETER, PUBLIC :: UDV_LAYOUT = 'STAB3'
#elif defined(STAB2)
    CHARACTER (len=*), PARAMETER, PUBLIC :: UDV_LAYOUT = 'STAB2'
#elif defined(STAB1)
    CHARACTER (len=*), PARAMETER, PUBLIC :: UDV_LAYOUT = 'STAB1'
#else
    CHARACTER (len=*), PARAMETER, PUBLIC :: UDV_LAYOUT = 'default'
#endif

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Handles UDV decompositions
!>
!> @details
!> The UDV instance contains the following variables
!> @param Ndim Integer
!> \verbatim
!> The total number of orbitals
!> \endverbatim
!> @param N_part Integer
!> \verbatim
!> For the finite temperature code N_part=Ndim. For the projective code, N_part corresponds to the number of particles per flavor.
!> \endverbatim
!> @param U(Ndim,N\_part) Complex
!> @param D(N\_part) Complex
!> @param V(N\_part,N\_part) Complex
!> @param side Char
!> \verbatim
!>  side = R  for right propagation :   U(tau,0) * P_R = U_R d_r v_r
!>  side = L  for left  propagation :   (P_L * U(Theta,tau) )^{dag} =  U_L d_l {v_l}^{dag}
!>  For the finite temperature code, P_L and _P_R are unit matrices
!>  For the projective code the matrices v_l and v_r are not allocated
!> \endverbatim
!> @param L(N\_part) Real
!> \verbatim
!>  Space for the logscale option D=e^{L}
!> \endverbatim
!> @param det_U Complex, det_ok Logical
!> \verbatim
!>  det_U = det(U)/|det(U)|, tracked by every writer of U (reset: 1; decompose: from the Householder reflectors of
!>  the QR, see Householder_det_phase; assignment and Sendrecv copy it).  det_ok: det_U is valid (square U of
!>  the finite temperature code).  Used by CGR for the determinant phase without an LU (ALF_CGR_LU, cgr1_mod).
!> \endverbatim
!--------------------------------------------------------------------

    TYPE UDV_State
        COMPLEX (Kind=Kind(0.d0)), allocatable :: U(:, :), V(:, :)
#if !defined(STABLOG)
        COMPLEX (Kind=Kind(0.d0)), allocatable :: D(:)
#else
        REAL    (Kind=Kind(0.d0)), allocatable :: L(:)
#endif
        COMPLEX (Kind=Kind(0.d0)) :: det_U = (1.d0, 0.d0)   ! det(U)/|det(U)| (tracked, see above)
        LOGICAL   :: det_ok = .false.                        ! det_U valid
        INTEGER   :: ndim, n_part  ! ndim: number of orbitals per flavor. n_part: number of particles per flavor
        CHARACTER :: side          ! side = R  for right propagation :   B       * P_R = U d v
                                   ! side = L  for lesft propagation :   (P_L B)^{dag} = U d v^{dag}
        CONTAINS
            PROCEDURE :: alloc => alloc_UDV_state
            PROCEDURE :: init => init_UDV_state
            PROCEDURE :: dealloc => dealloc_UDV_state
            PROCEDURE :: reset => reset_UDV_state
            PROCEDURE :: assign => assign_UDV_state
            PROCEDURE :: decompose => decompose_UDV_state
            PROCEDURE :: print => print_UDV_state
            PROCEDURE :: setscale => setscale_UDV_state
            PROCEDURE :: getscale => getscale_UDV_state
            PROCEDURE :: testscale => testscale_UDV_state
            PROCEDURE :: Sendrecv => Sendrecv_UDV_state
            GENERIC :: ASSIGNMENT(=) => assign
    END TYPE UDV_State

    logical, save :: trigger_scale_warning = .true.

CONTAINS
!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function initializes the memory of an object.
!>
!> @param [inout] this class(UDV_state)
!> \verbatim The object to be  allocated \endverbatim
!> @param [in] t Integer
!> \verbatim Number of orbitals \endverbatim
!> @param [in]  t_part optional   Integer
!> \verbatim Number of particles (projective code)  or number of orbitals (finite temperature code).
!>If not present then t_part is set to t \endverbatim
!>
!-------------------------------------------------------------------
     SUBROUTINE alloc_UDV_state(this, t, t_part)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       INTEGER, INTENT(IN) :: t
       INTEGER, INTENT(IN), OPTIONAL :: t_part

       this%ndim = t
       this%det_ok = .false.
       if( present(t_part) ) then
          this%N_part=t_part
          ALLOCATE(this%U(this%ndim, this%N_part))
       else
          this%N_part=t
          ALLOCATE(this%U(this%ndim, this%N_part), this%V(this%N_part, this%N_part))
       endif
#if !defined(STABLOG)
       ALLOCATE(this%D(this%N_part))
#else
       ALLOCATE(this%L(this%N_part))
#endif
     END SUBROUTINE alloc_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function allocates  the memory of an object and initializes
!> the U=P and V=1 and D=1.
!>
!> @param [inout] this  class(UDV_state)
!> @param [in]  t Integer
!> \verbatim Number of orbitals \endverbatim
!> @param [in] side Character
!> @param [in] P(:,:) ,optional,  Complex
!> \verbatim If present sets this%U = P  \endverbatim
!>
!-------------------------------------------------------------------
     SUBROUTINE init_UDV_state(this, t, side, P)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       INTEGER,   INTENT(IN) :: t
       CHARACTER, INTENT(IN) :: side
       COMPLEX(kind=kind(0.d0)), INTENT(IN), OPTIONAL :: P(:,:)

       this%side=side
       if( present(P)) then
          if ( t .ne. size(P,1) ) then
             write(error_unit,*) "Mismatching Ndim between explicitly provided argument and implicitly provided size(P,1)"
             CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          endif
          if ( t < size(P,2) .or. size(P,2) < 0 ) then
             write(error_unit,*) "Illegal number of particles provided as size(P,2) (0 <= N_part <= Ndim)"
             CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          endif
          CALL this%alloc(t,size(P,2))
          CALL this%reset(side,P)
       else
          CALL this%alloc(t)
          CALL this%reset(side)
       endif
     END SUBROUTINE init_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function initializes the scales of an object: this%%D(scale_idx)=scale_val
!>
!> @param [inout] this Class(UDV_State)
!> @param [in]  scale_val, Complex
!> @param [in]  scale_idx, Integer
!>
!-------------------------------------------------------------------
     SUBROUTINE setscale_UDV_state(this, scale_val, scale_idx)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       COMPLEX (Kind=Kind(0.d0)), INTENT(IN) :: scale_val
       INTEGER, INTENT(IN) :: scale_idx

#if !defined(STABLOG)
       this%D(scale_idx)=scale_val
#else
       this%L(scale_idx)=log(dble(scale_val))
#endif
     END SUBROUTINE setscale_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function returns the scales of an object. scale_val=this%D(scale_idx)
!>
!> @param [in] this Class(UDV_state)
!> @param [out]  scale_val, Complex
!> @param [in]  scale_idx, Integer
!-------------------------------------------------------------------
     SUBROUTINE getscale_UDV_state(this, scale_val, scale_idx)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(IN) :: this
       COMPLEX (Kind=Kind(0.d0)), INTENT(out) :: scale_val
       INTEGER, INTENT(IN) :: scale_idx

#if !defined(STABLOG)
       scale_val=this%D(scale_idx)
#else
       scale_val=cmplx(exp(this%L(scale_idx)),0.d0,kind(0.d0))
#endif
     END SUBROUTINE getscale_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function prints a warning message if the scales in D grow too large or too small.
!> A switch to STABLOG is recommended for this scenario which usually solves it and prevents NaN's from getting generated.
!> The warning is only printed once and the test does not apply to the STABLOG option.
!>
!> @param [in] this Class(UDV_state)
!-------------------------------------------------------------------
     SUBROUTINE testscale_UDV_state(this)
       use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
       use Control, only: Control_All_Finite
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(IN) :: this

#if !defined(STABLOG)
       ! Check if any scale is NaN or Inf (bit-pattern test: any(D /= D) is folded away under -ffast-math)
       if ( .not. Control_All_Finite(this%D, size(this%D)) )  then
          !$omp critical(alf_stab_diagnostic)
          write(error_unit,*)
          write(error_unit,*) "Error: At least one scale is NaN or Inf."
          write(error_unit,*) "       Likely cause: extreme parameters (very large interaction, hopping, chemical"
          write(error_unit,*) "       potential or field values, or a very large Beta) overflowed double precision."
          write(error_unit,*) "       Check the input values first; if they are meant, switch to LOG (configure.sh LOG)."
          !$omp end critical(alf_stab_diagnostic)
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       end if 

       ! ATTENTION, the test assumes a (mostly) sorted array D [real and positive numbers]!
       ! Protect the process-wide, one-shot warning only on the rare warning path.
       if (dble(this%D(1)) > 0.1*huge(real(0.0, kind=kind(this%D(1)))) .or. &
            & dble(this%D(this%n_part)) < 10.0*tiny(real(0.0, kind=kind(this%D(1))))) then
          !$omp critical(alf_stab_diagnostic)
          if (trigger_scale_warning) then
             write(error_unit,*)
             if (dble(this%D(1)) > 0.1*huge(real(0.0, kind=kind(this%D(1))))) then
                write(error_unit,*) "Warning: Largest scale is approaching the largest representable value."
             else
                write(error_unit,*) "Warning: Smallest scale is approaching the smallest representable value."
             endif
             write(error_unit,*) "         Consider switching to LOG."
             trigger_scale_warning = .false.
          endif
          !$omp end critical(alf_stab_diagnostic)
       endif
#endif
     END SUBROUTINE testscale_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function deallocates the occupied memory.
!>
!> @param [inout] this Class(UDV_State)
!-------------------------------------------------------------------
     SUBROUTINE dealloc_UDV_state(this)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this

       !V is only allocated in finite temperature version
       IF(ALLOCATED(this%V)) DEALLOCATE(this%V)
       DEALLOCATE(this%U)
#if !defined(STABLOG)
       DEALLOCATE(this%D)
#else
       DEALLOCATE(this%L)
#endif
     END SUBROUTINE dealloc_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function reinitializes the opject to
!> U=P, V=1 and D=1.  If P is not present then U=1.
!>
!> @param [inout] this Class(UDV_state)
!> @param [IN] side Character
!> @param [IN] P(:,:), optional   Complex
!-------------------------------------------------------------------
     SUBROUTINE reset_UDV_state(this, side, P)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       CHARACTER, INTENT(IN) ::side
       COMPLEX (Kind=Kind(0.d0)), OPTIONAL :: P(:,:)
       COMPLEX (Kind=Kind(0.d0)) :: alpha, beta

       alpha = 0.D0
       beta = 1.D0
       this%side=side
       if( present(P) ) then
          if(size(P,1) .ne. this%ndim .or. size(P,2) .ne. this%N_part) then
             CALL this%dealloc
             CALL this%alloc(size(P,1),size(P,2))
          endif
          CALL la_zlacpy('A', this%ndim, this%N_part, P, this%ndim, this%U, this%ndim)
          this%det_ok = .false.
       else
          CALL la_zlaset('A', this%ndim, this%ndim, alpha, beta, this%U, this%ndim)
          CALL la_zlaset('A', this%ndim, this%ndim, alpha, beta, this%V, this%ndim)
          this%det_U = beta
          this%det_ok = .true.
       endif
#if !defined(STABLOG)
       this%D = beta
#else
       this%L = 0.d0
#endif
     END SUBROUTINE reset_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> A helper function to print the state.
!>
!> @param [inout] this Class(UVD_state)
!-------------------------------------------------------------------
     SUBROUTINE print_UDV_state(this)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(IN) :: this
       INTEGER :: i

       WRITE(*,*) "Side = ", this%side
       WRITE(*,*) "NDim = ", this%ndim
       WRITE(*,*) "N_part = ", this%N_part
       DO i = 1, this%ndim
          WRITE(*,*) this%U(i, :)
       ENDDO
       WRITE(*,*) "======================"
       if( ALLOCATED(this%V)) then
          DO i = 1, this%n_part
             WRITE(*,*) this%V(i, :)
          ENDDO
       else
          WRITE(*,*) "V is only stored in finite temperature version"
       endif
       WRITE(*,*) "======================"
#if !defined(STABLOG)
       WRITE(*,*) this%D(:)
#else
       WRITE(*,*) this%L(:)
#endif
     END SUBROUTINE print_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Assign this=src
!>
!> @param [inout] this  Class(UDV_state)
!> @param [in] src Class(UDV_state)
!-------------------------------------------------------------------
#if __INTEL_COMPILER_BUILD_DATE == 20190206 || __INTEL_COMPILER_BUILD_DATE == 20190416 || __INTEL_COMPILER_BUILD_DATE == 20190815
     ! Handle bug in ifort 19.3, 19.4 and 19.5, that breaks ASSIGNMENT(=), IMPURE is an Intel keyword.
     IMPURE ELEMENTAL SUBROUTINE assign_UDV_state(this, src)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       CLASS(UDV_State), INTENT(IN) :: src

       IF(this%ndim .ne. src%ndim .or. this%n_part .ne. src%n_part) call this%dealloc
       this%ndim = src%ndim
       this%n_part = src%n_part
       this%side = src%side
       this%det_U = src%det_U
       this%det_ok = src%det_ok

       IF(.not. ALLOCATED(this%U)) ALLOCATE(this%U(this%ndim, this%n_part))
       IF(.not. ALLOCATED(this%V) .and. ALLOCATED(src%V)) ALLOCATE(this%V(this%n_part, this%n_part))
       ASSOCIATE(ndim => src%ndim)
         CALL la_zlacpy('A', ndim, this%n_part, src%U, ndim, this%U, ndim)
         if (ALLOCATED(src%V)) CALL la_zlacpy('A', this%n_part, this%n_part, src%V, &
              & this%n_part, this%V, this%n_part)
       END ASSOCIATE
#if !defined(STABLOG)
       IF(.not. ALLOCATED(this%D)) ALLOCATE(this%D(this%n_part))
       this%D = src%D
#else
       IF(.not. ALLOCATED(this%L)) ALLOCATE(this%L(this%n_part))
       this%L = src%L
#endif
     END SUBROUTINE assign_UDV_state
#else
     SUBROUTINE assign_UDV_state(this, src)
       IMPLICIT NONE
       CLASS(UDV_State), INTENT(INOUT) :: this
       CLASS(UDV_State), INTENT(IN) :: src

       IF(this%ndim .ne. src%ndim .or. this%n_part .ne. src%n_part) call this%dealloc
       this%ndim = src%ndim
       this%n_part = src%n_part
       this%side = src%side
       this%det_U = src%det_U
       this%det_ok = src%det_ok

       IF(.not. ALLOCATED(this%U)) ALLOCATE(this%U(this%ndim, this%n_part))
       IF(.not. ALLOCATED(this%V) .and. ALLOCATED(src%V)) ALLOCATE(this%V(this%n_part, this%n_part))
       ASSOCIATE(ndim => src%ndim)
         CALL la_zlacpy('A', ndim, this%n_part, src%U, ndim, this%U, ndim)
         if (ALLOCATED(src%V)) CALL la_zlacpy('A', this%n_part, this%n_part, src%V, &
              & this%n_part, this%V, this%n_part)
       END ASSOCIATE
#if !defined(STABLOG)
       IF(.not. ALLOCATED(this%D)) ALLOCATE(this%D(this%n_part))
       this%D = src%D
#else
       IF(.not. ALLOCATED(this%L)) ALLOCATE(this%L(this%n_part))
       this%L = src%L
#endif
     END SUBROUTINE assign_UDV_state
#endif

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> UDV  decomposition based on QR
!>
!> @details
!> @param [inout] UDV Class(UDV_State)
     !> \verbatim
     !>  if UDV%side = r then
     !>  On input  IN  = A * UDV%D * UDV%V  and A is  an arbitrary matrix stored in UDV%U.
     !>                  UDV%D  and  UDV%V stem from previous calls to this routine.
     !>  On outut  IN  = UDV%U * UDV%D * UDV%V
     !>                  Here Det(V) = 1,  D is a real diagonal matrix, and U column orthornormal
     !>
     !>  if UDV%side = l then
     !>  On input  IN  = A * UDV%D * (UDV%V)^{dag}  and A is  an arbitrary matrix stored in UDV%U.
     !>                  UDV%D and  UDV%V stem from previous calls to this routine.
     !>  On outut  IN  = UDV%U * UDV%D * (UDV%V)^{dag}
     !>                  Here Det(V) = 1,  D is a real diagonal matrix, and U column orthornormal
     !> \endverbatim
!>
!-------------------------------------------------------------------
     SUBROUTINE decompose_UDV_state(UDVR)
       Use QDRP_mod, only: Pivot_Phase, QDRP_decompose
       Implicit None
       CLASS(UDV_State), intent(inout) :: UDVR
       COMPLEX (Kind=Kind(0.d0)), allocatable, Dimension(:) :: TAU, WORK
       COMPLEX (Kind=Kind(0.d0)) ::  Z_ONE, beta, phase
       INTEGER :: INFO, i, LWORK, Ndim, N_part
       INTEGER, allocatable, Dimension(:) :: IPVT
#if defined(STABLOG)
       REAL (Kind=Kind(0.d0)), allocatable, Dimension(:) :: tmpnorm
       REAL (Kind=Kind(0.d0)) :: tmpL, DZNRM2
       INTEGER :: J, PVT
       COMPLEX (Kind=Kind(0.d0)), allocatable, Dimension(:) :: D
#else
       LOGICAL :: FORWRD
#endif

       ! QR(TMP * U * D) * V
       Z_ONE = cmplx(1.d0, 0.d0, kind(0.D0))
       Ndim = UDVR%ndim
       N_part = UDVR%n_part
       ALLOCATE(TAU(N_part), IPVT(N_part))
#if !defined(STABLOG)
       ! TMP1 = TMP1 * D
       If( ALLOCATED(UDVR%V) ) then
          DO i = 1,N_part
             UDVR%U(:, i) = UDVR%U(:, i)*UDVR%D(i)
          ENDDO
       endif
#if defined(QR_PREPIVOT)
       ! Test-only (default off): the CPU oracle of the pre-pivoted decomposition of the GPU path (gpu_stab_mod, la_zqrpp):
       ! sort the columns by 2-norm (stable, descending) and factor them unpivoted. IPVT gets ZGEQP3 semantics (column j of
       ! A*P is column IPVT(j) of A), so Pivot_Phase, ZLAPMR/T below are unchanged.
       block
         Use linalg_mod, only: la_dznrm2
         Real(Kind=Kind(0.d0)), allocatable :: pp_nrm(:)
         Complex(Kind=Kind(0.d0)), allocatable :: pp_tmp(:,:)
         Integer, allocatable :: pp_perm(:)
         Integer :: pp_i, pp_j, pp_k
         Allocate(pp_nrm(N_part), pp_tmp(Ndim,N_part), pp_perm(N_part))
         do pp_j = 1, N_part
            pp_nrm(pp_j) = la_dznrm2(Ndim, UDVR%U(1,pp_j), 1)
            pp_perm(pp_j) = pp_j
         enddo
         do pp_i = 2, N_part
            pp_k = pp_perm(pp_i)
            pp_j = pp_i - 1
            do while (pp_j >= 1)
               if (pp_nrm(pp_perm(pp_j)) >= pp_nrm(pp_k)) exit
               pp_perm(pp_j+1) = pp_perm(pp_j)
               pp_j = pp_j - 1
            enddo
            pp_perm(pp_j+1) = pp_k
         enddo
         do pp_j = 1, N_part
            pp_tmp(:,pp_j) = UDVR%U(1:Ndim,pp_perm(pp_j))
         enddo
         UDVR%U(1:Ndim,1:N_part) = pp_tmp
         IPVT = 1   ! all columns fixed: LAPACK pivoting off
         call QDRP_decompose(Ndim, N_part, UDVR%U, UDVR%D, IPVT, TAU, WORK, LWORK)
         IPVT = pp_perm
         Deallocate(pp_nrm, pp_tmp, pp_perm)
       end block
#else
       !use lapack internal pivoting
       IPVT = 0
       call QDRP_decompose(Ndim, N_part, UDVR%U, UDVR%D, IPVT, TAU, WORK, LWORK)
#endif
       Phase=cmplx(1.d0,0.d0,kind(0.d0))
       do i=1,N_part
          Phase=Phase*UDVR%U(i,i)
       enddo
       Call Pivot_Phase(phase,IPVT,N_part)
       if(udvr%side == "L" .or. udvr%side == "l" ) then
          Phase=CONJG(Phase)
       endif
       beta=1/Phase
       If( ALLOCATED(UDVR%V) ) then
          !scale first row of R with 1/phase to set Det(R)=1 [=Det(V)]
          call la_zscal(N_part,beta,UDVR%U,Ndim)
          ! Permute V. Since we multiply with V from the right we have to permute the rows.
          ! A V = A P P^-1 V = Q R P^-1 V
          FORWRD = .true.
          if(udvr%side == "R" .or. udvr%side == "r" ) then
             CALL la_zlapmr(FORWRD, N_part, N_part, UDVR%V, N_part, IPVT) ! lapack 3.3
          else
             CALL la_zlapmt(FORWRD, N_part, N_part, UDVR%V, N_part, IPVT)
          endif
       endif
#else
       !manually perform pivoting (using the logscale if LOG is defined)
       ALLOCATE(tmpnorm(N_part),D(N_part))
       if ( ALLOCATED(UDVR%V) ) then
          Do i=1,N_part
             tmpnorm(i) = log(DZNRM2( Ndim, UDVR%U( 1, I ), 1 ))+UDVR%L(I)
          enddo
       else
          Do i=1,N_part
             tmpnorm(i) = log(DZNRM2( Ndim, UDVR%U( 1, I ), 1 ))
          enddo
       endif
       ! TmpMat=UDVr%V
       ! phase=det_c(tmpmat,ndim)
       ! write(*,*) "Phase in:",phase
       Phase=cmplx(1.d0,0.d0,kind(0.d0))
       do i=1,N_part
          PVT = I
          do j=I+1,N_part
             if( tmpnorm(J)>tmpnorm(PVT) ) PVT=J
          enddo
          IPVT(I)=PVT
          IF( PVT.NE.I ) THEN
             CALL ZSWAP( ndim, UDVR%U( 1, PVT ), 1, UDVR%U( 1, I ), 1 )
             If( ALLOCATED(UDVR%V) ) then
                if(udvr%side == "R" .or. udvr%side == "r" ) then
                   CALL ZSWAP( N_part, UDVR%V( PVT, 1 ), N_part, UDVR%V( I, 1 ), N_part )
                else
                   CALL ZSWAP( N_part, UDVR%V( 1, PVT ), 1, UDVR%V( 1, I ), 1 )
                endif
             endif
             tmpL=UDVR%L(I)
             UDVR%L(I)=UDVR%L(PVT)
             UDVR%L(PVT)=tmpL
             tmpnorm( PVT ) = tmpnorm( I )
             phase=-phase
          END IF
       enddo
       !disable lapack internal pivoting
       IPVT = 1
       call QDRP_decompose(Ndim, N_part, UDVR%U, D, IPVT, TAU, WORK, LWORK)
       do i=1,N_part
          Phase=Phase*UDVR%U(i,i)
       enddo
       if(udvr%side == "L" .or. udvr%side == "l" ) then
          Phase=CONJG(Phase)
       endif
       beta=1/Phase
       If( ALLOCATED(UDVR%V) ) then
          !scale first row of R with 1/phase to set Det(R)=1 [=Det(V)]
          call la_zscal(N_part,beta,UDVR%U,Ndim)
          do i=1,N_part
             do j=i+1,N_part
                UDVR%U(i,j)=UDVR%U(i,j)*cmplx(exp(UDVR%L(j)-UDVR%L(I)),0.d0,kind(0.d0))
             enddo
             UDVR%L(I)=log(dble(D(I))) + UDVR%L(I)
          enddo
       else
          do i=1,N_part
             UDVR%L(I)=log(dble(D(I)))
          enddo
       endif
       DEALLOCATE(D, tmpnorm)
#endif
       If( ALLOCATED(UDVR%V) ) then
          if(UDVR%side == "R" .or. UDVR%side == "r" ) then
             ! V = R * V
             CALL la_ztrmm('L', 'U', 'N', 'N', N_part, N_part, Z_ONE, UDVR%U, Ndim, UDVR%V, N_part)
          else
             ! V = V * R^dagger
             CALL la_ztrmm('R', 'U', 'C', 'N', N_part, N_part, Z_ONE, UDVR%U, Ndim, UDVR%V, N_part)
          endif
       endif
       ! Generate explicitly U in the previously abused storage of U
       CALL la_zungqr(Ndim, N_part, N_part, UDVR%U, Ndim, TAU, WORK, LWORK, INFO)
       ! scale first column of U to correct the scaling in V such that UDV is not changed
       call la_zscal(Ndim,phase,UDVR%U,1)
       ! det(U) = det(H_1 ... H_n) * phase (column 1 scaled by phase): no LU needed for the CGR phase
       UDVR%det_U = Householder_det_phase(TAU, N_part) * phase
       UDVR%det_U = UDVR%det_U/abs(UDVR%det_U)
       UDVR%det_ok = (Ndim == N_part)

       DEALLOCATE(TAU, WORK, IPVT)

     END SUBROUTINE decompose_UDV_state

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function sends the UDV-State to MPI-process of rank dest
!> and replaces the state with the one it receives from MPI-process of rank source
!
!> @param [inout] this The Class(UDV_state)
!> @param [in] dest MPI-rank of process where this will be sent
!> @param [in] sendtag
!> @param [in] source MPI-rank of process from which the new state will be received
!> @param [in] recvtag
!> @param [out] STATUS
!> @param [out] IERR
 !-------------------------------------------------------------------

     SUBROUTINE Sendrecv_UDV_state(this, dest, sendtag, source, recvtag, STATUS, IERR)
       Use comm_mod, only: comm_sendrecv_replace
       Implicit None

       CLASS(UDV_State), INTENT(INOUT) :: this
       INTEGER, intent(in)  :: dest, sendtag, source, recvtag
       Integer, intent(out) :: STATUS(:), IERR      ! kept for the caller (Exchange_Step); the status is not needed
       ! Z9: the MPI count is a default integer, so U and V go in blocks of whole columns of at most
       ! MAX_COUNT elements; one block (as before) for ndim <= 32768. The shapes are those of the arrays
       ! (U is ndim x N_part, V is absent in the projector case).
       Integer, parameter :: MAX_COUNT = 2**30
       STATUS = 0
       IERR = 0
       Call send_columns(this%U)
       if (allocated(this%V)) Call send_columns(this%V)
#if !defined(STABLOG)
       CALL comm_sendrecv_replace(this%D, dest, sendtag, source, recvtag)
#else
       CALL comm_sendrecv_replace(this%L, dest, sendtag, source, recvtag)
#endif
       CALL comm_sendrecv_replace(this%det_U, dest, sendtag, source, recvtag)
       CALL comm_sendrecv_replace(this%det_ok, dest, sendtag, source, recvtag)
     contains
       subroutine send_columns(A)
         Complex (Kind=Kind(0.d0)), intent(inout), contiguous :: A(:,:)
         Integer :: ncols, j1, ncol_now
         ncols = int(max(1_int64, int(MAX_COUNT,int64) / int(max(1,size(A,1)),int64)))
         Do j1 = 1, size(A,2), ncols
            ncol_now = min(ncols, size(A,2) - j1 + 1)
            CALL comm_sendrecv_replace(A(:,j1:j1+ncol_now-1), dest, sendtag, source, recvtag)
         Enddo
       end subroutine send_columns
     END SUBROUTINE Sendrecv_UDV_state

!--------------------------------------------------------------------
!> @brief
!> det(H_1 ... H_n)/|det|, H_i = I - tau_i v_i v_i^H the Householder reflectors of a LAPACK QR (ZGEQRF, ZGEQP3).
!> @details
!> LAPACK scales v_i(i) = 1 and |v_i|^2 = 2 Re(tau_i)/|tau_i|^2, so det H_i = 1 - tau_i |v_i|^2 = -tau_i/conj(tau_i)
!> (1 for tau_i = 0): modulus 1, so the product never under- or overflows (unlike a raw LU product for N > ~2950).
!--------------------------------------------------------------------
     Complex (Kind=Kind(0.d0)) Function Householder_det_phase(TAU, N)
       Implicit None
       Integer, intent(in) :: N
       Complex (Kind=Kind(0.d0)), intent(in) :: TAU(:)
       Complex (Kind=Kind(0.d0)) :: z
       Integer :: i

       Householder_det_phase = cmplx(1.d0, 0.d0, kind(0.d0))
       do i = 1, N
          if (TAU(i) /= cmplx(0.d0, 0.d0, kind(0.d0))) then
             z = TAU(i)/abs(TAU(i))
             Householder_det_phase = -Householder_det_phase*z*z
          endif
       enddo
     end Function Householder_det_phase

   END MODULE UDV_State_mod
