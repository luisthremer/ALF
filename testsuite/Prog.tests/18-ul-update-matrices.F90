! compile with
! gfortran -Wall -std=f2003 -I ../../Prog_8/  -I ../../Libraries/Modules/ -L ../../Libraries/Modules/ 18-ul-update-matrices.F90 ../../Prog_8/wrap_helpers.o ../../Prog_8/UDV_WRAP.o ../../Libraries/Modules/modules_90.a ../../../../lapack-3.6.1/liblapack.a -lblas

Program TESTULUPDATEMATRICES
        Use UDV_State_mod
implicit none
interface
SUBROUTINE ul_update_matrices_old(U, D, V, V1, TMP, TMP1, Ndim, NCON)
        Use UDV_Wrap_mod
        Implicit None
        INTEGER, intent(in) :: Ndim, NCON
        COMPLEX (Kind=Kind(0.d0)) :: U(Ndim,Ndim), V(Ndim,Ndim), V1(Ndim,Ndim), TMP(Ndim,Ndim),TMP1(Ndim,Ndim)
        COMPLEX (Kind=Kind(0.d0)) :: D(Ndim)
        end Subroutine
end interface

        COMPLEX(Kind=Kind(0.D0)), Dimension(:,:), allocatable :: V1, TMP, TMP1, Uold, Vold, TMPold, Bref, Bnew
        COMPLEX(Kind=Kind(0.D0)), Dimension(:), allocatable ::  Dold
        INTEGER         :: i, j, Ndim, NCON
        COMPLEX(Kind=Kind(0.D0)) :: Z, dnew, beta
        REAL(Kind=Kind(0.D0)) :: err, maxerr(3) = 0.D0
        ! #92 / TA1: tolerance, relative to the largest element
        REAL(Kind=Kind(0.D0)), parameter :: Tol = 1.D-12
        TYPE(UDV_State) :: UDVL
        
        do Ndim = 5, 200,5
        CALL UDVL%alloc(Ndim)
        udvl%side='l'
        Allocate (Uold(Ndim, Ndim), Vold(Ndim, Ndim))
        ALLocate(TMP(Ndim, Ndim), TMPold(Ndim, Ndim), Dold(Ndim), TMP1(Ndim, Ndim), V1(Ndim, Ndim))
        Uold = 0.D0
        Vold = 0.D0
        do i = 1, Ndim
        do j = 1, Ndim
        TMP(i, j) = 1.D0/(i+j)
        enddo
        Dold(i) = 1.D0!i*i
        Uold(i,i) = 1.D0
        Vold(i,i) = 1.D0
        Vold(1,i) = 1.D0
        Vold(i,1) = 1.D0
        call udvl%setscale(Dold(i),i)
        enddo
        UDVL%U = Uold
        UDVL%V = Vold
        TMPold = TMP
        NCON = 1
        Z=cmplx(1.d0,0.d0,kind(0.d0))
        beta=0.d0
        CALL ZGEMM('C', 'C', Ndim, Ndim, Ndim, Z, TMP(1, 1), Ndim, UDVL%U, Ndim, beta, TMP1(1, 1), Ndim)
        UDVL%U=TMP1
        ! reference (#92): the product the decomposition must reproduce, from the input A = U, D and V
        Allocate(Bref(Ndim, Ndim), Bnew(Ndim, Ndim))
        do i = 1, Ndim
        Bnew(:, i) = UDVL%U(:, i)*Dold(i)
        enddo
        CALL ZGEMM('N', 'C', Ndim, Ndim, Ndim, Z, Bnew, Ndim, Vold, Ndim, beta, Bref, Ndim)
        CALL UDVL%decompose!(TMP, TMP1, NCON)
        call ul_update_matrices_old(Uold, Dold, Vold, V1, TMPold, TMP1, Ndim, NCON)
        
        ! compare (#92 / TA1; the old element-wise checks at 1e-15 were all commented out)
        ! 1. new U D V^dag reproduces A D V^dag of the input
        do i = 1, Ndim
        call UDVL%getscale(dnew, i)
        Bnew(:, i) = UDVL%U(:, i)*dnew
        enddo
        CALL ZGEMM('N', 'C', Ndim, Ndim, Ndim, Z, Bnew, Ndim, UDVL%V, Ndim, beta, TMP1, Ndim)
        err = maxval(abs(TMP1 - Bref))/maxval(abs(Bref))
        maxerr(1) = max(maxerr(1), err)
        if (err > Tol) then
        write (*,*) "Ndim", Ndim, ": U D V^dag differs from the input product, max diff / max", err
        STOP 2
        endif
        ! 2. new U is unitary
        CALL ZGEMM('C', 'N', Ndim, Ndim, Ndim, Z, UDVL%U, Ndim, UDVL%U, Ndim, beta, TMP1, Ndim)
        do i = 1, Ndim
        TMP1(i, i) = TMP1(i, i) - 1.D0
        enddo
        err = maxval(abs(TMP1))
        maxerr(2) = max(maxerr(2), err)
        if (err > Tol) then
        write (*,*) "Ndim", Ndim, ": U is not unitary, max |U^dag U - 1|", err
        STOP 3
        endif
        ! 3. largest scale against the old routine: both pivot the column of largest norm first, so D(1) is its norm
        !    (the old routine pivots once by the initial column norms, the new one by LAPACK's updated norms: the
        !    other scales differ by design)
        call UDVL%getscale(dnew, 1)
        maxerr(3) = max(maxerr(3), abs(dnew - Dold(1))/abs(Dold(1)))
        if (abs(dnew - Dold(1)) > Tol*abs(Dold(1))) then
        write (*,*) "Ndim", Ndim, ": largest scale new", dnew, "old", Dold(1)
        STOP 4
        endif
        Deallocate(Bref, Bnew)
        CALL UDVL%dealloc
        Deallocate(Vold, Uold, Dold, TMP, TMPold, V1, TMP1)
        enddo
        
write (*,*) "largest errors (UDV product, unitarity, D(1)):", maxerr, " tolerance", Tol
write (*,*) "success"
end Program TESTULUPDATEMATRICES

SUBROUTINE ul_update_matrices_old(U, D, V, V1, TMP, TMP1, Ndim, NCON)
        Use UDV_Wrap_mod
        Implicit None
        INTEGER, intent(in) :: Ndim, NCON
        COMPLEX (Kind=Kind(0.d0)) :: U(Ndim,Ndim), V(Ndim,Ndim), V1(Ndim,Ndim), TMP(Ndim,Ndim),TMP1(Ndim,Ndim)
        COMPLEX (Kind=Kind(0.d0)) :: D(Ndim)
        COMPLEX (Kind=Kind(0.d0)) ::  Z_ONE, beta
        INTEGER :: n

        Z_ONE = cmplx(1.d0, 0.d0, kind(0.D0))
        beta = 0.D0
        CALL ZGEMM('C', 'C', Ndim, Ndim, Ndim, Z_ONE, TMP, Ndim, U(1, 1), Ndim, beta, TMP1, Ndim)
        DO n = 1,NDim
            TMP1(:, n) = TMP1(:, n) * D(n)
        ENDDO
        CALL UDV_WRAP_Pivot(TMP1, TMP, D, V1,NCON,Ndim,Ndim)
        CALL ZGEMM('N', 'C', Ndim, Ndim, Ndim, Z_ONE, V(1, 1), Ndim, V1, Ndim, beta, TMP1, Ndim)
        V = TMP1
END SUBROUTINE ul_update_matrices_old
