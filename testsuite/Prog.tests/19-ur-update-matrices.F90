Program TESTURUPDATEMATRICES
Use UDV_State_mod
implicit none
interface
SUBROUTINE ur_update_matrices_old(U, D, V, V1, TMP, TMP1, Ndim, NCON)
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
        TYPE(UDV_State) :: udvl 
        COMPLEX(Kind=Kind(0.D0)) :: Z, dnew, beta
        REAL(Kind=Kind(0.D0)) :: err, maxerr(3) = 0.D0
        ! #92 / TA1: tolerance, relative to the largest element
        REAL(Kind=Kind(0.D0)), parameter :: Tol = 1.D-12
        
        do Ndim = 10, 200,10
        CALL udvl%alloc(Ndim)
        udvl%side='r'
        Allocate (Uold(Ndim, Ndim), Vold(Ndim, Ndim))
        ALLocate(TMP(Ndim, Ndim), TMPold(Ndim, Ndim), Dold(Ndim), TMP1(Ndim, Ndim), V1(Ndim, Ndim))
        Uold = 0.D0
        Vold = 0.D0
        do i = 1, Ndim
        do j = 1, Ndim
        TMP(i, j) = 1.D0/(i+j)
        enddo
        Dold(i) = i*i
        Uold(i,i) = 1.D0
        Vold(i,i) = 1.D0
        call udvl%setscale(Dold(i),i)
        enddo
        udvl%U = Uold
        udvl%V = Vold
        TMPold = TMP
        NCON = 1
        Z=cmplx(1.d0,0.d0,kind(0.d0))
        beta=0.d0
        CALL ZGEMM('C', 'C', Ndim, Ndim, Ndim, Z, TMP(1, 1), Ndim, UDVL%U, Ndim, beta, TMP1(1, 1), Ndim)
        UDVL%U=TMP1
        ! reference (#92): the product the decomposition must reproduce, from the input A = U, D and V
        Allocate(Bref(Ndim, Ndim), Bnew(Ndim, Ndim))
        do i = 1, Ndim
        Bnew(:, i) = udvl%U(:, i)*Dold(i)
        enddo
        CALL ZGEMM('N', 'N', Ndim, Ndim, Ndim, Z, Bnew, Ndim, Vold, Ndim, beta, Bref, Ndim)
        CALL UDVL%decompose!(TMP, TMP1, NCON)
        call ur_update_matrices_old(Uold, Dold, Vold, V1, TMPold, TMP1, Ndim, NCON)
        
        ! compare (#92 / TA1; the old element-wise checks at 1e-15 were all commented out)
        ! 1. new U D V reproduces A D V of the input
        do i = 1, Ndim
        call udvl%getscale(dnew, i)
        Bnew(:, i) = udvl%U(:, i)*dnew
        enddo
        CALL ZGEMM('N', 'N', Ndim, Ndim, Ndim, Z, Bnew, Ndim, udvl%V, Ndim, beta, TMP1, Ndim)
        err = maxval(abs(TMP1 - Bref))/maxval(abs(Bref))
        maxerr(1) = max(maxerr(1), err)
        if (err > Tol) then
        write (*,*) "Ndim", Ndim, ": U D V differs from the input product, max diff / max", err
        STOP 2
        endif
        ! 2. new U is unitary
        CALL ZGEMM('C', 'N', Ndim, Ndim, Ndim, Z, udvl%U, Ndim, udvl%U, Ndim, beta, TMP1, Ndim)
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
        call udvl%getscale(dnew, 1)
        maxerr(3) = max(maxerr(3), abs(dnew - Dold(1))/abs(Dold(1)))
        if (abs(dnew - Dold(1)) > Tol*abs(Dold(1))) then
        write (*,*) "Ndim", Ndim, ": largest scale new", dnew, "old", Dold(1)
        STOP 4
        endif
        Deallocate(Bref, Bnew)
        CALL udvl%dealloc
        Deallocate(Vold, Uold, Dold, TMP, TMPold, V1, TMP1)
        enddo
        
write (*,*) "largest errors (UDV product, unitarity, D(1)):", maxerr, " tolerance", Tol
write (*,*) "success"
end Program TESTURUPDATEMATRICES

SUBROUTINE ur_update_matrices_old(U, D, V, V1, TMP, TMP1, Ndim, NCON)
        Use UDV_Wrap_mod
        Implicit None
        INTEGER, intent(in) :: Ndim, NCON
        COMPLEX (Kind=Kind(0.d0)) :: U(Ndim,Ndim), V(Ndim,Ndim), V1(Ndim,Ndim), TMP(Ndim,Ndim),TMP1(Ndim,Ndim)
        COMPLEX (Kind=Kind(0.d0)) :: D(Ndim)
        COMPLEX (Kind=Kind(0.d0)) ::  Z_ONE, beta
        INTEGER :: n

        Z_ONE = cmplx(1.d0, 0.d0, kind(0.D0))
        beta = 0.D0
        CALL ZGEMM('N', 'N', Ndim, Ndim, Ndim, Z_ONE, TMP, Ndim, U(1, 1), Ndim, beta, TMP1, Ndim)
        DO n = 1,NDim
            TMP1(:, n) = TMP1(:, n)*D(n)
        ENDDO
        CALL UDV_WRAP_Pivot(TMP1, U, D , V1,NCON,Ndim,Ndim)
        CALL ZGEMM('N', 'N', Ndim, Ndim, Ndim, Z_ONE, V1, Ndim, V(1, 1), Ndim, beta, TMP1, Ndim)
        V = TMP1
END SUBROUTINE ur_update_matrices_old
