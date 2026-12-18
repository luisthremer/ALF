! compile with
!gfortran -std=f2003 -I ../../Prog/ -I ../../Libraries/Modules/ -L ../../Libraries/Modules/  27-Op-mmultL-m1.F90 ../../Prog/Operator_mod.o ../../Prog/Fields_mod.o ../../Libraries/Modules/modules_90.a -llapack -lblas
!
Program Mmult_m1
!
      Use Operator_mod
      Use Fields_mod
        
      Implicit None
!
   
!
      Complex (Kind=Kind(0.D0)) :: spin
      Complex (Kind=Kind(0.D0)), Dimension (:, :), Allocatable :: VH, &
     & matnew, matold, matref, expo
      Integer :: i, n, j, k, Ndim, opn, nt, n_cop, isign
      Real (Kind=Kind(0.D0)) :: diff, cnd, maxref = 0.D0, maxrt = 0.D0
      Type (Operator) :: Op
      Type  (Fields)  :: nsigma_single
      Character       :: Cop
          
!
! setup some test data
      Ndim = 5
      !
      do  n_cop  =  1,3
         Select case(n_cop)
         case(1)
            cop  ='N'
         case(2)
            cop  ='C'
         case(3)
            cop = 'T'
         end Select
         do opn = 1,5
            Call nsigma_single%make(1,1)
            Do nt = 1,4
               Allocate (VH(opn, Ndim), matold(Ndim, Ndim), matnew(Ndim,  Ndim), matref(Ndim, Ndim), expo(opn, opn))
               Call Op_make (Op, opn)
               !
               Do i = 1, Op%n
                  Op%P (i) = i
                  Do n = 1, Op%n
                     Op%O (i, n) = CMPLX (1.d-1*dble(n+i), 1.d-1*dble(n-i), kind(0.D0))   ! Hermitian, non-zero (#92)
                  End Do
               End Do
               !
               Op%type = nt
               Op%g = 2.D0
               Op%alpha = 0.D0
               Call Op_set (Op)
               !
               Select case(nt)
               case (1) 
                  nsigma_single%f(1,1) = cmplx(real(1,kind=kind(0.d0)), 0.d0, kind(0.d0))
               case (2) 
                  nsigma_single%f(1,1) = cmplx(real(2,kind=kind(0.d0)), 0.d0, kind(0.d0))
               case (3) 
                  nsigma_single%f(1,1) = cmplx(3.14159267d0, 0.d0, kind(0.d0))
               case (4) 
                  nsigma_single%f(1,1) = cmplx(-1.d0, 0.5d0, kind(0.d0))
               end Select
               nsigma_single%local_type(1)   = Op%type
               !
               
               Do i = 1, Ndim
                  Do n = 1, Ndim
                     matnew (i, n) = CMPLX (i, n, kind(0.D0))
                     matold (i, n) = CMPLX (i, n, kind(0.D0))
                  End Do
               End Do
               !
               ! Reference (#92), independent of the eigen-decomposition in Op_set:
               ! Mat(:,P) * op( exp(sign*g*phi*O) ), exp by Taylor series with scaling and squaring.
               cnd = dble(opn)
               Do isign = 1, -1, -2
                  Call Expm_taylor(isign*Op%g*nsigma_single%phi(1,1)*Op%O(1:opn,1:opn), opn, expo)
                  cnd = cnd*maxval(abs(expo))
                  If (cop == 'T') expo = transpose(expo)
                  If (cop == 'C') expo = conjg(transpose(expo))
                  matref = matold
                  Do j = 1, opn
                     matref(:, Op%P(j)) = cmplx(0.d0, 0.d0, kind(0.D0))
                     Do k = 1, opn
                        matref(:, Op%P(j)) = matref(:, Op%P(j)) + matold(:, Op%P(k))*expo(k, j)
                     End Do
                  End Do
                  matnew = matold
                  Call Op_mmultL(Matnew,Op,nsigma_single%f(1,1),cop, 1, isign)
                  diff = maxval(abs(matnew - matref))/maxval(abs(matref))
                  maxref = max(maxref, diff)
                  If (diff > 1D-12) Then
                     Write (*,*) "opn: ", opn, " OP%type", Nt, " Cop ", Cop, " sign ", isign
                     Write (*,*) "ERROR: Op_mmultL differs from the dense exp reference, max diff / max", diff
                     Stop 2
                  End If
               End Do
               !
               ! and the round trip exp(+) exp(-) = 1, to rounding times the condition number of exp(g*phi*O)
               matnew = matold
               Call Op_mmultL(Matnew,Op,nsigma_single%f(1,1),cop, 1, 1)
               Call Op_mmultL(Matnew,Op,nsigma_single%f(1,1),cop, 1,-1)
               diff = maxval(abs(matnew - matold))/maxval(abs(matold))
               maxrt = max(maxrt, diff/cnd)
               If (diff > 1D-13*cnd) Then
                  Write (*,*) "opn: ", opn, " OP%type", Nt, " Cop ", Cop
                  Write (*,*) "ERROR: Op_mmultL(+1) Op_mmultL(-1) is not 1, max diff / max", diff, " condition", cnd
                  Stop 3
               End If
               !
               Deallocate (VH, matnew, matold, matref, expo)
               call Op_clear(Op, opn)
            End Do
            Call nsigma_single%clear() 
         enddo
      enddo
   write (*,*) "largest error against exp reference:", maxref, " tolerance 1e-12"
   write (*,*) "largest round-trip error / condition:", maxrt, " tolerance 1e-13"
   write (*,*) "SUCCESS"
 contains

   ! exp(X) of a small dense matrix: Taylor series of X/2^s, squared s times.
   Subroutine Expm_taylor(X, N, E)
      Integer, Intent(In) :: N
      Complex (Kind=Kind(0.D0)), Intent(In)  :: X(N, N)
      Complex (Kind=Kind(0.D0)), Intent(Out) :: E(N, N)
      Complex (Kind=Kind(0.D0)) :: Y(N, N), T(N, N)
      Real (Kind=Kind(0.D0)) :: nrm
      Integer :: s, m, l
      nrm = maxval(sum(abs(X), dim=1))
      s = 0
      Do while (nrm/2.d0**s > 0.5d0)
         s = s + 1
      End Do
      Y = X/2.d0**s
      E = cmplx(0.d0, 0.d0, kind(0.D0))
      T = cmplx(0.d0, 0.d0, kind(0.D0))
      Do l = 1, N
         E(l, l) = cmplx(1.d0, 0.d0, kind(0.D0))
         T(l, l) = cmplx(1.d0, 0.d0, kind(0.D0))
      End Do
      Do m = 1, 30
         T = matmul(T, Y)/dble(m)
         E = E + T
      End Do
      Do m = 1, s
         E = matmul(E, E)
      End Do
   End Subroutine Expm_taylor
 end Program MMult_m1

