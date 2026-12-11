! #177: Tau_integral (ana_mod) against the brute-force trapezoid over all Ltrot intervals of [0,beta], with
! c(tau) = cosh(beta/2 - tau) (symmetric c(tau) = c(beta-tau)), for odd and even Ltrot.
Program tau_integral_test
  Use ana_mod, only: Tau_integral
  Implicit none
  Integer :: Ltrot, Lt, Lt_eff, nt, nfail, k
  Real (Kind=Kind(0.d0)) :: beta, dtau, brute
  Complex (Kind=Kind(0.d0)), allocatable :: c(:)
  Complex (Kind=Kind(0.d0)) :: r
  Logical :: PH
  nfail = 0
  beta = 4.5d0
  do Ltrot = 2, 9
     Lt = Ltrot + 1
     dtau = beta/dble(Ltrot)
     allocate(c(Lt))
     do nt = 1, Lt
        c(nt) = cmplx(cosh(0.5d0*beta - dble(nt-1)*dtau), 0.d0, kind(0.d0))
     enddo
     brute = 0.d0
     do nt = 1, Lt-1
        brute = brute + 0.5d0*dble(c(nt)+c(nt+1))
     enddo
     do k = 1, 2
        PH = (k == 1)
        if (PH) then
           if (mod(Lt-1,2) == 0) then
              Lt_eff = (Lt-1)/2 + 1
           else
              Lt_eff = Lt/2
           endif
        else
           Lt_eff = Lt
        endif
        r = Tau_integral(c, Lt_eff, PH)
        if (abs(dble(r)-brute) > 1.d-13*brute) then
           nfail = nfail + 1
           write(*,*) 'mismatch Ltrot, PH:', Ltrot, PH, dble(r), brute
        endif
     enddo
     deallocate(c)
  enddo
  ! Ltrot = 3, C0=1, C1=2 (symmetric 1,2,2,1): trapezoid = 1.5+2+1.5 = 5
  Lt = 4
  allocate(c(Lt)); c = [1.d0, 2.d0, 2.d0, 1.d0]
  r = Tau_integral(c, 2, .true.)
  if (abs(dble(r)-5.d0) > 1.d-14) nfail = nfail + 1
  if (nfail /= 0) then
     write(*,*) 'FAIL: 2-tau-integral', nfail
     stop 1
  endif
  write(*,*) 'PASS: 2-tau-integral'
End Program tau_integral_test
