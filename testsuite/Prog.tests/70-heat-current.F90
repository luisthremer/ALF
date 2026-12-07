! Test of Heat_current_mod.
!  1. Heat_current_tau and Heat_current_eq for a hopping matrix with complex elements, all four kinds of pairs and
!     arbitrary "Green functions", against reference numbers. The reference comes from the Python formulas of
!     docs/ai/heat_current/heat_wick.py (script gen_test_reference.py), which are checked against exact
!     many-body traces by docs/ai/heat_current/check_wick_ed.py.
!  2. Free fermions on the square lattice, pairs (i+a_1,i), (i+2a_1,i), (i+a_1+a_2,i), (i+a_1-a_2,i): then J is the energy
!     current sum_k e_k v_k n_k and <J(tau) J(0)> = 2 sum_k (e_k v_k)^2 f_k (1-f_k) for every tau.
!  3. Device modes: the Wick terms that Heat_current_eq records (Predefined_Obs_device), summed here on the host, give
!     the host value (one and two flavours).
Program Test_heat_current
  Use Heat_current_mod, only: Heat_current_type, Heat_current_setup, Heat_current_clear, Heat_current_eq, Heat_current_tau
  Use Predefined_Obs_device, only: Obs_dev_record_begin, Obs_dev_record_end, Obs_dev_reset, OBS_PLAN_EQ, OBS_ONE, &
       &                           obs_steps, obs_nstep, obs_te, obs_tc
  Implicit None

  Integer, parameter :: L1 = 6, L2 = 4, V = L1*L2
  Real (Kind=Kind(0.d0)), parameter :: pi = acos(-1.d0)
  Type (Heat_current_type) :: Heat_J
  Complex (Kind=Kind(0.d0)) :: T(V,V), G00(V,V,2), GTT(V,V,2), GT0(V,V,2), G0T(V,V,2), Z, Zref, tx, ty
  Integer :: Pairs(2,4*V), x, y, i, j, nc, nk1, nk2, nt
  Real (Kind=Kind(0.d0)) :: W(4*V), U, beta, tau, k1, k2, ek, vk, fk, X_exact, phase

  Complex (Kind=Kind(0.d0)) :: E(2)
  Integer :: k, nfl, n_fl_test
  Logical :: lk

  ! --- 1. reference numbers ---
  U  = 3.d0
  T  = cmplx(0.d0,0.d0,kind(0.d0))
  nc = 0
  Do x = 0,L1-1
     Do y = 0,L2-1
        i  = idx(x,y)
        tx = -exp(cmplx(0.d0, 0.3d0,kind(0.d0)))*(1.d0 + 0.1d0*y)
        ty = -exp(cmplx(0.d0,-0.2d0,kind(0.d0)))
        T(i,idx(x+1,y)) = T(i,idx(x+1,y)) + tx;  T(idx(x+1,y),i) = T(idx(x+1,y),i) + conjg(tx)
        T(i,idx(x,y+1)) = T(i,idx(x,y+1)) + ty;  T(idx(x,y+1),i) = T(idx(x,y+1),i) + conjg(ty)
        T(i,i) = T(i,i) + 0.05d0*x
        Pairs(1,nc+1) = idx(x+1,y  );  Pairs(2,nc+1) = i;  W(nc+1) = 1.d0
        Pairs(1,nc+2) = idx(x+2,y  );  Pairs(2,nc+2) = i;  W(nc+2) = 2.d0
        Pairs(1,nc+3) = idx(x+1,y+1);  Pairs(2,nc+3) = i;  W(nc+3) = 1.d0
        Pairs(1,nc+4) = idx(x+1,y-1);  Pairs(2,nc+4) = i;  W(nc+4) = 1.d0
        nc = nc + 4
     Enddo
  Enddo
  Call pseudo_green(G00(:,:,1), 1.1d0, 0.7d0 , 0.4d0 , 0.9d0 , 0.5d0)
  Call pseudo_green(GTT(:,:,1), 0.3d0, 1.3d0 , 0.8d0 , 0.2d0 , 0.5d0)
  Call pseudo_green(GT0(:,:,1), 0.6d0, 0.5d0 , 1.2d0 , 0.35d0, 0.3d0)
  Call pseudo_green(G0T(:,:,1), 0.9d0, 0.25d0, 0.15d0, 1.05d0,-0.3d0)
  Call pseudo_green(G00(:,:,2), 0.2d0 , 0.45d0, 1.4d0 , 0.1d0 , 0.5d0)
  Call pseudo_green(GTT(:,:,2), 1.7d0 , 0.15d0, 0.55d0, 0.65d0, 0.5d0)
  Call pseudo_green(GT0(:,:,2), 0.35d0, 0.95d0, 0.25d0, 1.15d0, 0.3d0)
  Call pseudo_green(G0T(:,:,2), 1.25d0, 0.05d0, 0.75d0, 0.3d0 ,-0.3d0)
  Call Heat_current_setup(Heat_J, T, Pairs, W, U)
  If ( Heat_J%N_M /= 192 .or. Heat_J%N_B /= 24 ) then
     Write(*,*) "N_M, N_B: ", Heat_J%N_M, Heat_J%N_B
     Error Stop 1
  endif
  ! the two spin species share the Green functions (N_FL = 1, N_SUN = 2)
  Z    = Heat_current_tau(Heat_J, GT0(:,:,1:1), G0T(:,:,1:1), G00(:,:,1:1), GTT(:,:,1:1))
  Zref = cmplx(4.461917030195910d+01, 2.937560783557042d+00, kind(0.d0))
  If ( abs(Z - Zref) > 1.D-11 ) then
     Write(*,*) "Heat_current_tau: ", Z, Zref
     Error Stop 2
  endif
  Z    = Heat_current_eq(Heat_J, G00(:,:,1:1))
  Zref = cmplx(-1.396666958701861d+00, 3.188328884917304d-01, kind(0.d0))
  If ( abs(Z - Zref) > 1.D-12 ) then
     Write(*,*) "Heat_current_eq: ", Z, Zref
     Error Stop 3
  endif
  ! one flavour per spin species (N_FL = 2, N_SUN = 1)
  Z    = Heat_current_tau(Heat_J, GT0, G0T, G00, GTT)
  Zref = cmplx(4.447216651318261d+01, 2.047595730003572d+00, kind(0.d0))
  If ( abs(Z - Zref) > 1.D-11 ) then
     Write(*,*) "Heat_current_tau, N_FL = 2: ", Z, Zref
     Error Stop 6
  endif
  Z    = Heat_current_eq(Heat_J, G00)
  Zref = cmplx(-6.386929786908313d-01, 1.125076461260234d-01, kind(0.d0))
  If ( abs(Z - Zref) > 1.D-12 ) then
     Write(*,*) "Heat_current_eq, N_FL = 2: ", Z, Zref
     Error Stop 7
  endif

  ! --- 3. recorded Wick terms: sum_k c_k E1_k E2_k with E = GRC(i,j,f) = delta_ij - G(j,i,f) ---
  Do n_fl_test = 1,2
     Call Obs_dev_reset()
     Call Obs_dev_record_begin(OBS_PLAN_EQ)
     Z  = Heat_current_eq(Heat_J, G00(:,:,1:n_fl_test))
     lk = Obs_dev_record_end()
     If ( .not. lk .or. obs_nstep /= 1 .or. abs(Z) > 0.d0 ) Error Stop 8
     Z = cmplx(0.d0,0.d0,kind(0.d0))
     Do k = obs_steps(1)%t0, obs_steps(1)%t1
        Do nfl = 1,2
           E(nfl) = cmplx(1.d0,0.d0,kind(0.d0))
           If ( obs_te(4*nfl,k) == OBS_ONE ) cycle
           E(nfl) = -G00(obs_te(4*nfl-2,k), obs_te(4*nfl-3,k), obs_te(4*nfl-1,k))
           If ( obs_te(4*nfl-2,k) == obs_te(4*nfl-3,k) ) E(nfl) = E(nfl) + 1.d0
        Enddo
        Z = Z + obs_tc(k)*E(1)*E(2)
     Enddo
     Call Obs_dev_reset()
     Zref = Heat_current_eq(Heat_J, G00(:,:,1:n_fl_test))
     If ( abs(Z - Zref) > 1.D-12 .or. abs(Zref) < 0.1d0 ) then
        Write(*,*) "Recorded terms of Heat_current_eq, N_FL = ", n_fl_test, Z, Zref
        Error Stop 9
     endif
  Enddo

  ! --- 2. free fermions, energy current of the square lattice ---
  beta = 2.d0
  T    = cmplx(0.d0,0.d0,kind(0.d0))
  Do x = 0,L1-1
     Do y = 0,L2-1
        i = idx(x,y)
        T(i,idx(x+1,y)) = T(i,idx(x+1,y)) - 1.d0;  T(idx(x+1,y),i) = T(idx(x+1,y),i) - 1.d0
        T(i,idx(x,y+1)) = T(i,idx(x,y+1)) - 1.d0;  T(idx(x,y+1),i) = T(idx(x,y+1),i) - 1.d0
     Enddo
  Enddo
  Call Heat_current_setup(Heat_J, T, Pairs, W, 0.d0)
  X_exact = 0.d0
  Do nk1 = 0,L1-1
     Do nk2 = 0,L2-1
        k1 = 2.d0*pi*nk1/L1;  k2 = 2.d0*pi*nk2/L2
        ek = -2.d0*(cos(k1) + cos(k2));  vk = 2.d0*sin(k1);  fk = 1.d0/(exp(beta*ek) + 1.d0)
        X_exact = X_exact + 2.d0*(ek*vk)**2*fk*(1.d0-fk)
     Enddo
  Enddo
  Do nt = 0,4
     tau = beta*nt/4.d0
     G00 = cmplx(0.d0,0.d0,kind(0.d0));  GT0 = G00;  G0T = G00
     ! flavour 1 only
     Do nk1 = 0,L1-1
        Do nk2 = 0,L2-1
           k1 = 2.d0*pi*nk1/L1;  k2 = 2.d0*pi*nk2/L2
           ek = -2.d0*(cos(k1) + cos(k2));  fk = 1.d0/(exp(beta*ek) + 1.d0)
           Do i = 1,V
              Do j = 1,V
                 phase = k1*(mod(i-1,L1) - mod(j-1,L1)) + k2*((i-1)/L1 - (j-1)/L1)
                 Z = exp(cmplx(0.d0,phase,kind(0.d0)))/V
                 G00(i,j,1) = G00(i,j,1) + Z*(1.d0-fk)                  ! <c_i c^dagger_j>
                 GT0(i,j,1) = GT0(i,j,1) + Z*(1.d0-fk)*exp(-tau*ek)     ! <c_i(tau) c^dagger_j(0)>
                 G0T(i,j,1) = G0T(i,j,1) - Z*fk*exp(tau*ek)             ! -<c^dagger_j(tau) c_i(0)>
              Enddo
           Enddo
        Enddo
     Enddo
     Z = Heat_current_tau(Heat_J, GT0(:,:,1:1), G0T(:,:,1:1), G00(:,:,1:1), G00(:,:,1:1))
     If ( abs(Z - X_exact) > 1.D-10 ) then
        Write(*,*) "Free fermions, tau = ", tau, Z, X_exact
        Error Stop 4
     endif
  Enddo
  If ( abs(Heat_current_eq(Heat_J, G00(:,:,1:1))) > 1.D-12 ) Error Stop 5

  Call Heat_current_clear(Heat_J)
  Write(*,*) "success"

contains

  Integer function idx(x, y)
    Integer, Intent(IN) :: x, y
    idx = modulo(x,L1) + L1*modulo(y,L2) + 1
  end function idx

  Subroutine pseudo_green(G, a, b, c, d, diag)
    Complex (Kind=Kind(0.d0)), Intent(OUT) :: G(V,V)
    Real (Kind=Kind(0.d0)), Intent(IN) :: a, b, c, d, diag
    Integer :: i, j
    Do j = 1,V
       Do i = 1,V
          G(i,j) = cmplx(0.05d0*cos(a*i + b*j), 0.05d0*sin(c*i - d*j), kind(0.d0))
       Enddo
       G(j,j) = G(j,j) + diag
    Enddo
  end Subroutine pseudo_green

end Program Test_heat_current
