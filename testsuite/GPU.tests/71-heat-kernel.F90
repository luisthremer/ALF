! Device kernel of the heat current correlation (k_heat of gpu_measure_mod, time-displaced scalar step of the slot
! measure) against the host formula Heat_current_tau, on the data of test 70-heat-current: one flavour shared by the two
! spin species and two flavours. The tables are the ones Heat_current_tau records (Predefined_Obs_device).
Program Test_heat_kernel
  Use Heat_current_mod, only: Heat_current_type, Heat_current_setup, Heat_current_clear, Heat_current_tau
  Use Predefined_Obs_device, only: Obs_dev_record_begin, Obs_dev_record_end, Obs_dev_reset, OBS_PLAN_TAU, OBS_STEP_TSCAL, &
       &                           OBS_TSCAL_HEAT, obs_steps, obs_nstep, obs_nterm, obs_te, obs_tc
  Use device_memory_mod, only: ob_te, ob_tc
  Use gpu_measure_mod, only: k_heat
  Implicit None

  Integer, parameter :: L1 = 6, L2 = 4, V = L1*L2
  Type (Heat_current_type) :: Heat_J
  Complex (Kind=Kind(0.d0)) :: T(V,V), G00(V,V,2), GTT(V,V,2), GT0(V,V,2), G0T(V,V,2), Z, Zref, tx, ty
  Integer :: Pairs(2,4*V), x, y, i, nc, nfl
  Real (Kind=Kind(0.d0)) :: W(4*V), U
  Logical :: lk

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
  Do nfl = 1,2
     Zref = Heat_current_tau(Heat_J, GT0(:,:,1:nfl), G0T(:,:,1:nfl), G00(:,:,1:nfl), GTT(:,:,1:nfl))
     Call Obs_dev_reset()
     Call Obs_dev_record_begin(OBS_PLAN_TAU)
     Z  = Heat_current_tau(Heat_J, GT0(:,:,1:nfl), G0T(:,:,1:nfl), G00(:,:,1:nfl), GTT(:,:,1:nfl))
     lk = Obs_dev_record_end()
     If ( .not. lk .or. obs_nstep /= 1 .or. abs(Z) > 0.d0 ) Error Stop 1
     If ( obs_steps(1)%knd /= OBS_STEP_TSCAL .or. obs_steps(1)%sub /= OBS_TSCAL_HEAT .or. obs_steps(1)%n /= Heat_J%N_M &
          & .or. obs_steps(1)%norb /= Heat_J%N_B .or. obs_nterm /= Heat_J%N_M + Heat_J%N_B ) Error Stop 2
     If ( allocated(ob_te) ) Deallocate ( ob_te, ob_tc )
     Allocate ( ob_te(8,obs_nterm), ob_tc(obs_nterm) )
     ob_te = obs_te(:,1:obs_nterm)
     ob_tc = obs_tc(1:obs_nterm)
     Call k_heat(obs_steps(1)%t0, obs_steps(1)%n, obs_steps(1)%norb, V, nfl, GT0(:,:,1:nfl), G0T(:,:,1:nfl), &
          &      G00(:,:,1:nfl), GTT(:,:,1:nfl), Z)
     Call Obs_dev_reset()
     Write(*,*) "N_FL = ", nfl, " kernel ", Z, " host ", Zref
     If ( abs(Z - Zref) > 1.D-11 .or. abs(Zref) < 1.d0 ) Error Stop 3
  Enddo
  Call Heat_current_clear(Heat_J)
  Write(*,*) "heat kernel test PASSED"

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

end Program Test_heat_kernel
