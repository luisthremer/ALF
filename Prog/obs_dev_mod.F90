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

!--------------------------------------------------------------------
!> @brief
!> P2.18: description of a model's measurements in a form a device backend can evaluate (compiled in every build).
!>
!> @details
!> A model describes in Alloc_obs what its Obser / ObserT measure, with no GPU code:
!>  * correlations: which predefined correlation (Green, SpinSUN, SpinMz, Den, dimer of a bond table) fills which Obs_eq / Obs_tau
!>    entry (obs_dev_eq, obs_dev_tau, obs_dev_bonds);
!>  * scalars and local observables as a sparse Wick term list: every target (Obs_scal(i)%Obs_vec(m), Obs_local(i)%Obs_Latt(I,1,no))
!>    is  const + sum_k c_k E1_k [E2_k]  with matrix elements E = GRC(i,j,f) = delta_ij - G(j,i,f) or E = GR(i,j,f) = G(i,j,f)
!>    of the equal-time Green function (obs_dev_scal / obs_dev_local, obs_dev_term, obs_dev_const; helpers obs_dev_kin for the
!>    kinetic energy of a hopping matrix, obs_dev_dens for the particle number, obs_dev_copy for sums such as Ener = Kin + Pot);
!>  * obs_dev_done: which parts are complete (the registered parts are everything the model measures from G).
!> Obser starts with  If (obs_dev_obser(GR, Phase, Ntau, Mc_step_weight)) Return  (or runs a remainder that does not read G before
!> returning, e.g. observables of the bosonic fields).  obs_dev_obser is .false. unless a device backend has set the hook (GPU
!> builds, gpu_obs_mod), so the host path of every other build is unchanged.
!> Counting rule of the device measurement: N and Ave_sign of every Obs_scal, of the registered Obs_eq and Obs_local; for the tau
!> part of the registered Obs_tau (at nt = 0).  A remainder counts its own entries.
!--------------------------------------------------------------------
Module obs_dev_mod
  Use Lattices_v3, only: Lattice, Unit_cell
  Use Predefined_Hoppings, only: Hopping_Matrix_type, inquire_hop, Generic_hopping
  Implicit none
  Private
  Public :: obs_dev_begin, obs_dev_eq, obs_dev_tau, obs_dev_bonds, obs_dev_scal, obs_dev_local, obs_dev_term, obs_dev_const, &
       &    obs_dev_kin, obs_dev_dens, obs_dev_copy, obs_dev_done, obs_dev_obser, obs_dev_obsert, obs_dev_hook, obs_dev_hook_t, &
       &    obs_dev_release, obs_dev_recon

  !> correlation kinds (Predefined_Obs routines): SpinMz fills three entries (SpinZ, SpinXY, SpinT)
  !> OD_DIMER and OD_COTUN (time-displaced only) use the bond table of obs_dev_bonds
  Integer, Parameter, Public :: OD_GREEN = 1, OD_SPINSUN = 2, OD_DEN = 3, OD_SPINMZ = 4, OD_DIMER = 5, OD_COTUN = 6
  !> matrix element types of a Wick term: GRC(i,j,f) = delta_ij - G(j,i,f), GR(i,j,f) = G(i,j,f), none (one-body term)
  Integer, Parameter, Public :: OD_GRC = 0, OD_GR = 1, OD_NONE = -1
  !> target arrays
  Integer, Parameter, Public :: OD_T_SCAL = 1, OD_T_LOCAL = 2
  Integer, Parameter :: OD_MAXC = 32

  Abstract Interface
     !> .true. when the backend has measured the registered parts (it decides at every call, e.g. not in a host sweep)
     Logical Function obs_dev_hook_t(GR, Phase, Ntau, Mc_step_weight)
       Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:), Phase
       Integer, intent(in) :: Ntau
       Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
     End Function obs_dev_hook_t
  End Interface
  !> set by a device backend (gpu_obs_mod) when the device measures the registered parts
  Procedure (obs_dev_hook_t), Pointer :: obs_dev_hook => null()

  ! ---- the registry (read by the device backend) ----
  Logical, Public, Save :: od_set = .false.                  !< obs_dev_begin called
  Logical, Public, Save :: od_keep = .false.                 !< tests: the backend keeps the description after copying it
  Logical, Public, Save :: od_eq_done = .false., od_tau_done = .false.   !< the registered parts are complete
  Logical, Public, Save :: od_eq_rest = .false., od_tau_rest = .false.   !< Obser / ObserT run a remainder without G
  Logical, Public, Save :: od_tau_dev = .false.             !< set by the backend only while it calls ObserT for the remainder
  Character (len=200), Public, Save :: od_reason = 'model has no device measurement description (obs_dev_mod)'
  Integer, Public, Save :: od_N = 0, od_Norb = 0, od_Ndim = 0, od_NFL = 0, od_NSUN = 0
  Integer, Allocatable, Public, Save :: od_inv(:,:)          !< Invlist(1:N, 1:Norb)
  Integer, Allocatable, Public, Save :: od_imj(:,:)          !< Latt%imj
  ! correlations: kind and the Obs_eq / Obs_tau indices (three for SpinMz)
  Integer, Public, Save :: od_neq = 0, od_ntau = 0
  Integer, Public, Save :: od_eq_kind(OD_MAXC) = 0, od_eq_obs(3,OD_MAXC) = 0
  Integer, Public, Save :: od_tau_kind(OD_MAXC) = 0, od_tau_obs(3,OD_MAXC) = 0
  ! orbitals of the observable's unit cell (default: all orbitals of the model, in order): od_*_orbs(1:od_*_norb(r), r)
  Integer, Parameter, Public :: OD_MAXO = 64
  Integer, Public, Save :: od_eq_norb(OD_MAXC) = 0, od_eq_orbs(OD_MAXO,OD_MAXC) = 0
  Integer, Public, Save :: od_tau_norb(OD_MAXC) = 0, od_tau_orbs(OD_MAXO,OD_MAXC) = 0
  ! P2.19 (G15): per registration, without the background term Obs_Latt0 (latt0 = .false.) and a real factor on the output
  Logical, Public, Save :: od_eq_l0(OD_MAXC) = .true., od_tau_l0(OD_MAXC) = .true.
  Real (Kind=Kind(0.d0)), Public, Save :: od_eq_sc(OD_MAXC) = 1.d0, od_tau_sc(OD_MAXC) = 1.d0
  ! P2.19 (G15): Calc_Fl reconstruction of flavour od_rc_r from the computed flavour od_rc_c (obs_dev_recon)
  Integer, Parameter, Public :: OD_RC_NONE = 0, OD_RC_COPY = 1, OD_RC_PH = 2
  Integer, Public, Save :: od_rc_mode = OD_RC_NONE, od_rc_r = 0, od_rc_c = 0
  Logical, Public, Save :: od_rc_conj_eq = .false., od_rc_conj_tau = .true.
  Real (Kind=Kind(0.d0)), Allocatable, Public, Save :: od_rc_s(:)       !< site signs s_i of the particle-hole form
  ! bond table of the dimer correlation: od_bond(I, nb, 1:2) = the two Ndim indices of bond nb of unit cell I
  Integer, Allocatable, Public, Save :: od_bond(:,:,:)
  ! Wick terms
  Integer, Public, Save :: od_ntg = 0, od_nt = 0
  Integer, Allocatable, Public, Save :: od_tg_typ(:), od_tg_a(:), od_tg_b(:), od_tg_c(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Public, Save :: od_tg_const(:)
  Integer, Allocatable, Public, Save :: od_t_tg(:), od_t_e(:,:)      !< od_t_e(1:8, k) = i1, j1, f1, y1, i2, j2, f2, y2
  Complex (Kind=Kind(0.d0)), Allocatable, Public, Save :: od_t_c(:)

Contains

!--------------------------------------------------------------------
!> @brief Starts the description (drops a previous one).
!> @details List(I1,:) of the Predefined_Obs routines must be the inverse of Invlist (Ndim = N*Norb); otherwise od_reason is set
!> and nothing will be measured on the device.
!> @param[in] Latt lattice, Latt_unit unit cell, Invlist (I, no) -> Ndim index, Ndim, N_FL, N_SUN of the model
!--------------------------------------------------------------------
  Subroutine obs_dev_begin(Latt, Latt_unit, Invlist, Ndim, N_FL, N_SUN)
    Implicit none
    Type (Lattice), intent(in) :: Latt
    Type (Unit_cell), intent(in) :: Latt_unit
    Integer, intent(in) :: Invlist(:,:), Ndim, N_FL, N_SUN
    Integer :: I, no
    Logical, Allocatable :: seen(:)
    Character (len=16) :: sv
    call od_free()
    ! the description is only kept where a device backend can use it: GPU builds without ALF_GPU_DISABLE=1 (the CPU path
    ! does not pay for the term lists)
#ifdef ALF_GPU
    sv = ''
    call get_environment_variable('ALF_GPU_DISABLE', sv)
    if (trim(sv) == '1') return
#else
    sv = ''
    return
#endif
    od_set = .true.
    od_N = Latt%N; od_Norb = Latt_unit%Norb; od_Ndim = Ndim; od_NFL = N_FL; od_NSUN = N_SUN
    od_reason = 'Ndim /= N*Norb or Invlist is not a bijection'
    if (Ndim /= od_N*od_Norb .or. size(Invlist,1) < od_N .or. size(Invlist,2) < od_Norb) then
       od_set = .false.; return
    endif
    allocate(od_inv(od_N,od_Norb), od_imj(od_N,od_N), seen(Ndim))
    od_inv = Invlist(1:od_N,1:od_Norb)
    seen = .false.
    do no = 1, od_Norb
       do I = 1, od_N
          if (od_inv(I,no) < 1 .or. od_inv(I,no) > Ndim) then
             od_set = .false.; return
          endif
          if (seen(od_inv(I,no))) then
             od_set = .false.; return
          endif
          seen(od_inv(I,no)) = .true.
       enddo
    enddo
    od_imj = Latt%imj(1:od_N,1:od_N)
    od_reason = 'description incomplete (obs_dev_done not called)'
  End Subroutine obs_dev_begin

!> @brief Obs_eq(k1) (and k2, k3 for SpinMz: SpinZ, SpinXY, SpinT) is the predefined equal-time correlation of this kind.
!> @param[in] orbs optional: the observable's unit cell is these orbitals of the model (List of the Predefined_Obs call restricted
!> to them, e.g. the c orbitals of the Kondo model); default all orbitals.  Not used by the bond kinds.
  Subroutine obs_dev_eq(ckind, k1, k2, k3, orbs, latt0, factor)
    Implicit none
    Integer, intent(in) :: ckind, k1
    Integer, intent(in), optional :: k2, k3, orbs(:)
    Logical, intent(in), optional :: latt0          !< .false.: no background term (Obs_Latt0) is accumulated
    Real (Kind=Kind(0.d0)), intent(in), optional :: factor   !< factor on the output (default 1)
    if (.not. od_set) return
    if (od_neq == OD_MAXC) then
       od_set = .false.; od_reason = 'more than OD_MAXC equal-time correlations'; return
    endif
    od_neq = od_neq + 1
    od_eq_kind(od_neq) = ckind; od_eq_obs(:,od_neq) = 0; od_eq_obs(1,od_neq) = k1
    if (present(k2)) od_eq_obs(2,od_neq) = k2
    if (present(k3)) od_eq_obs(3,od_neq) = k3
    call set_orbs(od_eq_norb(od_neq), od_eq_orbs(:,od_neq), orbs)
    od_eq_l0(od_neq) = .true.; od_eq_sc(od_neq) = 1.d0
    if (present(latt0)) od_eq_l0(od_neq) = latt0
    if (present(factor)) od_eq_sc(od_neq) = factor
  End Subroutine obs_dev_eq

!> @brief Obs_tau(k1) (k2, k3 for SpinMz) is the predefined time-displaced correlation of this kind (orbs: as obs_dev_eq).
  Subroutine obs_dev_tau(ckind, k1, k2, k3, orbs, latt0, factor)
    Implicit none
    Integer, intent(in) :: ckind, k1
    Integer, intent(in), optional :: k2, k3, orbs(:)
    Logical, intent(in), optional :: latt0          !< .false.: no background term (Obs_Latt0) is accumulated
    Real (Kind=Kind(0.d0)), intent(in), optional :: factor   !< factor on the output (default 1)
    if (.not. od_set) return
    if (od_ntau == OD_MAXC) then
       od_set = .false.; od_reason = 'more than OD_MAXC time-displaced correlations'; return
    endif
    od_ntau = od_ntau + 1
    od_tau_kind(od_ntau) = ckind; od_tau_obs(:,od_ntau) = 0; od_tau_obs(1,od_ntau) = k1
    if (present(k2)) od_tau_obs(2,od_ntau) = k2
    if (present(k3)) od_tau_obs(3,od_ntau) = k3
    call set_orbs(od_tau_norb(od_ntau), od_tau_orbs(:,od_ntau), orbs)
    od_tau_l0(od_ntau) = .true.; od_tau_sc(od_ntau) = 1.d0
    if (present(latt0)) od_tau_l0(od_ntau) = latt0
    if (present(factor)) od_tau_sc(od_ntau) = factor
  End Subroutine obs_dev_tau

  Subroutine set_orbs(norb, list, orbs)
    Implicit none
    Integer, intent(out) :: norb, list(:)
    Integer, intent(in), optional :: orbs(:)
    Integer :: no
    list = 0
    if (present(orbs)) then
       norb = min(size(orbs), OD_MAXO); list(1:norb) = orbs(1:norb)
    else
       norb = min(od_Norb, OD_MAXO)
       do no = 1, norb
          list(no) = no
       enddo
    endif
    if (any(list(1:norb) < 1) .or. any(list(1:norb) > od_Norb) .or. od_Norb > OD_MAXO) then
       od_set = .false.; od_reason = 'orbital list of a correlation out of range'
    endif
  End Subroutine set_orbs

!> @brief Bond table of OD_DIMER: bond(I, nb, 1:2) are the Ndim indices of the two ends of bond nb of unit cell I
!> (Predefined_Obs_dimer_eq(bond(I,nb,1), bond(I,nb,2), bond(J,nb2,1), bond(J,nb2,2)) into Obs_Latt(imj(I,J),1,nb,nb2)).
  Subroutine obs_dev_bonds(bond)
    Implicit none
    Integer, intent(in) :: bond(:,:,:)
    if (.not. od_set) return
    ! the device kernels take one bond per unit cell and two different ends (the Latt0 term of the dimer assumes i /= m)
    if (size(bond,1) /= od_N .or. size(bond,3) < 2 .or. any(bond(:,:,1:2) < 1) .or. any(bond(:,:,1:2) > od_Ndim) .or. &
         & any(bond(:,:,1) == bond(:,:,2))) then
       od_set = .false.; od_reason = 'bond table out of range or with equal ends'
       return
    endif
    if (allocated(od_bond)) deallocate(od_bond)
    allocate(od_bond(size(bond,1),size(bond,2),2))
    od_bond = bond(:,:,1:2)
  End Subroutine obs_dev_bonds

!> @brief New target Obs_scal(iobs)%Obs_vec(ivec); returns its id for obs_dev_term / obs_dev_const.
  Integer Function obs_dev_scal(iobs, ivec)
    Implicit none
    Integer, intent(in) :: iobs, ivec
    obs_dev_scal = new_target(OD_T_SCAL, iobs, ivec, 0)
  End Function obs_dev_scal

!> @brief New target Obs_local(iobs)%Obs_Latt(I,1,no); returns its id.
  Integer Function obs_dev_local(iobs, I, no)
    Implicit none
    Integer, intent(in) :: iobs, I, no
    obs_dev_local = new_target(OD_T_LOCAL, iobs, I, no)
  End Function obs_dev_local

  Integer Function new_target(typ, a, b, c)
    Implicit none
    Integer, intent(in) :: typ, a, b, c
    Integer, Allocatable :: t1(:), t2(:), t3(:), t4(:)
    Complex (Kind=Kind(0.d0)), Allocatable :: z(:)
    Integer :: n
    new_target = 0
    if (.not. od_set) return
    if (.not. allocated(od_tg_typ)) then
       allocate(od_tg_typ(16), od_tg_a(16), od_tg_b(16), od_tg_c(16), od_tg_const(16))
    elseif (od_ntg == size(od_tg_typ)) then
       n = 2*od_ntg
       allocate(t1(n), t2(n), t3(n), t4(n), z(n))
       t1(1:od_ntg) = od_tg_typ(1:od_ntg); t2(1:od_ntg) = od_tg_a(1:od_ntg); t3(1:od_ntg) = od_tg_b(1:od_ntg)
       t4(1:od_ntg) = od_tg_c(1:od_ntg); z(1:od_ntg) = od_tg_const(1:od_ntg)
       call move_alloc(t1, od_tg_typ); call move_alloc(t2, od_tg_a); call move_alloc(t3, od_tg_b)
       call move_alloc(t4, od_tg_c); call move_alloc(z, od_tg_const)
    endif
    od_ntg = od_ntg + 1
    od_tg_typ(od_ntg) = typ; od_tg_a(od_ntg) = a; od_tg_b(od_ntg) = b; od_tg_c(od_ntg) = c
    od_tg_const(od_ntg) = (0.d0, 0.d0)
    new_target = od_ntg
  End Function new_target

!--------------------------------------------------------------------
!> @brief Adds the term c * E1 [* E2] to target tg.
!> @details E1 = GRC(i1,j1,f1) (y1 = OD_GRC) or GR(i1,j1,f1) (y1 = OD_GR); the optional second factor likewise.  An
!> expectation value of four fermion operators is two such terms (Wick); the model writes them as it writes its host Obser.
!--------------------------------------------------------------------
  Subroutine obs_dev_term(tg, c, i1, j1, f1, y1, i2, j2, f2, y2)
    Implicit none
    Integer, intent(in) :: tg, i1, j1, f1, y1
    Complex (Kind=Kind(0.d0)), intent(in) :: c
    Integer, intent(in), optional :: i2, j2, f2, y2
    Integer, Allocatable :: it(:), ie(:,:)
    Complex (Kind=Kind(0.d0)), Allocatable :: z(:)
    Integer :: n
    if (.not. od_set .or. tg < 1) return
    if (.not. allocated(od_t_tg)) then
       allocate(od_t_tg(1024), od_t_e(8,1024), od_t_c(1024))
    elseif (od_nt == size(od_t_tg)) then
       n = 2*od_nt
       allocate(it(n), ie(8,n), z(n))
       it(1:od_nt) = od_t_tg(1:od_nt); ie(:,1:od_nt) = od_t_e(:,1:od_nt); z(1:od_nt) = od_t_c(1:od_nt)
       call move_alloc(it, od_t_tg); call move_alloc(ie, od_t_e); call move_alloc(z, od_t_c)
    endif
    od_nt = od_nt + 1
    od_t_tg(od_nt) = tg; od_t_c(od_nt) = c
    od_t_e(1:4,od_nt) = (/ i1, j1, f1, y1 /)
    od_t_e(5:8,od_nt) = (/ 1, 1, 1, OD_NONE /)
    if (present(y2)) od_t_e(5:8,od_nt) = (/ i2, j2, f2, y2 /)
  End Subroutine obs_dev_term

!> @brief Adds the constant c to target tg (per measurement).
  Subroutine obs_dev_const(tg, c)
    Implicit none
    Integer, intent(in) :: tg
    Complex (Kind=Kind(0.d0)), intent(in) :: c
    if (.not. od_set .or. tg < 1) return
    od_tg_const(tg) = od_tg_const(tg) + c
  End Subroutine obs_dev_const

!--------------------------------------------------------------------
!> @brief Kinetic energy of the hopping matrix as one-body terms of target tg (Predefined_Hoppings_Compute_Kin times coef).
!> @details Same terms and order as Predefined_Hoppings_Compute_Kin without pinning: mode 1 = T_Loc only, else bonds and T_Loc.
!> Only for a model that calls Predefined_Hoppings_Compute_Kin without the pinning arguments (all stock models); a model with
!> pinned vertices writes its kinetic terms with obs_dev_term.
!--------------------------------------------------------------------
  Subroutine obs_dev_kin(tg, hop, Latt, Latt_unit, coef)
    Implicit none
    Integer, intent(in) :: tg
    Type (Hopping_Matrix_type), allocatable, intent(in) :: hop(:)
    Type (Lattice), intent(in) :: Latt
    Type (Unit_cell), intent(in) :: Latt_unit
    Real (Kind=Kind(0.d0)), intent(in) :: coef
    Integer :: mode, nf, I, J, no_I, Nb, n_1, n_2
    Complex (Kind=Kind(0.d0)) :: Z
    if (.not. od_set .or. tg < 1) return
    mode = inquire_hop(hop)
    if (mode == 0) return
    do nf = 1, size(hop,1)
       do I = 1, od_N
          if (mode /= 1) then
             do Nb = 1, hop(nf)%N_bonds
                no_I = hop(nf)%list(Nb,1)
                n_1 = hop(nf)%list(Nb,3); n_2 = hop(nf)%list(Nb,4)
                J = Latt%nnlist(I,n_1,n_2)
                Z = hop(nf)%T(Nb) * Generic_hopping(I, no_I, n_1, n_2, hop(nf)%list(Nb,2), hop(nf)%N_Phi, hop(nf)%Phi_X, &
                     &                              hop(nf)%Phi_Y, hop(nf)%Bulk, Latt, Latt_unit)
                call obs_dev_term(tg, coef*Z, od_inv(I,no_I), od_inv(J,hop(nf)%list(Nb,2)), nf, OD_GRC)
                call obs_dev_term(tg, coef*conjg(Z), od_inv(J,hop(nf)%list(Nb,2)), od_inv(I,no_I), nf, OD_GRC)
             enddo
          endif
          do no_I = 1, od_Norb
             call obs_dev_term(tg, coef*hop(nf)%T_Loc(no_I), od_inv(I,no_I), od_inv(I,no_I), nf, OD_GRC)
          enddo
       enddo
    enddo
  End Subroutine obs_dev_kin

!> @brief Particle number sum_{f,i} GRC(i,i,f) times coef into target tg.
  Subroutine obs_dev_dens(tg, coef)
    Implicit none
    Integer, intent(in) :: tg
    Real (Kind=Kind(0.d0)), intent(in) :: coef
    Integer :: nf, I
    do nf = 1, od_NFL
       do I = 1, od_Ndim
          call obs_dev_term(tg, cmplx(coef, 0.d0, kind(0.d0)), I, I, nf, OD_GRC)
       enddo
    enddo
  End Subroutine obs_dev_dens

!> @brief Appends the terms and the constant of target tfrom to target tto (sums of scalars, e.g. Ener = Kin + Pot).
  Subroutine obs_dev_copy(tfrom, tto)
    Implicit none
    Integer, intent(in) :: tfrom, tto
    Integer :: k, n, e(8)
    Complex (Kind=Kind(0.d0)) :: c
    if (.not. od_set .or. tfrom < 1 .or. tto < 1) return
    n = od_nt
    do k = 1, n
       if (od_t_tg(k) /= tfrom) cycle
       e = od_t_e(:,k); c = od_t_c(k)          ! copies: obs_dev_term may reallocate the term arrays
       call obs_dev_term(tto, c, e(1), e(2), e(3), e(4), e(5), e(6), e(7), e(8))
    enddo
    od_tg_const(tto) = od_tg_const(tto) + od_tg_const(tfrom)
  End Subroutine obs_dev_copy

!--------------------------------------------------------------------
!> @brief Ends the description.
!> @param[in] eq_done the registered equal-time parts are all Obser measures from G
!> @param[in] tau_done the registered tau parts are all ObserT measures from the Green functions
!> @param[in] eq_rest Obser has a remainder without G after obs_dev_obser (optional, default .false.)
!> @param[in] tau_rest ObserT has a remainder without the Green functions (optional, default .false.)
!> @param[in] reason why a part is not complete (info line)
!--------------------------------------------------------------------
  Subroutine obs_dev_done(eq_done, tau_done, eq_rest, tau_rest, reason)
    Implicit none
    Logical, intent(in) :: eq_done, tau_done
    Logical, intent(in), optional :: eq_rest, tau_rest
    Character (len=*), intent(in), optional :: reason
    if (.not. od_set) return
    od_eq_done = eq_done; od_tau_done = tau_done
    od_eq_rest = .false.; od_tau_rest = .false.
    if (present(eq_rest)) od_eq_rest = eq_rest
    if (present(tau_rest)) od_tau_rest = tau_rest
    od_reason = ''
    if (present(reason)) od_reason = reason
  End Subroutine obs_dev_done

!--------------------------------------------------------------------
!> @brief First line of Obser: .true. when the device has measured the registered parts (the host must not read GR then).
!--------------------------------------------------------------------
  Logical Function obs_dev_obser(GR, Phase, Ntau, Mc_step_weight)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:), Phase
    Integer, intent(in) :: Ntau
    Real (Kind=Kind(0.d0)), intent(in) :: Mc_step_weight
    obs_dev_obser = .false.
    if (associated(obs_dev_hook)) obs_dev_obser = obs_dev_hook(GR, Phase, Ntau, Mc_step_weight)
  End Function obs_dev_obser

!--------------------------------------------------------------------
!> @brief P2.19 (G15): the model's GR_reconstruction / GRT_reconstruction (Calc_Fl) in one of two forms.
!> @details OD_RC_COPY: G_r(i,j) = op(G_c(i,j));  OD_RC_PH: G_r(i,j) = delta_ij - s_i s_j op(G_c(j,i)), op = conjg if conj_eq.
!> Time displaced (GRT_reconstruction): COPY: GT0_r = op'(GT0_c), G0T_r = op'(G0T_c); PH: G0T_r(i,j) = -s_i s_j op'(GT0_c(j,i)),
!> GT0_r(i,j) = -s_i s_j op'(G0T_c(j,i)), op' = conjg if conj_tau.  The model states that its own rule is this one (it checks a
!> pair rule such as a sublattice parity against s_i s_j itself before calling).
!--------------------------------------------------------------------
  Subroutine obs_dev_recon(nf_r, nf_c, mode, conj_eq, conj_tau, s)
    Implicit none
    Integer, intent(in) :: nf_r, nf_c, mode
    Logical, intent(in) :: conj_eq, conj_tau
    Real (Kind=Kind(0.d0)), intent(in), optional :: s(:)
    if (.not. od_set) return
    od_rc_mode = mode; od_rc_r = nf_r; od_rc_c = nf_c; od_rc_conj_eq = conj_eq; od_rc_conj_tau = conj_tau
    if (allocated(od_rc_s)) deallocate(od_rc_s)
    allocate(od_rc_s(od_Ndim)); od_rc_s = 1.d0
    if (present(s)) then
       if (size(s) /= od_Ndim) then
          od_set = .false.; od_reason = 'reconstruction signs: wrong length'; return
       endif
       od_rc_s = s
    endif
  End Subroutine obs_dev_recon

!> @brief First line of ObserT of a model with a tau remainder: .true. when the registered tau parts were measured on the device
!> (the host must not read the Green functions then; only the remainder runs).
  Logical Function obs_dev_obsert()
    Implicit none
    obs_dev_obsert = od_tau_dev
  End Function obs_dev_obsert

!> @brief Frees the term lists and tables after a backend has copied them (the flags stay).
  Subroutine obs_dev_release()
    Implicit none
    od_set = .false.; od_reason = 'description released after the device copy'
    if (allocated(od_inv)) deallocate(od_inv)
    if (allocated(od_imj)) deallocate(od_imj)
    if (allocated(od_bond)) deallocate(od_bond)
    if (allocated(od_tg_typ)) deallocate(od_tg_typ, od_tg_a, od_tg_b, od_tg_c, od_tg_const)
    if (allocated(od_t_tg)) deallocate(od_t_tg, od_t_e, od_t_c)
  End Subroutine obs_dev_release

  Subroutine od_free()
    Implicit none
    od_set = .false.; od_eq_done = .false.; od_tau_done = .false.; od_eq_rest = .false.; od_tau_rest = .false.
    od_neq = 0; od_ntau = 0; od_ntg = 0; od_nt = 0
    od_rc_mode = OD_RC_NONE; od_rc_r = 0; od_rc_c = 0
    if (allocated(od_rc_s)) deallocate(od_rc_s)
    od_reason = 'model has no device measurement description (obs_dev_mod)'
    if (allocated(od_inv)) deallocate(od_inv)
    if (allocated(od_imj)) deallocate(od_imj)
    if (allocated(od_bond)) deallocate(od_bond)
    if (allocated(od_tg_typ)) deallocate(od_tg_typ, od_tg_a, od_tg_b, od_tg_c, od_tg_const)
    if (allocated(od_t_tg)) deallocate(od_t_tg, od_t_e, od_t_c)
  End Subroutine od_free

End Module obs_dev_mod
