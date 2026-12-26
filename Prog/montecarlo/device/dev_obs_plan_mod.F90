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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!> @brief
!> What the measurements of a model consist of, for the device: the recorded calls of the Predefined_Obs helpers, checked,
!> and their tables on the device.
!> @details
!> A model that declares Predefined_Obs_set_helpers_only is called once on dummy Green functions (Plan_make). Its calls
!> become the steps of Predefined_Obs_device. The recording is repeated with other Green functions and other time slices: a
!> formula that reads G outside the helpers, or a sequence that depends on the slice, shows there. Such a plan is not
!> used: the Green functions of the group are then fetched for ham%Obser or ham%ObserT (plan%ok, plan%why).
#ifdef ALF_GPU
Module dev_obs_plan_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use Hamiltonian_main, only: ham, Obs_scal, Obs_local, Obs_eq, Obs_tau, Ndim, N_FL, Ltrot, reconstruction_needed
  Use QMC_runtime_var, only: get_Ltau
  Use Fields_mod, only: Fields
  Use Observables, only: observable_set
  Use Predefined_Obs_device, only: OBS_COTUN, OBS_PARITY, OBS_PLAN_EQ, OBS_PLAN_TAU, OBS_RC_PH, OBS_SPINMZ, OBS_SPINSUN, OBS_STEP_CORR, &
       &                   OBS_STEP_DIMER, OBS_STEP_GRC, OBS_STEP_HOST, OBS_STEP_RECON, OBS_STEP_SCAL, OBS_STEP_TBOND, OBS_STEP_TCORR, &
       &                   OBS_STEP_TRECON, OBS_STEP_VEC, OBS_STEP_WCORR, OBS_STEP_WSUM, OBS_TDIMER, Obs_dev_record_begin, &
       &                   Obs_dev_record_end, Obs_dev_reset, Obs_dev_resolve_channels, obs_helpers_only, obs_imj, obs_nref, obs_nstep, &
       &                   obs_ntarget, obs_nterm, obs_nti, obs_ntx, obs_plan_hi, obs_plan_lo, obs_steps, obs_tc, obs_te, obs_tg, obs_ti, &
       &                   obs_tx
  Use dev_group_mod, only: Dev_map_i, Dev_map_z, Dev_map_d
  Use dev_obs_kernels_mod, only: KO_DIMER, KO_COTUN, KO_CELLS, KR_NONE, KR_COPY, KR_PH
  Implicit none
  Private
  Public :: dev_plan_t, plan, Plan_make, Plan_free

  Integer, parameter :: dp = kind(0.d0)

  Type :: dev_plan_t
     Logical :: ok(2) = .false.                         !< by plan (OBS_PLAN_EQ, OBS_PLAN_TAU): on the device
     Character (len=160) :: why(2) = ' '
     Integer :: cells = 1, nb = 1, nt = 1               !< extents of the accumulators: cells, orbitals or bonds, displacements
     Integer :: na(2) = 0                               !< accumulated correlations
     Integer, allocatable :: kind_(:), slot(:,:)        !< by step: KO_* (0: nothing to do); accumulator of each observable
     Integer, allocatable :: at(:,:)                    !< (observable, plan): its accumulator
     Integer, allocatable :: scal(:), t0(:), t1(:)      !< the scalar steps and their terms
     Integer, allocatable :: jc(:,:), ti(:), te(:,:), tg(:,:)
     Complex (dp), allocatable :: tc(:)
     Real (dp), allocatable :: tx(:)
     ! the correlations of site pairs in one kernel (Ker_obs_pairs), a flavour that is not computed derived in the kernels
     Logical :: fused(2) = .false., derive(2) = .false.
     Integer :: nblk = 1, no(2) = 1, i0(2) = 0, nsun(2) = 1, fc = 1, fr = 1, rule = KR_NONE
     Integer :: ko(6,2) = 0, oo(6,2) = 0                !< step and accumulator of the sums, see Ker_obs_collect
     Integer, allocatable :: ic(:,:), rf(:), rm(:,:)    !< cell I with imj(I,J) = d; source and rule of a flavour, (:,1) none, (:,2) derived
     Real (dp), allocatable :: sg(:)                    !< signs s_i of the rule KR_PH
  End Type dev_plan_t
  Type (dev_plan_t), target :: plan

Contains

  !> @brief Records and checks the measurements of the model, with the fields of any walker.
  Subroutine Plan_make(sigma)
    Type (Fields), intent(in) :: sigma
    Type (observable_set) :: probe
    Complex (dp), allocatable :: G(:,:,:,:)
    Logical :: own(2), fixed(2), rebuilt
    Type (dev_plan_t) :: blank                        ! nvfortran refuses the empty constructor dev_plan_t()
    Integer :: p, last, n
    plan = blank
    If (.not. obs_helpers_only) then
       plan%why = 'the model does not declare that it reads G only through the Predefined_Obs helpers'
       Return
    Endif
    last = merge(OBS_PLAN_TAU, OBS_PLAN_EQ, get_Ltau() == 1 .and. allocated(Obs_tau))
    If (last == OBS_PLAN_EQ) plan%why(OBS_PLAN_TAU) = 'no time-displaced measurement'
    Allocate (G(Ndim,Ndim,N_FL,4))
    Call probe%copy_layout(Obs_scal, Obs_local, Obs_eq, Obs_tau)
    Do p = OBS_PLAN_EQ, last
       Call probe_model(sigma, p, probe, own(p), fixed(p))
    Enddo
    rebuilt = .false.
    If (reconstruction_needed) rebuilt = rebuilds_itself(sigma)
    Call Obs_dev_reset()
    Call probe%reset()
    Do p = OBS_PLAN_EQ, last
       Do n = 1, 4
          Call dense(G(:,:,:,n), n)
       Enddo
       Call record(sigma, p, probe, G, merge(1, 0, p == OBS_PLAN_EQ), .true., plan%ok(p))
       If (.not. plan%ok(p)) plan%why(p) = 'a helper without a device form'
       Call check(p)
       If (plan%ok(p) .and. own(p)) Call refuse(p, 'a formula of the model reads G outside the helpers')
       If (plan%ok(p) .and. .not. fixed(p)) Call refuse(p, 'the sequence of the helpers depends on the time slice')
    Enddo
    If (rebuilt) then
       Do p = OBS_PLAN_EQ, last
          If (plan%ok(p)) Call refuse(p, 'the model reconstructs flavours outside the helpers')
       Enddo
    Endif
    If (any(plan%ok)) then
       Call Obs_dev_resolve_channels(probe)
       Call tables()
    else
       Call Obs_dev_reset()
    Endif
    Call probe%release()
  End Subroutine Plan_make

  Subroutine refuse(p, why)
    Integer, intent(in) :: p
    Character (len=*), intent(in) :: why
    plan%ok(p) = .false.
    plan%why(p) = why
  End Subroutine refuse

  !> A dense matrix without symmetry, another one for every v.
  Subroutine dense(G, v)
    Complex (dp), intent(out) :: G(:,:,:)
    Integer, intent(in) :: v
    Integer :: i, j, f
    Do f = 1, size(G,3)
       Do j = 1, size(G,2)
          Do i = 1, size(G,1)
             G(i,j,f) = cmplx(0.3d0*sin(dble(v*i+3*j+7*f)), 0.2d0*cos(dble(2*i+v*j+5*f)), dp)
          Enddo
       Enddo
    Enddo
  End Subroutine dense

  !> One recording of plan p at time slice (equal time) or displacement t.
  Subroutine record(sigma, p, probe, G, t, with_recon, no_host)
    Type (Fields), intent(in) :: sigma
    Integer, intent(in) :: p, t
    Type (observable_set), intent(inout) :: probe
    Complex (dp), intent(inout) :: G(:,:,:,:)
    Logical, intent(in) :: with_recon
    Logical, intent(out) :: no_host
    Call Obs_dev_record_begin(p)
    If (p == OBS_PLAN_EQ) then
       If (with_recon .and. reconstruction_needed) Call ham%GR_reconstruction(sigma, G(:,:,:,1))
       Call ham%Obser(sigma, probe%scal, probe%local, probe%eq, G(:,:,:,1), (1.d0,0.d0), t, 1.d0)
    else
       If (with_recon .and. reconstruction_needed) then
          Call ham%GR_reconstruction(sigma, G(:,:,:,3))
          Call ham%GR_reconstruction(sigma, G(:,:,:,4))
          Call ham%GRT_reconstruction(sigma, G(:,:,:,1), G(:,:,:,2))
       Endif
       Call ham%ObserT(sigma, probe%tau, t, G(:,:,:,1), G(:,:,:,2), G(:,:,:,3), G(:,:,:,4), (1.d0,0.d0), 1.d0)
    Endif
    no_host = Obs_dev_record_end()
  End Subroutine record

  !> own: the observables change with one of the Green functions although no helper computes; fixed: the same helpers in the
  !> same order at every slice tried. From zero every time: nothing unset enters the comparison.
  Subroutine probe_model(sigma, p, probe, own, fixed)
    Type (Fields), intent(in) :: sigma
    Integer, intent(in) :: p
    Type (observable_set), intent(inout) :: probe
    Logical, intent(out) :: own, fixed
    Complex (dp), allocatable :: G(:,:,:,:), a(:), b(:)
    Character (len=48), allocatable :: seq(:), ref(:)
    Integer :: t, times(3), k, n, nmat
    Logical :: lk
    nmat = merge(1, 4, p == OBS_PLAN_EQ)
    times = [1, max(Ltrot/2,1), Ltrot]
    If (p == OBS_PLAN_TAU) times = [0, 1, max(Ltrot/2,1)]
    Allocate (G(Ndim,Ndim,N_FL,4))
    own = .false.
    fixed = .true.
    Do t = 1, 3
       Do n = 1, 4
          Call dense(G(:,:,:,n), n)
       Enddo
       Do k = 0, nmat
          If (k > 0) Call dense(G(:,:,:,k), k+4)
          Call Obs_dev_reset()
          Call probe%reset()
          Call record(sigma, p, probe, G, times(t), .false., lk)
          seq = obs_steps(1:obs_nstep)%what
          If (.not. allocated(ref)) ref = seq
          If (size(seq) /= size(ref)) then
             fixed = .false.
          else
             If (any(seq /= ref)) fixed = .false.
          Endif
          If (k == 0) then
             Call values(probe, a)
             If (any(bad(a))) own = .true.
             Cycle
          Endif
          Call values(probe, b)
          If (any(bad(b)) .or. any(a /= b)) own = .true.
          Call dense(G(:,:,:,k), k)
       Enddo
    Enddo
  End Subroutine probe_model

  !> The model's reconstruction writes G although the helpers only record.
  Logical Function rebuilds_itself(sigma)
    Type (Fields), intent(in) :: sigma
    Complex (dp), allocatable :: G(:,:,:,:), R(:,:,:,:)
    Logical :: lk
    Integer :: n
    Allocate (G(Ndim,Ndim,N_FL,2), R(Ndim,Ndim,N_FL,2))
    Call dense(R(:,:,:,1), 1)
    Call dense(R(:,:,:,2), 2)
    G = R
    Call Obs_dev_reset()
    Call Obs_dev_record_begin(OBS_PLAN_EQ)
    Call ham%GR_reconstruction(sigma, G(:,:,:,1))
    lk = Obs_dev_record_end()
    n = obs_nstep
    ! nothing recorded: the model fills the flavours in a way that is not seen here
    rebuilds_itself = n == 0 .or. any(G /= R)
    G = R
    Call Obs_dev_record_begin(OBS_PLAN_TAU)
    Call ham%GRT_reconstruction(sigma, G(:,:,:,1), G(:,:,:,2))
    lk = Obs_dev_record_end()
    rebuilds_itself = rebuilds_itself .or. obs_nstep == n .or. any(G /= R)
  End Function rebuilds_itself

  !> All raw numbers of a set in one list.
  Subroutine values(o, x)
    Type (observable_set), intent(in) :: o
    Complex (dp), allocatable, intent(inout) :: x(:)
    Integer (int64) :: n
    Integer :: i, pass
    If (allocated(x)) Deallocate (x)
    Do pass = 1, 2
       n = 0
       If (allocated(o%scal)) then
          Do i = 1, size(o%scal)
             Call put([cmplx(o%scal(i)%N, o%scal(i)%Ave_sign, dp)], 1_int64)
             Call put(o%scal(i)%Obs_vec, size(o%scal(i)%Obs_vec,kind=int64))
          Enddo
       Endif
       If (allocated(o%local)) then
          Do i = 1, size(o%local)
             Call put([cmplx(o%local(i)%N, o%local(i)%Ave_sign, dp)], 1_int64)
             Call put(o%local(i)%Obs_Latt, size(o%local(i)%Obs_Latt,kind=int64))
          Enddo
       Endif
       If (allocated(o%eq)) then
          Do i = 1, size(o%eq)
             Call put([cmplx(o%eq(i)%N, o%eq(i)%Ave_sign, dp)], 1_int64)
             Call put(o%eq(i)%Obs_Latt, size(o%eq(i)%Obs_Latt,kind=int64))
             Call put(o%eq(i)%Obs_Latt0, size(o%eq(i)%Obs_Latt0,kind=int64))
          Enddo
       Endif
       If (allocated(o%tau)) then
          Do i = 1, size(o%tau)
             Call put([cmplx(o%tau(i)%N, o%tau(i)%Ave_sign, dp)], 1_int64)
             Call put(o%tau(i)%Obs_Latt, size(o%tau(i)%Obs_Latt,kind=int64))
             Call put(o%tau(i)%Obs_Latt0, size(o%tau(i)%Obs_Latt0,kind=int64))
          Enddo
       Endif
       If (pass == 1) Allocate (x(n))
    Enddo
  Contains
    Subroutine put(y, m)
      Integer (int64), intent(in) :: m
      Complex (dp), intent(in) :: y(m)
      If (pass == 2) x(n+1:n+m) = y
      n = n+m
    End Subroutine put
  End Subroutine values

  !> NaN or Inf by the bits: -ffast-math may not fold this away.
  Elemental Logical Function bad(z)
    Complex (dp), intent(in) :: z
    Integer (int64), parameter :: e = int(z'7FF', int64)
    bad = iand(ishft(transfer(real(z,dp),0_int64),-52),e) == e .or. iand(ishft(transfer(aimag(z),0_int64),-52),e) == e
  End Function bad

  !> Every step of plan p must have a kernel for its sizes.
  Subroutine check(p)
    Integer, intent(in) :: p
    Integer :: k
    Logical :: site
    If (.not. plan%ok(p)) Return
    Do k = obs_plan_lo(p), obs_plan_hi(p)
       Associate (s => obs_steps(k))
         site = s%same_latt
         If (allocated(obs_imj)) site = site .and. s%n == size(obs_imj,1)
         Select case (s%knd)
         case (OBS_STEP_SCAL, OBS_STEP_VEC, OBS_STEP_WSUM, OBS_STEP_WCORR)
            If (p == OBS_PLAN_TAU) Call refuse(p, trim(s%what)//' in ObserT')
            If (s%knd == OBS_STEP_WSUM .and. (s%nw < s%n .or. s%n > s%ndim)) Call refuse(p, trim(s%what)//': fewer weights than sites')
            If (s%knd == OBS_STEP_WCORR) then
               If (.not. site .or. s%n > s%ndim .or. s%nw /= s%n*merge(s%n+1,1,s%sub == OBS_PARITY)) &
                    & Call refuse(p, trim(s%what)//': weights or sites do not fit the lattice')
            Endif
         case (OBS_STEP_CORR, OBS_STEP_TCORR)
            If (.not. s%inv_full .or. .not. site) Call refuse(p, trim(s%what)//': List is not one row per (unit cell, orbital)')
         case (OBS_STEP_DIMER, OBS_STEP_TBOND)
            If (.not. ((s%nfl == 1 .and. any(s%nsun == [2,4,6,8])) .or. &
                 & (s%nfl == 2 .and. .not. (s%knd == OBS_STEP_TBOND .and. s%sub == OBS_COTUN)))) &
                 & Call refuse(p, trim(s%what)//': no formula for this N_FL and N_SUN')
            If (.not. site) Call refuse(p, trim(s%what)//': another lattice than the other correlations')
         case (OBS_STEP_RECON, OBS_STEP_TRECON)
            If (s%sub == OBS_RC_PH .and. (s%n < 1 .or. s%n > s%ndim)) Call refuse(p, 'sign table larger than G')
         case (OBS_STEP_HOST)
            Call refuse(p, 'helper without a device form: '//trim(s%what))
         case (OBS_STEP_GRC)
            Continue                                   ! rho = 1 - G^T: always possible
         case default
            Call refuse(p, 'a step of a kind that the device does not know: '//trim(s%what))
         End select
       End associate
    Enddo
    If (allocated(obs_imj) .and. plan%ok(p)) then
       If (.not. partners()) Call refuse(p, 'the distances of the lattice are not one to one')
    Endif
  End Subroutine check

  !> plan%jc(I,d): the cell J with imj(I,J) = d; .false. if there is not exactly one.
  Logical Function partners()
    Integer :: n, I, J, d
    n = size(obs_imj,1)
    partners = size(obs_imj,2) == n
    If (.not. partners) Return
    If (allocated(plan%jc)) Deallocate (plan%jc)
    Allocate (plan%jc(n,n), source=0)
    Do J = 1, n
       Do I = 1, n
          d = obs_imj(I,J)
          If (d < 1 .or. d > n) then
             partners = .false.
             Return
          Endif
          plan%jc(I,d) = J
       Enddo
    Enddo
    partners = all(plan%jc > 0)
    If (.not. partners) Return
    If (allocated(plan%ic)) Deallocate (plan%ic)
    Allocate (plan%ic(n,n), source=0)
    Do J = 1, n
       Do I = 1, n
          plan%ic(J,obs_imj(I,J)) = I
       Enddo
    Enddo
  End Function partners

  !> The accumulators of the observables and the tables on the device.
  Subroutine tables()
    Integer :: k, j, r, p, n
    Associate (d => plan)
      n = max(obs_nstep, 1)
      Allocate (d%kind_(n), d%slot(3,n), d%at(max(obs_nref,1),2), source=0)
      If (.not. allocated(d%jc)) Allocate (d%jc(1,1), source=1)
      d%cells = size(d%jc,1)
      Do p = OBS_PLAN_EQ, OBS_PLAN_TAU
         If (.not. d%ok(p)) cycle
         Do k = obs_plan_lo(p), obs_plan_hi(p)
            Associate (s => obs_steps(k))
              Select case (s%knd)
              case (OBS_STEP_CORR, OBS_STEP_TCORR)
                 d%kind_(k) = s%sub
                 ! as the helpers: these two do nothing for other numbers of flavours and colours
                 If (s%sub == OBS_SPINSUN .and. s%nfl /= 1) d%kind_(k) = 0
                 If (s%sub == OBS_SPINMZ .and. .not. (s%nfl == 2 .and. s%nsun == 1)) d%kind_(k) = 0
              case (OBS_STEP_DIMER)
                 d%kind_(k) = KO_DIMER
              case (OBS_STEP_TBOND)
                 d%kind_(k) = merge(KO_DIMER, KO_COTUN, s%sub == OBS_TDIMER)
              case (OBS_STEP_WCORR)
                 d%kind_(k) = 1
              case default
                 Cycle
              End select
              d%nb = max(d%nb, s%norb)
              If (p == OBS_PLAN_TAU) d%nt = max(d%nt, s%nt)
              Do j = 1, s%nref
                 r = s%ref(j)
                 If (d%at(r,p) == 0) then
                    d%na(p) = d%na(p)+1
                    d%at(r,p) = d%na(p)
                 Endif
                 d%slot(j,k) = d%at(r,p)
              Enddo
              If (s%nref == 1) d%slot(2:3,k) = d%slot(1,k)
            End associate
         Enddo
      Enddo
      If (d%ok(OBS_PLAN_EQ)) then
         d%scal = pack([(k, k = obs_plan_lo(1), obs_plan_hi(1))], obs_steps(obs_plan_lo(1):obs_plan_hi(1))%knd == OBS_STEP_SCAL)
      else
         d%scal = [Integer ::]
      Endif
      d%t0 = obs_steps(d%scal)%t0
      d%t1 = obs_steps(d%scal)%t1
      Allocate (d%ti(max(obs_nti,1)), d%te(8,max(obs_nterm,1)), d%tg(3,max(obs_ntarget,1)), source=1)
      Allocate (d%tc(max(obs_nterm,1)), d%tx(max(obs_ntx,1)))
      d%tc = 0.d0
      d%tx = 0.d0
      If (obs_nti > 0) d%ti = obs_ti(1:obs_nti)
      If (obs_ntarget > 0) d%tg = obs_tg(:,1:obs_ntarget)
      If (obs_ntx > 0) d%tx = obs_tx(1:obs_ntx)
      If (obs_nterm > 0) then
         d%te = obs_te(:,1:obs_nterm)
         d%tc = obs_tc(1:obs_nterm)
      Endif
      Call derived_flavours()
      Do p = OBS_PLAN_EQ, OBS_PLAN_TAU
         If (d%ok(p)) Call fuse(p)
      Enddo
      If (.not. allocated(d%ic)) Allocate (d%ic(1,1), source=1)
      d%nblk = (d%cells+KO_CELLS-1)/KO_CELLS
      Call map_tables(.true.)
    End associate
  End Subroutine tables

  !> The rule by which a flavour follows from another one, from the recorded reconstruction steps: two flavours, the same rule
  !> in all steps, signs X(i,j) = s_i s_j on all sites. plan%rule stays KR_NONE if this is not so.
  Subroutine derived_flavours()
    Integer :: k, first, rule, n
    Allocate (plan%rf(N_FL), plan%rm(N_FL,2), plan%sg(Ndim))
    plan%rf = 1
    plan%rm = KR_NONE
    plan%sg = 1.d0
    If (N_FL /= 2 .or. .not. reconstruction_needed) Return
    first = 0
    Do k = 1, obs_nstep
       Associate (s => obs_steps(k))
         If (s%knd /= OBS_STEP_RECON .and. s%knd /= OBS_STEP_TRECON) cycle
         If (first == 0) first = k
         Associate (r => obs_steps(first))
           If (s%nfr /= r%nfr .or. s%nfc /= r%nfc .or. (s%conj .neqv. r%conj) .or. s%sub /= r%sub) Return
           If (s%sub == OBS_RC_PH) then
              n = s%n
              If (n /= Ndim) Return
              If (any(obs_tx(s%x0+1:s%x0+n*n) /= obs_tx(r%x0+1:r%x0+n*n))) Return
           Endif
         End associate
       End associate
    Enddo
    If (first == 0) Return
    Associate (r => obs_steps(first))
      rule = merge(KR_PH, KR_COPY, r%sub == OBS_RC_PH)
      If (r%conj) rule = rule+1
      If (r%sub == OBS_RC_PH) then
         Associate (X => reshape(obs_tx(r%x0+1:r%x0+Ndim*Ndim), [Ndim,Ndim]))
           If (any(abs(X(:,1)) /= 1.d0) .or. X(1,1) /= 1.d0) Return
           If (any(X /= spread(X(:,1),2,Ndim)*spread(X(:,1),1,Ndim))) Return
           plan%sg = X(:,1)
         End associate
      Endif
      plan%rf(r%nfr) = r%nfc
      plan%rm(r%nfr,2) = rule
      plan%fc = r%nfc
      plan%fr = r%nfr
      plan%rule = rule
    End associate
  End Subroutine derived_flavours

  !> Plan p: the correlations of site pairs become one kernel if every kind occurs once and all have the same sites and colours.
  !> If all other steps can derive the flavour that is not computed, no kernel has to write it.
  Subroutine fuse(p)
    Integer, intent(in) :: p
    Integer :: k, first, i, j
    Logical :: all_derive
    Associate (d => plan)
      If (N_FL > 2) Return
      If (N_FL == 2 .and. d%fc == d%fr) then
         d%fc = 1
         d%fr = 2
      Endif
      first = 0
      all_derive = d%rule /= KR_NONE
      Do k = obs_plan_lo(p), obs_plan_hi(p)
         Associate (s => obs_steps(k))
           Select case (s%knd)
           case (OBS_STEP_CORR, OBS_STEP_TCORR)
              If (d%kind_(k) == 0) cycle
              If (first == 0) first = k
              Associate (r => obs_steps(first))
                If (s%norb /= r%norb .or. s%nsun /= r%nsun .or. s%nfl /= N_FL) Return
                If (any(obs_ti(s%i0+1:s%i0+s%n*s%norb) /= obs_ti(r%i0+1:r%i0+s%n*s%norb))) Return
              End associate
              i = s%sub
              If (d%oo(i,p) /= 0) Return
              If (i == OBS_SPINMZ .and. s%nref /= 3) Return
              d%ko(i,p) = k
              d%oo(i,p) = d%slot(1,k)
              If (i == OBS_SPINMZ) then
                 d%ko(5:6,p) = k
                 d%oo(5:6,p) = d%slot(2:3,k)
              Endif
           case (OBS_STEP_GRC, OBS_STEP_SCAL, OBS_STEP_VEC, OBS_STEP_RECON, OBS_STEP_TRECON)
              Cycle
           case default
              all_derive = .false.
           End select
         End associate
      Enddo
      d%derive(p) = all_derive
      If (first == 0) Return
      Do i = 1, 5
         Do j = i+1, 6
            If (d%oo(i,p) /= 0 .and. d%oo(i,p) == d%oo(j,p)) then
               d%derive(p) = .false.
               Return
            Endif
         Enddo
      Enddo
      d%fused(p) = .true.
      d%no(p) = obs_steps(first)%norb
      d%i0(p) = obs_steps(first)%i0
      d%nsun(p) = obs_steps(first)%nsun
      Do k = obs_plan_lo(p), obs_plan_hi(p)
         If (obs_steps(k)%knd == OBS_STEP_CORR .or. obs_steps(k)%knd == OBS_STEP_TCORR) d%kind_(k) = 0
      Enddo
    End associate
  End Subroutine fuse

  Subroutine map_tables(enter)
    Logical, intent(in) :: enter
    Call Dev_map_i(enter, size(plan%jc,kind=int64), plan%jc)
    Call Dev_map_i(enter, size(plan%ti,kind=int64), plan%ti)
    Call Dev_map_i(enter, size(plan%te,kind=int64), plan%te)
    Call Dev_map_i(enter, size(plan%tg,kind=int64), plan%tg)
    Call Dev_map_z(enter, size(plan%tc,kind=int64), plan%tc)
    Call Dev_map_d(enter, size(plan%tx,kind=int64), plan%tx)
    Call Dev_map_i(enter, size(plan%ic,kind=int64), plan%ic)
    Call Dev_map_i(enter, size(plan%rf,kind=int64), plan%rf)
    Call Dev_map_i(enter, size(plan%rm,kind=int64), plan%rm)
    Call Dev_map_d(enter, size(plan%sg,kind=int64), plan%sg)
  End Subroutine map_tables

  Subroutine Plan_free()
    Type (dev_plan_t) :: blank
    If (allocated(plan%tc)) Call map_tables(.false.)
    plan = blank
    Call Obs_dev_reset()
  End Subroutine Plan_free

End Module dev_obs_plan_mod
#endif
