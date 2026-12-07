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
!     - We prefer that all modifications to the source code are published under the same license
!       back to the original authors, so that the whole community can benefit from them.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Heat current of the SU(2) Hubbard model and its Wick decomposition.
!>
!> @details
!> The operator is
!> \f[ \hat J = i \sum_p w_p [ \hat h_{a_p}, \hat h_{b_p} ], \qquad
!>     \hat h_a = \sum_\sigma c^\dagger_\sigma A^a c_\sigma + U (n_{a\uparrow}-1/2)(n_{a\downarrow}-1/2), \qquad
!>     A^a = (P_a T + T P_a)/2 , \f]
!> where T is the hopping matrix (\f$ H_T = \sum_\sigma c^\dagger_\sigma T c_\sigma \f$), P_a the projector on
!> site a and p runs over a list of ordered pairs of sites (a_p, b_p) with weight w_p.
!> Carrying out the commutators by hand gives  \f$ \hat J = \hat J_2 + \hat J_4 \f$,
!> \f[ \hat J_2 = \sum_\sigma c^\dagger_\sigma M c_\sigma, \qquad
!>     M = \frac{i}{4} \sum_p w_p \left[ T_{ab} ( |a\rangle\langle t_b| + |t_a\rangle\langle b| ) + (T^2)_{ab} |a\rangle\langle b|
!>         - (a \leftrightarrow b) \right], \quad |t_a\rangle = T |a\rangle , \f]
!> \f[ \hat J_4 = \sum_\sigma \sum_{p, T_{ab} \neq 0} \hat B_{p\sigma} \hat N_{p,-\sigma}, \quad
!>     \hat B_{p\sigma} = g_p c^\dagger_{a\sigma} c_{b\sigma} + \bar g_p c^\dagger_{b\sigma} c_{a\sigma}, \quad
!>     g_p = i w_p U T_{ab}/2, \quad \hat N_{p\sigma} = n_{a\sigma} + n_{b\sigma} - 1 . \f]
!> For Green functions that are diagonal in the spin (identical for the two spin species: N_FL = 1, N_SUN = 2; or one
!> flavour per spin species: N_FL = 2, N_SUN = 1), every expectation value factorises into single-species correlators
!> of two bilinears,
!> \f$ \langle X(\tau) Y(0) \rangle = \langle X \rangle \langle Y \rangle - \sum x_{ij} y_{kl} G0T(l,i) GT0(j,k) \f$,
!> see docs/ai/HEAT_CURRENT.md. The cost per time slice is O(N_M Ndim + N_B Ndim + N_B^2), with N_M = O(Ndim)
!> non-zero elements of M and N_B = O(Ndim) bonds.
!> The module knows no model and no lattice: the caller provides T, the pairs and U.
!> Device modes (Predefined_Obs_device): Heat_current_eq is a scalar helper, it records its Wick terms. Heat_current_tau
!> is a time-displaced scalar helper of kind OBS_TSCAL_HEAT: it records M and the bonds as two tables of terms, and the
!> device variant of the slot measure evaluates the same formula on the device (kernel k_heat of gpu_measure_mod).
!
!--------------------------------------------------------------------
    Module Heat_current_mod

      Use Predefined_Obs_device, only: obs_mode, OBS_HOST, OBS_GRC, OBS_TSCAL_HEAT, Obs_dev_scal, Obs_dev_term, &
           &                           Obs_dev_tscal, Obs_dev_step_size
      Implicit none
      Private
      Public :: Heat_current_type, Heat_current_setup, Heat_current_clear, Heat_current_eq, Heat_current_tau

      Type Heat_current_type
         !> Dimension of the single-particle space
         Integer :: Ndim = 0
         !> Number of non-zero elements of M; M(M_I(n), M_J(n)) = M_V(n)
         Integer :: N_M = 0
         Integer, allocatable :: M_I(:), M_J(:)
         Complex (Kind=Kind(0.d0)), allocatable :: M_V(:)
         !> Number of bonds of J_4; bond n joins the sites B_S(1,n) = a and B_S(2,n) = b and has the coefficient B_G(n) = g
         Integer :: N_B = 0
         Integer, allocatable :: B_S(:,:)
         Complex (Kind=Kind(0.d0)), allocatable :: B_G(:)
         !> Work space, allocated once
         Complex (Kind=Kind(0.d0)), allocatable :: W1(:,:), W2(:,:), X(:,:,:)
      end type Heat_current_type

    contains

!--------------------------------------------------------------------
!> @brief
!> Builds M and the bond list from the hopping matrix and the list of pairs.
!>
!> @param [inout] this
!> @param [in] T       hermitian hopping matrix, T(Ndim,Ndim)
!> @param [in] Pairs   Pairs(1,p) = a_p, Pairs(2,p) = b_p, a_p /= b_p
!> @param [in] W       weights w_p
!> @param [in] U       Hubbard interaction
!--------------------------------------------------------------------
      Subroutine Heat_current_setup(this, T, Pairs, W, U)

        Implicit none

        Type (Heat_current_type), Intent(INOUT) :: this
        Complex (Kind=Kind(0.d0)), Intent(IN)   :: T(:,:)
        Integer, Intent(IN)                     :: Pairs(:,:)
        Real (Kind=Kind(0.d0)), Intent(IN)      :: W(:), U

        Complex (Kind=Kind(0.d0)), allocatable :: M(:,:)
        Complex (Kind=Kind(0.d0)) :: Z, T2ab, T2ba
        Real (Kind=Kind(0.d0)), parameter :: Zero = 1.D-12
        Integer :: Ndim, p, a, b, i, j, n

        Call Heat_current_clear(this)
        Ndim = Size(T,1)
        this%Ndim = Ndim
        Allocate ( M(Ndim,Ndim) )
        M = cmplx(0.d0,0.d0,kind(0.d0))
        n = 0
        Do p = 1, Size(Pairs,2)
           a = Pairs(1,p)
           b = Pairs(2,p)
           If ( a == b ) cycle
           If ( abs(T(a,b)) > Zero ) n = n + 1
           T2ab = cmplx(0.d0,0.d0,kind(0.d0))
           T2ba = cmplx(0.d0,0.d0,kind(0.d0))
           Do i = 1,Ndim
              T2ab = T2ab + T(a,i)*T(i,b)
              T2ba = T2ba + T(b,i)*T(i,a)
           Enddo
           ! M = M + i w [A^a, A^b]
           Z = cmplx(0.d0, 0.25d0*W(p), kind(0.d0))
           Do j = 1,Ndim
              M(a,j) = M(a,j) + Z*T(a,b)*T(b,j)
              M(j,b) = M(j,b) + Z*T(a,b)*T(j,a)
              M(b,j) = M(b,j) - Z*T(b,a)*T(a,j)
              M(j,a) = M(j,a) - Z*T(b,a)*T(j,b)
           Enddo
           M(a,b) = M(a,b) + Z*T2ab
           M(b,a) = M(b,a) - Z*T2ba
        Enddo
        this%N_B = n
        Allocate ( this%B_S(2,n), this%B_G(n) )
        n = 0
        Do p = 1, Size(Pairs,2)
           a = Pairs(1,p)
           b = Pairs(2,p)
           If ( a == b ) cycle
           If ( abs(T(a,b)) > Zero ) then
              n = n + 1
              this%B_S(1,n) = a
              this%B_S(2,n) = b
              this%B_G(n)   = cmplx(0.d0, 0.5d0*W(p)*U, kind(0.d0)) * T(a,b)
           endif
        Enddo

        n = 0
        Do j = 1,Ndim
           Do i = 1,Ndim
              If ( abs(M(i,j)) > Zero ) n = n + 1
           Enddo
        Enddo
        this%N_M = n
        Allocate ( this%M_I(n), this%M_J(n), this%M_V(n) )
        n = 0
        Do j = 1,Ndim
           Do i = 1,Ndim
              If ( abs(M(i,j)) > Zero ) then
                 n = n + 1
                 this%M_I(n) = i
                 this%M_J(n) = j
                 this%M_V(n) = M(i,j)
              endif
           Enddo
        Enddo
        Deallocate ( M )
        Allocate ( this%W1(Ndim,Ndim), this%W2(Ndim,Ndim), this%X(8,this%N_B,2) )

      end Subroutine Heat_current_setup

!--------------------------------------------------------------------
!> @brief
!> Frees the memory.
!--------------------------------------------------------------------
      Subroutine Heat_current_clear(this)

        Implicit none
        Type (Heat_current_type), Intent(INOUT) :: this

        If ( allocated(this%M_I) ) Deallocate ( this%M_I, this%M_J, this%M_V )
        If ( allocated(this%B_S) ) Deallocate ( this%B_S, this%B_G )
        If ( allocated(this%W1 ) ) Deallocate ( this%W1, this%W2, this%X )
        this%Ndim = 0
        this%N_M  = 0
        this%N_B  = 0

      end Subroutine Heat_current_clear

!--------------------------------------------------------------------
!> @brief
!> Equal time expectation value <J> for one configuration.
!>
!> @param [in] this
!> @param [in] GR   GR(i,j,nf) = <c_{i,nf} c^dagger_{j,nf}>. Size(GR,3) = 1: the two spin species share GR (N_FL = 1,
!>                  N_SUN = 2). Size(GR,3) = 2: one flavour per spin species (N_FL = 2, N_SUN = 1).
!--------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) function Heat_current_eq(this, GR)

        Implicit none

        Type (Heat_current_type), Intent(IN)  :: this
        Complex (Kind=Kind(0.d0)), Intent(IN) :: GR(:,:,:)

        Complex (Kind=Kind(0.d0)) :: Z, ZB(2), ZN(2), G
        Integer :: n, nf, nr, N_FL, a, b

        N_FL = Size(GR,3)
        If ( obs_mode /= OBS_HOST ) then
           ! RUN: Z from the device. RECORD: the terms of the host formula below; spin nf carries B, spin nr carries N
           If ( Obs_dev_scal('heat current', Z) ) then
              Heat_current_eq = Z
              return
           endif
           Do nf = 1,2
              nr = 3 - nf
              If ( N_FL == 1 ) nr = 1
              Do n = 1,this%N_M
                 Call Obs_dev_term(this%M_V(n), this%M_I(n), this%M_J(n), min(nf,N_FL), OBS_GRC)
              Enddo
              Do n = 1,this%N_B
                 a = this%B_S(1,n)
                 b = this%B_S(2,n)
                 G = this%B_G(n)
                 Call Obs_dev_term(      G , a, b, min(nf,N_FL), OBS_GRC, a, a, nr, OBS_GRC)
                 Call Obs_dev_term(      G , a, b, min(nf,N_FL), OBS_GRC, b, b, nr, OBS_GRC)
                 Call Obs_dev_term(     -G , a, b, min(nf,N_FL), OBS_GRC)
                 Call Obs_dev_term( conjg(G), b, a, min(nf,N_FL), OBS_GRC, a, a, nr, OBS_GRC)
                 Call Obs_dev_term( conjg(G), b, a, min(nf,N_FL), OBS_GRC, b, b, nr, OBS_GRC)
                 Call Obs_dev_term(-conjg(G), b, a, min(nf,N_FL), OBS_GRC)
              Enddo
           Enddo
           Heat_current_eq = Z
           return
        endif
        Z = cmplx(0.d0,0.d0,kind(0.d0))
        Do nf = 1,N_FL
           Do n = 1,this%N_M
              Z = Z + this%M_V(n)*GRC(GR(:,:,nf), this%M_I(n), this%M_J(n))
           Enddo
        Enddo
        If ( N_FL == 1 ) Z = 2.d0*Z
        Do n = 1,this%N_B
           Do nf = 1,N_FL
              Call One_point(this, n, GR(:,:,nf), ZB(nf), ZN(nf))
           Enddo
           If ( N_FL == 1 ) then
              ZB(2) = ZB(1)
              ZN(2) = ZN(1)
           endif
           Z = Z + ZB(1)*ZN(2) + ZB(2)*ZN(1)
        Enddo
        Heat_current_eq = Z

      end function Heat_current_eq

!--------------------------------------------------------------------
!> @brief
!> Time displaced correlation <J(tau) J(0)> for one configuration.
!>
!> @details
!> The third dimension of the Green functions is the flavour: size 1 if the two spin species share the Green functions
!> (N_FL = 1, N_SUN = 2), size 2 for one flavour per spin species (N_FL = 2, N_SUN = 1).
!>
!> @param [inout] this  (only the work space is changed)
!> @param [in] GT0   GT0(i,j,nf) =   <c_i(tau) c^dagger_j(0)>
!> @param [in] G0T   G0T(i,j,nf) = - <c^dagger_j(tau) c_i(0)>
!> @param [in] G00   G00(i,j,nf) =   <c_i(0) c^dagger_j(0)>
!> @param [in] GTT   GTT(i,j,nf) =   <c_i(tau) c^dagger_j(tau)>
!--------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) function Heat_current_tau(this, GT0, G0T, G00, GTT)

        Implicit none

        Type (Heat_current_type), Intent(INOUT) :: this
        Complex (Kind=Kind(0.d0)), Intent(IN), contiguous :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)

        ! One-point functions of bond p and spin nf: X(1,p,nf) = <B>_0, X(2,p,nf) = <N>_0, X(3,p,nf) = <B>_tau, X(4,p,nf) = <N>_tau
        ! Connected parts with O = c^dagger M c:  X(5,p,nf) = c(O(tau),B), X(6,p,nf) = c(O(tau),N), X(7,p,nf) = c(B(tau),O),
        ! X(8,p,nf) = c(N(tau),O).  C(1:4,nf) = c(B(tau),B'), c(N(tau),N'), c(B(tau),N'), c(N(tau),B') of a pair of bonds.
        Complex (Kind=Kind(0.d0)) :: Z, ZB, ZN, O0(2), OT(2), COO(2), C(4,2), G, GC, G2, G2C
        Complex (Kind=Kind(0.d0)) :: R(2,2), S(2,2), P(2,2), Q(2,2), QP(2,2), QYP(2,2)
        Integer :: Ndim, N_FL, n, i, k, m, m1, mu, nu, nf, nr, sa(2), sb(2)

        Ndim = this%Ndim
        N_FL = Size(GT0,3)
        If ( obs_mode /= OBS_HOST ) then
           ! RUN: Z from the device. RECORD: the tables of the device kernel, M (N_M terms) and the bonds (N_B terms)
           If ( .not. Obs_dev_tscal(OBS_TSCAL_HEAT, 'heat current correlation', GT0, G0T, G00, GTT, Z) ) then
              Do n = 1,this%N_M
                 Call Obs_dev_term(this%M_V(n), this%M_I(n), this%M_J(n), 1, OBS_GRC)
              Enddo
              Do n = 1,this%N_B
                 Call Obs_dev_term(this%B_G(n), this%B_S(1,n), this%B_S(2,n), 1, OBS_GRC)
              Enddo
              Call Obs_dev_step_size(this%N_M, this%N_B)
           endif
           Heat_current_tau = Z
           return
        endif

        Do nf = 1,N_FL
           ! <O>_0, <O>_tau, W1 = M GT0, W2 = M G0T
           O0(nf) = cmplx(0.d0,0.d0,kind(0.d0))
           OT(nf) = cmplx(0.d0,0.d0,kind(0.d0))
           Do n = 1,this%N_M
              O0(nf) = O0(nf) + this%M_V(n)*GRC(G00(:,:,nf), this%M_I(n), this%M_J(n))
              OT(nf) = OT(nf) + this%M_V(n)*GRC(GTT(:,:,nf), this%M_I(n), this%M_J(n))
           Enddo
           this%W1 = cmplx(0.d0,0.d0,kind(0.d0))
           this%W2 = cmplx(0.d0,0.d0,kind(0.d0))
           Do k = 1,Ndim
              Do n = 1,this%N_M
                 this%W1(this%M_I(n),k) = this%W1(this%M_I(n),k) + this%M_V(n)*GT0(this%M_J(n),k,nf)
                 this%W2(this%M_I(n),k) = this%W2(this%M_I(n),k) + this%M_V(n)*G0T(this%M_J(n),k,nf)
              Enddo
           Enddo
           ! c(O(tau),O) = - Tr( M GT0 M G0T )
           COO(nf) = cmplx(0.d0,0.d0,kind(0.d0))
           Do k = 1,Ndim
              Do i = 1,Ndim
                 COO(nf) = COO(nf) - this%W1(i,k)*this%W2(k,i)
              Enddo
           Enddo
           Do n = 1,this%N_B
              sa = this%B_S(:,n)
              G  = this%B_G(n)
              GC = conjg(G)
              Call One_point(this, n, G00(:,:,nf), ZB, ZN)
              this%X(1,n,nf) = ZB
              this%X(2,n,nf) = ZN
              Call One_point(this, n, GTT(:,:,nf), ZB, ZN)
              this%X(3,n,nf) = ZB
              this%X(4,n,nf) = ZN
              ! R(mu,nu) = (G0T M GT0)(sa(mu),sa(nu)),  S(mu,nu) = (GT0 M G0T)(sa(mu),sa(nu))
              Do nu = 1,2
                 Do mu = 1,2
                    R(mu,nu) = cmplx(0.d0,0.d0,kind(0.d0))
                    S(mu,nu) = cmplx(0.d0,0.d0,kind(0.d0))
                    Do i = 1,Ndim
                       R(mu,nu) = R(mu,nu) + G0T(sa(mu),i,nf)*this%W1(i,sa(nu))
                       S(mu,nu) = S(mu,nu) + GT0(sa(mu),i,nf)*this%W2(i,sa(nu))
                    Enddo
                 Enddo
              Enddo
              this%X(5,n,nf) = -( G*R(2,1) + GC*R(1,2) )
              this%X(6,n,nf) = -( R(1,1) + R(2,2) )
              this%X(7,n,nf) = -( G*S(2,1) + GC*S(1,2) )
              this%X(8,n,nf) = -( S(1,1) + S(2,2) )
           Enddo
        Enddo
        If ( N_FL == 1 ) then
           O0 (2) = O0 (1)
           OT (2) = OT (1)
           COO(2) = COO(1)
           this%X(:,:,2) = this%X(:,:,1)
        endif

        ! <J_2(tau) J_2(0)>
        Z = (OT(1) + OT(2))*(O0(1) + O0(2)) + COO(1) + COO(2)

        ! <J_2(tau) J_4(0)> + <J_4(tau) J_2(0)>;  nf is the spin of B, nr the opposite spin (of N)
        Do nf = 1,2
           nr = 3 - nf
           Do n = 1,this%N_B
              Z = Z + (OT(nf)*this%X(1,n,nf) + this%X(5,n,nf))*this%X(2,n,nr) &
                   &   + this%X(1,n,nf)*(OT(nr)*this%X(2,n,nr) + this%X(6,n,nr)) &
                   &   + (this%X(3,n,nf)*O0(nf) + this%X(7,n,nf))*this%X(4,n,nr) &
                   &   + this%X(3,n,nf)*(this%X(4,n,nr)*O0(nr) + this%X(8,n,nr))
           Enddo
        Enddo

        ! <J_4(tau) J_4(0)>:  bond m at time 0, bond n at time tau
        Do m = 1,this%N_B
           sb  = this%B_S(:,m)
           G2  = this%B_G(m)
           G2C = conjg(G2)
           Do n = 1,this%N_B
              sa = this%B_S(:,n)
              G  = this%B_G(n)
              GC = conjg(G)
              Do nf = 1,N_FL
                 ! P(mu',mu) = G0T(sb(mu'),sa(mu)),  Q(mu,mu') = GT0(sa(mu),sb(mu'))
                 Do m1 = 1,2
                    Do mu = 1,2
                       P(m1,mu) = G0T(sb(m1),sa(mu),nf)
                       Q(mu,m1) = GT0(sa(mu),sb(m1),nf)
                    Enddo
                 Enddo
                 Do nu = 1,2
                    Do mu = 1,2
                       QP (mu,nu) = Q(mu,1)*P(1,nu) + Q(mu,2)*P(2,nu)
                       QYP(mu,nu) = G2*Q(mu,1)*P(2,nu) + G2C*Q(mu,2)*P(1,nu)
                    Enddo
                 Enddo
                 C(1,nf) = -( G*QYP(2,1) + GC*QYP(1,2) )
                 C(2,nf) = -( QP (1,1) + QP (2,2) )
                 C(3,nf) = -( G*QP (2,1) + GC*QP (1,2) )
                 C(4,nf) = -( QYP(1,1) + QYP(2,2) )
              Enddo
              If ( N_FL == 1 ) C(:,2) = C(:,1)
              Do nf = 1,2
                 nr = 3 - nf
                 Z = Z + (this%X(3,n,nf)*this%X(1,m,nf) + C(1,nf))*(this%X(4,n,nr)*this%X(2,m,nr) + C(2,nr)) &
                      &   + (this%X(3,n,nf)*this%X(2,m,nf) + C(3,nf))*(this%X(4,n,nr)*this%X(1,m,nr) + C(4,nr))
              Enddo
           Enddo
        Enddo

        Heat_current_tau = Z

      end function Heat_current_tau

!--------------------------------------------------------------------
!> @brief
!> <c^dagger_i c_j> from GR(j,i) = <c_j c^dagger_i>
!--------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) pure function GRC(GR, i, j)

        Implicit none
        Complex (Kind=Kind(0.d0)), Intent(IN) :: GR(:,:)
        Integer, Intent(IN) :: i, j

        GRC = -GR(j,i)
        If ( i == j ) GRC = GRC + 1.d0

      end function GRC

!--------------------------------------------------------------------
!> @brief
!> One-point functions of bond n:  ZB = <g c^dagger_a c_b + conjg(g) c^dagger_b c_a>,  ZN = <n_a + n_b - 1>
!--------------------------------------------------------------------
      pure Subroutine One_point(this, n, GR, ZB, ZN)

        Implicit none
        Type (Heat_current_type), Intent(IN)   :: this
        Integer, Intent(IN)                    :: n
        Complex (Kind=Kind(0.d0)), Intent(IN)  :: GR(:,:)
        Complex (Kind=Kind(0.d0)), Intent(OUT) :: ZB, ZN

        Integer :: a, b

        a  = this%B_S(1,n)
        b  = this%B_S(2,n)
        ZB = this%B_G(n)*GRC(GR,a,b) + conjg(this%B_G(n))*GRC(GR,b,a)
        ZN = GRC(GR,a,a) + GRC(GR,b,b) - 1.d0

      end Subroutine One_point

    end Module Heat_current_mod
