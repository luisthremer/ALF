!  Copyright (C) 2022-2026 The ALF project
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
!       http://alf.physik.uni-wuerzburg.de
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Test model: open chain with a phonon on every bond (luisthremer/ALF#463). Written from the model template only.
!>
!> @details
!> L1 sites i, bonds b = (b, b+1) with b = 1..L1-1, two colours (N_FL = 1, N_SUN = 2):
!> \f[ H = -t \sum_b B_b + \sum_b \left[ \frac{P_b^2}{2M} + \frac{K}{2} Q_b^2 + \lambda Q_b B_b \right]
!>      + \frac{U}{2} \sum_i (n_i - 1)^2, \quad B_b = \sum_\sigma ( c^\dagger_{b\sigma} c_{b+1,\sigma} + h.c. ) \f]
!> The field of the bond vertex IS the coordinate \f$ Q_b(\tau) \f$ (type 3, two sites, not diagonal). U <= 0 uses the
!> predefined on-site vertex (type 2, real coupling), so there is no sign problem. Order of Op_V: the sites (only if
!> U /= 0), then the bonds. The bare action couples neighbouring time slices (periodic):
!> \f[ S_0 = \sum_{b,\tau} \left[ \frac{M}{2\Delta\tau} (Q_{b,\tau+1} - Q_{b,\tau})^2 + \frac{\Delta\tau K}{2} Q_{b,\tau}^2 \right] \f]
!> Bare_action_link holds this formula. The ratio of one move, the difference of two configurations and the force are
!> all built from it.
!>
!> The global move shifts one whole column Q_b by a random amount. The exact reference for L1 = 2 is
!> testsuite/Model.tests/ref_bond_phonon.py.
!>
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_Bond_Phonon_smod

      Use program_variant_mod, only: Tempering_folder

      Use Operator_mod
      Use WaveFunction_mod
      Use Lattices_v3
      Use MyMats
      Use Random_Wrap
      Use Files_mod
      Use Matrix
      Use Observables
      Use Fields_mod
      Use Predefined_Hoppings
      Use LRC_Mod

      Implicit none
      
      type, extends(ham_base) :: ham_Bond_Phonon
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
        procedure, nopass :: S0
        procedure, nopass :: Get_Delta_S0_global
        procedure, nopass :: Ham_Langevin_HMC_S0
        procedure, nopass :: Global_move
        procedure, nopass :: write_parameters_hdf5
        procedure, nopass :: model_identity
      end type ham_Bond_Phonon

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = 'Bond_Phonon'  ! Value not relevant
      Integer            :: L1 = 2   ! Number of sites of the open chain
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Model_Generic
      !Integer              :: N_SUN        = 2        ! Number of colors
      !Integer              :: N_FL         = 1        ! Number of flavors
      real(Kind=Kind(0.d0)) :: Dtau         = 0.1d0    ! Thereby Ltrot=Beta/dtau
      real(Kind=Kind(0.d0)) :: Beta         = 2.d0     ! Inverse temperature
      !logical              :: Symm         = .false.  ! Whether symmetrization takes place
      !logical              :: Projector    = .false.  ! Whether the projective algorithm is used
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_Bond_Phonon
      real(Kind=Kind(0.d0)) :: Ham_T        = 1.d0     ! Hopping parameter
      real(Kind=Kind(0.d0)) :: Ham_U        = -2.d0    ! On-site interaction, must not be positive
      real(Kind=Kind(0.d0)) :: Ham_lambda   = 0.7d0    ! Coupling of the phonon coordinate to the bond kinetic energy
      real(Kind=Kind(0.d0)) :: Ham_M        = 1.d0     ! Mass of the phonon
      real(Kind=Kind(0.d0)) :: Ham_K        = 1.d0     ! Spring constant of the phonon
      real(Kind=Kind(0.d0)) :: Shift_width  = 2.d0     ! Global move: the shift is uniform in (-Shift_width/2, Shift_width/2)
      !#PARAMETERS END#

      Type (Lattice),       target :: Latt
      Type (Unit_cell),     target :: Latt_unit
      Integer, allocatable :: List(:,:), Invlist(:,:)  ! For orbital structure of Unit cell
      Integer :: N_bond           ! Number of bonds
      Integer :: N_site_op        ! Number of on-site vertices; bond b is the vertex N_site_op + b

    contains
      
      module Subroutine Ham_Alloc_Bond_Phonon
        allocate(ham_Bond_Phonon::ham)
      end Subroutine Ham_Alloc_Bond_Phonon

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_Bond_Phonon_read_write_parameters.F90"

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Sets the Hamiltonian
!--------------------------------------------------------------------
      Subroutine Ham_Set

          Use comm_mod, only: comm_rank, comm_size, comm_world_rank
          Implicit none

          integer                :: unit_info
          Character (len=64)     :: file_info

          Integer        :: irank_g, igroup
          irank_g = comm_rank(Group_Comm)
          igroup  = comm_world_rank()/comm_size(Group_Comm)

          ! From dynamically generated file "Hamiltonian_Bond_Phonon_read_write_parameters.F90"
          call read_parameters()

          If (N_FL /= 1 .or. N_SUN /= 2) Call Refuse('N_FL = 1 and N_SUN = 2 are required')
          If (Projector) Call Refuse('no projector version: the bare action is periodic in imaginary time')
          If (Symm) Call Refuse('Symm = .T. needs a symmetric order of the vertices, which this model does not have')
          If (Ham_U > 0.d0) Call Refuse('Ham_U must not be positive')
          If (Ham_M <= 0.d0 .or. Ham_K <= 0.d0) Call Refuse('Ham_M and Ham_K must be positive')
          If (L1 < 2) Call Refuse('L1 must be at least 2')

          Ltrot = Ham_Trotter_slices(beta, dtau, "Beta")
          Thtrot = 0
          If (Ltrot < 2) Call Refuse('at least two time slices are required')

          ! Setup the Bravais lattice
          call Ham_Latt

          ! Setup the hopping / single-particle part
          call Ham_Hop

          ! Setup the interaction.
          call Ham_V

          If (Irank_g == 0) then
             File_info = Tempering_folder(igroup)//"info"
             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
             Write(unit_info,*) '====================================='
             Write(unit_info,*) 'Model is      :  Bond_Phonon'
             Write(unit_info,*) '# sites       : ', L1
             Write(unit_info,*) 'Symm. decomp  : ', Symm
             Write(unit_info,*) 'Finite temperture version'
             Write(unit_info,*) 'Beta          : ', Beta
             Write(unit_info,*) 'dtau,Ltrot_eff: ', dtau,Ltrot
             Call Ham_Trotter_warn(unit_info, Beta, dtau, 'Beta')
             Write(unit_info,*) 'N_SUN         : ',   N_SUN
             Write(unit_info,*) 'N_FL          : ', N_FL
             Write(unit_info,*) 't             : ', Ham_T
             Write(unit_info,*) 'Ham_U         : ', Ham_U
             Write(unit_info,*) 'Ham_lambda    : ', Ham_lambda
             Write(unit_info,*) 'Ham_M, Ham_K  : ', Ham_M, Ham_K
             Write(unit_info,*) 'Shift_width   : ', Shift_width
             Close(unit_info)
          Endif
        end Subroutine Ham_Set

!--------------------------------------------------------------------
!> @brief
!> Stops the run: the model does not have what the parameters ask for
!--------------------------------------------------------------------
        Subroutine Refuse(reason)
          Implicit none
          Character (len=*), Intent(In) :: reason
          Write(error_unit,*) 'Bond_Phonon: ', reason
          Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
        end Subroutine Refuse

!--------------------------------------------------------------------
!> @brief
!> Sets the lattice. It only labels the sites for the predefined correlation functions; the chain itself is open.
!--------------------------------------------------------------------
        Subroutine Ham_Latt

          Use Predefined_Lattices
          Implicit none
          Character (len=64) :: Lattice_type

          Lattice_type = "N_leg_ladder"
          Call Predefined_Latt(Lattice_type, L1, 1, Ndim, List, Invlist, Latt, Latt_unit)
          N_bond = L1 - 1

        end Subroutine Ham_Latt

!--------------------------------------------------------------------
!> @brief
!> Sets the hopping  -t sum_b B_b  as one matrix
!--------------------------------------------------------------------
        Subroutine Ham_Hop

          Implicit none
          Integer :: i, b

          Allocate(Op_T(1,N_FL))
          Call Op_make(Op_T(1,1),Ndim)
          Do i = 1,Ndim
             Op_T(1,1)%P(i) = i
          Enddo
          Do b = 1,N_bond
             Op_T(1,1)%O(b,b+1) = cmplx(-Ham_T, 0.d0, kind(0.D0))
             Op_T(1,1)%O(b+1,b) = cmplx(-Ham_T, 0.d0, kind(0.D0))
          Enddo
          Op_T(1,1)%g     = cmplx(-Dtau, 0.d0, kind(0.D0))
          Op_T(1,1)%alpha = cmplx(0.d0, 0.d0, kind(0.D0))
          Call Op_set(Op_T(1,1))

        end Subroutine Ham_Hop

!--------------------------------------------------------------------
!> @brief
!> Sets the interaction: the on-site vertices (type 2), then the bonds exp(-dtau lambda Q_b B_b) (type 3)
!--------------------------------------------------------------------
        Subroutine Ham_V

          Use Predefined_Int
          Implicit none
          Integer :: i, b, n

          N_site_op = 0
          If (Ham_U < 0.d0) N_site_op = Ndim
          Allocate(Op_V(N_site_op + N_bond,N_FL))
          Do i = 1,N_site_op
             Call Predefined_Int_U_SUN(Op_V(i,1), i, N_SUN, Dtau, Ham_U)
          Enddo
          Do b = 1,N_bond
             n = N_site_op + b
             Call Op_make(Op_V(n,1),2)
             Op_V(n,1)%P(1)   = b
             Op_V(n,1)%P(2)   = b + 1
             Op_V(n,1)%O(1,2) = cmplx(1.d0, 0.d0, kind(0.D0))
             Op_V(n,1)%O(2,1) = cmplx(1.d0, 0.d0, kind(0.D0))
             Op_V(n,1)%g      = cmplx(-Dtau*Ham_lambda, 0.d0, kind(0.D0))
             Op_V(n,1)%alpha  = cmplx(0.d0, 0.d0, kind(0.D0))
             Op_V(n,1)%type   = 3
             Call Op_set(Op_V(n,1))
          Enddo

        end Subroutine Ham_V

!--------------------------------------------------------------------
!> @brief
!> The bare action of one bond between the slices tau (field q) and tau+1 (field q_next), and its two derivatives.
!> The only place that knows the formula of the bare action.
!--------------------------------------------------------------------
        Subroutine Bare_action_link(q, q_next, s, ds_dq, ds_dq_next)
          Implicit none
          Real (Kind=Kind(0.d0)), Intent(In)  :: q, q_next
          Real (Kind=Kind(0.d0)), Intent(Out) :: s, ds_dq, ds_dq_next

          ds_dq_next = Ham_M*(q_next - q)/Dtau
          s          = 0.5d0*ds_dq_next*(q_next - q) + 0.5d0*Dtau*Ham_K*q*q
          ds_dq      = -ds_dq_next + Dtau*Ham_K*q
        end Subroutine Bare_action_link

!--------------------------------------------------------------------
!> @brief
!> Bare action of the two links that contain the field of vertex n on slice nt, if this field has the value q, and
!> its derivative with respect to q. Zero for the on-site vertices.
!--------------------------------------------------------------------
        Subroutine Bare_action_field(nsigma, n, nt, q, s, ds)
          Implicit none
          Type(Fields), Intent(In) :: nsigma
          Integer, Intent(In)      :: n, nt
          Real (Kind=Kind(0.d0)), Intent(In)  :: q
          Real (Kind=Kind(0.d0)), Intent(Out) :: s, ds
          Real (Kind=Kind(0.d0)) :: q_prev, q_next, s1, s2, d1, d2, d_other
          Integer :: nt_prev, nt_next

          s = 0.d0; ds = 0.d0
          If (n <= N_site_op) return
          nt_prev = nt - 1; If (nt_prev < 1)     nt_prev = Ltrot
          nt_next = nt + 1; If (nt_next > Ltrot) nt_next = 1
          q_prev = real(nsigma%f(n,nt_prev), kind(0.d0))
          q_next = real(nsigma%f(n,nt_next), kind(0.d0))
          Call Bare_action_link(q_prev, q, s1, d_other, d1)
          Call Bare_action_link(q, q_next, s2, d2, d_other)
          s = s1 + s2; ds = d1 + d2
        end Subroutine Bare_action_field

!--------------------------------------------------------------------
!> @brief
!> Single field ratio  exp(-S0(new)) / exp(-S0(old))
!--------------------------------------------------------------------
        Real (Kind=Kind(0.d0)) function S0(nsigma, n,nt,Hs_new)
          Implicit none
          Type(Fields), intent(in) :: nsigma
          Integer, Intent(IN) :: n
          Integer, Intent(IN) :: nt
          Complex (Kind=Kind(0.d0)), Intent(In) :: Hs_new
          Real (Kind=Kind(0.d0)) :: s_old, s_new, ds

          Call Bare_action_field(nsigma, n, nt, real(nsigma%f(n,nt), kind(0.d0)), s_old, ds)
          Call Bare_action_field(nsigma, n, nt, real(Hs_new, kind(0.d0)), s_new, ds)
          S0 = exp(s_old - s_new)
        end function S0

!--------------------------------------------------------------------
!> @brief
!> Difference  -S0(nsigma) + S0(nsigma_old)  of two whole configurations
!--------------------------------------------------------------------
        Real (Kind=kind(0.d0)) Function Get_Delta_S0_global(nsigma, Nsigma_old)
          Implicit none
          Type(Fields), intent(in)   :: nsigma
          Type (Fields),  INTENT(IN) :: nsigma_old
          Real (Kind=Kind(0.d0)) :: s_old, s_new, d1, d2
          Integer :: n, nt, nt_next

          Get_Delta_S0_global = 0.d0
          Do nt = 1,Ltrot
             nt_next = nt + 1; If (nt_next > Ltrot) nt_next = 1
             Do n = N_site_op + 1, N_site_op + N_bond
                Call Bare_action_link(real(nsigma_old%f(n,nt), kind(0.d0)), real(nsigma_old%f(n,nt_next), kind(0.d0)), s_old, d1, d2)
                Call Bare_action_link(real(nsigma%f(n,nt), kind(0.d0)), real(nsigma%f(n,nt_next), kind(0.d0)), s_new, d1, d2)
                Get_Delta_S0_global = Get_Delta_S0_global - s_new + s_old
             Enddo
          Enddo
        end Function Get_Delta_S0_global

!--------------------------------------------------------------------
!> @brief
!> Force of the bare action  dS0/df(n,nt)  for all fields
!--------------------------------------------------------------------
        Subroutine Ham_Langevin_HMC_S0(nsigma, Forces_0)
          Implicit none
          Type(Fields), intent(in) :: nsigma
          Real (Kind=Kind(0.d0)), Intent(inout), allocatable :: Forces_0(:,:)
          Real (Kind=Kind(0.d0)) :: s, ds
          Integer :: n, nt

          Do nt = 1,Ltrot
             Do n = 1,size(Forces_0,1)
                Call Bare_action_field(nsigma, n, nt, real(nsigma%f(n,nt), kind(0.d0)), s, ds)
                Forces_0(n,nt) = ds
             Enddo
          Enddo
        end Subroutine Ham_Langevin_HMC_S0

!--------------------------------------------------------------------
!> @brief
!> Global move: shift the whole column Q_b of one random bond by a random amount. The proposal is symmetric (T0 = 1).
!--------------------------------------------------------------------
        Subroutine Global_move(nsigma, rng, T0_Proposal_ratio, nsigma_old, size_clust)
          Implicit none
          Type(Fields), intent(inout) :: nsigma
          Type(legacy_rng_t), intent(inout) :: rng
          Real (Kind=Kind(0.d0)), intent(out) :: T0_Proposal_ratio, size_clust
          Type (Fields),  Intent(IN)  :: nsigma_old
          Real (Kind=Kind(0.d0)) :: shift
          Integer :: n, nt

          n     = N_site_op + rng%choose(N_bond)
          shift = Shift_width*(rng%uniform() - 0.5d0)
          Do nt = 1,Ltrot
             nsigma%f(n,nt) = nsigma_old%f(n,nt) + cmplx(shift, 0.d0, kind(0.d0))
          Enddo
          T0_Proposal_ratio = 1.d0
          size_clust        = real(Ltrot, kind(0.d0))
        end Subroutine Global_move

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Specifiy the equal time and time displaced observables
!> @details
!--------------------------------------------------------------------
        Subroutine  Alloc_obs(Ltau)

          Implicit none
          !>  Ltau=1 if time displaced correlations are considered.
          Integer, Intent(In) :: Ltau
          Integer    ::  i, N, Nt
          Character (len=64) ::  Filename
          Character (len=:), allocatable ::  Channel


          ! Scalar observables
          Allocate ( Obs_scal(8) )
          Do I = 1,Size(Obs_scal,1)
            N = 1
            select case (I)
            case (1)
              Filename = "Kin"
            case (2)
              Filename = "Pot"
            case (3)
              Filename = "Part"
            case (4)
              Filename = "Ener"
            case (5)
              Filename = "Q"
            case (6)
              Filename = "Q2"
            case (7)
              Filename = "QB"
            case (8)
              N = Ltrot/2 + 1;   Filename = "QQ"
            case default
              Write(6,*) ' Error in Alloc_obs '
            end select
            Call Obser_Vec_make(Obs_scal(I),N,Filename)
          enddo

          ! Equal time correlators
          Allocate ( Obs_eq(2) )
          Do I = 1,Size(Obs_eq,1)
            select case (I)
            case (1)
              Filename = "Green"
            case (2)
              Filename = "Den"
            case default
              Write(6,*) ' Error in Alloc_obs '
            end select
            Nt = 1
            Channel = '--'
            Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
          enddo

          If (Ltau == 1) then
            ! Time-displaced correlators
            Allocate ( Obs_tau(2) )
            Do I = 1,Size(Obs_tau,1)
              select case (I)
              case (1)
                Channel = 'P' ; Filename = "Green"
              case (2)
                Channel = 'PH'; Filename = "Den"
              case default
                Write(6,*) ' Error in Alloc_obs '
              end select
              Nt = Ltrot+1-2*Thtrot
              Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
            enddo
          endif

        End Subroutine Alloc_obs

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Computes equal time observables
!> @details
!> @param [IN] Gr   Complex(:,:,:)
!> \verbatim
!>  Green function: Gr(I,J,nf) = <c_{I,nf } c^{dagger}_{J,nf } > on time slice ntau
!> \endverbatim
!> @param [IN] Phase   Complex
!> \verbatim
!>  Phase
!> \endverbatim
!> @param [IN] Ntau Integer
!> \verbatim
!>  Time slice
!> \endverbatim
!-------------------------------------------------------------------
        subroutine Obser(nsigma, dest_scal, dest_local, dest_eq, GR,Phase,Ntau, Mc_step_weight)

          Use Predefined_Obs

          Implicit none

          Type(Fields), intent(in) :: nsigma
          Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
          Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
          Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
          Integer,                   INTENT(IN) :: Ntau
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight

          !Local
          Complex (Kind=Kind(0.d0)), allocatable :: GRC(:,:,:)
          Complex (Kind=Kind(0.d0)) :: ZP, ZS
          Complex (Kind=Kind(0.d0)) :: ZB, ZBsum, ZQB, Zkin, Zpot, Zrho, Zener
          Real    (Kind=Kind(0.d0)) :: q, q_next, Qsum, Q2sum, dQ2sum, QQ(Ltrot/2+1)
          Integer :: I, b, n, k, nt

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))

          ZS = ZS*Mc_step_weight

          allocate(GRC(Ndim,Ndim,N_FL))
          
          Call Predefined_Obs_GRC(GR, GRC)
          ! GRC(i,j,nf) = < c^{dagger}_{i,nf } c_{j,nf } >

          ! Compute scalar observables
          Do I = 1,Size(dest_scal,1)
             dest_scal(I)%N         =  dest_scal(I)%N + 1
             dest_scal(I)%Ave_sign  =  dest_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo

          ! Own formulas: the bond kinetic energy from the Green function, and the phonon from the fields alone
          ZBsum = cmplx(0.d0, 0.d0, kind(0.D0)); ZQB = ZBsum
          Qsum = 0.d0; Q2sum = 0.d0; dQ2sum = 0.d0; QQ = 0.d0
          Do b = 1,N_bond
             n = N_site_op + b
             q = real(nsigma%f(n,Ntau), kind(0.d0))
             ZB    = real(N_SUN, kind(0.d0)) * (GRC(b,b+1,1) + GRC(b+1,b,1))
             ZBsum = ZBsum + ZB
             ZQB   = ZQB + q*ZB
             Qsum  = Qsum  + q
             Q2sum = Q2sum + q*q
             Do k = 0,Ltrot/2
                nt = Ntau + k; If (nt > Ltrot) nt = nt - Ltrot
                q_next = real(nsigma%f(n,nt), kind(0.d0))
                QQ(k+1) = QQ(k+1) + q*q_next
                If (k == 1) dQ2sum = dQ2sum + (q_next - q)**2
             Enddo
          Enddo
          Zkin = -Ham_T*ZBsum
          ! Predefined helpers: U/2 sum_i (n_i - 1)^2 = U sum_i n_up n_down - U/2 (N - Ndim)
          Zrho = Predefined_Obs_density(GRC, owner_slot=dest_scal(3)%owner_slot) * real(N_SUN, kind(0.d0))
          Zpot = Ham_U*Predefined_Obs_onsite_pair(GRC, 1, 1, owner_slot=dest_scal(2)%owner_slot) &
               & - 0.5d0*Ham_U*(Zrho - real(Ndim, kind(0.d0)))
          ! Total energy, with the kinetic energy of the phonon 1/(2 dtau) - M/(2 dtau^2) (Q(tau+1) - Q(tau))^2 per bond
          Zener = Zkin + Zpot + Ham_lambda*ZQB + 0.5d0*Ham_K*Q2sum &
               &  + real(N_bond, kind(0.d0))/(2.d0*Dtau) - Ham_M/(2.d0*Dtau**2)*dQ2sum

          dest_scal(1)%Obs_vec(1) = dest_scal(1)%Obs_vec(1) + Zkin  * ZP*ZS
          dest_scal(2)%Obs_vec(1) = dest_scal(2)%Obs_vec(1) + Zpot  * ZP*ZS
          dest_scal(3)%Obs_vec(1) = dest_scal(3)%Obs_vec(1) + Zrho  * ZP*ZS
          dest_scal(4)%Obs_vec(1) = dest_scal(4)%Obs_vec(1) + Zener * ZP*ZS
          dest_scal(5)%Obs_vec(1) = dest_scal(5)%Obs_vec(1) + Qsum/real(N_bond, kind(0.d0))  * ZP*ZS
          dest_scal(6)%Obs_vec(1) = dest_scal(6)%Obs_vec(1) + Q2sum/real(N_bond, kind(0.d0)) * ZP*ZS
          dest_scal(7)%Obs_vec(1) = dest_scal(7)%Obs_vec(1) + ZQB   * ZP*ZS
          dest_scal(8)%Obs_vec(:) = dest_scal(8)%Obs_vec(:) + QQ(:)/real(N_bond, kind(0.d0)) * ZP*ZS

          ! Compute equal-time correlations
          Call Predefined_Obs_eq_Green_measure( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, dest_eq(1) )
          Call Predefined_Obs_eq_Den_measure  ( Latt, Latt_unit, List, GR, GRC, N_SUN, ZS, ZP, dest_eq(2) )

          deallocate(GRC)
        end Subroutine Obser


!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Computes time displaced  observables
!> @details
!> @param [IN] NT, Integer
!> \verbatim
!>  Imaginary time
!> \endverbatim
!> @param [IN] GT0, GTT, G00, GTT,  Complex(:,:,:)
!> \verbatim
!>  Green functions:
!>  GT0(I,J,nf) = <T c_{I,nf }(tau) c^{dagger}_{J,nf }(0  )>
!>  G0T(I,J,nf) = <T c_{I,nf }(0  ) c^{dagger}_{J,nf }(tau)>
!>  G00(I,J,nf) = <T c_{I,nf }(0  ) c^{dagger}_{J,nf }(0  )>
!>  GTT(I,J,nf) = <T c_{I,nf }(tau) c^{dagger}_{J,nf }(tau)>
!> \endverbatim
!> @param [IN] Phase   Complex
!> \verbatim
!>  Phase
!> \endverbatim
!-------------------------------------------------------------------
        Subroutine ObserT(nsigma, dest_tau, NT,  GT0,G0T,G00,GTT, PHASE,  Mc_step_weight)

          Use Predefined_Obs

          Implicit none

          Type(Fields), intent(in) :: nsigma
          Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
          Integer         , INTENT(IN) :: NT
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL),G0T(Ndim,Ndim,N_FL),G00(Ndim,Ndim,N_FL),GTT(Ndim,Ndim,N_FL)
          Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
          Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight
          
          !Locals
          Complex (Kind=Kind(0.d0)) :: ZP, ZS

          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS * Mc_step_weight

          ! Compute observables
          Call Predefined_Obs_tau_Green_measure( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, dest_tau(1) )
          Call Predefined_Obs_tau_Den_measure  ( Latt, Latt_unit, List, NT, GT0,G0T,G00,GTT, N_SUN, ZS, ZP, dest_tau(2) )

        end Subroutine OBSERT
        
    end submodule ham_Bond_Phonon_smod
