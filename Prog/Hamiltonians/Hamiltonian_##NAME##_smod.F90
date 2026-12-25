!  Copyright (C) 2022 The ALF project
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
!> This File is a template for defining new models. 
!> One can define a new model class by copying this file, replacing all occurrences
!> of ##NAME## (also in the file name) by the Hamiltonian name, populating the subroutines below as needed
!> and adding the Hamiltonian name to the file Prog/Hamiltonians.list.
!> The input parameters are declared between the "PARAMETERS START" and "PARAMETERS END" lines, one namelist per
!> block: add, change or remove parameters there, the code that reads them is generated.
!> The test testsuite/Model.tests/template_builds.py builds a copy made this way.

!> @details
!> The public variables of this module are the following
!>
!>
!> @param [public] OP_V
!> \verbatim
!> Type (Operator), dimension(:,:), allocatable
!> List of operators of type=1,2 and 3 describing the sequence of interactions on a time slice.
!> The first index runs over this sequence. The second corresponds to the flavor index.  \endverbatim
!>
!> @param [public] OP_T
!> \verbatim
!> Type (Operator), dimension(:,:), allocatable
!> Sequence of  operators  accounting for the  hopping on a  time slice. This can include  various
!> checkerboard decompositions. The first index runs over this sequence. The second corresponds to
!> the flavor index. \endverbatim
!> *  The progagation reads:
!> \f$ \prod_{\tau} \; \;  \prod_{n=1}^{N_V}e^{V_n(\tau)}  \prod_{n=1}^{N_T}e^{T_n}  \f$.  That is
!> first the hopping and then the potential energy.
!>
!>@param [public] WF_L
!> \verbatim Type (WaveFunction), dimension(:),   allocatable
!> Left trial wave function.  \endverbatim
!>
!> @param [public] WF_R
!> \verbatim Type (WaveFunction), dimension(:),   allocatable
!> Right trial wave function.   For both wave functions the index runs over the flavor index. \endverbatim
!>
!> @param [in] nsigma (explicit argument, inout for proposals)
!> \verbatim Type(Fields)
!> Contains all auxiliary fields in the variable f(:,:). The first index runs through the operator
!> sequence. The second through the time slices.   \endverbatim
!
!> @param [public]  Ndim
!> \verbatim Integer
!> Total number of orbitals. e.g. # unit cells * # orbitals per unit cell.  \endverbatim
!
!> @param [public]  N_FL
!> \verbatim Integer
!> # of flavors.  Propagation is block diagonal in flavors.  \endverbatim
!
!> @param [public]  N_SUN
!> \verbatim Integer
!> # of colors.  Propagation is color independent.  \endverbatim
!>
!> @param [public] Ltrot
!> \verbatim Integer
!> Available measurment interval in units of Delta Tau. \endverbatim
!>
!> @param [public] Thtrot
!>  \verbatim Integer
!> Effective projection parameter in units of Delta Tau.  (Only relevant if projective option is turned on) \endverbatim
!>
!> @param [public] Projector
!> \verbatim Logical
!> Flag for projector. If true then the total number of time slices will correspond to Ltrot + 2*Thtrot \endverbatim
!>
!> @param [public] Group_Comm
!> \verbatim Integer
!> Defines MPI communicator  \endverbatim
!
!> @param [public] Symm
!> \verbatim Logical  \endverbatim
!> If set to true then the green functions will be symmetrized
!> before being  sent to the Obser, ObserT subroutines.
!> In particular, the transformation,  \f$ \tilde{G} =  e^{-\Delta \tau T /2 } G e^{\Delta \tau T /2 } \f$
!> will be carried out  and \f$ \tilde{G} \f$  will be sent to the Obser and ObserT subroutines.  Note that
!> if you want to use this  feature, then you have to be sure the hopping and interaction terms are decomposed
!> symmetrically. If Symm is true, the propagation reads:
!> \f$ \prod_{\tau} \; \;  \prod_{n=N_T}^{1}e^{T_n/2} \prod_{n=1}^{N_V}e^{V_n(\tau)}  \prod_{n=1}^{N_T}e^{T_n/2}  \f$
!>
!>
!> @par Write access
!> The model variables above are PROTECTED in Hamiltonian_main. A Hamiltonian, being a
!> submodule, sets them in Ham_set; the rest of the code can only read them.
!>
!> You still have to add some docu for the other private variables in this module.
!>
!--------------------------------------------------------------------

    submodule (Hamiltonian_main) ham_##NAME##_smod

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
      
      type, extends(ham_base) :: ham_##NAME##
      contains
        ! Set Hamiltonian-specific procedures
        procedure, nopass :: Ham_Set
        procedure, nopass :: Alloc_obs
        procedure, nopass :: Obser
        procedure, nopass :: ObserT
        ! procedure, nopass :: ##PROCEDURE_NAME##  ! Some other procedure defined in ham_base
        procedure, nopass :: write_parameters_hdf5
        procedure, nopass :: model_identity
      end type ham_##NAME##

      !#PARAMETERS START# VAR_lattice
      Character (len=64) :: Model = '##NAME##'  ! Value not relevant
      Character (len=64) :: Lattice_type = 'Square'
      Integer            :: L1 = 6   ! Length in direction a_1
      Integer            :: L2 = 6   ! Length in direction a_2
      !#PARAMETERS END#

      ! A line that starts with "!" names a variable of Hamiltonian_main: it is read, but not declared here.
      !#PARAMETERS START# VAR_Model_Generic
      !Integer              :: N_SUN        = 2        ! Number of colors
      !Integer              :: N_FL         = 1        ! Number of flavors
      real(Kind=Kind(0.d0)) :: Dtau         = 0.1d0    ! Thereby Ltrot=Beta/dtau
      real(Kind=Kind(0.d0)) :: Beta         = 5.d0     ! Inverse temperature
      logical               :: Checkerboard = .true.   ! Whether checkerboard decomposition is used
      !logical              :: Symm         = .true.   ! Whether symmetrization takes place
      !logical              :: Projector    = .false.  ! Whether the projective algorithm is used
      real(Kind=Kind(0.d0)) :: Theta        = 10.d0    ! Projection parameter
      !#PARAMETERS END#

      !#PARAMETERS START# VAR_##NAME##
      real(Kind=Kind(0.d0)) :: Ham_T        = 1.d0     ! Hopping parameter
      !#PARAMETERS END#

      Type (Lattice),       target :: Latt
      Type (Unit_cell),     target :: Latt_unit
      Type (Hopping_Matrix_type), Allocatable :: Hopping_Matrix(:)
      Integer, allocatable :: List(:,:), Invlist(:,:)  ! For orbital structure of Unit cell

    contains
      
      module Subroutine Ham_Alloc_##NAME##
        allocate(ham_##NAME##::ham)
      end Subroutine Ham_Alloc_##NAME##

! Dynamically generated on compile time from parameters list.
! Supplies the subroutines read_parameters and write_parameters_hdf5.
#include "Hamiltonian_##NAME##_read_write_parameters.F90"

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

          integer                :: ierr, nf, unit_info
          Character (len=64)     :: file_info


          Integer        :: irank_g, igroup
          irank_g = comm_rank(Group_Comm)
          igroup  = comm_world_rank()/comm_size(Group_Comm)

!           ! From dynamically generated file "Hamiltonian_##NAME##_read_write_parameters.F90"
!           call read_parameters()
! 
!           Ltrot = Ham_Trotter_slices(beta, dtau, "Beta")
!           Thtrot = 0
!           if (Projector) Thtrot = Ham_Trotter_slices(theta, dtau, "Theta")
!           Ltrot = Ltrot+2*Thtrot
! 
!           ! Setup the Bravais lattice
!           call Ham_Latt
! 
!           ! Setup the hopping / single-particle part
!           call Ham_Hop
! 
!           ! Setup the interaction.
!           call Ham_V
! 
!           ! Setup the trival wave function, in case of a projector approach
!           if (Projector) Call Ham_Trial()

          If (Irank_g == 0) then
             File_info = Tempering_folder(igroup)//"info"
             Open(newunit=unit_info, file=file_info, status="unknown", position="append")
!              Write(unit_info,*) '====================================='
!              Write(unit_info,*) 'Model is      :  ##NAME##'
!              Write(unit_info,*) 'Lattice is    : ', Lattice_type
!              Write(unit_info,*) '# unit cells  : ', Latt%N 
!              Write(unit_info,*) '# of orbitals : ', Latt_unit%Norb
!              Write(unit_info,*) 'Checkerboard  : ', Checkerboard
!              Write(unit_info,*) 'Symm. decomp  : ', Symm
!              if (Projector) then
!                 Write(unit_info,*) 'Projective version'
!                 Write(unit_info,*) 'Theta         : ', Theta
!                 Write(unit_info,*) 'Tau_max       : ', beta
!              else
!                 Write(unit_info,*) 'Finite temperture version'
!                 Write(unit_info,*) 'Beta          : ', Beta
!              endif
!              Write(unit_info,*) 'dtau,Ltrot_eff: ', dtau,Ltrot
!              Call Ham_Trotter_warn(unit_info, Beta, dtau, 'Beta')
!              if (Projector) Call Ham_Trotter_warn(unit_info, Theta, dtau, 'Theta')
!              Write(unit_info,*) 'N_SUN         : ',   N_SUN
!              Write(unit_info,*) 'N_FL          : ', N_FL
!              if (Projector) then
!                 Do nf = 1,N_FL
!                    Write(unit_info,*) 'Degen of right trial wave function: ', WF_R(nf)%Degen
!                    Write(unit_info,*) 'Degen of left  trial wave function: ', WF_L(nf)%Degen
!                 enddo
!              endif
             Close(unit_info)
          Endif
        end Subroutine Ham_Set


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


!           ! Scalar observables
!           Allocate ( Obs_scal(4) )
!           Do I = 1,Size(Obs_scal,1)
!             select case (I)
!             case (1)
!               N = 1;   Filename = "Kin"
!             case (2)
!               N = 1;   Filename = "Pot"
!             case (3)
!               N = 1;   Filename = "Part"
!             case (4)
!               N = 1;   Filename = "Ener"
!             case default
!               Write(6,*) ' Error in Alloc_obs '
!             end select
!             Call Obser_Vec_make(Obs_scal(I),N,Filename)
!           enddo
! 
!           ! Equal time correlators
!           Allocate ( Obs_eq(3) )
!           Do I = 1,Size(Obs_eq,1)
!             select case (I)
!             case (1)
!               Filename = "Green"
!             case (2)
!               Filename = "SpinZ"
!             case (3)
!               Filename = "Den"
!             case default
!               Write(6,*) ' Error in Alloc_obs '
!             end select
!             Nt = 1
!             Channel = '--'
!             Call Obser_Latt_make(Obs_eq(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
!           enddo
! 
!           If (Ltau == 1) then
!             ! Time-displaced correlators
!             Allocate ( Obs_tau(3) )
!             Do I = 1,Size(Obs_tau,1)
!               select case (I)
!               case (1)
!                 Channel = 'P' ; Filename = "Green"
!               case (2)
!                 Channel = 'PH'; Filename = "SpinZ"
!               case (3)
!                 Channel = 'PH'; Filename = "Den"
!               case default
!                 Write(6,*) ' Error in Alloc_obs '
!               end select
!               Nt = Ltrot+1-2*Thtrot
!               If(Projector) Channel = 'T0'
!               Call Obser_Latt_make(Obs_tau(I), Nt, Filename, Latt, Latt_unit, Channel, dtau)
!             enddo
!           endif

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
          Complex (Kind=Kind(0.d0)) :: ZK
          Complex (Kind=Kind(0.d0)) :: ZP, ZS
          ! Add local variables as needed

          Call Obs_weights(Phase, Mc_step_weight, ZP, ZS)

          allocate(GRC(Ndim,Ndim,N_FL))
          
          Call Predefined_Obs_GRC(GR, GRC)
          ! GRC(i,j,nf) = < c^{dagger}_{i,nf } c_{j,nf } >

          ! Compute scalar observables (the Predefined_Obs helpers: Predefined_Obs_density, Predefined_Obs_onsite_pair,
          ! Predefined_Hoppings_Compute_Kin, ...). If Obser and ObserT read GR only through the helpers, call
          ! Predefined_Obs_set_helpers_only() in Alloc_obs: a device build may then measure the model on the device.
          ! A sample enters as value*ZP*ZS (Obs_weights, above). The helpers count their own observables; what the model
          ! adds itself is counted with Call Obs_count_sign(dest_scal, ZS).


          ! Compute equal-time correlations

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
          ! Add local variables as needed

          Call Obs_weights(Phase, Mc_step_weight, ZP, ZS)

          ! Compute observables. Count what the model adds itself with Call Obs_count_sign(<observables>, ZS, NT).

        end Subroutine OBSERT
        
    end submodule ham_##NAME##_smod
