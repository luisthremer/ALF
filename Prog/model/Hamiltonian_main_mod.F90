!  Copyright (C) 2016 - 2026 The ALF project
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
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de 
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> This module defines the interface between the Hamiltonians (= model and observables definition) and
!> the Monte Carlo core. Hamiltonians are defined as submodules of this module. The Monte Carlo core
!> has only access to public members of this module. For defining a new Hamiltonian named <new_ham_name>, 
!> the user has to create the file Hamiltonians/Hamiltonian_<new_ham_name>_smod.F90 and add the line
!> <new_ham_name> to Hamiltonians.list.

!> @details
!> The public variables of this module are the following
!>
!>
!> @param [public] ham
!> \verbatim
!> class(ham_base), allocatable
!> Object that contains all the Hamiltonian-specific procedures needed by the Monte Carlo core.
!> The procedures can be overloaded in the Hamiltonians. \endverbatim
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
!> @param [public] S0_slice_local
!> \verbatim Logical
!> .true. if ham%S0(n,nt,Hs_new) depends on no field of slice nt other than field n (fields of other
!> slices may enter). Then all proposals of one sequential pass over a slice may be drawn before
!> any of its updates (device vertex-block pass). Default .false. (always safe); a model sets it
!> in Ham_set only where its S0 has this property. Checked against the model's S0 by the test
!> 70-S0-slice-local (ADR 0010). \endverbatim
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
!> Op_V, Op_T, WF_L, WF_R, Calc_Fl, Calc_Fl_map, Ndim, N_FL, N_FL_eff, N_SUN, Ltrot, Thtrot,
!> Projector, Group_Comm, Symm, reconstruction_needed, S0_slice_local, host_parallel_safe and
!> needs_global_tau_moves are PUBLIC, PROTECTED: every module can
!> read them, but only this module and its submodules (the Hamiltonians) can change them.
!> They are fixed once Ham_set and Setup_flavor_map have run. The Monte Carlo core sets
!> Group_Comm with Set_Group_Comm and releases the model with Clear_Ham_state. Unit tests that
!> build a model without a Hamiltonian use Set_model_for_testing.
!> Fields and continuous-update caches belong to the walker. The model object ham is shared.
!>
!> You still have to add some docu for the other private variables in this module.
!>
!--------------------------------------------------------------------


! nvfortran (PGI) wrongly rejects ALLOCATE/DEALLOCATE of PROTECTED module arrays in submodules,
! although submodules access them by host association (Fortran 2008). For nvfortran the arrays are
! therefore not protected; the other compilers still enforce the read-only rule.
#if defined(__PGI) || defined(__NVCOMPILER)
#define PROTECTED_ARRAY
#else
#define PROTECTED_ARRAY , protected
#endif

    Module Hamiltonian_main
      Use runtime_error_mod, only: Terminate_on_error, ERROR_HAMILTONIAN, Is_finite
      Use comm_mod, only: is_root, comm_allreduce_sum_i4, comm_barrier
      Use files_mod, only: str_to_upper
      Use Operator_mod, only: Operator, Op_V_is_symmetric, Op_clear
      Use WaveFunction_mod, only: WaveFunction, WF_clear
      Use flavour_symmetry_mod, only: Flavour_symmetry_find, Flavour_symmetry_clear, Flavour_symmetry_on, Flavour_weight, flavour_rule
      Use Predefined_Obs_Recon, only: Predefined_Obs_reconstruct, Predefined_Obs_reconstruct_tau
      Use Observables, only: observable_set, Obser_Vec, Obser_Latt, Obser_Latt_Local, &
           &                 Obser_Vec_Init, Obser_Latt_Init, Obser_Latt_Local_Init, &
           &                 Print_bin_Vec, Print_bin_Latt, Print_bin_Latt_Local
      Use Fields_mod, only: Fields
      use iso_fortran_env, only: output_unit, error_unit, int64
      
    Use Random_Wrap, only: legacy_rng_t
    Implicit none
    
    private
    public :: Alloc_Ham, ham_base, ham, LOG_T0_REJECTED, Validate_Ham_Variables
    public :: Ham_Trotter_slices, Ham_Trotter_warn
    public :: Setup_flavor_map, Clear_Ham_state, Set_Group_Comm, Set_model_for_testing
    public :: Setup_observable_owners, Clear_observable_owners, Observable_owner_bounds, Observable_destination
    public :: Observable_host_bytes, Pool_observables
    public :: Obs_scal, Obs_eq, Obs_tau, Obs_local   ! read by the device variant of the slot measure (Predefined_Obs helpers)
      
      ! Sentinel value for rejected global moves in log scale
      Real (Kind=Kind(0.d0)), parameter :: LOG_T0_REJECTED = -huge(1.d0)
      
      ! Sentinel value for uninitialized integer Hamiltonian variables
      Integer, parameter, private :: HAM_VAR_UNSET_INT = -huge(0)

      ! Set to .True. to override the symmetric decomposition check in Ham_Set_base
      Logical, private :: override_symmetric_decomposition_check = .False.
      
      type ham_base
      contains
        procedure, nopass :: ham_set => ham_set_base
        procedure, nopass :: Alloc_obs => Alloc_obs_base
        procedure, nopass :: Obser => Obser_base
        procedure, nopass :: ObserT => ObserT_base
        procedure, nopass :: Pr_obs => Pr_obs_base
        procedure, nopass :: Init_obs => Init_obs_base
        procedure, nopass :: Global_move_tau => Global_move_tau_base
        procedure, nopass :: Global_MALA_move_tau => Global_MALA_move_tau_base
        procedure, nopass :: Hamiltonian_set_nsigma => Hamiltonian_set_nsigma_base
        procedure, nopass :: Overide_global_tau_sampling_parameters => Overide_global_tau_sampling_parameters_base
        procedure, nopass :: Global_move => Global_move_base
        procedure, nopass :: Global_MALA_move => Global_MALA_move_base
        procedure, nopass :: Global_move_log_T0 => Global_move_log_T0_base
        procedure, nopass :: Delta_S0_global => Delta_S0_global_base
        procedure, nopass :: Get_Delta_S0_global => Get_Delta_S0_global_base
        procedure, nopass :: S0 => S0_base
        procedure, nopass :: Ham_Langevin_HMC_S0 => Ham_Langevin_HMC_S0_base
        procedure, nopass :: Ham_Langevin_HMC_S0_single => Ham_Langevin_HMC_S0_single_base
        procedure, nopass :: weight_reconstruction => weight_reconstruction_base
        procedure, nopass :: GR_reconstruction => GR_reconstruction_base
        procedure, nopass :: GRT_reconstruction => GRT_reconstruction_base
        procedure, nopass :: Apply_B_HMC => Apply_B_HMC_base
        procedure, nopass :: write_parameters_hdf5 => write_parameters_hdf5_base
        procedure, nopass :: model_identity => model_identity_base
      end type ham_base
      
      class(ham_base), allocatable :: ham

      Type (Operator),     dimension(:,:), allocatable, public PROTECTED_ARRAY :: Op_V
      Type (Operator),     dimension(:,:), allocatable, public PROTECTED_ARRAY :: Op_T
      Type (WaveFunction), dimension(:),   allocatable, public PROTECTED_ARRAY :: WF_L
      Type (WaveFunction), dimension(:),   allocatable, public PROTECTED_ARRAY :: WF_R
      Logical            , dimension(:),   allocatable, public PROTECTED_ARRAY :: Calc_Fl
      Integer            , dimension(:),   allocatable, public PROTECTED_ARRAY :: Calc_Fl_map
      Integer      , public, protected        :: Ndim
      Integer      , public, protected        :: N_FL, N_FL_eff
      Integer      , public, protected        :: N_SUN
      Integer      , public, protected        :: Ltrot
      Integer      , public, protected        :: Thtrot
      Logical      , public, protected        :: Projector
      Integer      , public, protected        :: Group_Comm
      Logical      , public, protected        :: Symm
      Logical      , public, protected        :: reconstruction_needed
      Logical      , public, protected        :: S0_slice_local = .false.   ! ADR 0010
      ! Explicit promise for concurrent host stabilisation and equal-time measurements:
      ! model state is read-only, writes go to arguments, no random draws, I/O or collectives.
      Logical      , public, protected        :: host_parallel_safe = .false.
      !> A model sets it in Ham_set if some of its fields are moved by Global_move_tau only: the run needs Global_tau_moves.
      Logical      , public, protected        :: needs_global_tau_moves = .false.


      ! Every walker owns a set. The model allocation Obs_* gives the layout and
      ! receives the sum of the sets at the end of a bin. The directory
      ! borrows each walker's pointer from setup until device teardown.
      Type, public :: observable_owner
         Type(observable_set), pointer :: data => null()
      End Type observable_owner
      Type(observable_owner), allocatable :: owner_directory(:)

      Type (Obser_Vec       ), dimension(:), allocatable :: Obs_scal
      Type (Obser_Latt_local), dimension(:), allocatable :: Obs_local
      Type (Obser_Latt      ), dimension(:), allocatable :: Obs_eq
      Type (Obser_Latt      ), dimension(:), allocatable :: Obs_tau


#include "Hamiltonians_interface.h"
!!$      This file will  be dynamically generated and appended
!!$      interface
!!$         module subroutine Ham_Alloc_Kondo()
!!$         end subroutine Ham_Alloc_Kondo
!!$         module subroutine Ham_Alloc_Hubbard()
!!$         end subroutine Ham_Alloc_Hubbard
!!$         module subroutine Ham_Alloc_Hubbard_Plain_Vanilla()
!!$         end subroutine Ham_Alloc_Hubbard_Plain_Vanilla
!!$         module subroutine Ham_Alloc_tV()
!!$         end subroutine Ham_Alloc_tV
!!$         module subroutine Ham_Alloc_LRC()
!!$         end subroutine Ham_Alloc_LRC
!!$         module subroutine Ham_Alloc_Z2_Matter()
!!$         end subroutine Ham_Alloc_Z2_Matter
!!$      end interface
      
    contains

    subroutine Alloc_Ham(ham_name)
       Implicit none
       Character (len=64), intent(in) :: ham_name

       Select Case (str_to_upper(ham_name))
#include "Hamiltonians_case.h"
!!$       This file will be dynamically generated and appended
       Case default
          write(error_unit, '(A,A,A)') 'Hamiltonian ', trim(ham_name), ' not yet implemented!'
          CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
       end Select
       
       ! Initialize Hamiltonian variables to sentinel/safe default values
       Call Init_Ham_Variables()
    end subroutine Alloc_Ham
    
    !--------------------------------------------------------------------
    !> @brief
    !> Sets the Hamiltonian.
    !> @details
    !> This has to be overloaded in the Hamiltonian submodule.
    !--------------------------------------------------------------------
    subroutine Ham_Set_base()
      implicit none
      write(error_unit, *) 'Ham_set not defined!'
      CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    end subroutine Ham_Set_base
    
    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Single spin flip S0 ratio
    !> @details
    !> S0=exp(-S0(new))/exp(-S0(old)) where the new configuration correpsonds to the old one up to
    !> a spin flip of Operator n on time slice nt
    !> @details
    !--------------------------------------------------------------------
          Real (Kind=Kind(0.d0)) function S0_base(nsigma, n,nt,Hs_new)
            Implicit none
            !> Operator index
            Type(Fields), intent(in) :: nsigma
            Integer, Intent(IN) :: n
            !> Time slice
            Integer, Intent(IN) :: nt
            !> New local field on time slice nt and operator index n
            Complex (Kind=Kind(0.d0)), Intent(In) :: Hs_new
            
            S0_base = 1.d0
            If ( Op_V(n,1)%type == 1 ) then
               write(error_unit, *) 'function S0 not implemented'
               CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
            endif
            
          end function S0_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Specifiy the equal time and time displaced observables
    !> @details
    !--------------------------------------------------------------------
          Subroutine  Alloc_obs_base(Ltau)

             Implicit none
             !>  Ltau=1 if time displaced correlations are considered.
             Integer, Intent(In) :: Ltau
             write(error_unit, *) "Warning: Alloc_obs not implemented."
          End Subroutine Alloc_obs_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Global moves
    !>
    !> @details
    !>  This routine generates a
    !>  global update  and returns the propability T0_Proposal_ratio  =  T0( sigma_out-> sigma_in ) /  T0( sigma_in -> sigma_out)
    !> @param [IN] nsigma_old,  Type(Fields)
    !> \verbatim
    !>  Old configuration. The new configuration is stored in nsigma.
    !> \endverbatim
    !> @param [OUT]  T0_Proposal_ratio Real
    !> \verbatimam
    !>  T0_Proposal_ratio  =  T0( sigma_new -> sigma_old ) /  T0( sigma_old -> sigma_new)
    !> \endverbatim
    !> @param [OUT]  Size_clust Real
    !> \verbatim
    !>  Size of cluster that will be flipped.
    !> \endverbatim
    !-------------------------------------------------------------------
          Subroutine Global_move_base(nsigma, rng, T0_Proposal_ratio, nsigma_old, size_clust)

             Implicit none
            Type(Fields), intent(inout) :: nsigma
            Type(legacy_rng_t), intent(inout) :: rng
             Real (Kind=Kind(0.d0)), intent(out) :: T0_Proposal_ratio, size_clust
             Type (Fields),  Intent(IN)  :: nsigma_old

             write(error_unit, *) 'Global_move not implemented'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)

          End Subroutine Global_move_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Proposes a global move in space and time, returning the proposal ratio on logarithmic scale
    !>
    !> @details
    !> This subroutine wraps around Global_move to keep T0_Proposal_ratio on a logarithmic scale,
    !> avoiding numerical over/underflow issues for very small or very large proposal ratios.
    !> Following the same pattern as Get_Delta_S0_global, which wraps Delta_S0_global.
    !>
    !> @param [OUT] Log_T0_Proposal_ratio Real
    !> \verbatim
    !>  Log_T0_Proposal_ratio = log(T0_Proposal_ratio)
    !>                        = log( T0( sigma_new -> sigma_old ) / T0( sigma_old -> sigma_new) )
    !>  If T0_Proposal_ratio is zero or negative, returns -huge(1.d0)
    !> \endverbatim
    !> @param [IN] nsigma_old,  Type(Fields)
    !> \verbatim
    !>  Old configuration. The new configuration is stored in nsigma.
    !> \endverbatim
    !> @param [OUT] Size_clust Real
    !> \verbatim
    !>  Size of cluster that will be flipped.
    !> \endverbatim
    !-------------------------------------------------------------------
          Subroutine Global_move_log_T0_base(nsigma, rng, Log_T0_Proposal_ratio, nsigma_old, size_clust)

             Implicit none
            Type(Fields), intent(inout) :: nsigma
            Type(legacy_rng_t), intent(inout) :: rng
             Real (Kind=Kind(0.d0)), intent(out) :: Log_T0_Proposal_ratio, size_clust
             Type (Fields),  Intent(IN)  :: nsigma_old

             Logical, save              :: warning_printed = .False.
             Real (Kind=Kind(0.d0))     :: T0_Proposal_ratio
             Real (Kind=Kind(0.d0))     :: min_safe_T0, max_safe_T0

             ! Call the Hamiltonian's (possibly overridden) Global_move implementation
             Call ham%Global_move(nsigma, rng, T0_Proposal_ratio, nsigma_old, size_clust)

             ! Define safe range for T0_Proposal_ratio to avoid extreme log values
             ! Using sqrt of machine limits keeps log(T0) within roughly [-354, 354] in double precision
             min_safe_T0 = sqrt(tiny(1.d0))
             max_safe_T0 = sqrt(huge(1.d0))

             ! Convert to logarithmic scale
             if (T0_Proposal_ratio > 0.d0) then
                Log_T0_Proposal_ratio = log(T0_Proposal_ratio)

                ! Warn if T0_Proposal_ratio approaches the limits of double precision
                if (.not. warning_printed .and. (T0_Proposal_ratio < min_safe_T0 .or. T0_Proposal_ratio > max_safe_T0)) then
                   write(error_unit,*)
                   write(error_unit,*) "WARNING:       Global_move produces T0_Proposal_ratio outside safe range!"
                   write(error_unit,*) "T0_Proposal_ratio = ", T0_Proposal_ratio
                   write(error_unit,*) "Safe range: [", min_safe_T0, ",", max_safe_T0, "]"
                   write(error_unit,*) "This may cause numerical issues. Hamiltonian implementations should override"
                   write(error_unit,*) "Global_move_log_T0 to compute log(T0_Proposal_ratio) directly in a numerically safe way."
                   write(error_unit,*) "Suppressing further warnings."
                   write(error_unit,*)
                   warning_printed = .True.
                endif
             else
                ! For T0_Proposal_ratio <= 0, return a very negative number
                Log_T0_Proposal_ratio = LOG_T0_REJECTED
             endif

          End Subroutine Global_move_log_T0_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Computes the ratio exp(S0(new))/exp(S0(old))
    !>
    !> @details
    !> This function computes the ratio \verbatim  e^{-S0(nsigma)}/e^{-S0(nsigma_old)} \endverbatim
    !> @param [IN] nsigma_old,  Type(Fields)
    !> \verbatim
    !>  Old configuration. The new configuration is stored in nsigma.
    !> \endverbatim
    !-------------------------------------------------------------------
          Real (Kind=kind(0.d0)) Function Delta_S0_global_base(nsigma, Nsigma_old)

             !  This function computes the ratio:  e^{-S0(nsigma)}/e^{-S0(nsigma_old)}
             Implicit none

             ! Arguments
            Type(Fields), intent(in) :: nsigma
             Type (Fields),  INTENT(IN) :: nsigma_old

             Logical, save              :: first_call=.True.
             integer                    :: field_id, tau
             Type (Fields)              :: step
             Real (kind=kind(0.0d0))    :: log_ratio, ratio

             ! S0(step, n, tau, Hs_new) = exp(-S0(field n changed)) / exp(-S0(step)), all other fields as in step. The fields
             ! are changed one after the other from the old to the new configuration, so that every factor belongs to a
             ! configuration in between: a bare action that couples two changed fields is counted in full.
             ! Unchanged fields are left out: S0 of a two-valued field may take the flip for granted and not look at Hs_new.
             ! ham%S0, not S0_base: the Hamiltonian may provide its own.
             Call step%make_like(nsigma_old)
             step%f = nsigma_old%f
             log_ratio = 0.d0
             Delta_S0_global_base = 0.d0
             do tau=1,size(nsigma_old%f,2)
                do field_id=1,size(nsigma_old%f,1)
                   if (step%f(field_id,tau) == nsigma%f(field_id,tau)) cycle
                   ratio = ham%S0(step, field_id, tau, nsigma%f(field_id,tau))
                   if (.not. Is_finite(ratio)) then
                      write(error_unit,*) "Delta_S0_global: the bare-action ratio of a single field is not finite."
                      write(error_unit,*) "The Hamiltonian has to provide Get_Delta_S0_global, which returns the logarithm."
                      CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
                   endif
                   if (ratio <= 0.d0) return      ! a configuration of weight zero
                   log_ratio = log_ratio + log(ratio)
                   step%f(field_id,tau) = nsigma%f(field_id,tau)
                enddo
             enddo
             Delta_S0_global_base = exp(min(log_ratio, log(huge(1.d0))))

             if (first_call) then
                write(output_unit,*)
                write(output_unit,*) "ATTENTION:     The base implementation of Delta_S0_global is used!"
                write(output_unit,*) "This relies on a proper version of S0, but may be inefficient for some models."
                write(output_unit,*) "Consider overwriting this function to benefit from model specific properties."
                write(output_unit,*) "Suppressing further printouts of this message."
                write(output_unit,*)
                first_call=.False.
             endif

          end Function Delta_S0_global_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Computes the difference - S0(new) + S0(old)
    !>
    !> @details
    !> This function computes the difference \verbatim Delta_S0 = -S0(nsigma) + S0(nsigma_old) \endverbatim
    !> @param [IN] nsigma_old,  Type(Fields)
    !> \verbatim
    !>  Old configuration. The new configuration is stored in nsigma.
    !> \endverbatim
    !-------------------------------------------------------------------
          Real (Kind=kind(0.d0)) Function Get_Delta_S0_global_base(nsigma, Nsigma_old)

             !  This function computes the difference:  -S0(nsigma) + S0(nsigma_old)
             Implicit none

             ! Arguments
            Type(Fields), intent(in) :: nsigma
             Type (Fields),  INTENT(IN) :: nsigma_old

             Logical, save              :: first_call=.True.
             Real (kind=kind(0.0d0))    :: ratio

             ratio = ham%Delta_S0_global(nsigma, nsigma_old)
             if (ratio > 0.d0) then
                Get_Delta_S0_global_base = log(ratio) ! to avoid overflows we return the log of the ratio
             else
                Get_Delta_S0_global_base = -0.25d0*huge(1.d0) ! weight zero; finite, so that sums with it stay defined
             endif

             if (first_call) then
                write(output_unit,*)
                write(output_unit,*) "ATTENTION:     The base implementation of Get_Delta_S0_global is used!"
                write(output_unit,*) "NOTE: We are replacing Delta_S0_global by Get_Delta_S0_global to avoid overflows!"
                write(output_unit,*) "Consider overwriting this NEW function which returns log(Delta_S0_global)."
                write(output_unit,*) "Suppressing further printouts of this message."
                write(output_unit,*)
                first_call=.False.
             endif

          end Function Get_Delta_S0_global_base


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
          subroutine Obser_base(nsigma, dest_scal, dest_local, dest_eq, GR,Phase,Ntau, Mc_step_weight)

             Implicit none

            Type(Fields), intent(in) :: nsigma
            Type(Obser_Vec), allocatable, intent(inout) :: dest_scal(:)
            Type(Obser_Latt_Local), allocatable, intent(inout) :: dest_local(:)
            Type(Obser_Latt), allocatable, intent(inout) :: dest_eq(:)
             Complex (Kind=Kind(0.d0)), INTENT(IN) :: GR(Ndim,Ndim,N_FL)
             Complex (Kind=Kind(0.d0)), Intent(IN) :: PHASE
             Integer, INTENT(IN)          :: Ntau
             Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight
             Logical, save              :: first_call=.True.
             
             If  (first_call)    then 
                write(error_unit, *) "Warning: Obser not implemented."
                first_call=.false.
             endif
          end Subroutine Obser_base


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
          Subroutine ObserT_base(nsigma, dest_tau, NT, GT0, G0T, G00, GTT, PHASE, Mc_step_weight)
             Implicit none
    
            Type(Fields), intent(in) :: nsigma
            Type(Obser_Latt), allocatable, intent(inout) :: dest_tau(:)
             Integer         , INTENT(IN) :: NT
             Complex (Kind=Kind(0.d0)), INTENT(IN) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL)
             Complex (Kind=Kind(0.d0)), INTENT(IN) :: G00(Ndim,Ndim,N_FL), GTT(Ndim,Ndim,N_FL)
             Complex (Kind=Kind(0.d0)), INTENT(IN) :: Phase
             Real    (Kind=Kind(0.d0)), INTENT(IN) :: Mc_step_weight
             Logical, save              :: first_call=.True.
             
             If  (first_call)    then 
                write(error_unit, *) "Warning: ObserT not implemented."
                first_call=.false.
             endif
             
    
          end Subroutine ObserT_base

    Subroutine Observable_error(message, failing_group)
      Character(len=*), intent(in) :: message
      Integer, optional, intent(in) :: failing_group
      Write(error_unit,'(A)') 'Model observables: '//trim(message)
      Flush(error_unit)
      ! Only the collective empty-bin check guarantees participation of the entire group.
      If (present(failing_group)) Call comm_barrier(failing_group)
      Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
    End Subroutine Observable_error

    !> @brief Estimate the host storage of the enabled model bins on this rank.
    !> @details Includes descriptions, channel descriptors, mutable arrays, and
    !> the output set that receives their sum. Excludes shared geometry and scratch.
    Integer(int64) Function Observable_host_bytes(nw) result(bytes)
      Integer, intent(in) :: nw
      Integer :: i
      Integer(int64) :: sets, overhead
      Type(observable_set) :: layout
      Type(observable_owner) :: ref

      If (nw < 1) Call Observable_error('invalid walker count')
      bytes = 0_int64
      If (allocated(Obs_scal)) then
         Do i = 1, size(Obs_scal)
            Associate (v => Obs_scal(i))
               Call Add_bytes(int(storage_size(v)/8,int64), 1)
               Call Add_bytes(size(v%Obs_vec,kind=int64), storage_size(v%Obs_vec)/8)
               If (allocated(v%description)) Call Add_bytes(size(v%description,kind=int64), len(v%description))
            End associate
         Enddo
      Endif
      If (allocated(Obs_local)) then
         Do i = 1, size(Obs_local)
            Associate (v => Obs_local(i))
               Call Add_bytes(int(storage_size(v)/8 + len(v%Channel),int64), 1)
               Call Add_bytes(size(v%Obs_Latt,kind=int64), storage_size(v%Obs_Latt)/8)
            End associate
         Enddo
      Endif
      If (allocated(Obs_eq)) Call Lattice_bytes(Obs_eq)
      If (allocated(Obs_tau)) Call Lattice_bytes(Obs_tau)
      sets = int(nw,int64) + 1
      overhead = 2*storage_size(ref)/8 + storage_size(layout)/8
      If (bytes > huge(bytes)/sets) Call Observable_error('bin storage overflow')
      bytes = bytes*sets
      Call Add_bytes(int(nw,int64), int(overhead))
    Contains
      Subroutine Add_bytes(count, width)
        Integer(int64), intent(in) :: count
        Integer, intent(in) :: width
        If (width == 0) return
        If (count < 0 .or. count > (huge(bytes)-bytes)/width) Call Observable_error('channel storage overflow')
        bytes = bytes + count*width
      End Subroutine Add_bytes

      Subroutine Lattice_bytes(channels)
        Type(Obser_Latt), intent(in) :: channels(:)
        Integer :: j
        Do j = 1, size(channels)
           Associate (v => channels(j))
              Call Add_bytes(int(storage_size(v)/8 + len(v%Channel),int64), 1)
              Call Add_bytes(size(v%Obs_Latt,kind=int64), storage_size(v%Obs_Latt)/8)
              Call Add_bytes(size(v%Obs_Latt0,kind=int64), storage_size(v%Obs_Latt0)/8)
           End associate
        Enddo
      End Subroutine Lattice_bytes
    End Function Observable_host_bytes

    !> @brief Allocate one independent set per local walker in logical ID order.
    !> @details The directory is immutable between setup and teardown, including on
    !> changes of traversal order and group width.
    Subroutine Setup_observable_owners(owners, ids)
      Type(observable_owner), intent(inout) :: owners(:)
      Integer, intent(in) :: ids(:)
      Integer :: i, nw, stat
      Character(len=256) :: message

      nw = size(owners)
      If (allocated(owner_directory) .or. size(ids) /= nw .or. nw < 1) Call Observable_error('invalid setup')
      If (ids(1) < 0 .or. ids(1) > huge(0)-(nw-1)) Call Observable_error('invalid logical ID range')
      If (Observable_host_bytes(nw) < 0) Call Observable_error('invalid host storage')
      Allocate(owner_directory(ids(1):ids(1)+(nw-1)), stat=stat, errmsg=message)
      If (stat /= 0) Call Observable_error(message)
      Do i = 1, nw
         If (ids(i) /= ids(1)+(i-1) .or. associated(owners(i)%data)) Call Observable_error('invalid logical ID')
         Allocate(owners(i)%data, stat=stat, errmsg=message)
         If (stat /= 0) Call Observable_error(message)
         Call owners(i)%data%copy_layout(Obs_scal, Obs_local, Obs_eq, Obs_tau, i)
         owner_directory(ids(i))%data => owners(i)%data
      Enddo
    End Subroutine Setup_observable_owners

    !> @brief Local logical IDs in ascending order for bin-level work.
    !> @details Standalone slot tests without walker setup use the original set.
    Subroutine Observable_owner_bounds(first_id, last_id)
      Integer, intent(out) :: first_id, last_id
      first_id = 0
      last_id = 0
      If (.not. allocated(owner_directory)) return
      first_id = lbound(owner_directory,1)
      last_id = ubound(owner_directory,1)
    End Subroutine Observable_owner_bounds

    !> @brief Resolve a measurement lane's stable ID to its host destination.
    !> @details Null only without Setup_observable_owners: an isolated slot
    !> fixture, which reads the model arrays. QMC_init sets the owners up in every run.
    Function Observable_destination(logical_id) result(dest)
      Integer, intent(in) :: logical_id
      Type(observable_set), pointer :: dest
      Nullify(dest)
      If (.not. allocated(owner_directory)) return
      If (logical_id < lbound(owner_directory,1) .or. logical_id > ubound(owner_directory,1)) &
           & Call Observable_error('nonlocal logical ID')
      dest => owner_directory(logical_id)%data
    End Function Observable_destination

    !> @brief Release the walker and output sets after device teardown.
    !> @details Drop all borrowed references before freeing their targets.
    Subroutine Clear_observable_owners(owners)
      Type(observable_owner), intent(inout) :: owners(:)
      Type(observable_set) :: output
      Integer :: i
      Deallocate(owner_directory)
      Do i = 1, size(owners)
         If (.not.associated(owners(i)%data)) cycle
         Call owners(i)%data%release()
         Deallocate(owners(i)%data)
      Enddo
      Call move_alloc(Obs_scal,output%scal)
      Call move_alloc(Obs_local,output%local)
      Call move_alloc(Obs_eq,output%eq)
      Call move_alloc(Obs_tau,output%tau)
      Call output%release()
    End Subroutine Clear_observable_owners

    !> @brief Form a rank's raw model bin in stable logical ID order.
    !> @details All pending device contributions must have been flushed.
    !> The print routines still perform the only division and rank reduction.
    !> Collective validation applies to model channels only, independently of
    !> tempering acceptance.
    Subroutine Pool_observables()
      Integer :: id, bad_ranks
      Logical :: invalid

      invalid = .false.
      If (allocated(owner_directory)) then
         Call Reset_output()
         Do id = lbound(owner_directory,1), ubound(owner_directory,1)
            Call Add_owner(owner_directory(id)%data, invalid)
         Enddo
      Endif
      ! Each rank normalises locally before averaging. A rank with no
      ! samples is undefined even when a different rank has measured.
      If (allocated(Obs_scal))  invalid = invalid .or. any(Obs_scal%N  <= 0)
      If (allocated(Obs_local)) invalid = invalid .or. any(Obs_local%N <= 0)
      If (allocated(Obs_eq))    invalid = invalid .or. any(Obs_eq%N    <= 0)
      If (allocated(Obs_tau))   invalid = invalid .or. any(Obs_tau%N   <= 0)
      Call comm_allreduce_sum_i4(merge(1,0,invalid), bad_ranks, Group_Comm)
      If (bad_ranks > 0) Call Observable_error('empty model channel or invalid measurement count before bin output', Group_Comm)
    End Subroutine Pool_observables

    Subroutine Add_owner(src, invalid)
      Type(observable_set), intent(in) :: src
      Logical, intent(inout) :: invalid
      Integer :: i
      If (allocated(src%scal)) then
         Do i = 1, size(src%scal)
            Associate (out => Obs_scal(i), part => src%scal(i))
               Call Add_count(out%N, part%N)
               out%Ave_Sign = out%Ave_Sign + part%Ave_Sign
               out%Obs_vec = out%Obs_vec + part%Obs_vec
            End associate
         Enddo
      Endif
      If (allocated(src%local)) then
         Do i = 1, size(src%local)
            Associate (out => Obs_local(i), part => src%local(i))
               Call Add_count(out%N, part%N)
               out%Ave_Sign = out%Ave_Sign + part%Ave_Sign
               out%Obs_Latt = out%Obs_Latt + part%Obs_Latt
            End associate
         Enddo
      Endif
      If (allocated(src%eq)) Call Add_lattice(Obs_eq, src%eq)
      If (allocated(src%tau)) Call Add_lattice(Obs_tau, src%tau)
    Contains
      Subroutine Add_count(total, count)
        Integer, intent(inout) :: total
        Integer, intent(in) :: count
        If (count < 0 .or. count > huge(total)-total) then
           invalid = .true.
        Else
           total = total + count
        Endif
      End Subroutine Add_count

      Subroutine Add_lattice(dest, source)
        Type(Obser_Latt), intent(inout) :: dest(:)
        Type(Obser_Latt), intent(in) :: source(:)
        Integer :: j
        Do j = 1, size(source)
           Associate (out => dest(j), part => source(j))
              Call Add_count(out%N, part%N)
              out%Ave_Sign = out%Ave_Sign + part%Ave_Sign
              out%Obs_Latt = out%Obs_Latt + part%Obs_Latt
              out%Obs_Latt0 = out%Obs_Latt0 + part%Obs_Latt0
           End associate
        Enddo
      End Subroutine Add_lattice
    End Subroutine Add_owner


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Prints out the bins.  No need to change this routine.
    !-------------------------------------------------------------------
          Subroutine  Pr_obs_base(LTAU)
    
             Implicit none
    
             Integer,  Intent(In) ::  Ltau
    
             !Local
             Integer :: I
    
    
             Call Pool_observables()
             if ( allocated(Obs_scal) ) then
               Do I = 1,Size(Obs_scal,1)
                  Call Print_bin_Vec(Obs_scal(I), Group_Comm)
               enddo
             endif
             if ( allocated(Obs_local) ) then
               Do I = 1,Size(Obs_local,1)
                  Call Print_bin_Latt_Local(Obs_Local(I), Group_Comm)
               enddo
             endif
             if ( allocated(Obs_eq) ) then
               Do I = 1,Size(Obs_eq,1)
                  Call Print_bin_Latt(Obs_eq(I), Group_Comm)
               enddo
             endif
             if ( allocated(Obs_tau) ) then
               Do I = 1,Size(Obs_tau,1)
                  Call Print_bin_Latt(Obs_tau(I), Group_Comm)
               enddo
             endif
    
          end Subroutine Pr_obs_base


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Initializes observables to zero before each bins.  No need to change
    !> this routine.
    !-------------------------------------------------------------------
          Subroutine  Init_obs_base(Ltau)
    
             Implicit none
             Integer, Intent(In) :: Ltau
    
             ! Local
             Integer :: I
    
             If (allocated(owner_directory)) then
                Do I = lbound(owner_directory,1), ubound(owner_directory,1)
                   Call owner_directory(I)%data%reset()
                Enddo
                Return
             Endif
             Call Reset_output()
          End Subroutine Init_obs_base

          Subroutine Reset_output()
             Integer :: I
             if ( allocated(Obs_scal) ) then
               Do I = 1,Size(Obs_scal,1)
                  Call Obser_vec_Init(Obs_scal(I))
               Enddo
             endif
    
             if ( allocated(Obs_local) ) then
               Do I = 1,Size(Obs_local,1)
                  Call Obser_Latt_Local_Init(Obs_local(I))
               Enddo
             Endif

             if ( allocated(Obs_eq) ) then
               Do I = 1,Size(Obs_eq,1)
                  Call Obser_Latt_Init(Obs_eq(I))
               Enddo
             endif
    
             if ( allocated(Obs_tau) ) then
               Do I = 1,Size(Obs_tau,1)
                  Call Obser_Latt_Init(Obs_tau(I))
               Enddo
             Endif
    
          End Subroutine Reset_output


    !--------------------------------------------------------------------
    !> @author
    !> ALF Collaboration
    !>
    !> @brief
    !> Specify a global move on a given time slice tau.
    !>
    !> @details
    !> @param[in] ntau Integer
    !> \verbatim
    !>  Time slice
    !> \endverbatim
    !> @param[out] T0_Proposal_ratio, Real
    !> \verbatim
    !>  T0_Proposal_ratio = T0( sigma_new -> sigma ) /  T0( sigma -> sigma_new)
    !> \endverbatim
    !> @param[out] S0_ratio, Real
    !> \verbatim
    !>  S0_ratio = e^( S_0(sigma_new) ) / e^( S_0(sigma) )
    !> \endverbatim
    !> @param[out] Flip_length  Integer
    !> \verbatim
    !>  Number of flips stored in the first  Flip_length entries of the array Flip_values.
    !>  Has to be smaller than NDIM
    !> \endverbatim
    !> @param[out] Flip_list  Integer(Ndim)
    !> \verbatim
    !>  List of spins to be flipped: nsigma%f(Flip_list(1),ntau) ... nsigma%f(Flip_list(Flip_Length),ntau)
    !>  Note that Ndim = size(Op_V,1)
    !> \endverbatim
    !> @param[out] Flip_value  Real(Ndim)
    !> \verbatim
    !>  Flip_value(:)= nsigma%flip(Flip_list(:),ntau)
    !>  Note that Ndim = size(Op_V,1)
    !> \endverbatim
    !--------------------------------------------------------------------
          Subroutine Global_move_tau_base(nsigma, rng, T0_Proposal_ratio, S0_ratio, &
                &                     Flip_list, Flip_length,Flip_value,ntau)

             Implicit none
            Type(Fields), intent(in) :: nsigma
            Type(legacy_rng_t), intent(inout) :: rng
             Real (Kind = Kind(0.d0)),   INTENT(OUT) :: T0_Proposal_ratio,  S0_ratio
             Integer                   , INTENT(OUT) :: Flip_list(:)
             Complex (Kind = Kind(0.d0)),INTENT(OUT) :: Flip_value(:)
             Integer, INTENT(OUT) :: Flip_length
             Integer, INTENT(IN)  :: ntau
             
             write(error_unit, *) 'Global_move_tau not implemented'
             CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          end Subroutine Global_move_tau_base

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Specify a global langevin move on a given time slice tau.
!>
!> @details
!> @param[in] ntau Integer
!> \verbatim
!>  Time slice
!> \endverbatim
!> @param[out] Flip_length  Integer
!> \verbatim
!>  Number of flips stored in the first  Flip_length entries of the array Flip_values.
!>  Has to be smaller than NDIM
!> \endverbatim
!> @param[out] Flip_list  Integer(Ndim)
!> \verbatim
!>  List of spins to be flipped: nsigma%f(Flip_list(1),ntau) ... nsigma%f(Flip_list(Flip_Length),ntau)
!>  Note that Ndim = size(Op_V,1)
!> \endverbatim
!--------------------------------------------------------------------
      Subroutine Global_MALA_move_tau_base(nsigma, Flip_list, Flip_length,ntau)

         Implicit none
        Type(Fields), intent(in) :: nsigma
         Integer                   , INTENT(OUT) :: Flip_list(:)
         Integer, INTENT(OUT) :: Flip_length
         Integer, INTENT(IN)  :: ntau

         Logical, save              :: first_call=.True.
         integer :: n
      
         Flip_length = size(flip_list,1)
         do n = 1, Flip_length
            flip_list(n) = n
         enddo

         If  (first_call)    then
            write(output_unit,*)
            write(output_unit,*) "ATTENTION:     Base implementation of Global_MALA_move_tau is being called!"
            write(output_unit,*) "All fields of type 3 will be updated in the global tau MALA moves."
            write(output_unit,*) "Suppressing further printouts of this message."
            write(output_unit,*)
            first_call=.false.
         endif
         
      end Subroutine Global_MALA_move_tau_base

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Specify a global Metropolis-adjusted langevin move.
!>
!> @details
!> @param[out] Flip_length  Integer
!> \verbatim
!>  Number of flips stored in the first  Flip_length entries of the array Flip_values.
!>  Has to be smaller than NDIM*Ltrot
!> \endverbatim
!> @param[out] Flip_list  Integer(Ndim,Ltrot)
!> \verbatim
!>  List of spins to be flipped: nsigma%f(Flip_list(1,1),Flip_list(1,2)) ... nsigma%f(Flip_list(Flip_Length,1),Flip_list(Flip_Length,2))
!>  Note that Ndim = size(Op_V,1)
!> \endverbatim
!--------------------------------------------------------------------
      Subroutine Global_MALA_move_base(nsigma, rng, Flip_list)

         Implicit none
        Type(Fields), intent(in) :: nsigma
        Type(legacy_rng_t), intent(inout) :: rng
         Integer                   , INTENT(OUT) :: Flip_list(:,:)

         Logical, save              :: first_call=.True.
         
         If  (first_call)    then
            write(output_unit,*)
            write(output_unit,*) "ATTENTION:     Base implementation of Global_MALA_move is being called!"
            write(output_unit,*) "All fields of type 3 will be updated in the global MALA moves."
            write(output_unit,*) "Suppressing further printouts of this message."
            write(output_unit,*)
            first_call=.false.
         endif

         Flip_list = 1

      end Subroutine Global_MALA_move_base

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> The user can set the initial field.
!>
!> @details
!> @param[OUT] Initial_field Real(:,:)
!> \verbatim
!>  Upon entry Initial_field is not allocated. If alloacted then it will contain the
!>  the initial field
!> \endverbatim
!--------------------------------------------------------------------
          Subroutine  Hamiltonian_set_nsigma_base(nsigma, rng, Initial_field)
             Implicit none

            Type(Fields), intent(inout) :: nsigma
            Type(legacy_rng_t), intent(inout) :: rng
             Complex (Kind=Kind(0.d0)), allocatable, dimension(:,:), Intent(INOUT) :: Initial_field

             !  Consider  when we implement  different debugging  levels
!!$             write(output_unit,*)
!!$             write(output_unit,*) "ATTENTION:     Base implementation of Hamiltonian_set_nsigma is getting calling!"
!!$             write(output_unit,*) "This routine does not actually change the initial field configuration."
!!$             write(output_unit,*)

          end Subroutine Hamiltonian_set_nsigma_base


!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> This routine allows to user to  determine the global_tau sampling parameters at run time
!> It is especially usefull if these parameters are dependent on other parameters.
!>
!> @details
!> \endverbatim
!--------------------------------------------------------------------
          Subroutine Overide_global_tau_sampling_parameters_base(Nt_sequential_start,Nt_sequential_end, &
                           &        N_Global_tau, N_Global_tau_MALA)

             Implicit none
             Integer, Intent(INOUT) :: Nt_sequential_start,Nt_sequential_end, N_Global_tau, N_Global_tau_MALA

!!$             write(output_unit,*)
!!$             write(output_unit,*) "ATTENTION:     Base implementation of Overide_global_tau_sampling_parameters is getting calling!"
!!$             write(output_unit,*) "This routine does not actually change the parameters."
!!$             write(output_unit,*)

          end Subroutine Overide_global_tau_sampling_parameters_base


  !--------------------------------------------------------------------
  !> @author 
  !> ALF Collaboration
  !>
  !> @brief 
  !>   Forces_0  = \partial S_0 / \partial s  are calculated and returned to  main program.
  !> 
  !-------------------------------------------------------------------
          Subroutine Ham_Langevin_HMC_S0_base(nsigma, Forces_0)

            Implicit none

            Type(Fields), intent(in) :: nsigma
            Real (Kind=Kind(0.d0)), Intent(inout), allocatable :: Forces_0(:,:)

            logical, save                                      :: first_call=.True.

            Forces_0  = 0.d0

            if (first_call) then
               write(output_unit,*)
               write(output_unit,*) "ATTENTION:     Base implementation of Ham_Langevin_HMC_S0 is being called!"
               write(output_unit,*) "This assumes trivial S0 action and is likely incorrect!"
               write(output_unit,*) "Consider overwriting this routine according to the model in your Hamiltonian."
               write(output_unit,*) "Suppressing further printouts of this message."
               write(output_unit,*)
               first_call=.False.
            endif
            ! Johannes: I would actually like to terminate the code. I cannot come up with a scenario where Forces_0=0 is correct!
            
          end Subroutine Ham_Langevin_HMC_S0_base

!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!>   Forces_0(n,nt)  = \partial S_0 / \partial s(n,nt)  are calculated and returned to  main program.
!>
!-------------------------------------------------------------------
        Subroutine Ham_Langevin_HMC_S0_single_base(nsigma, Force_0,n,nt)

          Implicit none

          Type(Fields), intent(in) :: nsigma
          Real (Kind=Kind(0.d0)), Intent(out)   :: Force_0
          integer , intent(in)                  :: n, nt

          logical, save                         :: first_call=.True.
          real (kind=kind(0.d0)), allocatable   :: forces_0(:,:)

          allocate(forces_0(size(nsigma%f,1),size(nsigma%f,2)))
          call ham%Ham_Langevin_HMC_S0(nsigma, Forces_0)
          force_0 = forces_0(n,nt)

          if (first_call) then
             write(output_unit,*)
             write(output_unit,*) "ATTENTION:     Base implementation of Ham_Langevin_HMC_S0_single is being called!"
             write(output_unit,*) "This uses the subroutine Ham_Langevin_HMC_S0, which provides all bosonic forces."
             write(output_unit,*) "Since Ham_Langevin_HMC_S0_single only requires one force this might be inefficient."
             write(output_unit,*) "Consider overwriting this routine according to the model in your Hamiltonian."
             write(output_unit,*) "Suppressing further printouts of this message."
             write(output_unit,*)
             first_call=.False.
          endif

          deallocate(forces_0)
          
        end Subroutine Ham_Langevin_HMC_S0_single_base


  !--------------------------------------------------------------------
  !> @author 
  !> ALF Collaboration
  !>
  !> @brief 
  !>   p_HMC are the conjugate momenta to the fields phi in the HMC updating scheme.
  !>   The relevant part of the action reads -1/2 p_HMC^T M^{-1} p_HMC, where M^{-1} = B^T * B is the
  !>   "mass" of the conjugate momenta (tuning parameter in HMC) 
  !>   If we define p_tilde_HMC= B*p_HMC then the Forces to update p_tilde_HMC are: 
  !>        p_tilde_HMC --> p_tilde_HMC - delta t B del H /del phi .
  !>   and the Forces to update phi are: 
  !>        phi --> phi + delta t B^T p_tilde_HMC
  !>   By detault, M=1 => B=1, hence this routine does nothing!
  !>   We  note  that  Forces_HMC(:,:)   has  to be  understood as  a vection  with  superindex x=(n1,n2)
  !>   such  that B =  B(x,y).   Since  we  want  M to be positive definite  the  Kernel of  B has  to consist         
  !>   solely of the zero vector.        
  !>         
  !> @details
  !> @param[inout] Forces_HMC Real(:,:)
  !> \verbatim
  !>  del H /del phi or p_tilde_HMC on input
  !>  Forces_HMS --> B^op Forces_HMC  
  !> \endverbatim .
  !> @param[in] ltrans Logical
  !> \verbatim
  !>  ltrans = .true.  : op='T'
  !>  ltrans = .false. : op='N'
  !> \endverbatim 
  !> 
  !-------------------------------------------------------------------
          Subroutine Apply_B_HMC_base(nsigma, Forces_HMC, ltrans )

            Implicit none

            Type(Fields), intent(in) :: nsigma
            Real (Kind=Kind(0.d0)), Intent(inout), allocatable :: Forces_HMC(:,:)
            Logical               , Intent(in)                 :: ltrans

          end Subroutine Apply_B_HMC_base
    
!--------------------------------------------------------------------
!> @brief
!> Reconstructs dependent flavors of the configuration's weight.
!> @details
!> This has to be overloaded in the Hamiltonian submodule.
!--------------------------------------------------------------------
          subroutine weight_reconstruction_base(nsigma, weight)
            implicit none
            Type(Fields), intent(in) :: nsigma
            complex (Kind=Kind(0.d0)), Intent(inout) :: weight(:)

            if (Flavour_symmetry_on()) then
               call Flavour_weight(weight)
               return
            endif
            write(error_unit, *) 'weight_reconstruction not defined!'
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
            
          end subroutine weight_reconstruction_base


!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Reconstructs dependent flavors of equal time Greens function
!> @details
!> This has to be overloaded in the Hamiltonian submodule.
!> @param [INOUT] Gr   Complex(:,:,:)
!> \verbatim
!>  Green function: Gr(I,J,nf) = <c_{I,nf } c^{dagger}_{J,nf } > on time slice ntau
!> \endverbatim
!-------------------------------------------------------------------
          subroutine GR_reconstruction_base(nsigma, GR)
            
            Implicit none
            
            Type(Fields), intent(in) :: nsigma
            Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: GR(Ndim,Ndim,N_FL)
            Integer :: nf
            
            if (Flavour_symmetry_on()) then
               do nf = 1, N_FL
                  associate (r => flavour_rule(nf))
                  if (r%from == 0) cycle
                  if (r%ph) then
                     call Predefined_Obs_reconstruct(GR, nf, r%from, r%conj, r%X)
                  else
                     call Predefined_Obs_reconstruct(GR, nf, r%from, r%conj)
                  endif
                  end associate
               enddo
               return
            endif
            write(error_unit, *) "Warning: GR_reconstruction not implemented."
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
          end Subroutine GR_reconstruction_base


!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Reconstructs dependent flavors of time displaced Greens function G0T and GT0
!> @details
!> This has to be overloaded in the Hamiltonian submodule.
!> @param [INOUT] GT0, G0T,  Complex(:,:,:)
!> \verbatim
!>  Green functions:
!>  GT0(I,J,nf) = <T c_{I,nf }(tau) c^{dagger}_{J,nf }(0  )>
!>  G0T(I,J,nf) = <T c_{I,nf }(0  ) c^{dagger}_{J,nf }(tau)>
!> \endverbatim
!-------------------------------------------------------------------
         Subroutine GRT_reconstruction_base(nsigma, GT0, G0T)
           Implicit none
           
           Type(Fields), intent(in) :: nsigma
           Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: GT0(Ndim,Ndim,N_FL), G0T(Ndim,Ndim,N_FL)
           Integer :: nf
           
           if (Flavour_symmetry_on()) then
              do nf = 1, N_FL
                 associate (r => flavour_rule(nf))
                 if (r%from == 0) cycle
                 if (r%ph) then
                    call Predefined_Obs_reconstruct_tau(GT0, G0T, nf, r%from, r%conj, r%X)
                 else
                    call Predefined_Obs_reconstruct_tau(GT0, G0T, nf, r%from, r%conj)
                 endif
                 end associate
              enddo
              return
           endif
           write(error_unit, *) "Warning: GRT_reconstruction not implemented."
           CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         end Subroutine GRT_reconstruction_base
         
         
         subroutine write_parameters_hdf5_base(filename)
           implicit none
           
           Character (len=64), intent(in) :: filename

           write(output_unit,*)
           write(output_unit,*) "ATTENTION:     Base implementation of write_parameters_hdf5 is getting calling!"
           write(output_unit,*) "This routine does not actually store the parameters in the hdf5 file."
           write(output_unit,*) "Usually, a python script is generating a model specific routine, granted that the Hamiltonian"
           write(output_unit,*) "respects the design rule. Without parameters, the HDF5 file's compatibility with pyALF is limited."
           write(output_unit,*)
           
         end subroutine write_parameters_hdf5_base

         !> @brief Text identifying all inputs of the model, for restart records. A Hamiltonian binds
         !> the generated model_identity of its parameter file; without that ok is .false.
         subroutine model_identity_base(text, ok)
           Implicit none
           Character (len=:), allocatable, intent(out) :: text
           Logical, intent(out) :: ok
           text = ''
           ok = .false.
         end subroutine model_identity_base


    !--------------------------------------------------------------------
    !> @brief
    !> Initializes Hamiltonian variables to sentinel/safe default values.
    !> @details
    !> Called from Alloc_Ham before ham_set. Integer variables are set to
    !> sentinel values that will be caught by Validate_Ham_Variables if
    !> ham_set fails to initialize them. Logical variables are set to
    !> safe defaults (.false.).
    !> Variables managed by main.F90 (Group_Comm, N_FL_eff,
    !> reconstruction_needed) are not touched here.
    !--------------------------------------------------------------------
    subroutine Init_Ham_Variables()
      implicit none
      Ndim      = HAM_VAR_UNSET_INT
      N_FL      = HAM_VAR_UNSET_INT
      N_SUN     = HAM_VAR_UNSET_INT
      Ltrot     = HAM_VAR_UNSET_INT
      Thtrot    = HAM_VAR_UNSET_INT
      Projector = .false.
      Symm      = .false.
      S0_slice_local = .false.
      host_parallel_safe = .false.
      needs_global_tau_moves = .false.
    end subroutine Init_Ham_Variables


    !--------------------------------------------------------------------
    !> @brief
    !> Validates that all required Hamiltonian variables have been properly
    !> set by ham_set.
    !> @details
    !> Called from main.F90 after ham_set returns. Checks that integer
    !> variables have been set to valid values (not the sentinel) and that
    !> they satisfy basic physical constraints.
    !--------------------------------------------------------------------
    subroutine Validate_Ham_Variables()
      implicit none

      Integer :: n, nf, i

      if (Ndim == HAM_VAR_UNSET_INT .or. Ndim <= 0) then
         write(error_unit, '(A,I0)') 'Ham_set error: Ndim was not set or has invalid value: ', Ndim
         write(error_unit, '(A)') 'Ndim must be a positive integer (total number of orbitals).'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (N_FL == HAM_VAR_UNSET_INT .or. N_FL <= 0) then
         write(error_unit, '(A,I0)') 'Ham_set error: N_FL was not set or has invalid value: ', N_FL
         write(error_unit, '(A)') 'N_FL must be a positive integer (number of flavors).'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (N_SUN == HAM_VAR_UNSET_INT .or. N_SUN <= 0) then
         write(error_unit, '(A,I0)') 'Ham_set error: N_SUN was not set or has invalid value: ', N_SUN
         write(error_unit, '(A)') 'N_SUN must be a positive integer (number of colors).'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (Ltrot == HAM_VAR_UNSET_INT .or. Ltrot <= 0) then
         write(error_unit, '(A,I0)') 'Ham_set error: Ltrot was not set or has invalid value: ', Ltrot
         write(error_unit, '(A)') 'Ltrot must be a positive integer (number of time slices); check that Dtau > 0.'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      ! Ltrot = nint(Beta/Dtau) is huge (nint of Inf) for Dtau = 0
      if (Ltrot == huge(Ltrot)) then
         write(error_unit, '(A)') 'Ham_set error: Ltrot = nint(Beta/Dtau) overflows; Dtau must be > 0 and finite.'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (Thtrot == HAM_VAR_UNSET_INT .or. Thtrot < 0) then
         write(error_unit, '(A,I0)') 'Ham_set error: Thtrot was not set or has invalid value: ', Thtrot
         write(error_unit, '(A)') 'Thtrot must be a non-negative integer (projection parameter).'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (Projector .and. Thtrot == 0) then
         write(error_unit, '(A)') 'Ham_set warning: Projector is .true. but Thtrot = 0.'
         write(error_unit, '(A)') 'This means no projection is actually applied. Check Theta and Dtau.'
      endif

      ! --- Array allocation and dimension checks ---

      if (.not. allocated(Op_V)) then
         write(error_unit, '(A)') 'Ham_set error: Op_V was not allocated.'
         write(error_unit, '(A)') 'Op_V must be allocated with shape (:, N_FL) in Ham_Set.'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif
      if (size(Op_V, 2) /= N_FL) then
         write(error_unit, '(A,I0)') 'Ham_set error: Op_V has wrong second dimension: ', size(Op_V, 2)
         write(error_unit, '(A,I0)') 'Expected size(Op_V, 2) = N_FL = ', N_FL
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (.not. allocated(Op_T)) then
         write(error_unit, '(A)') 'Ham_set error: Op_T was not allocated.'
         write(error_unit, '(A)') 'Op_T must be allocated with shape (:, N_FL) in Ham_Set.'
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif
      if (size(Op_T, 2) /= N_FL) then
         write(error_unit, '(A,I0)') 'Ham_set error: Op_T has wrong second dimension: ', size(Op_T, 2)
         write(error_unit, '(A,I0)') 'Expected size(Op_T, 2) = N_FL = ', N_FL
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif

      if (Projector) then
         if (.not. allocated(WF_L) .or. .not. allocated(WF_R)) then
            write(error_unit, '(A)') 'Ham_set error: Projector is .true. but WF_L and/or WF_R were not allocated.'
            write(error_unit, '(A)') 'Trial wave functions must be allocated with shape (N_FL) when Projector = .true.'
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         endif
         if (size(WF_L) /= N_FL) then
            write(error_unit, '(A,I0)') 'Ham_set error: WF_L has wrong size: ', size(WF_L)
            write(error_unit, '(A,I0)') 'Expected size(WF_L) = N_FL = ', N_FL
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         endif
         if (size(WF_R) /= N_FL) then
            write(error_unit, '(A,I0)') 'Ham_set error: WF_R has wrong size: ', size(WF_R)
            write(error_unit, '(A,I0)') 'Expected size(WF_R) = N_FL = ', N_FL
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         endif
      endif

      ! --- Validate projector indices for Op_V and Op_T are in [1, Ndim] ---
      do nf = 1, N_FL
         do n = 1, size(Op_V, 1)
            do i = 1, Op_V(n, nf)%N
               if (Op_V(n, nf)%P(i) < 1 .or. Op_V(n, nf)%P(i) > Ndim) then
                  write(error_unit, '(A,I0,A,I0,A,I0,A,I0)') &
                       'Ham_set error: Op_V(', n, ',', nf, ')%P(', i, ') = ', Op_V(n, nf)%P(i)
                  write(error_unit, '(A,I0,A)') &
                       '   Valid projector index range is 1..Ndim = ', Ndim, '.'
                  CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
               endif
            enddo
         enddo
      enddo
      do nf = 1, N_FL
         do n = 1, size(Op_T, 1)
            do i = 1, Op_T(n, nf)%N
               if (Op_T(n, nf)%P(i) < 1 .or. Op_T(n, nf)%P(i) > Ndim) then
                  write(error_unit, '(A,I0,A,I0,A,I0,A,I0)') &
                       'Ham_set error: Op_T(', n, ',', nf, ')%P(', i, ') = ', Op_T(n, nf)%P(i)
                  write(error_unit, '(A,I0,A)') &
                       '   Valid projector index range is 1..Ndim = ', Ndim, '.'
                  CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
               endif
            enddo
         enddo
      enddo

      ! --- Check that Op_V operator sequence is symmetric when Symm = .true. ---
      ! The product (I + g_1*V_1)...(I + g_N*V_N) must equal (I + g_N*V_N)...(I + g_1*V_1).
      ! This is satisfied when operators are palindromically arranged OR when they commute.
      if (Symm .and. .not. override_symmetric_decomposition_check) then
         if (.not. Op_V_is_symmetric(Op_V, N_FL, Ndim)) then
            write(error_unit, '(A)') 'Ham_set warning: Symm = .true. but Op_V operator sequence is not symmetric.'
            write(error_unit, '(A)') '   The product of (I + g*V) in forward order differs from reverse order.'
            write(error_unit, '(A)') '   A symmetric Trotter decomposition requires the operator sequence to be'
            write(error_unit, '(A)') '   either palindromically arranged (Op_V(i) = Op_V(N+1-i) for all i),'
            write(error_unit, '(A)') '   or composed of mutually commuting operators.'
            write(error_unit, '(A)') '   Check the operator arrangement in Ham_V.'
            write(error_unit, '(A)') '   '
            write(error_unit, '(A)') '   In many cases, this is an error and should be treated as such.'
            write(error_unit, '(A)') '   However, in some cases, like to Kondo models, this is acceptable as'
            write(error_unit, '(A)') '   symmetric decomposition is restored once the auxiliary fields are averaged.'
            write(error_unit, '(A)') '   You may set "override_symmetric_decomposition_check" to .true. to override this warning.'
            ! CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         endif
      endif

    end subroutine Validate_Ham_Variables

    !--------------------------------------------------------------------
    !> @brief
    !> Number of Trotter slices nint(T/Dtau) for T = Beta or Theta, range-checked before the nint.
    !> @details
    !> Replaces the bare `nint(T/Dtau)` of the models (KNOWN_ISSUES.md, Z12): for Dtau = 0, Dtau = 1e-300 or
    !> Theta = 1e9 the division or the nint raises a floating-point trap in -ffpe-trap builds before the
    !> checks of Validate_Ham_Variables can print their message. Stops if Dtau is not > 0 and finite or if
    !> the result would exceed huge(0)/4 (so that Ltrot + 2*Thtrot cannot overflow). For every other input
    !> the result is the same as nint(T/Dtau). If T is not a multiple of Dtau, a warning goes to stderr
    !> (Z13; the info file gets it from Ham_Trotter_warn).
    !> @param [in] T     Beta or Theta (finite)
    !> @param [in] Dtau  Trotter step
    !> @param [in] name  'Beta' or 'Theta', for the messages
    !--------------------------------------------------------------------
    integer function Ham_Trotter_slices(T, Dtau, name)
      Implicit none
      Real (Kind=Kind(0.d0)), Intent(IN) :: T, Dtau
      Character (len=*),      Intent(IN) :: name
      Real (Kind=Kind(0.d0)), parameter :: n_max = real(huge(0)/4, kind(0.d0))
      Logical :: too_big

      if ( .not. Is_finite(Dtau) .or. .not. (Dtau > 0.d0) ) then
         write(error_unit, '(A,ES12.4)') 'Ham_set error: Dtau must be > 0 and finite; Dtau = ', Dtau
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif
      ! Dtau < 1: compare without dividing (T/Dtau could overflow); Dtau >= 1: the quotient cannot overflow.
      if (Dtau < 1.d0) then
         too_big = abs(T) > n_max*Dtau
      else
         too_big = abs(T)/Dtau > n_max
      endif
      if ( too_big ) then
         write(error_unit, '(A,A,A)') 'Ham_set error: ', name, '/Dtau is too large; the number of time slices must be below 5e8.'
         write(error_unit, '(A,A,ES12.4,A,ES12.4)') name, ' =', T, ', Dtau =', Dtau
         CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
      endif
      Ham_Trotter_slices = nint(T/Dtau)
      if ( is_root(Group_Comm) ) call Ham_Trotter_warn(error_unit, T, Dtau, name)
    end function Ham_Trotter_slices

    !--------------------------------------------------------------------
    !> @brief
    !> Writes a warning to unit if T (Beta or Theta) is not a multiple of Dtau (KNOWN_ISSUES.md, Z13).
    !> @details
    !> The simulation runs at Ltrot*Dtau, not at T. Warns if abs(Ltrot*Dtau - T) > 1e-10*abs(T). Writes nothing
    !> otherwise. Call only after Ham_Trotter_slices accepted T and Dtau.
    !--------------------------------------------------------------------
    subroutine Ham_Trotter_warn(unit, T, Dtau, name)
      Implicit none
      Integer,                Intent(IN) :: unit
      Real (Kind=Kind(0.d0)), Intent(IN) :: T, Dtau
      Character (len=*),      Intent(IN) :: name
      Integer :: n
      n = nint(T/Dtau)
      if ( abs(dble(n)*Dtau - T) > 1.d-10*abs(T) ) then
         write(unit,'(A,A,ES14.6,A,ES14.6,A,I0,A,ES14.6)') 'Warning: ', name, T, ' is not a multiple of Dtau =', Dtau, &
              &  '; the simulation uses ', n, ' slices, i.e. ', dble(n)*Dtau
      endif
    end subroutine Ham_Trotter_warn


    !--------------------------------------------------------------------
    !> @brief
    !> Sets up the flavours that are actually computed.
    !> @details
    !> Called from main.F90 after ham_set. If the Hamiltonian did not
    !> allocate Calc_Fl, all flavours are computed. N_FL_eff counts the
    !> computed flavours, Calc_Fl_map(1:N_FL_eff) lists them, and
    !> reconstruction_needed is set if some flavours are reconstructed
    !> instead of computed. A device build looks for flavours that follow
    !> from another one itself (flavour_symmetry_mod).
    !--------------------------------------------------------------------
    subroutine Setup_flavor_map(derive)
      implicit none
      Logical, intent(in), optional :: derive   !< look for flavours that follow from others (device build only)
      Integer :: I

      If ( .not. allocated(Calc_Fl)) then
        allocate(Calc_Fl(N_FL))
        Calc_Fl=.True.
#ifdef ALF_GPU
        ! the device engine computes only flavours that do not follow from another one
        if (present(derive)) then
           if (derive) call Flavour_symmetry_find(Ndim, Op_T, Op_V, Projector, WF_L, WF_R, Calc_Fl)
        endif
#endif
      endif
      ! Count number of flavors to be calculated
      N_FL_eff=0
      Do I=1,N_Fl
        if (Calc_Fl(I)) N_FL_eff=N_FL_eff+1
      Enddo
      reconstruction_needed=.false.
      If (N_FL_eff /= N_FL) reconstruction_needed=.true.
      !initialize the flavor map
      allocate(Calc_Fl_map(N_FL_eff))
      N_FL_eff=0
      Do I=1,N_Fl
        if (Calc_Fl(I)) then
           N_FL_eff=N_FL_eff+1
           Calc_Fl_map(N_FL_eff)=I
        endif
      Enddo

    end subroutine Setup_flavor_map


    !--------------------------------------------------------------------
    !> @brief
    !> Releases the model state at the end of the run.
    !> @details
    !> Called from main.F90 after the bin loop: clears the trial wave
    !> functions (projector code), the interaction and hopping operators,
    !> and the flavour map.
    !--------------------------------------------------------------------
    subroutine Clear_Ham_state()
      implicit none
      Integer :: n, nf

      if (Projector) then
         DO nf = 1, N_FL
            CALL WF_clear(WF_R(nf))
            CALL WF_clear(WF_L(nf))
         ENDDO
         DEALLOCATE(WF_R, WF_L)
      endif
      do nf = 1, N_FL
        do n = 1, size(OP_V,1)
          call Op_clear(Op_V(n,nf),Op_V(n,nf)%N)
        enddo
        do n = 1, size(OP_T,1)
          call Op_clear(Op_T(n,nf),Op_T(n,nf)%N)
        enddo
      enddo
      deallocate(Calc_Fl_map)
      ! Calc_Fl is set by Ham_set or Setup_flavor_map; a new model may have another N_FL
      if (allocated(Calc_Fl)) deallocate(Calc_Fl)
      call Flavour_symmetry_clear()
      S0_slice_local = .false.
      host_parallel_safe = .false.
      needs_global_tau_moves = .false.

    end subroutine Clear_Ham_state


    !--------------------------------------------------------------------
    !> @brief
    !> Sets the communicator of the group of MPI ranks that simulate the
    !> same parameter set (created in main.F90 by MPI_COMM_SPLIT).
    !--------------------------------------------------------------------
    subroutine Set_Group_Comm(comm)
      implicit none
      Integer, intent(in) :: comm

      Group_Comm = comm

    end subroutine Set_Group_Comm


    !--------------------------------------------------------------------
    !> @brief
    !> Installs a model built outside a Hamiltonian. For unit tests only.
    !> @details
    !> Production runs set the model state in ham_set. Unit tests that
    !> need a small hand-made model call this routine instead; the
    !> operator arrays are moved in (Op_T_in and Op_V_in are deallocated
    !> on return). Calc_Fl_in (optional) marks the computed flavours, as a
    !> model with reconstruction sets Calc_Fl. Call Setup_flavor_map afterwards.
    !--------------------------------------------------------------------
    subroutine Set_model_for_testing(Ndim_in, N_FL_in, N_SUN_in, Ltrot_in, Thtrot_in, &
         &                           Projector_in, Symm_in, Op_T_in, Op_V_in, Calc_Fl_in)
      implicit none
      Integer, intent(in) :: Ndim_in, N_FL_in, N_SUN_in, Ltrot_in, Thtrot_in
      Logical, intent(in) :: Projector_in, Symm_in
      Type (Operator), dimension(:,:), allocatable, intent(inout) :: Op_T_in, Op_V_in
      Logical, intent(in), optional :: Calc_Fl_in(:)

      Ndim      = Ndim_in
      N_FL      = N_FL_in
      N_SUN     = N_SUN_in
      Ltrot     = Ltrot_in
      Thtrot    = Thtrot_in
      Projector = Projector_in
      Symm      = Symm_in
      call move_alloc(Op_T_in, Op_T)
      call move_alloc(Op_V_in, Op_V)
      if (present(Calc_Fl_in)) Calc_Fl = Calc_Fl_in

    end subroutine Set_model_for_testing


    end Module Hamiltonian_main
