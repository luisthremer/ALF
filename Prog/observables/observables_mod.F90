!  Copyright (C) 2016 - 2020 The ALF project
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
!> @author
!> ALF-project
!
!> @brief
!> This module defines the Obser_Vec and Obser_Latt types and provides
!> routine to initialize them and to print out the bins
!
!--------------------------------------------------------------------


     Module Observables

       Use program_variant_mod, only: tempering_enabled

       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_HAMILTONIAN
       Use io_adapter_mod, only: hdf5_enabled, io_hdf5_bin_latt, io_hdf5_bin_latt_local, io_hdf5_bin_vec
       Use Lattices_v3, only: Unit_cell, Lattice
       use iso_fortran_env, only: output_unit, error_unit
       Implicit none

       !> Text bins (<name>, <name>_info files): the format without HDF5, or always with -DOBS_LEGACY
#if defined OBS_LEGACY
       Logical, parameter :: obs_text_output = .true.
#else
       Logical, parameter :: obs_text_output = .not. hdf5_enabled
#endif

!--------------------------------------------------------------------       
       Type :: Obser_Vec
!>  Data structure for
!>  < O_n >  n : =1, size(Obs,1)
          !private
          Integer                     :: N                    ! Number of measurements
          real      (Kind=Kind(0.d0)) :: Ave_Sign             ! Averarge sign
          complex   (Kind=Kind(0.d0)), pointer :: Obs_vec(:)  ! Vector of observables
          Character (len=64) :: File_Vec                      ! Name of file in which the bins will be written out
          Character (len=64) :: analysis_mode                 ! How to analyze the observable
          Character (len=64), allocatable :: description(:)   ! Optional short description
          Integer :: owner_slot = 1  ! local index of the scalar result in a device group
       contains
          !procedure :: make        => Obser_vec_make
          procedure :: init        => Obser_vec_init
          procedure :: print_bin   => print_bin_vec
          procedure :: measure     => Obser_vec_measure
       end type Obser_Vec
!--------------------------------------------------------------------       
      Type :: Obser_Latt_Local
         Integer :: owner_slot = 1  ! local index of the destination in the device ranges
!>  Data structure for
!>  < O(i,tau)_n >  
!>  where i is the unit cell, n  the orbital and tau the imaginary time.       
!>  For equal   time correlation functions, tau runs from 1,1
!>  For unequal time correlation functions, tau runs from 1,Ltrot+1
         Integer            :: N                                    ! Number of measurements
         Real      (Kind=Kind(0.d0)) :: Ave_Sign                    ! Averarge sign
         complex   (Kind=Kind(0.d0)), pointer :: Obs_Latt (:,:,:)   ! i, tau, norb
         Character (len=64) :: File_Latt                            ! Name of file in which the bins will be written out
         Type (Lattice),       pointer :: Latt                      ! Pointer to Bravais lattice
         Type (Unit_cell),     pointer :: Latt_unit                 ! Pointer to unit cell
         Real      (Kind=Kind(0.d0))   :: dtau                      ! Imaginary time step
         Character (len=:),  allocatable  :: Channel    ! Type of observable. Possible values:
      contains
         !procedure :: make        => Obser_latt_local_make
         procedure :: init        => Obser_latt_local_init
         procedure :: print_bin   => print_bin_latt_local
      end type Obser_Latt_local

!--------------------------------------------------------------------
       Type :: Obser_Latt
         Integer :: owner_slot = 1  ! local index of the destination in the device ranges
!>  Data structure for
!>  < O^{dagger}(i,tau)_n O(j,0)_m>  - < O_n> <O_m>
!>  where it is assumed that translation symmetry as specified by the lattice Latt is present.
!>  Obs_Latt(i-j,tau,n,m) = < O^{dagger}(i,tau)_n O(j,0)_m>
!>  Obs_Latt0(n) = < O_n>
!>  For equal   time correlation functions, tau runs from 1,1
!>  For unequal time correlation functions, tau runs from 1,Ltrot+1
          Integer            :: N                                    ! Number of measurements
          Real      (Kind=Kind(0.d0)) :: Ave_Sign                    ! Averarge sign
          complex   (Kind=Kind(0.d0)), pointer :: Obs_Latt (:,:,:,:) ! i-j, tau, norb, norb
          complex   (Kind=Kind(0.d0)), pointer :: Obs_Latt0(:)       ! norb
          Character (len=64) :: File_Latt                            ! Name of file in which the bins will be written out
          Type (Lattice),       pointer :: Latt                      ! Pointer to Bravais lattice
          Type (Unit_cell),     pointer :: Latt_unit                 ! Pointer to unit cell
          Real      (Kind=Kind(0.d0))   :: dtau                      ! Imaginary time step
          Character (len=:),  allocatable  :: Channel    ! Type of observable. Possible values:
                                           ! - T0  : zero temperature
                                           ! - P   : finite temperature particle
                                           ! - P_PH: finite temperature particle   with particle-hole  symmetry
                                           ! - PH  : finite temperature particle-hole
                                           ! - PP  : finite temperature particle-particle
       contains
          !procedure :: make        => Obser_latt_make
          procedure :: init        => Obser_latt_init
          procedure :: print_bin   => print_bin_latt
       end type Obser_Latt

!>  Obs_count_sign (scalar, local, lattice observable): one observable or a whole list
       Interface Obs_count_sign
          Module procedure Count_sign_vec, Count_sign_latt_local, Count_sign_latt
       End Interface Obs_count_sign
       Private :: Count_sign_vec, Count_sign_latt_local, Count_sign_latt

       ! A set owns all accumulator targets. Never assign one set to another:
       ! copying the pointer components of the channels would alias the sums.
       Type :: observable_set
          Type(Obser_Vec), allocatable :: scal(:)
          Type(Obser_Latt_Local), allocatable :: local(:)
          Type(Obser_Latt), allocatable :: eq(:), tau(:)
       contains
          procedure :: copy_layout => Set_copy_layout
          procedure :: reset => Set_reset
          procedure :: release => Set_release
       End Type observable_set

       Private :: Set_copy_layout, Set_reset, Set_release, Obs_allocation_error

       !> Fourier transform of a tau-resolved lattice observable (Ntau > 1) in Print_bin_Latt, set by the device variant of
       !> the slot measure (gpu_measure_mod) when the device path is active; null otherwise (then the host transform runs).
       !> Y(nk, j) = sum_nr exp(-i k.r) X(nr, j) / Ns for the ns x m matrix X = Obs_Latt(:, :, :, :).
       Abstract Interface
          Subroutine Obs_FT_hook_t(X, Y, Latt, ns, m)
            Import :: Lattice
            Integer, Intent(In) :: ns, m
            Complex (Kind=Kind(0.d0)), Intent(In)    :: X(ns, m)
            Complex (Kind=Kind(0.d0)), Intent(Inout) :: Y(ns, m)
            Type (Lattice), Intent(In) :: Latt
          End Subroutine Obs_FT_hook_t
       End Interface
       Procedure (Obs_FT_hook_t), Pointer :: Obs_FT_hook => null()

       Contains

       Subroutine Obs_allocation_error(message)
          Character(len=*), intent(in) :: message
          Write(error_unit,'(A)') 'Observable allocation failed: '//trim(message)
          Call Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
       End Subroutine Obs_allocation_error

       !> @brief Reproduce the enabled channels with new, zeroed accumulator targets.
       !> @details Only lattice geometry is linked. Use the channel constructors
       !> so optional descriptions and time extents follow the selected model.
       Subroutine Set_copy_layout(this, scal, local, eq, tau, owner_slot)
          Class(observable_set), intent(inout) :: this
          Type(Obser_Vec), allocatable, intent(in) :: scal(:)
          Type(Obser_Latt_Local), allocatable, intent(in) :: local(:)
          Type(Obser_Latt), allocatable, intent(in) :: eq(:), tau(:)
          Integer, optional, intent(in) :: owner_slot
          Integer :: i, slot, stat
          Character(len=256) :: message

          slot = 1
          If (present(owner_slot)) slot = owner_slot
          If (allocated(scal)) then
             Allocate(this%scal(size(scal)), stat=stat, errmsg=message)
             If (stat /= 0) Call Obs_allocation_error(message)
             Do i = 1, size(scal)
                this%scal(i)%owner_slot = slot
                Associate (src => scal(i))
                   If (allocated(src%description)) then
                      Call Obser_Vec_make(this%scal(i), size(src%Obs_vec), src%File_Vec, src%analysis_mode, src%description)
                   Else
                      Call Obser_Vec_make(this%scal(i), size(src%Obs_vec), src%File_Vec, src%analysis_mode)
                   Endif
                End associate
             Enddo
          Endif
          If (allocated(local)) then
             Allocate(this%local(size(local)), stat=stat, errmsg=message)
             If (stat /= 0) Call Obs_allocation_error(message)
             Do i = 1, size(local)
                Call Obser_Latt_local_make(this%local(i), size(local(i)%Obs_Latt,2), local(i)%File_Latt, &
                     & local(i)%Latt, local(i)%Latt_unit, local(i)%Channel, local(i)%dtau)
                this%local(i)%owner_slot = slot
             Enddo
          Endif
          If (allocated(eq)) Call Copy_lattice(this%eq, eq)
          If (allocated(tau)) Call Copy_lattice(this%tau, tau)
       Contains
          Subroutine Copy_lattice(dest, source)
             Type(Obser_Latt), allocatable, intent(out) :: dest(:)
             Type(Obser_Latt), intent(in) :: source(:)
             Integer :: j
             Allocate(dest(size(source)), stat=stat, errmsg=message)
             If (stat /= 0) Call Obs_allocation_error(message)
             Do j = 1, size(source)
                Call Obser_Latt_make(dest(j), size(source(j)%Obs_Latt,2), source(j)%File_Latt, &
                     & source(j)%Latt, source(j)%Latt_unit, source(j)%Channel, source(j)%dtau)
                dest(j)%owner_slot = slot
             Enddo
          End Subroutine Copy_lattice
       End Subroutine Set_copy_layout

       !> @brief Reset all raw bins of one owner.
       !> @details The layout and the targets stay fixed across bins.
       Subroutine Set_reset(this)
          Class(observable_set), intent(inout) :: this
          Integer :: i
          If (allocated(this%scal)) then
             Do i = 1, size(this%scal)
                Call Obser_Vec_Init(this%scal(i))
             Enddo
          Endif
          If (allocated(this%local)) then
             Do i = 1, size(this%local)
                Call Obser_Latt_Local_Init(this%local(i))
             Enddo
          Endif
          If (allocated(this%eq)) then
             Do i = 1, size(this%eq)
                Call Obser_Latt_Init(this%eq(i))
             Enddo
          Endif
          If (allocated(this%tau)) then
             Do i = 1, size(this%tau)
                Call Obser_Latt_Init(this%tau(i))
             Enddo
          Endif
       End Subroutine Set_reset

       !> @brief Release channel targets before deallocating their descriptors.
       !> @details Model geometry is borrowed and never deallocated here.
       Subroutine Set_release(this)
          Class(observable_set), intent(inout) :: this
          Integer :: i
          If (allocated(this%scal)) then
             Do i = 1, size(this%scal)
                Deallocate(this%scal(i)%Obs_vec)
             Enddo
             Deallocate(this%scal)
          Endif
          If (allocated(this%local)) then
             Do i = 1, size(this%local)
                Deallocate(this%local(i)%Obs_Latt)
             Enddo
             Deallocate(this%local)
          Endif
          If (allocated(this%eq)) Call Release_lattice(this%eq)
          If (allocated(this%tau)) Call Release_lattice(this%tau)
       Contains
          Subroutine Release_lattice(channels)
             Type(Obser_Latt), allocatable, intent(inout) :: channels(:)
             Integer :: j
             Do j = 1, size(channels)
                Deallocate(channels(j)%Obs_Latt, channels(j)%Obs_Latt0)
             Enddo
             Deallocate(channels)
          End Subroutine Release_lattice
       End Subroutine Set_release

       !> Normalisation of Obs_Latt0: N*Ns*Ntau in double precision (the 32-bit integer product overflows for large bins).
       Pure Function Obs_Latt0_norm(N, Ns, Ntau) result(res)
          Implicit none
          Integer, intent(in) :: N, Ns, Ntau
          Real (Kind=Kind(0.d0)) :: res
          res = dble(N)*dble(Ns)*dble(Ntau)
       end Function Obs_Latt0_norm

      Subroutine Obser_Latt_local_make(Obs, Nt, Filename, Latt, Latt_unit, Channel, dtau)
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Create lattice type observable
!>
!> @details
!> Create lattice type observable. Be aware that Latt and Latt_unit don't get copied
!> but linked, meaning changing them after making the observable still affects the
!> observable.
!>
!> @param [INOUT] Obs, Type(Obser_Latt_local)
!> \verbatim
!>  Observable to define
!> \endverbatim
!> @param [IN] Nt, Integer
!> \verbatim
!>  Number of imaginary time points, set to 1 for equal time correlators.
!> \endverbatim
!> @param [IN] Filename, Character(len=64)
!> \verbatim
!>  Name of file in which the bins will be written out.
!> \endverbatim
!> @param [INOUT] Latt, Type(Lattice)
!> \verbatim
!>  Bravais lattice. Only gets linked, needs attribute target or pointer.
!> \endverbatim
!> @param [INOUT] Latt_unit, Type(Unit_cell)
!> \verbatim
!>  Unit cell. Only gets linked, needs attribute target or pointer.
!> \endverbatim
!> @param [IN] dtau, Real(Kind=Kind(0.d0))
!> \verbatim
!>  Imaginary time step. Only relevant for time displaced observables.
!> \endverbatim
!-------------------------------------------------------------------
         Implicit none
         type(Obser_Latt_local), Intent(INOUT)      :: Obs
         Integer,           Intent(IN)         :: Nt
         Character(len=64), Intent(IN)         :: Filename
         ! INTENT(INOUT) required: flang rejects INTENT(IN) when a pointer to the dummy
         ! argument is stored (Obs%Latt => Latt). Latt is not modified in this routine.
         Type(Lattice),     Intent(INOUT), target :: Latt
         ! INTENT(INOUT) required: flang rejects INTENT(IN) when a pointer to the dummy
         ! argument is stored (Obs%Latt_unit => Latt_unit). Latt_unit is not modified in this routine.
         Type(Unit_cell),   Intent(INOUT), target :: Latt_unit
         Character(len=*),  Intent(IN)         :: Channel
         Real(Kind=Kind(0.d0)),  Intent(IN)    :: dtau
         Integer :: stat
         Character(len=256) :: message
         If (Nt > 1) then
            write(error_unit,*) "Nt > 1 not yet implemented for local observables"
            CALL Terminate_on_error(ERROR_HAMILTONIAN,__FILE__,__LINE__)
         endif
         Allocate (Obs%Obs_Latt(Latt%N, Nt, Latt_unit%Norb), stat=stat, errmsg=message)
         If (stat /= 0) Call Obs_allocation_error(message)
         Obs%Obs_Latt = cmplx(0.d0,0.d0,kind(0.d0))
         Obs%N = 0
         Obs%Ave_Sign = 0.d0
         Obs%File_Latt = Filename
         Obs%Latt => Latt
         Obs%Latt_unit => Latt_unit
         Obs%Channel = Channel
         Obs%dtau = dtau
      end subroutine Obser_Latt_local_make
!--------------------------------------------------------------------
         
      Subroutine Obser_Latt_local_Init(Obs)
         Implicit none
         class(Obser_Latt_local), intent(INOUT) :: Obs
         Obs%Obs_Latt  = cmplx(0.d0,0.d0,kind(0.d0))
         Obs%N         = 0
         Obs%Ave_Sign  = 0.d0
      end subroutine Obser_Latt_Local_Init
         
!--------------------------------------------------------------------

         Subroutine Obser_Latt_make(Obs, Nt, Filename, Latt, Latt_unit, Channel, dtau)
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Create lattice type observable
!>
!> @details
!> Create lattice type observable. Be aware that Latt and Latt_unit don't get copied
!> but linked, meaning changing them after making the observable still affects the
!> observable.
!>
!> @param [INOUT] Obs, Type(Obser_Latt)
!> \verbatim
!>  Observable to define
!> \endverbatim
!> @param [IN] Nt, Integer
!> \verbatim
!>  Number of imaginary time points, set to 1 for equal time correlators.
!> \endverbatim
!> @param [IN] Filename, Character(len=64)
!> \verbatim
!>  Name of file in which the bins will be written out.
!> \endverbatim
!> @param [INOUT] Latt, Type(Lattice)
!> \verbatim
!>  Bravais lattice. Only gets linked, needs attribute target or pointer.
!> \endverbatim
!> @param [INOUT] Latt_unit, Type(Unit_cell)
!> \verbatim
!>  Unit cell. Only gets linked, needs attribute target or pointer.
!> \endverbatim
!> @param [IN] Channel, Character(len=*)
!> \verbatim
!>  MaxEnt channel. Only relevant for time displaced observables.
!> \endverbatim
!> @param [IN] dtau, Real(Kind=Kind(0.d0))
!> \verbatim
!>  Imaginary time step. Only relevant for time displaced observables.
!> \endverbatim
!-------------------------------------------------------------------
           Implicit none
           type(Obser_Latt), Intent(INOUT)      :: Obs
           Integer,           Intent(IN)         :: Nt
           Character(len=64), Intent(IN)         :: Filename
           ! INTENT(INOUT) required: flang rejects INTENT(IN) when a pointer to the dummy
           ! argument is stored (Obs%Latt => Latt). Latt is not modified in this routine.
           Type(Lattice),     Intent(INOUT), target :: Latt
           ! INTENT(INOUT) required: flang rejects INTENT(IN) when a pointer to the dummy
           ! argument is stored (Obs%Latt_unit => Latt_unit). Latt_unit is not modified in this routine.
           Type(Unit_cell),   Intent(INOUT), target :: Latt_unit
           Character(len=*),  Intent(IN)         :: Channel
           Real(Kind=Kind(0.d0)),  Intent(IN)    :: dtau
           Integer :: stat
           Character(len=256) :: message
           Allocate (Obs%Obs_Latt(Latt%N, Nt, Latt_unit%Norb, Latt_unit%Norb), stat=stat, errmsg=message)
           If (stat /= 0) Call Obs_allocation_error(message)
           Allocate (Obs%Obs_Latt0(Latt_unit%Norb), stat=stat, errmsg=message)
           If (stat /= 0) Call Obs_allocation_error(message)
           Obs%Obs_Latt  = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%Obs_Latt0 = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%N = 0
           Obs%Ave_Sign = 0.d0
           Obs%File_Latt = Filename
           Obs%Latt => Latt
           Obs%Latt_unit => Latt_unit
           Obs%Channel = Channel
           Obs%dtau = dtau
         end subroutine Obser_Latt_make
!--------------------------------------------------------------------

         Subroutine Obser_Latt_Init(Obs)
           Implicit none
           class(Obser_Latt), intent(INOUT) :: Obs
           Obs%Obs_Latt  = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%Obs_Latt0 = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%N         = 0
           Obs%Ave_Sign  = 0.d0
         end subroutine Obser_Latt_Init

!--------------------------------------------------------------------

         Subroutine Obser_Vec_make(Obs, N, Filename, analysis_mode, description)
!--------------------------------------------------------------------
!> @author
!> ALF Collaboration
!>
!> @brief
!> Create scalar type observable
!>
!> @param [INOUT] Obs, Type(Obser_vec)
!> \verbatim
!>  Observable to define
!> \endverbatim
!> @param [IN] N, Integer
!> \verbatim
!>  Number of scalars in this observable.
!> \endverbatim
!> @param [IN] Filename, Character(len=64)
!> \verbatim
!>  Name of file in which the bins will be written out.
!> \endverbatim
!> @param [IN] analysis_mode, Character(len=64), optional
!> \verbatim
!>  How to analyze the observable.
!> \endverbatim
!> @param [IN] description(:), Character(len=64), optional
!> \verbatim
!>  Optional array to describe observable.
!> \endverbatim
!-------------------------------------------------------------------
           Implicit none
           type(Obser_vec), intent(INOUT) :: Obs
           Integer, Intent(IN)             :: N
           Character (len=64), Intent(IN)  :: Filename
           Character (len=64), Intent(IN), optional :: analysis_mode
           Character (len=64), Intent(IN), optional :: description(:)
           
           Integer :: stat
           Character(len=256) :: message
           Allocate (Obs%Obs_vec(N), stat=stat, errmsg=message)
           If (stat /= 0) Call Obs_allocation_error(message)
           Obs%Obs_vec = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%N = 0
           Obs%Ave_Sign = 0.d0
           Obs%File_Vec = Filename
           if(present(analysis_mode)) then
             Obs%analysis_mode = analysis_mode
           else
             Obs%analysis_mode = 'identity'
           endif
           if(present(description)) then
             allocate(Obs%description(size(description, 1)), stat=stat, errmsg=message)
             If (stat /= 0) Call Obs_allocation_error(message)
             Obs%description = description
           endif
         end subroutine Obser_Vec_make
!--------------------------------------------------------------------

         Subroutine Obser_Vec_Init(Obs)
           Implicit none
           class(Obser_vec), intent(INOUT) :: Obs
           Obs%Obs_vec = cmplx(0.d0,0.d0,kind(0.d0))
           Obs%N       = 0
           Obs%Ave_Sign= 0.d0
         end subroutine Obser_Vec_Init

!--------------------------------------------------------------------

!> @brief
!> Weight and sign of one measurement: the only place that computes them.
!>
!> @details
!> A sample O of a configuration with the phase Phase = e^{i phi} enters the sums as O*ZP*ZS, and the average sign
!> as Re(ZS) (Obs_count_sign), so that < O > = sum(O*ZP*ZS)/sum(ZS):
!> ZP = Phase/Re(Phase),  ZS = Re(Phase)/|Re(Phase)| * Mc_step_weight.
!> Obser and ObserT of a model call it once and hand ZP and ZS to the Predefined_Obs routines.
!> @param [IN]  Phase           phase of the configuration
!> @param [IN]  Mc_step_weight  weight of the configuration in Monte Carlo time (Langevin: the running time step, else 1)
!> @param [OUT] ZP, ZS          factors of the sample
!--------------------------------------------------------------------
         Subroutine Obs_weights(Phase, Mc_step_weight, ZP, ZS)
           Implicit none
           Complex (Kind=Kind(0.d0)), Intent(In)  :: Phase
           Real    (Kind=Kind(0.d0)), Intent(In)  :: Mc_step_weight
           Complex (Kind=Kind(0.d0)), Intent(Out) :: ZP, ZS

           ZP = Phase/Real(Phase, kind(0.D0))
           ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
           ZS = ZS*Mc_step_weight
         End Subroutine Obs_weights

!--------------------------------------------------------------------
!> @brief
!> Obs_count_sign( Obs, ZS [, NT] ): count one measurement and add its sign, for one observable or every element of a list.
!>
!> @details
!> Without NT every call counts (scalar, local and equal-time observables). Time-displaced observables pass the
!> displacement NT: one pass over all displacements is one measurement, so only NT = 0 counts.
!> The lattice helpers of Predefined_Obs (Green, SpinSUN, SpinMz, Den) call it for their own observables.
!--------------------------------------------------------------------
         Elemental Subroutine Count_sign_vec(Obs, ZS)
           Implicit none
           Type (Obser_Vec),          Intent(InOut) :: Obs
           Complex (Kind=Kind(0.d0)), Intent(In)    :: ZS

           Obs%N        = Obs%N + 1
           Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
         End Subroutine Count_sign_vec

         !> @brief Obs_count_sign for a local observable.
         Elemental Subroutine Count_sign_latt_local(Obs, ZS)
           Implicit none
           Type (Obser_Latt_Local),   Intent(InOut) :: Obs
           Complex (Kind=Kind(0.d0)), Intent(In)    :: ZS

           Obs%N        = Obs%N + 1
           Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
         End Subroutine Count_sign_latt_local

         !> @brief Obs_count_sign for an equal-time or (with NT) time-displaced observable.
         Elemental Subroutine Count_sign_latt(Obs, ZS, NT)
           Implicit none
           Type (Obser_Latt),         Intent(InOut) :: Obs
           Complex (Kind=Kind(0.d0)), Intent(In)    :: ZS
           Integer,                   Intent(In), Optional :: NT

           If ( present(NT) ) then
              If ( NT /= 0 ) return
           endif
           Obs%N        = Obs%N + 1
           Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
         End Subroutine Count_sign_latt

!--------------------------------------------------------------------

         Subroutine Obser_vec_measure(obs, value, Phase)
           Implicit none

           class (Obser_vec),        Intent(Inout) :: Obs
           complex(Kind=Kind(0.d0)), Intent(In)    :: value(:)  ! Vector of observables
           complex(Kind=Kind(0.d0)), Intent(IN), optional    :: Phase
            !Local
           Complex (Kind=Kind(0.d0)) :: ZP, ZS

           if ( present(Phase) ) then
              Call Obs_weights(Phase, 1.d0, ZP, ZS)
              obs%obs_vec   = obs%obs_vec + value *ZS*ZP
           else
              ZS = cmplx(1.d0, 0.d0, kind(0.d0))
              obs%obs_vec   = obs%obs_vec  + value
           endif
           Call Obs_count_sign(obs, ZS)

         end Subroutine  Obser_vec_measure

!--------------------------------------------------------------------

         Subroutine  Print_bin_Latt(Obs, Group_Comm)
           Use Lattices_v3, only: Fourier_R_to_K, FT_R_to_K_C_prepare
           Use comm_mod, only: comm_reduce_mean, comm_reduce_mean_array, is_root, comm_world_rank, comm_size
           Implicit none

           class(Obser_Latt),        Intent(Inout)   :: Obs
           Integer,                  Intent(In)      :: Group_Comm

           ! Local
           Integer :: Ns, Nt, no, no1, I, Ntau
           Complex (Kind=Kind(0.d0)), allocatable, target :: Tmp(:,:,:,:)
           Complex (Kind=Kind(0.d0)), allocatable :: In_C(:), Out_C(:) 
           Character (len=64) :: File_pr,  File_suff
           Real    (Kind=Kind(0.d0))              :: x_p(2)
           Character (len=64) :: File_aux, tmp_str
           logical            :: File_exists
           Character (len=7), parameter  :: File_h5 = "data.h5"
           Character (len=64)            :: filename, groupname
           Integer         :: igroup

           igroup           = comm_world_rank()/comm_size(Group_Comm)

           Ns    = Size(Obs%Obs_Latt,1)
           Ntau  = Size(Obs%Obs_Latt,2)
           if ( .not. (Obs%Latt%N == Ns ) ) then
              Write(error_unit,*) 'Error in Print_bin_Latt'
              CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
           endif
           If (Ntau == 1) then
              File_suff = "_eq"
           else
              File_suff = "_tau"
           endif
           write(File_pr, '(A,A)') trim(Obs%File_Latt), Trim(File_suff)
           groupname = File_pr
           filename = File_h5
           Allocate (Tmp(Ns, Ntau, Obs%Latt_unit%Norb, Obs%Latt_unit%Norb))
           Obs%Obs_Latt  = Obs%Obs_Latt /dble(Obs%N   )
           Obs%Obs_Latt0 = Obs%Obs_Latt0/Obs_Latt0_norm(Obs%N,Ns,Ntau)
           Obs%Ave_sign  = Obs%Ave_Sign /dble(Obs%N   )

           ! Average over the ranks of the group (no-op without MPI)
           Call comm_reduce_mean_array(Obs%Obs_Latt, size(Obs%Obs_Latt), Group_Comm)
           Call comm_reduce_mean(Obs%Ave_sign, Group_Comm)
           Call comm_reduce_mean_array(Obs%Obs_Latt0, size(Obs%Obs_Latt0), Group_Comm)

           If (is_root(Group_Comm)) then
              If (tempering_enabled) then
              write(File_pr ,'(A,I0,A,A,A)') "Temp_",igroup,"/",trim(Obs%File_Latt),trim(File_suff )
              write(filename ,'(A,I0,A,A)') "Temp_",igroup,"/",trim(File_h5)
              endif
              If (associated(Obs_FT_hook) .and. Ntau > 1) then
                 ! GPU path: one GEMM with the phase table (summation order differs from the host loop: rounding level)
                 Call Obs_FT_hook(Obs%Obs_Latt, Tmp, Obs%Latt, Ns, Ntau*Obs%Latt_unit%Norb*Obs%Latt_unit%Norb)
              else
              ! The  temporary arrays are needed to avoid a buf in the GCC  16.1.0  compiler on Mac Silicon
              ! phase table built before the parallel region; every (tau, orbital pair) transform is independent, so the
              ! threads (OMP_NUM_THREADS, 1 when unset) give the same numbers as the serial loop
              Call FT_R_to_K_C_prepare(Obs%Latt)
              ! small lattices: no thread team (the transform is then too short to pay for it; valgrind sees libgomp's thread stacks as leaks)
              !$OMP PARALLEL PRIVATE(In_C, Out_C, nt, no, no1) IF(Ns >= 256)
              allocate(In_C(Size(Obs%Obs_Latt,1)), Out_C(Size(Obs%Obs_Latt,1)))
              !$OMP DO COLLAPSE(3) SCHEDULE(DYNAMIC)
              do nt = 1, Ntau
                 do no = 1, Obs%Latt_unit%Norb
                    do no1 = 1, Obs%Latt_unit%Norb
                       In_C = Obs%Obs_Latt(:,nt,no,no1)
                       Call Fourier_R_to_K(In_C, Out_C, Obs%Latt)
                       Tmp(:,nt,no,no1) = Out_C
                    enddo
                 enddo
              enddo
              !$OMP END DO
              deallocate(In_C, Out_C)
              !$OMP END PARALLEL
              endif

              !do nt = 1, Ntau
              !   do no = 1, Obs%Latt_unit%Norb
              !      do no1 = 1, Obs%Latt_unit%Norb
              !         Call Fourier_R_to_K(Obs%Obs_Latt(:,nt,no,no1), Tmp(:,nt,no,no1), Obs%Latt)
              !      enddo
              !   enddo
              !enddo

              if (obs_text_output) then
              write(File_aux, '(A,A)') trim(File_pr), "_info"
              inquire(file=File_aux, exist=File_exists)
              if (.not.File_exists) then
                 11 format(A20, ': ', A)
                 12 format(A20, ': ', I10)
                 13 format(A20, ': ', *(E26.17E3))
                 14 format(A20, ': ')
                 15 format((E26.17E3))
                 open(10, file=File_aux, status='new')
                 write(tmp_str, '(A, A)') trim(Obs%File_Latt), trim(File_suff)
                 write(10, 11) 'Observable', trim(tmp_str)
                 write(10, 11) 'Channel', trim(Obs%Channel)
                 write(10, 12) 'Ntau', Ntau
                 write(10, 13) 'dtau', Obs%dtau
                 write(10, '(A)') '       ====== Bravais Lattice ======'
                 write(10, 12) 'Unit cells', Obs%Latt%N
                 write(10, 13) 'L1', Obs%Latt%L1_p
                 write(10, 13) 'L2', Obs%Latt%L2_p
                 write(10, 13) 'a1', Obs%Latt%a1_p
                 write(10, 13) 'a2', Obs%Latt%a2_p
                 write(10, '(A)') '       ========= Unit cell ========='
                 write(10, 12) 'Coordination number', Obs%Latt_unit%N_coord
                 write(10, 12) 'Number of orbitals', Obs%Latt_unit%Norb
                 write(10, 12) 'Ndim', size(Obs%Latt_unit%Orb_pos_p, 2)
                 do no = 1, Obs%Latt_unit%Norb
                    write(tmp_str, '("Orbital ",I0)') no
                    write(10, 14, advance='no') trim(tmp_str)
                    do i = 1, size(Obs%Latt_unit%Orb_pos_p, 2)
                       write(10, 15, advance='no') Obs%Latt_unit%Orb_pos_p(no,i)
                    enddo
                    write(10, *)
                 enddo
                 close(10)
              endif

              Open(Unit=10, File=File_pr, status="unknown",  position="append")
              If ( Ntau == 1 ) then
                 Write(10, '(E25.17E3, 2(I11))') Obs%Ave_sign, Obs%Latt_unit%Norb, Obs%Latt%N
              else
                 Write(10, '(E25.17E3, 3(I11), E26.17E3)') Obs%Ave_sign, Obs%Latt_unit%Norb, Obs%Latt%N, Ntau, Obs%dtau
              endif
              Do no = 1, Obs%Latt_unit%Norb
                 Write(10, '("(", E25.17E3, ",", E25.17E3, ")")')  Obs%Obs_Latt0(no)
              enddo
              do I = 1, Obs%Latt%N
                 x_p = dble(Obs%Latt%listk(i,1))*Obs%Latt%b1_p + dble(Obs%Latt%listk(i,2))*Obs%Latt%b2_p
                 Write(10, '(E25.17E3, 1x, E25.17E3)') X_p(1), X_p(2)
                 Do nt = 1, Ntau
                    do no = 1, Obs%Latt_unit%Norb
                       do no1 = 1, Obs%Latt_unit%Norb
                          Write(10, '("(", E25.17E3, ",", E25.17E3, ")")') tmp(I,nt,no,no1)
                       enddo
                    enddo
                 enddo
              enddo
              close(10)
              endif

              if (hdf5_enabled) &
                 Call io_hdf5_bin_latt(filename, groupname, Obs%Latt, Obs%Latt_Unit, Obs%dtau, Obs%Channel, tmp, Obs%Obs_Latt0, Obs%Ave_sign)
           Endif

           deallocate (Tmp)

         End Subroutine Print_bin_Latt
         
!--------------------------------------------------------------------
         Subroutine  Print_bin_Latt_Local(Obs, Group_Comm)

            Use comm_mod, only: comm_reduce_mean, comm_reduce_mean_array, is_root, comm_world_rank, comm_size
            Implicit none

            class(Obser_Latt_Local),   Intent(Inout)   :: Obs
            Integer,                   Intent(In)      :: Group_Comm

            ! Local
            Integer :: Ns, I, Ntau
            Character (len=64) :: File_pr,  File_suff
            Integer :: Nt, no
            Real    (Kind=Kind(0.d0))              :: x_r(2)
            Character (len=64) :: File_aux, tmp_str
            logical            :: File_exists
            Character (len=7), parameter  :: File_h5 = "data.h5"
            Character (len=64)            :: filename, groupname
            Integer         :: igroup

            igroup           = comm_world_rank()/comm_size(Group_Comm)

            Ns    = Size(Obs%Obs_Latt,1)
            Ntau  = Size(Obs%Obs_Latt,2)
            if ( .not. (Obs%Latt%N == Ns ) ) then
               Write(error_unit,*) 'Error in Print_bin_Latt_Local'
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            If (Ntau == 1) then
               File_suff = "_local"
            else
               File_suff = "_localtau"
            endif
            write(File_pr, '(A,A)') trim(Obs%File_Latt), Trim(File_suff)
            groupname = File_pr
            filename = File_h5
            Obs%Obs_Latt  = Obs%Obs_Latt / dble(Obs%N)
            Obs%Ave_sign  = Obs%Ave_Sign / dble(Obs%N)

            ! Average over the ranks of the group (no-op without MPI)
            Call comm_reduce_mean_array(Obs%Obs_Latt, size(Obs%Obs_Latt), Group_Comm)
            Call comm_reduce_mean(Obs%Ave_sign, Group_Comm)

            If (is_root(Group_Comm)) then
               If (tempering_enabled) then
               write(File_pr ,'(A,I0,A,A,A)') "Temp_",igroup,"/",trim(Obs%File_Latt),trim(File_suff )
               write(filename ,'(A,I0,A,A)') "Temp_",igroup,"/",trim(File_h5)
               endif

               if (obs_text_output) then
               write(File_aux, '(A,A)') trim(File_pr), "_info"
               inquire(file=File_aux, exist=File_exists)
               if (.not.File_exists) then
                  11 format(A20, ': ', A)
                  12 format(A20, ': ', I10)
                  13 format(A20, ': ', *(E26.17E3))
                  14 format(A20, ': ')
                  15 format((E26.17E3))
                  open(10, file=File_aux, status='new')
                  write(tmp_str, '(A, A)') trim(Obs%File_Latt), trim(File_suff)
                  write(10, 11) 'Observable', trim(tmp_str)
                  write(10, 11) 'Channel', trim(Obs%Channel)
                  write(10, 12) 'Ntau', Ntau
                  write(10, 13) 'dtau', Obs%dtau
                  write(10, '(A)') '       ====== Bravais Lattice ======'
                  write(10, 12) 'Unit cells', Obs%Latt%N
                  write(10, 13) 'L1', Obs%Latt%L1_p
                  write(10, 13) 'L2', Obs%Latt%L2_p
                  write(10, 13) 'a1', Obs%Latt%a1_p
                  write(10, 13) 'a2', Obs%Latt%a2_p
                  write(10, '(A)') '       ========= Unit cell ========='
                  write(10, 12) 'Coordination number', Obs%Latt_unit%N_coord
                  write(10, 12) 'Number of orbitals', Obs%Latt_unit%Norb
                  write(10, 12) 'Ndim', size(Obs%Latt_unit%Orb_pos_p, 2)
                  do no = 1, Obs%Latt_unit%Norb
                     write(tmp_str, '("Orbital ",I0)') no
                     write(10, 14, advance='no') trim(tmp_str)
                     do i = 1, size(Obs%Latt_unit%Orb_pos_p, 2)
                        write(10, 15, advance='no') Obs%Latt_unit%Orb_pos_p(no,i)
                     enddo
                     write(10, *)
                  enddo
                  close(10)
               endif

               Open(Unit=10, File=File_pr, status="unknown",  position="append")
               If ( Ntau == 1 ) then
                  Write(10, '(E25.17E3, 2(I11))') Obs%Ave_sign, Obs%Latt_unit%Norb, Obs%Latt%N
               else
                  Write(10, '(E25.17E3, 3(I11), E26.17E3)') Obs%Ave_sign, Obs%Latt_unit%Norb, Obs%Latt%N, Ntau, Obs%dtau
               endif
               do I = 1, Obs%Latt%N
                  x_r = dble(Obs%Latt%list(i,1))*Obs%Latt%a1_p + dble(Obs%Latt%list(i,2))*Obs%Latt%a2_p
                  Write(10, '(E25.17E3, 1x, E25.17E3)') X_r(1), X_r(2)
                  Do nt = 1, Ntau
                     do no = 1, Obs%Latt_unit%Norb
                        Write(10, '("(", E25.17E3, ",", E25.17E3, ")")') Obs%Obs_Latt(I,nt,no)
                     enddo
                  enddo
               enddo
               close(10)
               endif

               if (hdf5_enabled) &
                  Call io_hdf5_bin_latt_local(filename, groupname, Obs%Latt, Obs%Latt_Unit, Obs%dtau, Obs%Channel, Obs%Obs_Latt, Obs%Ave_sign)
            Endif

         End Subroutine Print_bin_Latt_Local
!--------------------------------------------------------------------

!--------------------------------------------------------------------

         Subroutine  Print_bin_Vec(Obs,Group_Comm)
           Use comm_mod, only: comm_reduce_mean, comm_reduce_mean_array, is_root, comm_world_rank, comm_size
           Implicit none

           class(Obser_vec), intent(Inout) :: Obs
           Integer, INTENT(IN)  :: Group_Comm

           ! Local
           Integer :: I
           Character (len=64) :: File_pr
           Character (len=64) :: File_aux
           logical            :: File_exists

           Character (len=7), parameter  :: File_h5 = "data.h5"
           Character (len=64)            :: filename, groupname
           INTEGER        :: igroup

           igroup           = comm_world_rank()/comm_size(Group_Comm)
           Obs%Obs_vec  = Obs%Obs_vec /dble(Obs%N)
           Obs%Ave_sign = Obs%Ave_sign/dble(Obs%N)
           write(File_pr, '(A,A)') trim(Obs%File_Vec), "_scal"
           groupname = File_pr
           filename = File_h5

           ! Average over the ranks of the group (no-op without MPI)
           Call comm_reduce_mean_array(Obs%Obs_vec, size(Obs%Obs_vec), Group_Comm)
           Call comm_reduce_mean(Obs%Ave_sign, Group_Comm)

           if (is_root(Group_Comm)) then

              If (tempering_enabled) then
              write(File_pr,'(A,I0,A,A,A)') "Temp_",igroup,"/",trim(Obs%File_Vec), "_scal"
              write(filename ,'(A,I0,A,A)') "Temp_",igroup,"/",trim(File_h5)
              endif

              if (obs_text_output) then
              write(File_aux, '(A,A)') trim(File_pr), "_info"
              inquire(file=File_aux, exist=File_exists)
              if (.not.File_exists) then
                 open(10, file=File_aux, status='new')
                 write(10, '(A)') '====== Analysis Mode ======'
                 write(10, '(A)') trim(Obs%analysis_mode)
                 if(allocated(Obs%description)) then
                   write(10, '(A)') '====== Description ======'
                   do i=1, size(Obs%description, 1)
                     write(10, '(A)') trim(Obs%description(i))
                   enddo
                 endif
                 close(10)
              endif
              Open (Unit=10,File=File_pr, status="unknown",  position="append")
              !WRITE(10,*) size(Obs%Obs_vec,1)+1, (Obs%Obs_vec(I), I=1,size(Obs%Obs_vec,1)), Obs%Ave_sign
              write(10, '(I10)', advance='no') size(Obs%Obs_vec,1)+1
              do I=1,size(Obs%Obs_vec,1)
                 write(10, '(" (",E25.17E3,",",E25.17E3,")")', advance='no') Obs%Obs_vec(I)
              enddo
              write(10, '(E26.17E3)') Obs%Ave_sign
              close(10)
              endif

              if (hdf5_enabled) &
                 Call io_hdf5_bin_vec(filename, groupname, Obs%analysis_mode, Obs%description, Obs%Obs_vec, Obs%Ave_sign)
           endif

         End Subroutine Print_bin_Vec

       end Module Observables
