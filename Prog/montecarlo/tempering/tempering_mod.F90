!  Copyright (C) 2016 - 2022 The ALF project
!
!  This file is part of the ALF project.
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


!--------------------------------------------------------------------
!> @author
!> The ALF Project contributors
!>
!> @brief
!> Parallel tempering and parallel parameters: the only module with the TEMPERING and PARALLEL_PARAMS switches
!> of the Monte Carlo part (ticket #11, ADR 0007).
!>
!> @details
!> The tempering exchange is an algorithm step of its own, Tempering_exchange, called by the main program in the
!> sweeps where Tempering_due is true (every N_Tempering_frequency sweeps). It exists only with TEMPERING and without PARALLEL_PARAMS (parallel parameters:
!> the groups are independent runs, no exchange). Without TEMPERING every routine here does (almost) nothing.
!> The set-up (checks, group count, acceptance observable), the folder of a parameter set (Temp_<g>/) and the
!> tempering lines of the info file are here too.
!> Exchange_Step needs MPI point-to-point calls that comm_mod does not offer, so it keeps `use mpi`.
!--------------------------------------------------------------------
module tempering_mod
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use QMC_runtime_var, only: set_mpi_per_parameter_set
  Use comm_mod, only: mpi_enabled
  Use qmc_walker_mod, only: qmc_walker_t
  Use iso_fortran_env, only: error_unit
#if defined(TEMPERING)
  Use runtime_error_mod, only: ERROR_GLOBAL_UPDATES
  Use QMC_runtime_var, only: get_mpi_per_parameter_set, get_N_exchange_steps, get_N_Tempering_frequency, &
       &                     get_Tempering_calc_det, read_and_broadcast_TEMPERING_var, check_tempering_directories
  Use Global_mod, only: Compute_Fermion_Det, Compute_Ratio_Global
  Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Calc_Fl_map, Ltrot, Op_V, nsigma, &
       &                      Projector, WF_L, WF_R, Group_Comm, reconstruction_needed
  Use Operator_mod, only: Op_phase
  Use Control, only: Control_upgrade_Temp
  Use Observables, only: Obser_Vec, Obser_Vec_make, Obser_Vec_Init, Print_bin_Vec
  Use Fields_mod, only: Fields
  Use Random_Wrap, only: ranf_wrap
  Use replay_mod, only: replay_mode, Replay_decision, REPLAY_TEMPER
  use iso_fortran_env, only: int64
#endif
  Implicit none
  private
  public :: Tempering_setup, Tempering_folder, Tempering_write_info, Tempering_warn_langevin, &
       &    Tempering_init_obs, Tempering_print, Tempering_due, Tempering_exchange

#if defined(TEMPERING)
  Type (Obser_Vec) :: Tempering_acceptance
#endif

contains

  !> @brief Checks of a tempering run, group count and acceptance observable. Without TEMPERING: all MPI processes are one group.
  Subroutine Tempering_setup(Isize)
    Integer, intent(in) :: Isize
#if defined(TEMPERING)
    Integer :: N
    Character (len=64) :: Filename
    if (.not. mpi_enabled) then
       Write(error_unit,*) 'Mpi has to be defined for tempering runs'
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    call read_and_broadcast_TEMPERING_var()
    if ( mod(Isize,get_mpi_per_parameter_set()) .ne. 0 ) then
       Write (error_unit,*) "The number of MPI processes (", Isize, ") is not a multiple of mpi_per_parameter_set (", &
            &               get_mpi_per_parameter_set(), ")"
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    ! Exchange_Step pairs the parameter sets: it needs an even number of them (not for PARALLEL_PARAMS)
#if !defined(PARALLEL_PARAMS)
    if ( mod(Isize/get_mpi_per_parameter_set(),2) .ne. 0 ) then
       Write (error_unit,*) "Tempering needs an even number (>= 2) of parameter sets (MPI processes / mpi_per_parameter_set)"
       CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
#endif
    call check_tempering_directories()
    ! Allocates the Tempering_acceptance (Type Obser_vec) variable that monitors the exchange acceptance
    N = 1
    Filename = "Acc_Temp"
    Call Obser_Vec_make(Tempering_acceptance,N,Filename)
#else
    if (mpi_enabled) call set_mpi_per_parameter_set(Isize)
#endif
#if defined(PARALLEL_PARAMS) && !defined(TEMPERING)
    Write(error_unit,*) 'TEMPERING has to be defined for PARALLEL_PARAMS'
    CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
#endif
  end Subroutine Tempering_setup

  !> @brief Folder of parameter set igroup with its slash (Temp_<igroup>/ with tempering, empty otherwise).
  Function Tempering_folder(igroup) result(folder)
    Integer, intent(in) :: igroup
    Character (len=:), allocatable :: folder
#if defined(TEMPERING)
    Character (len=32) :: tmp
    write(tmp,'(A,I0,A)') "Temp_",igroup,"/"
    folder = trim(tmp)
#else
    folder = ""
#endif
  end Function Tempering_folder

  !> @brief Tempering lines of the info file (open on unit; only TEMPERING without PARALLEL_PARAMS).
  Subroutine Tempering_write_info(unit)
    Integer, intent(in) :: unit
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    Write(unit,*) '# of exchange steps  ', get_N_exchange_steps()
    Write(unit,*) 'Tempering frequency  ', get_N_Tempering_frequency()
    Write(unit,*) 'Tempering Calc_det   ', get_Tempering_calc_det()
#endif
  end Subroutine Tempering_write_info

  !> @brief Langevin mode has no tempering updates: says so if N_exchange_steps > 0 (TEMPERING only).
  Subroutine Tempering_warn_langevin(unit)
    Integer, intent(in) :: unit
#if defined(TEMPERING)
    if ( get_N_exchange_steps() > 0 ) then
       write(unit,*) "Langevin mode does not allow tempering updates."
       write(unit,*) "Overwriting N_exchange_steps to 0."
    endif
#endif
  end Subroutine Tempering_warn_langevin

  !> @brief True in a sweep with an exchange step (every N_Tempering_frequency sweeps; TEMPERING without PARALLEL_PARAMS).
  !> The stored Langevin/HMC/MALA forces are outdated after it.
  Logical Function Tempering_due(NSW)
    Integer, intent(in) :: NSW
    Tempering_due = .false.
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    Tempering_due = (MOD(NSW,get_N_Tempering_frequency()) == 0)
#endif
  end Function Tempering_due

  !> @brief The exchange step: exchanges configurations between parameter sets. Call it where Tempering_due(NSW)
  !> is true, with the host walker current (TEMPERING without PARALLEL_PARAMS only).
  Subroutine Tempering_exchange(walker)
    Type (qmc_walker_t), intent(inout) :: walker
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    CALL Exchange_Step(walker%Phase,walker%GR,walker%udvr, walker%udvl,walker%Stab_nt, walker%udvst, &
         &             get_N_exchange_steps(), get_Tempering_calc_det())
#endif
  end Subroutine Tempering_exchange

  !> @brief Sets the tempering acceptance to zero (TEMPERING only).
  Subroutine Tempering_init_obs()
#if defined(TEMPERING)
    Call Obser_vec_Init( Tempering_acceptance )
#endif
  end Subroutine Tempering_init_obs

  !> @brief Writes the tempering acceptance of the bin (TEMPERING without PARALLEL_PARAMS only).
  Subroutine Tempering_print()
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    Call Print_bin_Vec(Tempering_acceptance,Group_Comm)
#endif
  end Subroutine Tempering_print

#if defined(TEMPERING)
!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Handles parrallel tempering \n
!> This subroutine is called only if the tempering flag is switched on \n
!> Requires MPI
!>
!> @details
!> On entry and on exit the left storage is full, the Green function is on time slice 0 and the phase is set.
!> The same holds on exit but with updated quantities.
!>
!> @param[inout] Phase  Complex
!> \verbatim
!>  Is updated upon acceptance
!> \endverbatim
!> @param[inout] udvl, udvr Class(UDV_State)
!> \verbatim
!>  On entry udvl contains the last udv decomposition such that G=(1 + VL*DL*UL^{dag})^{-1}
!>  udvr  is used as working space
!> \endverbatim
!> @param[inout] GR Complex
!> \verbatim
!>  Green function. Is updated upon acceptance.
!> \endverbatim
!> @param[inout] udvst Class(UDV_State)
!> \verbatim
!>  Storage. Is updated with left propagation upon acceptance
!> \endverbatim
!> @param[in] Stab_nt Integer
!> \verbatim
!>  List of time slices for stabilization.
!> \endverbatim
!> @param[in] N_exchange_steps Integer
!> \verbatim
!> Number of exchange steps
!> \endverbatim
!> @param[in] Tempering_calc_det Logical
!> \verbatim
!>  If true then the fermion determinant is computed in the calulcation of the exchange weight.
!> \endverbatim
!>
!--------------------------------------------------------------------
      Subroutine Exchange_Step(Phase,GR, udvr, udvl, Stab_nt, udvst, N_exchange_steps, Tempering_calc_det)
        Use UDV_State_mod, only: UDV_State
        Use mpi
        use wrapul_mod, only: WRAPUL
        use cgr1_mod, only: CGR
        Implicit none

        !  Arguments
        COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT)                                :: Phase
        CLASS(UDV_State), intent(inout), allocatable, Dimension(:)              :: udvl, udvr
        COMPLEX (Kind=Kind(0.d0)), Dimension(:,:,:), INTENT(INOUT), allocatable :: GR
        CLASS(UDV_State), intent(inout), allocatable, Dimension(:, :) :: udvst
        INTEGER, dimension(:),     INTENT   (IN), allocatable         :: Stab_nt
        INTEGER, INTENT(IN) :: N_exchange_steps
        Logical, INTENT(IN) :: Tempering_calc_det


        !>  Local variables.
        Integer :: NST, NSTM, NF, nf_eff, NT, NT1, NVAR,N, N1,N2, I, NC, n_step,  N_count
        Type    (Fields)           :: nsigma_old
        Real    (Kind=Kind(0.d0)) :: log_T0_Proposal_ratio, Weight, delta_S0_log, ranf_val
        Complex (Kind=Kind(0.d0)) :: Z, Ratiotot, Phase_old, Phase_new
        Real    (Kind=Kind(0.d0)), allocatable :: Det_vec_old(:,:), Det_vec_new(:,:)
        Complex (Kind=Kind(0.d0)), allocatable :: Phase_Det_new(:), Phase_Det_old(:)
        Complex (Kind=Kind(0.d0)) :: Ratio(2), Ratio_p(2),Phase_array(N_FL)
        Logical :: TOGGLE, L_Test
        Integer, allocatable :: List_partner(:), List_masters(:)

        ! Keep track of where the configuration originally came from
        Integer        :: nsigma_irank, nsigma_old_irank, nsigma_irank_temp
        Integer        :: n_GR
        Integer (Kind=int64) :: n_GR_64

        !Integer, Dimension(:,:),  allocatable :: nsigma_orig, nsigma_test
        !Integer :: I1, I2

        Integer        :: Isize, Irank, Ierr, irank_g, isize_g, igroup
        Integer        :: STATUS(MPI_STATUS_SIZE)

        Character (Len=64)  :: storage


        CALL MPI_COMM_SIZE(MPI_COMM_WORLD,ISIZE,IERR)
        CALL MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,IERR)
        call MPI_Comm_rank(Group_Comm, irank_g, ierr)
        call MPI_Comm_size(Group_Comm, isize_g, ierr)
        igroup           = irank/isize_g
        nsigma_irank     = irank

        n1 = size(nsigma%f,1)
        n2 = size(nsigma%f,2)
        NSTM = Size(udvst, 1)
        call nsigma_old%make(n1, n2)
        if (Tempering_calc_det) then
           Allocate ( Det_vec_old(NDIM,N_FL), Det_vec_new(NDIM,N_FL) )
           Allocate ( Phase_Det_new(N_FL), Phase_Det_old(N_FL) )
        endif
        Allocate ( List_partner(0:Isize-1), List_masters(Isize/2) )

        !         Allocate ( nsigma_orig(n1,n2) )
        !         nsigma_orig = nsigma

        !  Compute for each core the old weights.
        L_test = .false.
        if (Tempering_calc_det) then
           ! Set old weight.
           storage = "Full"
           Call Compute_Fermion_Det(Phase_det_old,Det_Vec_old, udvl, udvst, Stab_nt, storage)
           Phase_array=1.0d0
           Do nf_eff = 1,N_Fl_eff
              nf=Calc_Fl_map(nf_eff)
              Phase_array(nf) = Phase_det_old(nf)
              Call Op_phase(Phase_array(nf),OP_V,Nsigma,nf)
           Enddo
           if (reconstruction_needed) call ham%weight_reconstruction(Phase_array)
           Phase_old=product(Phase_array)
           Phase_old=Phase_old**N_SUN
        endif
        !> Store old configuration
        nsigma_old%f = nsigma%f
        nsigma_old%t = nsigma%t
        nsigma_old_irank = nsigma_irank
        ! Setup the list of masters
        nc = 0
        Do I  = 0,Isize-1,2*Isize_g
           do n = 0,isize_g-1
              nc = nc + 1
              List_masters(nc)  = I + n
           enddo
        Enddo
        if (L_Test) then
           if (Irank == 0)  then
              Write(6,*) 'List  of masters: '
              Do nc = 1,Isize/2
                 Write(6,*) nc, list_masters(nc)
              Enddo
           endif
        endif
        DO N_count = 1,N_exchange_steps
           !  Set the partner rank on each core
           If (Irank == 0 ) then
              n_step = isize_g
              if (  ranf_wrap() > 0.5d0 ) n_step = -isize_g
              Do I = 0,Isize-1,2*isize_g
                 do n = 0,isize_g-1
                    List_partner(npbc_tempering(I  + n             ,Isize)) =  npbc_tempering(I + n   + n_step ,Isize)
                    List_partner(npbc_tempering(I  + n  + n_step  , Isize)) =  npbc_tempering(I + n            ,Isize)
                 enddo
              enddo
           endif

           CALL MPI_BCAST(List_partner, Isize  ,MPI_INTEGER,   0,MPI_COMM_WORLD,ierr)

           If (L_test) then
              if (Irank == 0 ) then
                 Write(6,*) 'Testing global : '
                 do  I = 0,Isize -1
                    Write(6,*)   I, List_partner(I) !, Phase_old, Phase
                    Write(11,*)  I, List_partner(I) !, Phase_old, Phase
                 enddo
                 Write(11,*)
              endif
           Endif


           !  Exchange configurations
           !  The types do not change --> no need to exchange them
           n = size(nsigma_old%f,1)*size(nsigma_old%f,2)
           CALL MPI_Sendrecv(nsigma_old%f    , n, MPI_COMPLEX16, List_partner(IRANK), 0, &
                    &        nsigma%f        , n, MPI_COMPLEX16, List_partner(IRANK), 0, MPI_COMM_WORLD,STATUS,IERR)
           CALL MPI_Sendrecv(nsigma_old_irank, 1, MPI_INTEGER, List_partner(IRANK), 0, &
                    &        nsigma_irank    , 1, MPI_INTEGER, List_partner(IRANK), 0, MPI_COMM_WORLD,STATUS,IERR)

           !  Each node now has a new configuration nsigma


           if (Tempering_calc_det) then
              !  HERE
              !  Compute ratio on weights one each rank
              storage = "Empty"
              Call Compute_Fermion_Det(Phase_det_new,Det_Vec_new, udvl, udvst, Stab_nt, storage)

              Phase_array = cmplx(1.d0,0.d0,kind=kind(0.d0))
              Do nf_eff = 1,N_Fl_eff
                 nf=Calc_FL_map(nf_eff)
                 Phase_array(nf) = Phase_det_new(nf)
                 Call Op_phase(Phase_array(nf),OP_V,Nsigma,nf)
              Enddo
              if (reconstruction_needed) call ham%weight_reconstruction(Phase_array)
              Phase_new=product(Phase_array)
              Phase_new=Phase_new**N_SUN

              log_T0_Proposal_ratio = 0.d0
              Ratiotot = Compute_Ratio_Global(Phase_Det_old, Phase_Det_new, &
                   &            Det_vec_old, Det_vec_new, nsigma_old, log_T0_Proposal_ratio,Ratio)

              If (L_Test) Write(6,*) 'Ratio_global: Irank, Partner',Irank,List_partner(Irank), &
                   &                  Ratiotot, Ratio(1)*exp(Ratio(2))
           else
              delta_S0_log = ham%Get_Delta_S0_global(Nsigma_old)
              Ratio(1) = 1.0d0 !!! @FAKHER @JONAS double check please
              Ratio(2) = delta_S0_log
           endif

           !  Acceptace/rejection decision taken on master node after receiving information from slave
           Do nc = 1,Isize/2 ! Loop over masters
              I = List_masters(nc)
              If (Irank == I ) Then
                 CALL MPI_SEND(Ratio   ,2, MPI_COMPLEX16  , List_partner(I), I+1024, MPI_COMM_WORLD,IERR)
              else if (IRANK == List_Partner(I) ) Then
                 CALL MPI_RECV(Ratio_p    , 2, MPI_COMPLEX16,  I, I+1024, MPI_COMM_WORLD,STATUS,IERR)
                 !Weight = abs(Ratiotot_p*Ratiotot)
                 Weight= abs(Ratio(1) * Ratio_p(1) * exp( Ratio_p(2) + Ratio(2)  ) )
                 TOGGLE = .false.
                 ranf_val = ranf_wrap()
                 if (replay_mode /= 0) call Replay_decision(REPLAY_TEMPER, Weight, ranf_val)
                 if ( Weight > ranf_val )  Toggle =.true.
                 If (L_Test) Write(6,*) 'Master : ', List_Partner(I), I, Weight, Toggle
              endif
           enddo

           !>  Send result of acceptance/rejection decision form master to slave
           Do nc =  1,Isize/2 ! Loop over masters
              I = List_masters(nc)
              If (Irank == List_Partner(I) ) Then
                 ! Write(6,*) 'Send from ', List_Partner(I), 'to, ', I, I + 512
                 CALL MPI_SEND(Toggle, 1, MPI_LOGICAL, I, I+1024, MPI_COMM_WORLD,IERR)
              else if (IRANK == I ) Then
                 CALL MPI_RECV(Toggle , 1, MPI_LOGICAL,   List_partner(I), I+1024 ,MPI_COMM_WORLD,STATUS,IERR)
                 If (L_Test) Write(6,*) 'Slave : ', Irank,  Toggle
              endif
           enddo

           If (L_Test) Write(6,*) 'Final: ',  Irank, List_partner(Irank), toggle
           Call Tempering_obser(Toggle)
           Call Control_upgrade_Temp  (Toggle)
           If (toggle)  then
              !     Move has been accepted
              if (Tempering_calc_det) then
                 Phase_old     = Phase_new
                 Phase_det_old = Phase_det_new
                 Det_vec_old   = Det_vec_new
              endif
              nsigma_old%f       = nsigma%f
              nsigma_old%t       = nsigma%t
              nsigma_old_irank = nsigma_irank
           else
              nsigma%f       = nsigma_old%f
              nsigma%t       = nsigma_old%t
              nsigma_irank = nsigma_old_irank
           endif
        enddo

        ! Finalize
        if (Tempering_calc_det) then
           ! If move has been accepted, no use to recomute storage
           If (.not.TOGGLE) then
              DO nf_eff = 1,N_FL_eff
                 nf=Calc_Fl_map(nf_eff)
                 if (Projector) then
                    CALL udvl(nf_eff)%reset('l',WF_L(nf)%P)
                 else
                    CALL udvl(nf_eff)%reset('l')
                 endif
              ENDDO
              DO NST = NSTM-1,1,-1
                 NT1 = Stab_nt(NST+1)
                 NT  = Stab_nt(NST  )
                 !Write(6,*) NT1,NT, NST
                 CALL WRAPUL(NT1,NT, udvl)
                 Do nf_eff = 1,N_FL_eff
                    udvst(NST, nf_eff) = udvl(nf_eff)
                 ENDDO
              ENDDO
              NT1 = stab_nt(1)
              CALL WRAPUL(NT1,0, udvl)
           Endif
           ! Compute the Green functions so as to provide correct starting point for the sequential updates.
           NVAR  = 1
           Phase_array = cmplx(1.d0,0.d0,kind(0.d0))
           do nf_eff = 1,N_Fl_eff
              nf=Calc_Fl_map(nf_eff)
              CALL CGR(Z, NVAR, GR(:,:,nf), udvr(nf_eff),  udvl(nf_eff))
              call Op_phase(Z,OP_V,Nsigma,nf)
              Phase_array(nf)=Z
           Enddo
           if (reconstruction_needed) call ham%weight_reconstruction(Phase_array)
           Phase=product(Phase_array)
           Phase=Phase**N_SUN
        else
           !  Send >> Phase, GR, udvr, udvl, udvst << to new node
           !  First step: Each node sends to IRANK=0 its value nsigma_irank,
           !  which is the node where its new Phase, GR, udvr, udvl, udvst is stored
           !  This node then tells each node where to send its now old Phase, GR, udvr, udvl, udvst
           !  Finally, the variables get submitted
           If (Irank == 0) then
              Do I = 1,Isize-1
                 CALL MPI_RECV(nsigma_irank_temp , 1, MPI_INTEGER, I, 0, MPI_COMM_WORLD,STATUS,IERR)
                 If ( nsigma_irank_temp == 0) then
                    nsigma_old_irank = I
                 else
                    CALL MPI_SEND(I , 1, MPI_INTEGER, nsigma_irank_temp, 0, MPI_COMM_WORLD,IERR)
                 endif
              enddo
              If ( nsigma_irank /= 0 ) then
                 CALL MPI_SEND(0 , 1, MPI_INTEGER, nsigma_irank, 0, MPI_COMM_WORLD,IERR)
              endif
           else
              CALL MPI_SEND(nsigma_irank     , 1, MPI_INTEGER, 0, 0, MPI_COMM_WORLD,IERR)
              CALL MPI_RECV(nsigma_old_irank , 1, MPI_INTEGER, 0, 0, MPI_COMM_WORLD,STATUS,IERR)
           endif

           if ( nsigma_irank /= irank ) then
              CALL MPI_Sendrecv_Replace(Phase, 1, MPI_COMPLEX16, nsigma_old_irank, 0, &
                   &        nsigma_irank, 0, MPI_COMM_WORLD, STATUS, IERR)

              ! 8-byte product: the element count of an MPI call is a default integer (KNOWN_ISSUES.md, L3)
              n_GR_64 = int(size(GR,1),int64)*int(size(GR,2),int64)*int(size(GR,3),int64)
              if ( n_GR_64 > int(huge(n_GR),int64) ) then
                 write(error_unit,*) "Tempering exchange: the Green function has ", n_GR_64, " elements, more than an MPI call can send."
                 CALL Terminate_on_error(ERROR_GLOBAL_UPDATES,__FILE__,__LINE__)
              endif
              n_GR = int(n_GR_64)
              CALL MPI_Sendrecv_Replace(GR, n_GR, MPI_COMPLEX16, nsigma_old_irank, 0, &
                   &        nsigma_irank, 0, MPI_COMM_WORLD, STATUS, IERR)

              do nf_eff = 1,N_Fl_eff
                 CALL udvr(nf_eff)%MPI_Sendrecv(nsigma_old_irank, 0, nsigma_irank, 0, STATUS, IERR)
              enddo
              do nf_eff = 1,N_Fl_eff
                 CALL udvl(nf_eff)%MPI_Sendrecv(nsigma_old_irank, 0, nsigma_irank, 0, STATUS, IERR)
              enddo
              do NST = 1, NSTM
                 do nf_eff = 1,N_Fl_eff
                    CALL udvst(NST, nf_eff)%MPI_Sendrecv(nsigma_old_irank, 0, nsigma_irank, 0, STATUS, IERR)
                 enddo
              enddo
           endif
        endif


        call nsigma_old%clear

        if (Tempering_calc_det) then
           Deallocate ( Det_vec_old, Det_vec_new )
           Deallocate ( Phase_Det_new, Phase_Det_old )
        endif
        Deallocate ( List_partner, List_masters )

      end Subroutine Exchange_Step

!--------------------------------------------------------------------
!> @author
!> The ALF Project contributors
!>
!> @brief
!> Periodic boundary conditions required to defined master and slave for the tempering
!--------------------------------------------------------------------
      Integer function  npbc_tempering(n,Isize)
        implicit none
        Integer,  INTENT(IN)   :: Isize,n

        npbc_tempering = n
        if (  npbc_tempering < 0       ) npbc_tempering = npbc_tempering +  Isize
        if (  npbc_tempering > Isize -1) npbc_tempering = npbc_tempering -  Isize

      end function npbc_tempering


!--------------------------------------------------------------------
!> @author
!> The ALF Project contributors
!>
!> @brief
!> Measures Tempering_acceptance
!--------------------------------------------------------------------
      Subroutine Tempering_obser(toggle)
        Implicit none

        Logical, intent(in) :: toggle
        Tempering_acceptance%N         =  Tempering_acceptance%N + 1
        Tempering_acceptance%Ave_sign  =  Tempering_acceptance%Ave_sign + 1.d0
        if (toggle) Tempering_acceptance%Obs_vec(1) = Tempering_acceptance%Obs_vec(1) +  cmplx(1.d0,0.d0,kind(0.d0))

      end Subroutine Tempering_obser
#endif

end module tempering_mod
