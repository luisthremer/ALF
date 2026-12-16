!  Copyright (C) 2016 - 2023 The ALF project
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
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Handles Hubbard Stratonovitch fields.
!>
!> @details
!> A general operator has the form: \f$ \gamma_{n,\tau} e^{ \phi_{n,\tau} g \hat{O}_{n,\tau} }  \f$.
!>
!> For  type=1 the fields, f, take two  integer values, \f$\pm 1 \f$ and  \f$ \gamma_{n,\tau}(f) = 1,  \phi_{n,\tau}(f) = f \f$
!>
!> For  type=2 the fields, f, take four integer values \f$\pm 1, \pm 2 \f$ and
!>     \f[ \gamma_{n,\tau}(\pm 1)  = 1 + \sqrt{6}/3,
!>      \gamma_{n,\tau}(\pm 2)  = 1 - \sqrt{6}/3,  \phi_{n,\tau}(\pm 1) = \pm \sqrt{2  ( 3 - \sqrt{6} ) },
!>       \phi_{n,\tau}(\pm 2) = \pm \sqrt{2  ( 3 + \sqrt{6} ) }  \f]
!> For  type=3 the fields, f, are real and  \f$ \gamma_{n,\tau}(f)  = 1, \phi_{n,\tau}(f) = f \f$
!>
!> For  type=4   is  for  two  HS  fields  per  vertex,  encoded in the  real  and imaginary parts of f.
!>                Re(f) = \pm 1, pm 2,  and   Im(f) is  real    with    
!>                 gamma = gamma(Re(f))   and   phi = \sqrt{1 + aimag(f) } eta(real(f))  
!--------------------------------------------------------------------


     Module Fields_mod
       
       Use program_variant_mod, only: Tempering_folder
       
       Use comm_mod, only: comm_world, comm_world_rank, comm_world_size, comm_rank, comm_size, comm_send, comm_recv, &
            &                  comm_allreduce_sum_i4
       Use io_adapter_mod, only: hdf5_enabled, io_hdf5_open, io_conf_read_h5, io_conf_write_h5
       Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_FIELDS, ERROR_FILE_NOT_FOUND, Is_finite
       Use Random_Wrap, only: RANSET, RANGET, NRANF, GET_SEED_LEN, RANF_WRAP
       use iso_fortran_env, only: output_unit, error_unit
       use iso_c_binding, only: c_char, c_int, c_null_char
       Implicit none

       Public Fields
       Public Fields_init
       Public Field_Phi, Field_Gama
       Public Chain_seed

       Private

       Interface
          ! libc rename(2): atomically replaces the target on POSIX file systems
          Function c_rename(old, new) Bind(C, name="rename") Result(rc)
            Import :: c_char, c_int
            Character (kind=c_char), Intent(in) :: old(*), new(*)
            Integer (c_int) :: rc
          End Function c_rename
       End Interface

       Real (Kind=Kind(0.d0))  :: Phi_st(-2:2,2),  Gama_st(-2:2,2)
       Real (Kind=Kind(0.d0))  :: FLIP_st(-2:2,3)
       Real (Kind=Kind(0.d0))  :: Amplitude

       Type Fields
          Complex (Kind=Kind(0.d0)), allocatable    :: f(:,:)             ! Field
          Integer                  , allocatable    :: t(:)               ! Type
          Integer                  , allocatable    :: Flip_protocol(:)   ! Flip_protocol   Allows  for different  flip  protocols.
                                                                          ! Used only  for  type  4.
          Real (Kind=Kind(0.d0)), allocatable     :: restart_cache(:)   ! Optional extra state stored with the configuration
                                                                          ! (Langevin/HMC forces, KNOWN_ISSUES L4); filled by
                                                                          ! the caller before out and by in when present in the file.
        CONTAINS
          procedure  :: make  => Fields_make
          procedure  :: clear => Fields_clear
          procedure  :: set   => Fields_set
          procedure  :: out   => Fields_out
          procedure  :: in    => Fields_in
          procedure  :: i     => Fields_get_i
          procedure  :: Phi   => Fields_Phi
          procedure  :: Gama  => Fields_Gama
          procedure  :: Flip  => Fields_Flip
          procedure, private  :: read_conf    => Fields_read_conf
          procedure, private  :: read_conf_h5 => Fields_read_conf_h5
          procedure, private  :: write_conf   => Fields_write_conf
       END TYPE Fields

    Contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Returns Phi of the field this(n_op,n_tau)
!>
!-------------------------------------------------------------------

      Complex (Kind=Kind(0.d0)) function  Fields_Phi(this,n_op,n_tau)

        Implicit none
        Class (Fields) :: this
        Integer, INTENT(IN) ::  n_op, n_tau

        Fields_Phi = Field_Phi(this%t(n_op), this%f(n_op,n_tau))
      end function Fields_Phi

!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Returns Phi of one field value f of type t (1: Ising, 2: four-valued, 3: continuous, 4: four-valued with an
!> amplitude in the imaginary part), without a Fields object.
!> @details
!> The routines that need Phi of a proposed or a given field value once per call (the wrap of a vertex, the ratio
!> of a local move) use this function: building a Fields object of one field for it costs three allocations per
!> call (issue #331).
!-------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) function  Field_Phi(t, f)

        Implicit none
        Integer,                   INTENT(IN) :: t
        Complex (Kind=Kind(0.d0)), INTENT(IN) :: f

        select case (t)
        case(1)
           Field_Phi = cmplx(Phi_st(Nint(real(f)),1), 0.d0,kind(0.d0))
        case(2)
           Field_Phi = cmplx(Phi_st(Nint(real(f)),2), 0.d0,kind(0.d0))
        case(3)
           Field_Phi = cmplx(real(f,kind(0.d0))     , 0.d0,kind(0.d0))
        case(4)
           Field_Phi = cmplx(Phi_st(Nint(real(f)),2),0.d0,kind(0.d0)) * &
                &       sqrt(cmplx( 1.d0 +  aimag(f), 0.d0,kind(0.d0)) )
        case default
           Write(error_unit,*) 'Error in Fields_Phi'
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        end select
      end function Field_Phi

!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Returns Gamma of the field this(n_op,n_tau)
!>
!-------------------------------------------------------------------
      Real (Kind=Kind(0.d0)) function Fields_Gama(this,n_op,n_tau)

        Implicit none
        Class (Fields) :: this
        Integer, INTENT(IN) ::  n_op, n_tau

        Fields_Gama = Field_Gama(this%t(n_op), this%f(n_op,n_tau))
      end function Fields_Gama

!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Returns Gamma of one field value f of type t, without a Fields object (see Field_Phi).
!-------------------------------------------------------------------
      Real (Kind=Kind(0.d0)) function Field_Gama(t, f)

        Implicit none
        Integer,                   INTENT(IN) :: t
        Complex (Kind=Kind(0.d0)), INTENT(IN) :: f

        select case (t)
        case(1)
           Field_GAMA = 1.d0
        case(2)
           Field_GAMA = GAMA_st(Nint(Real(f)),2)
        case(3)
           Field_GAMA = 1.d0
        case(4)
           Field_GAMA = GAMA_st(Nint(Real(f)),2)
        case default
           Write(error_unit,*) 'Error in Fields_GAMA'
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        end select

      end function Field_Gama

!-------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Flips the field this(n_op,n_tau)
!>
!-------------------------------------------------------------------
      Complex (Kind=Kind(0.d0)) function  Fields_flip(this,n_op,n_tau)

        Implicit none
        Class (Fields)      :: this
        Integer, INTENT(IN) :: n_op, n_tau

       
        select case (this%t(n_op))
        case(1)
           Fields_flip = - this%f(n_op,n_tau)
        case (2)
           Fields_flip =   cmplx(Flip_st( nint(real(this%f(n_op,n_tau))),nranf(3)),  0.d0,  Kind(0.d0) )
        case (3)
           Fields_flip =   cmplx(real(this%f(n_op,n_tau)) + Amplitude*( ranf_wrap() - 0.5D0), 0.d0,  Kind(0.d0))
        case (4)
           Select case (this%Flip_Protocol(n_op))
           case(1) ! Flip one of  the  two  fields randomly,  this is the  default
              If (ranf_wrap() > 0.5D0 )  then 
                 Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),nranf(3))             , &
                      &                 aimag(this%f(n_op,n_tau)), Kind(0.d0))
              else
                 Fields_flip =   cmplx( real(this%f(n_op,n_tau)) , &
                      &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( ranf_wrap() - 0.5D0) , Kind(0.d0))
              endif
           case(2) ! Flip both  fields
              Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),nranf(3))                , &
                   &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( ranf_wrap() - 0.5D0) , Kind(0.d0))
              
           case(3) ! Flip only  the  real  part
              Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),nranf(3))             , &
                   &                 aimag(this%f(n_op,n_tau)), Kind(0.d0))
           case(4) ! Flip only  the   impaginary  part
              Fields_flip =   cmplx( real(this%f(n_op,n_tau)) , &
                   &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( ranf_wrap() - 0.5D0) , Kind(0.d0))
           case default
              Write(error_unit,*) 'No flip protocol provided for  field. '
              CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
           end Select
           
        case default
           Write(error_unit,*) 'Error in Fields. '
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        end select
        
      end function Fields_flip
      
!-------------------------------------------------------------------

      Integer function Fields_get_i(this,n_op,n_tau)

        Implicit none
        Class (Fields) :: this
        Integer, INTENT(IN) ::  n_op, n_tau

        if ( this%t(n_op) == 1 .or.   this%t(n_op) == 2 ) then
           Fields_get_i = NINT(Real(this%f(n_op,n_tau)))
        else
           Write(error_unit,*) "Error in fields"
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        endif

      end function Fields_get_i
!--------------------------------------------------------------------
!> @brief
!> Seed of chain `chain` (0 .. n_chains-1) from the file File_seeds.
!> @details
!> Chain c reads line n_chains - c, the line an MPI run with n_chains ranks
!> and one walker per rank gives to rank c (Set_Random_number_Generator).
!> Every process reads the file itself.
!--------------------------------------------------------------------
     Integer function Chain_seed(File_seeds, chain, n_chains) result(seed)
       Character (LEN=*), Intent(IN) :: File_seeds
       Integer,           Intent(IN) :: chain, n_chains
       Integer :: i, ierr, iu

       OPEN(NEWUNIT=iu,FILE=File_seeds,STATUS='OLD',ACTION='READ',IOSTAT=IERR)
       IF (IERR /= 0) THEN
          WRITE(error_unit,*) 'Chain_seed: unable to open <seeds>',IERR
          CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
       END IF
       DO i = 1, n_chains - chain
          READ (iu,*,IOSTAT=IERR) seed
          IF (IERR /= 0) THEN
             WRITE(error_unit,*) 'Chain_seed: <seeds> needs ', n_chains, ' lines (one per chain)'
             CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
          END IF
       ENDDO
       CLOSE(iu)
     end function Chain_seed

!-------------------------------------------------------------------
      Subroutine Fields_make(this,N_OP,N_tau)
        Implicit none
        Class (Fields), INTENT(INOUT)  :: this
        Integer, INTENT(IN)            :: N_OP, N_tau

        !Write(6,*) "Allocating  fields: ", N_op, N_tau
        allocate (this%f(N_OP,N_tau), this%t(N_OP), this%Flip_protocol(N_OP) )

        
        this%f = cmplx(0.d0,0.d0,kind(0.d0)) ;  this%t = 0; this%flip_protocol = 1

      end Subroutine Fields_make
!-------------------------------------------------------------------
      Subroutine Fields_clear(this)
        Implicit none
        Class (Fields) :: this

        deallocate (this%f, this%t,  this%Flip_protocol )
        if (allocated(this%restart_cache)) deallocate(this%restart_cache)
      end Subroutine Fields_clear

!-------------------------------------------------------------------

      Subroutine Fields_init(Amplitude_in)

        Implicit none

        Real  (Kind=Kind(0.d0)), Optional, Intent(IN) :: Amplitude_in

        !Local
        Integer :: n

        Amplitude = 1.d0
        If (Present(Amplitude_in)) Amplitude = Amplitude_in

        Phi_st = 0.d0
        do n = -2,2
           Phi_st(n,1) = real(n,Kind=Kind(0.d0))
        enddo
        Phi_st(-2,2) = - SQRT(2.D0 * ( 3.D0 + SQRT(6.D0) ) )
        Phi_st(-1,2) = - SQRT(2.D0 * ( 3.D0 - SQRT(6.D0) ) )
        Phi_st( 1,2) =   SQRT(2.D0 * ( 3.D0 - SQRT(6.D0) ) )
        Phi_st( 2,2) =   SQRT(2.D0 * ( 3.D0 + SQRT(6.D0) ) )

        Do n = -2,2
           gama_st(n,1) = 1.d0
        Enddo
        GAMA_st(-2,2) = 1.D0 - SQRT(6.D0)/3.D0
        GAMA_st( 2,2) = 1.D0 - SQRT(6.D0)/3.D0
        GAMA_st(-1,2) = 1.D0 + SQRT(6.D0)/3.D0
        GAMA_st( 1,2) = 1.D0 + SQRT(6.D0)/3.D0

        FLIP_st(-2,1) = -1.d0
        FLIP_st(-2,2) =  1.d0
        FLIP_st(-2,3) =  2.d0

        FLIP_st(-1,1) =  1.d0
        FLIP_st(-1,2) =  2.d0
        FLIP_st(-1,3) = -2.d0

        FLIP_st( 1,1) =  2.d0
        FLIP_st( 1,2) = -2.d0
        FLIP_st( 1,3) = -1.d0

        FLIP_st( 2,1) = -2.d0
        FLIP_st( 2,2) = -1.d0
        FLIP_st( 2,3) =  1.d0

      end Subroutine Fields_init



!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Reads in field configuration
!>
!> @details
!> Reads in the field configuration and seeds if present so as to
!> pursue a run. If  the configuration is not present  the
!> routine will generate one randomly. Note that the random number generator is
!> initialized from the  seeds file in the routine Set_Random_number_Generator  of the
!> module random_wrap_mod.F90
!>
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> On input  test%t(:) is set. The operator types are time independent.
!> On output test%f(:,:) is initialized \endverbatim
!>
!> @param [IN] Group_Comm
!> \verbatim
!> Type Integer
!> Communicator for MPI \endverbatim
!>
!> @param [Optional]  Initial_field
!> \verbatim
!> Type Complex
!> Initial field \endverbatim
!--------------------------------------------------------------------
      Subroutine Fields_in(this,Group_Comm,Initial_field,chain,n_chains)

        Implicit none

        Class (Fields)        , INTENT(INOUT) :: this
        Integer               , INTENT(IN   ) :: Group_Comm
        Complex (Kind=Kind(0.d0)), Dimension(:,:), Optional   :: Initial_field
        ! Several walkers per process: chain index (file number confin_<chain>) and number of chains (Chain_seed)
        Integer               , INTENT(IN   ), Optional :: chain, n_chains

        ! LOCAL
        Integer                 :: IERR, SEED_IN, I, ISIZE, IRANK, irank_g, igroup, n_have, my_have
        Integer, DIMENSION(:), ALLOCATABLE :: SEED_VEC
        Logical ::   LCONF, LCONF_H5, LNEW
        Character (LEN=64) :: FILE_TG, FILE_seeds, FILE_info, File1, FILE_TG_H5, File1_h5
        Integer :: ich

        ! Without MPI: one rank, group 0
        ISIZE   = comm_world_size()
        IRANK   = comm_world_rank()
        irank_g = comm_rank(Group_Comm)
        igroup  = irank/comm_size(Group_Comm)
        ich = irank_g
        if (present(chain)) ich = chain

            File1 = Tempering_folder(igroup)//"confin_0"
            write(FILE_TG,'(A,I0)') Tempering_folder(igroup)//"confin_",ich
            FILE_info = Tempering_folder(igroup)//"info"
            FILE_seeds="seeds"
            write(FILE1_H5,  '(A,A)') trim(FILE1)  , ".h5"
            write(FILE_TG_H5,'(A,A)') trim(FILE_TG), ".h5"

            INQUIRE (FILE=File1, EXIST=LCONF)
            INQUIRE (FILE=File1_h5, EXIST=LCONF_H5)
            IF (LCONF .and. LCONF_H5) THEN
               write(error_unit,*) "ERROR: Both plain text configuration file confin_0 and HDF5 file confin_0.h5 exists."
               write(error_unit,*) "   Delete one of them to remove ambiguity, program aborted!"
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            ENDIF
            ! Rank 0 sends the seeds of the ranks that start fresh (below): all ranks must agree on whether the run starts
            ! fresh, else the receivers wait for ever (ticket #176: parameter set added to a restarted run).
            if (.not. present(chain)) then
               my_have = 0
               if (LCONF .or. LCONF_H5) my_have = 1
               CALL comm_allreduce_sum_i4(my_have, n_have, comm_world())
               if (n_have /= 0 .and. n_have /= ISIZE) then
                  if (IRANK == 0) then
                     write(error_unit,*) "ERROR: the configuration file confin_0 exists in some parameter-set folders but not in others."
                     write(error_unit,*) "   Either every folder has confin_0 (restart) or none has (fresh start), program aborted!"
                  endif
                  if (irank_g == 0) then
                     if (LCONF .or. LCONF_H5) then
                        write(error_unit,*) "   folder '"//Tempering_folder(igroup)//"' has confin_0"
                     else
                        write(error_unit,*) "   folder '"//Tempering_folder(igroup)//"' has NO confin_0"
                     endif
                  endif
                  CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
               endif
            endif
            LNEW = .false.
            IF (hdf5_enabled) THEN
               CALL io_hdf5_open()
               IF (LCONF_H5) THEN
                  CALL this%read_conf_h5(FILE_TG_H5)
               elseif (LCONF) THEN
                  write(error_unit,*) "WARNING: READING plain text configuration file confin_0 even though HDF5 support is compiled in."
                  write(error_unit,*) "   This feature is only for switching from plain text to HDF5, please do not mix up both formats!"
                  CALL this%read_conf(FILE_TG)
               ELSE
                  LNEW = .true.
               ENDIF
            ELSE
               IF (LCONF_H5) THEN
                  write(error_unit,*) "ERROR: HDF5 configuration file confin_0.h5 exists, even though program is compiled"
                  write(error_unit,*) "   without HDF5! You cannot mix up HDF5 runs with non-HDF5 runs, program aborted!"
                  CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
               ENDIF
               IF (LCONF) THEN
                  CALL this%read_conf(FILE_TG)
               ELSE
                  LNEW = .true.
               ENDIF
            ENDIF
            IF (LNEW) THEN
               if (present(chain)) then
                  SEED_IN = Chain_seed(FILE_seeds, chain, n_chains)
               else
               ! Rank 0 reads one seed per rank and sends it (without MPI: one rank, no sends)
               IF (IRANK == 0) THEN
                  WRITE(6,*) 'No initial configuration'
                  OPEN(UNIT=5,FILE=FILE_seeds,STATUS='OLD',ACTION='READ',IOSTAT=IERR)
                  IF (IERR /= 0) THEN
                     WRITE(error_unit,*) 'Fields_in: unable to open <seeds>',IERR
                     CALL Terminate_on_error(ERROR_FILE_NOT_FOUND,__FILE__,__LINE__)
                  END IF
                  DO I = ISIZE-1,1,-1
                     READ (5,*) SEED_IN
                     CALL comm_send(SEED_IN, I, I+1024)
                  ENDDO
                  READ(5,*) SEED_IN
                  CLOSE(5)
               ELSE
                  CALL comm_recv(SEED_IN, 0, IRANK + 1024)
               ENDIF
               endif
               ALLOCATE (SEED_VEC(1))
               SEED_VEC(1) = SEED_IN
               CALL RANSET(SEED_VEC)
               DEALLOCATE (SEED_VEC)
               If (Present(Initial_field)) then
                  this%f = Initial_field
               else
                  Call  this%set()
               endif
               if (irank_g == 0) then
                  Open (Unit = 50,file=FILE_info,status="unknown",position="append")
                  WRITE(50,*) 'No initial configuration, Seed_in', SEED_IN
                  Close(50)
               endif
            ENDIF
            call Fields_test(this)

       end Subroutine Fields_in
!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Writes out the field configuration
!>
!> @details
!
!> @param [IN] this
!> \verbatim
!> Type Fields
!>
!> @param [IN] Group_Comm
!> \verbatim
!> Type Integer
!> Communicator for MPI \endverbatim
!>
!--------------------------------------------------------------------

       SUBROUTINE Fields_out(this,Group_Comm,chain)

         IMPLICIT NONE

         Class (Fields), INTENT(INOUT) :: this
         Integer,        INTENT(IN   ) :: Group_Comm
         Integer,        INTENT(IN   ), Optional :: chain   ! several walkers per process: confout_<chain>

         ! LOCAL
         CHARACTER (LEN=64) :: FILE_TG
         Integer :: ich, irank_g, igroup

         irank_g = comm_rank(Group_Comm)
         igroup  = comm_world_rank()/comm_size(Group_Comm)
         ich = irank_g
         if (present(chain)) ich = chain
         write(FILE_TG,'(A,I0)') Tempering_folder(igroup)//"confout_",ich

         if (hdf5_enabled) write(FILE_TG,'(A,A)') trim(FILE_TG), ".h5"
         call this%write_conf(FILE_TG)

       END SUBROUTINE Fields_out


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Test if the field values are consistent with the field types.
!>
!> @details
!>
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> \endverbatim
!--------------------------------------------------------------------
       Subroutine  Fields_test(this)

         Implicit none

         Class (Fields), INTENT(INOUT) :: this

         Integer :: nt, I

         !Write(6,*) "Fields_set", size(this%f,1), size(this%f,2)
         Do nt = 1,size(this%f,2)
            Do I = 1,size(this%f,1)
               ! NaN passes the comparisons below (e.g. from confin_0.h5) and crashes the run later
               if (.not. (Is_finite(real(this%f(I,nt))) .and. Is_finite(aimag(this%f(I,nt))))) then
                  write(error_unit, '(A,I0,A,I0,A)') "Field I=", I, " nt=", nt, " is NaN or Inf"
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
               endif
               Select Case(this%t(i))
               Case(1)
                  ! Field should be 1 or -1
                  if (abs(abs(this%f(I,nt))-1.d0) > 1e-8 .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(2)
                  ! Field should be 1, -1, 2, or -2
                  if ((abs(abs(this%f(I,nt))-1.d0) > 1e-8 .and. abs(abs(this%f(I,nt))-2.d0) > 1e-8) .or. abs(aimag(this%f(I,nt))) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(3)
                  ! Field should be real
                  if (abs(aimag(this%f(I,nt))) > 0) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case(4)
                  ! Real part of Field should be 1, -1, 2, or -2
                  if (abs(abs(real(this%f(I,nt)))-1.d0) > 1e-8 .and. abs(abs(real(this%f(I,nt)))-2.d0) > 1e-8) then
                     write(error_unit, '(A,I0,A,I0,A,"(",ES13.5,",",ES13.5,")",A,I0)') &
                       & "Real part of field I=", I, " nt=", nt, "value=", this%f(I,nt), " does not fit to type ", this%t(i)
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  endif
               Case default
                  write(error_unit, '(A,I0,A,I0)') "Field ", I, " has unrecongnized type ", this%t(i)
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
               end Select
            enddo
         enddo

       end Subroutine Fields_test


!--------------------------------------------------------------------
       !> @author
!> ALF-project
!>
!> @brief
!> Sets the field.
!>
!> @details
!>
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> On input the size if this%f is used test%t is set.
!> On output this%f is  initialized to a random configuration \endverbatim
!--------------------------------------------------------------------
       Subroutine  Fields_set(this)

         Implicit none

         Class (Fields), INTENT(INOUT) :: this

         Integer :: nt, I, I1

         !Write(6,*) "Fields_set", size(this%f,1), size(this%f,2)
         Do nt = 1,size(this%f,2)
            Do I = 1,size(this%f,1)
               if (this%t(i)  < 4 ) then
                  this%f(I,nt)  = cmplx(1.d0,0.d0,kind(0.d0))
                  if ( ranf_wrap() > 0.5D0 ) this%f(I,nt) = cmplx(-1.d0,0.d0,kind(0.d0))
               else 
                  I1 = 1
                  if ( ranf_wrap() > 0.5D0 ) I1 = -1
                  this%f(I,nt)  = cmplx(dble(I1),  Amplitude*( ranf_wrap() - 0.5D0) ,Kind(0.d0))
               endif
            enddo
         enddo

       end Subroutine Fields_set

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Reads in field configuration for single process, private Subroutine.
!>
!
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!> On input  test%t(:) is set. The operator types are time independent.
!> On output test%f(:,:) is initialized \endverbatim
!>
!> @param [IN] filename
!> \verbatim
!> Type CHARACTER (LEN=64)
!> Name of file from which to read configuration and random seed \endverbatim
!--------------------------------------------------------------------
        SUBROUTINE Fields_read_conf(this, filename)
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER                :: K, I, NT, I1, ios
            INTEGER,ALLOCATABLE    :: SEED_VEC(:)
            Real (Kind=Kind(0.d0)) :: X
            Character (len=256)    :: line

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))

            OPEN (UNIT = 10, FILE=filename, STATUS='OLD', ACTION='READ')
            READ(10,*) SEED_VEC
            CALL RANSET(SEED_VEC)
            DO NT = 1,SIZE(this%f,2)
               DO I = 1,SIZE(this%f,1)
                  IF (this%t(I) == 1 .or.  this%t(I) == 2) then
                     Read(10,*)  I1
                     this%f(I,NT) = cmplx(real(I1,kind(0.d0)), 0.d0,kind(0.d0))
                  elseif (this%t(I) == 3)   then
                     Read(10,*)  X
                     this%f(I,NT) = cmplx(X,0.d0,kind(0.d0))
                  elseif (this%t(I) == 4)   then
                     Read(10,*)  this%f(I,NT)
                  Endif
               ENDDO
            ENDDO
            ! More values than fields: a confin of a larger lattice or of more time slices would be used in part
            ! An optional block "#restart_cache", n, n values follows the configuration (written for Langevin/HMC runs).
            DO
               READ(10,'(A)',IOSTAT=ios) line
               IF (ios /= 0) EXIT
               IF (trim(adjustl(line)) == "#restart_cache") THEN
                  READ(10,*,IOSTAT=ios) K
                  IF (ios /= 0 .or. K < 0) THEN
                     write(error_unit,'(A,A,A)') "Fields_read_conf: ", trim(filename), " has a damaged #restart_cache block"
                     CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                  ENDIF
                  if (allocated(this%restart_cache)) deallocate(this%restart_cache)
                  ALLOCATE(this%restart_cache(K))
                  DO I = 1,K
                     READ(10,*,IOSTAT=ios) this%restart_cache(I)
                     IF (ios /= 0) THEN
                        write(error_unit,'(A,A,A)') "Fields_read_conf: ", trim(filename), " has a damaged #restart_cache block"
                        CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
                     ENDIF
                  ENDDO
                  CYCLE
               ENDIF
               IF (len_trim(line) > 0) THEN
                  write(error_unit,'(A,A,A,I0,A,I0,A)') "Fields_read_conf: ", trim(filename), &
                       & " has more values than the ", SIZE(this%f,1), " x ", SIZE(this%f,2), &
                       & " fields of this run (another lattice size or Beta?)"
                  CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
               ENDIF
            ENDDO
            CLOSE(10)
            DEALLOCATE(SEED_VEC)
        END SUBROUTINE Fields_read_conf
!--------------------------------------------------------------------
        !> Reads seed and configuration from an HDF5 file (the file access is in io_adapter_mod).
        SUBROUTINE Fields_read_conf_h5(this, filename)
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER             :: K
            INTEGER,ALLOCATABLE :: SEED_VEC(:)

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))
            CALL io_conf_read_h5(filename, SEED_VEC, this%f, this%restart_cache)
            CALL RANSET(SEED_VEC)
            DEALLOCATE(SEED_VEC)
        END SUBROUTINE Fields_read_conf_h5


!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> Writes out field configuration for single process, private Subroutine.
!>
!
!> @param [INOUT] this
!> \verbatim
!> Type Fields
!>
!> @param [IN] filename
!> \verbatim
!> Type CHARACTER (LEN=64)
!> Name of file in which to write configuration and random seed \endverbatim
!--------------------------------------------------------------------
        SUBROUTINE Fields_write_conf(this, filename)
            IMPLICIT NONE

            Class (Fields)    , INTENT(INOUT) :: this
            CHARACTER (LEN=64), intent(in)    :: filename

            INTEGER             :: K, I, NT
            INTEGER,ALLOCATABLE :: SEED_VEC(:)
            CHARACTER (LEN=72)  :: tmpname

            CALL GET_SEED_LEN(K)
            ALLOCATE(SEED_VEC(K))
            CALL RANGET(SEED_VEC)

            if (hdf5_enabled) then
               CALL io_conf_write_h5(filename, SEED_VEC, this%f, this%restart_cache)
               DEALLOCATE(SEED_VEC)
               return
            endif

            ! Write to <filename>.tmp and rename it over <filename> after CLOSE: a kill during the write
            ! leaves the previous configuration intact (issue #179).
            tmpname = trim(filename)//".tmp"
            OPEN (UNIT = 10, FILE=trim(tmpname), STATUS='UNKNOWN', ACTION='WRITE')
            WRITE(10,*) SEED_VEC
            DO NT = 1,size(this%f,2)
               DO I = 1,size(this%f,1)
                  if (this%t(i) ==  3 ) then
                     WRITE(10,*) real(this%f(I,NT))
                  elseif ( this%t(i) ==  1  .or. this%t(i) ==  2 ) then
                     WRITE(10,*) nint(real(this%f(I,NT)))
                  elseif ( this%t(i) ==  4  ) then
                     WRITE(10,*) this%f(I,NT) 
                  endif
               ENDDO
            ENDDO
            if (allocated(this%restart_cache)) then
               ! Marker line, length, values (18 significant digits: exact on reading back with every compiler).
               WRITE(10,'(A)') "#restart_cache"
               WRITE(10,*) size(this%restart_cache)
               DO I = 1,size(this%restart_cache)
                  WRITE(10,'(ES25.17E3)') this%restart_cache(I)
               ENDDO
            endif
            CLOSE(10)
            if (c_rename(trim(tmpname)//c_null_char, trim(filename)//c_null_char) /= 0) then
               write(error_unit,*) "Fields_write_conf: cannot rename ", trim(tmpname), " to ", trim(filename)
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            DEALLOCATE(SEED_VEC)
            END SUBROUTINE Fields_write_conf
     end Module Fields_Mod
