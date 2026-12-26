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

     Module field_state_mod
       Use runtime_error_mod, only: Terminate_on_error, ERROR_FIELDS
       Use walker_report_mod, only: walker_report_t
       Use Random_Wrap, only: legacy_rng_t, legacy_draw_t
       Use iso_fortran_env, only: error_unit, int64
       Implicit none
       Private
       Public Fields, Fields_init, Field_Phi, Field_Gama

       Real (Kind=Kind(0.d0))  :: Phi_st(-2:2,2),  Gama_st(-2:2,2)
       Real (Kind=Kind(0.d0))  :: FLIP_st(-2:2,3)
       Real (Kind=Kind(0.d0))  :: Amplitude

       ! The model defines one common vertex layout at setup. Never change
       ! it during a run. Standalone fields (operator helpers and fixtures)
       ! instead own their own short descriptors.
       Integer, allocatable :: vertex_type(:), vertex_protocol(:)
       Public Fields_define_layout, Fields_views_valid

       Type Fields
          Complex (Kind=Kind(0.d0)), allocatable    :: f(:,:)             ! Field
          Integer, allocatable :: local_type(:), local_protocol(:)
          Logical :: from_checkpoint = .false.  ! independent of presence or validity of the optional L4 block
          Real (Kind=Kind(0.d0)), allocatable     :: restart_cache(:)   ! Optional extra state stored with the configuration
                                                                          ! (Langevin/HMC forces, KNOWN_ISSUES L4); filled by
                                                                          ! the caller before out and by in when present in the file.
        CONTAINS
          procedure  :: make  => Fields_make
          procedure  :: make_like => Fields_make_like
          procedure  :: t => Fields_type
          procedure  :: flip_protocol => Fields_protocol
          procedure  :: clear => Fields_clear
          procedure  :: set   => Fields_set

          procedure  :: i     => Fields_get_i
          procedure  :: Phi   => Fields_Phi
          procedure  :: Gama  => Fields_Gama
          procedure  :: Flip  => Fields_Flip

       END TYPE Fields

       ! Work counts are cumulative across slices and belong to the same
       ! walker as the updates. Pool them only when writing the rank report.
       Type, public :: update_counts_t
          Integer(int64) :: site_proposals = 0, site_accepted = 0
          ! Low-rank work below uses the original units. In particular
          ! a device G(p,p) proposal is counted per computed flavour.
          Integer(int64) :: proposals = 0, accepted = 0, flushes = 0
          Integer(int64) :: capacity = 0, forced = 0, fused = 0, blocks = 0
       End Type update_counts_t

       ! A correction belongs to one Green function across wraps and calls.
       ! Allocate the selected representation only on its first proposal.
       Type, public :: lowrank_state_t
          Type(update_counts_t) :: counts
          Integer :: generation = -1
          Integer              :: n_pend     = 0       ! pending accepted vertices since the last flush
          Integer, allocatable :: n_cols(:)            ! used columns per computed flavour
          Integer              :: last_accept_cols = 0 ! maxval(n_cols) right after the last accept (unit tests)
          Logical                                :: prop_valid = .false.
          Integer                                :: prop_n_op = 0, prop_nt = 0
          Complex (Kind=Kind(0.d0))              :: prop_Hs = (0.d0,0.d0)
          Integer,                   allocatable :: prop_r(:)        ! N_non_zero per computed flavour
          Complex (Kind=Kind(0.d0)), allocatable :: prop_Delta(:,:)   ! Delta_m = e^{Z1 E_m} - 1, (N_P_LIM, N_FL_eff)
          Complex (Kind=Kind(0.d0)), allocatable :: prop_Mat(:,:,:)   ! Mat = I + (I - G_PP) Delta, (N_P_LIM, N_P_LIM, N_FL_eff)
          Complex (Kind=Kind(0.d0)), allocatable :: prop_Gpp(:,:,:)   ! G_PP of the current G, (N_P_LIM, N_P_LIM, N_FL_eff)
          Complex (Kind=Kind(0.d0)), allocatable :: prop_d(:)         ! det(Mat) as Upgrade2, per computed flavour
          Complex (Kind=Kind(0.d0)), allocatable :: X(:,:,:), Y(:,:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: Xg(:,:), Yg(:,:), Tg(:,:), Cd(:,:)
          Logical            :: blk_nondiag = .false.   ! the current block contains non-diagonal content (accept or hook transform)
          Integer,                   allocatable :: S(:,:), slot(:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: Msub(:,:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: prop_W(:,:,:), prop_GPS(:,:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: Mc(:,:), Tc(:,:), Aw(:,:), Ak(:,:), Bt(:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: Tb(:,:)   ! Tri^T b^T (rank r >= 2 accept)
          Complex (Kind=Kind(0.d0)), allocatable :: Cw(:,:), Rw(:,:), Mw(:,:)  ! flush workspace: G0(:,S), E_S^T-G0(S,:), M Rw
       End Type lowrank_state_t

       Type, public :: local_update_t
          Type(lowrank_state_t) :: pending
          Type(update_counts_t) :: gpu_counts
          Type(legacy_draw_t), allocatable :: decisions(:)  ! deferred vertex-block accepts
          Complex (Kind=Kind(0.d0)), allocatable :: std_Delta(:,:), std_Mat(:,:), std_u(:,:), std_v(:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: std_y_v(:,:), std_xp_v(:,:), std_x_v(:,:)
          Complex (Kind=Kind(0.d0)), allocatable :: gstore(:,:,:), gr_st(:,:,:,:)
          Logical :: saved = .false., valid = .false.
          Integer :: vertex = 0, slice = 0
          Complex (Kind=Kind(0.d0)) :: proposed = (0.d0,0.d0)
          ! Total phase supplied by the owning decision before a grouped accept.
          Complex (Kind=Kind(0.d0)) :: decision_phase = (1.d0,0.d0)
          ! Device proposal and rollback log. The mapped arrays belong to the device group.
          Integer(int64) :: device_revision = -1
          Integer :: device_owner = -1
          Logical :: vtx_acc = .false.                    ! the update of the current vertex was accepted (deferred wrap of the fast path)
          Logical :: lr = .false., lrf = .false., lrg = .false.   ! path of the vertex of the last ratio: low-rank, fused, general delayed
          Complex (Kind=Kind(0.d0)), Allocatable :: l_gb(:,:,:), l_Dl(:,:), l_Delta(:), l_gpp(:)   ! what the accept needs from the ratio
          Logical, Allocatable :: l_gen(:)
          Integer, Allocatable :: flog(:,:)                ! fields flipped by explicit updates since LOCAL_G_SAVE
          Integer :: nflog = 0
          Logical :: gsave_on = .false.
       End Type local_update_t

       ! A call-scoped view. Construct at the slot boundary from TARGET
       ! dummies. Never store a view or return a pointer to its components.
       ! A serial group also carries its streams for the duration of a call.
       Type, public :: field_view_t
          Type(Fields), pointer :: sigma => null()
          Type(legacy_rng_t), pointer :: rng => null()
          Integer :: logical_id = -1  ! measurement owner, independent of lane position
          Type(local_update_t), pointer :: updates => null()
          Integer :: parameter_group = 0
          Type(walker_report_t), pointer :: report => null()
       End Type field_view_t

    Contains

      !> @brief Check each view before a slot call or decision.
      !> @details When a stream is required, verify its owner and reject duplicate identities.
      Logical function Fields_views_valid(lanes, nw, need_rng)
        Type(field_view_t), intent(in) :: lanes(:)
        Integer, intent(in) :: nw
        Logical, intent(in), optional :: need_rng
        Integer :: w, prior

        Fields_views_valid = .false.
        If (nw < 1 .or. size(lanes) /= nw) return
        Do w = 1, nw
           If (.not. associated(lanes(w)%sigma)) return
           If (associated(lanes(w)%report)) then
              If (lanes(w)%report%logical_id >= 0) then
                 If (lanes(w)%report%logical_id /= lanes(w)%logical_id .or. &
                      & lanes(w)%report%parameter_group /= lanes(w)%parameter_group) return
              Endif
           Endif
           If (present(need_rng)) then
              If (need_rng) then
                 If (.not. associated(lanes(w)%rng)) return
                 If (.not. lanes(w)%rng%owns(lanes(w)%parameter_group,lanes(w)%logical_id)) return
                 Do prior=1,w-1
                    If (lanes(prior)%logical_id == lanes(w)%logical_id .and. &
                         & lanes(prior)%parameter_group == lanes(w)%parameter_group) return
                 Enddo
              Endif
           Endif
        Enddo
        Fields_views_valid = .true.
      End function Fields_views_valid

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
        Class (Fields), Intent(in) :: this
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
        Class (Fields), Intent(in) :: this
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
      Complex (Kind=Kind(0.d0)) function  Fields_flip(this,n_op,n_tau,rng)

        Implicit none
        Class (Fields), Intent(in) :: this
        Integer, INTENT(IN) :: n_op, n_tau

        Type(legacy_rng_t), intent(inout) :: rng
        Integer :: flip

        select case (this%t(n_op))
        case(1)
           Fields_flip = - this%f(n_op,n_tau)
        case (2)
           Fields_flip =   cmplx(Flip_st( nint(real(this%f(n_op,n_tau))),rng%choose(3)),  0.d0,  Kind(0.d0) )
        case (3)
           Fields_flip =   cmplx(real(this%f(n_op,n_tau)) + Amplitude*( rng%uniform() - 0.5D0), 0.d0,  Kind(0.d0))
        case (4)
           Select case (this%Flip_Protocol(n_op))
           case(1) ! Flip one of  the  two  fields randomly,  this is the  default
              If (rng%uniform() > 0.5D0 )  then
                 Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),rng%choose(3))             , &
                      &                 aimag(this%f(n_op,n_tau)), Kind(0.d0))
              else
                 Fields_flip =   cmplx( real(this%f(n_op,n_tau)) , &
                      &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( rng%uniform() - 0.5D0) , Kind(0.d0))
              endif
           case(2) ! Preserve the real-component draw before the imaginary-component draw.
              flip = rng%choose(3)
              Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),flip)                , &
                   &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( rng%uniform() - 0.5D0) , Kind(0.d0))

           case(3) ! Flip only  the  real  part
              Fields_flip =   cmplx( Flip_st( nint(real(this%f(n_op,n_tau))),rng%choose(3))             , &
                   &                 aimag(this%f(n_op,n_tau)), Kind(0.d0))
           case(4) ! Flip only  the   impaginary  part
              Fields_flip =   cmplx( real(this%f(n_op,n_tau)) , &
                   &                 aimag(this%f(n_op,n_tau)) +  Amplitude*( rng%uniform() - 0.5D0) , Kind(0.d0))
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
        Class (Fields), Intent(in) :: this
        Integer, INTENT(IN) ::  n_op, n_tau

        if ( this%t(n_op) == 1 .or.   this%t(n_op) == 2 ) then
           Fields_get_i = NINT(Real(this%f(n_op,n_tau)))
        else
           Write(error_unit,*) "Error in fields"
           CALL Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        endif

      end function Fields_get_i

      !> @brief Publish the immutable vertex metadata for a model at setup.
      Subroutine Fields_define_layout(types, protocols)
        Integer, intent(in) :: types(:), protocols(:)
        vertex_type = types
        vertex_protocol = protocols
      end Subroutine Fields_define_layout

      !> @brief Read the operator type without exposing shared writable arrays.
      Integer function Fields_type(this, n)
        Class(Fields), intent(in) :: this
        Integer, intent(in) :: n
        If (allocated(this%local_type)) then
           Fields_type = this%local_type(n)
        else
           Fields_type = vertex_type(n)
        endif
      end function Fields_type

      !> @brief Read the flip protocol for vertex n.
      Integer function Fields_protocol(this, n)
        Class(Fields), intent(in) :: this
        Integer, intent(in) :: n
        If (allocated(this%local_protocol)) then
           Fields_protocol = this%local_protocol(n)
        else
           Fields_protocol = vertex_protocol(n)
        endif
      end function Fields_protocol

      !> @brief Allocate mutable storage and, for standalone fields, local metadata.
      Subroutine Fields_make(this, N_op, N_tau, shared)
        Class(Fields), intent(inout) :: this
        Integer, intent(in) :: N_op, N_tau
        Logical, optional, intent(in) :: shared
        Logical :: model_layout

        model_layout = .false.
        If (present(shared)) model_layout = shared
        If (model_layout) then
           If (.not. allocated(vertex_type)) Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
           If (size(vertex_type) /= N_op .or. size(vertex_protocol) /= N_op) &
                & Call Terminate_on_error(ERROR_FIELDS,__FILE__,__LINE__)
        else
           Allocate(this%local_type(N_op), this%local_protocol(N_op))
           this%local_type = 0
           this%local_protocol = 1
        endif
        Allocate(this%f(N_op,N_tau))
        this%f = cmplx(0.d0,0.d0,kind(0.d0))
      end Subroutine Fields_make

      !> @brief Allocate independent rollback storage with the same vertex layout.
      Subroutine Fields_make_like(this, source)
        Class(Fields), intent(inout) :: this
        Type(Fields), intent(in) :: source
        Call this%make(size(source%f,1), size(source%f,2), shared=.not. allocated(source%local_type))
        If (allocated(source%local_type)) then
           this%local_type = source%local_type
           this%local_protocol = source%local_protocol
        endif
      end Subroutine Fields_make_like

      !> @brief Release one configuration and its restart cache.
      Subroutine Fields_clear(this)
        Implicit none
        Class (Fields), Intent(inout) :: this

        deallocate(this%f)
        if (allocated(this%local_type)) deallocate(this%local_type, this%local_protocol)
        if (allocated(this%restart_cache)) deallocate(this%restart_cache)
        this%from_checkpoint = .false.
      end Subroutine Fields_clear

!-------------------------------------------------------------------

      !> @brief Set the shared field tables before model setup.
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
       Subroutine  Fields_set(this,rng)

         Implicit none

         Class (Fields), INTENT(INOUT) :: this

         Type(legacy_rng_t), intent(inout) :: rng
         Integer :: nt, I, I1

         !Write(6,*) "Fields_set", size(this%f,1), size(this%f,2)
         Do nt = 1,size(this%f,2)
            Do I = 1,size(this%f,1)
               if (this%t(i)  < 4 ) then
                  this%f(I,nt)  = cmplx(1.d0,0.d0,kind(0.d0))
                  if ( rng%uniform() > 0.5D0 ) this%f(I,nt) = cmplx(-1.d0,0.d0,kind(0.d0))
               else
                  I1 = 1
                  if ( rng%uniform() > 0.5D0 ) I1 = -1
                  this%f(I,nt)  = cmplx(dble(I1),  Amplitude*( rng%uniform() - 0.5D0) ,Kind(0.d0))
               endif
            enddo
         enddo

       end Subroutine Fields_set

     End Module field_state_mod
