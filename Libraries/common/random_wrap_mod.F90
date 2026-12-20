!  Copyright (C) 2016 - 2018 The ALF project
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


Module Random_Wrap
!--------------------------------------------------------------------
!> @author 
!> ALF-project
!
!> @brief 
!> Wrappers for random number generator
!
!--------------------------------------------------------------------
   Use iso_fortran_env, only: int64
   Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
   Implicit none
   Private
   Public :: legacy_rng_t, legacy_draw_t, Get_seed_Len, Ranset, Ranget, lcg, ranf_wrap, rang_wrap, nranf

   ! A prepared decision has already advanced the stream. Its owner retires
   ! it once, in order, even when replay forces a different outcome.
   Type :: legacy_draw_t
      Private
      Integer :: parameter_group = -1, logical_id = -1
      Integer(int64) :: generation = 0, ordinal = 0, position = 0
      Real(Kind=Kind(0.d0)) :: draw = 0.d0
   Contains
      Procedure :: value => Draw_value
      Procedure :: offset => Draw_offset
   End Type legacy_draw_t

   ! Position is the number of scalar uniforms consumed since fresh seeding
   ! or exact restore. Only the complete intrinsic words cross a restart.
   Type :: legacy_rng_t
      Private
      Integer, allocatable :: words(:)
      Integer :: parameter_group = -1, logical_id = -1
      Integer(int64) :: generation = 0, offset = 0, issued = 0, retired = 0
   Contains
      Procedure :: fresh => Stream_fresh
      Procedure :: restore => Stream_restore
      Procedure :: export => Stream_export
      Procedure :: owns => Stream_owns
      Procedure :: position => Stream_position
      Procedure :: idle => Stream_idle
      Procedure :: uniform => Stream_uniform
      Procedure :: gaussian => Stream_gaussian
      Procedure :: choose => Stream_choose
      Procedure :: prepare => Stream_prepare
      Procedure :: next => Stream_next
      Procedure :: consume => Stream_consume
   End Type legacy_rng_t
   Contains

     !> @brief Form a fresh legacy vector, retaining the historical meaning of a zero seed.
     Subroutine Expand_seed(input, words)
       Integer, intent(in) :: input(:)
       Integer, intent(out) :: words(:)
       Integer :: n, i, seed
       Real(Kind=Kind(0.d0)) :: unused

       n = size(input)
       If (n < 1) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       seed = input(1)
       If (seed == 0) then
          seed = 8752143
          n = 0
       Endif
       Do i=1,size(words)
          If (i <= n) then
             words(i) = input(i)
          else
             unused = lcg(seed)
             words(i) = seed
          Endif
       Enddo
     End Subroutine Expand_seed

     !> @brief Initialise one stream from its fresh seed line.
     Subroutine Stream_fresh(this, seed, parameter_group, logical_id)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: seed, parameter_group, logical_id
       Integer, allocatable :: words(:)
       Integer :: k
       Call Get_seed_Len(k)
       Allocate(words(k))
       Call Expand_seed([seed],words)
       Call this%restore(words,parameter_group,logical_id)
     End Subroutine Stream_fresh

     !> @brief Install a complete state from the same Fortran runtime, including a leading zero.
     !> @details No process-wide seed change occurs while the input is being staged.
     Subroutine Stream_restore(this, words, parameter_group, logical_id)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: words(:), parameter_group, logical_id
       Integer :: k
       Call Get_seed_Len(k)
       If (size(words)/=k .or. min(parameter_group,logical_id)<0 .or. .not.this%idle()) &
            & Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       ! The runtime can map a seed vector to a different representation.
       ! Capture the state a legacy GET would return even before the first draw.
       this%words = words
       !$omp critical(alf_legacy_random)
       Call random_seed(put=words)
       Call random_seed(get=this%words)
       !$omp end critical(alf_legacy_random)
       this%parameter_group = parameter_group
       this%logical_id = logical_id
       this%generation = this%generation+1
       this%offset = 0
       this%issued = 0
       this%retired = 0
     End Subroutine Stream_restore

     !> @brief Export every word only at a completed decision boundary.
     Subroutine Stream_export(this, words)
       Class(legacy_rng_t), intent(in) :: this
       Integer, intent(out) :: words(:)
       If (.not.allocated(this%words)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       If (size(words) /= size(this%words) .or. .not.this%idle()) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       words = this%words
     End Subroutine Stream_export

     !> @brief Check the parameter group and persistent ID, independent of lane position.
     Logical Function Stream_owns(this, parameter_group, logical_id)
       Class(legacy_rng_t), intent(in) :: this
       Integer, intent(in) :: parameter_group, logical_id
       Stream_owns = allocated(this%words) .and. this%parameter_group==parameter_group .and. this%logical_id==logical_id
     End Function Stream_owns

     !> @brief Count scalar uniforms, including prepared decisions and both Gaussian draws.
     Integer(int64) Function Stream_position(this)
       Class(legacy_rng_t), intent(in) :: this
       Stream_position = this%offset
     End Function Stream_position

     !> @brief Report whether every prepared acceptance has been consumed.
     Logical Function Stream_idle(this)
       Class(legacy_rng_t), intent(in) :: this
       Stream_idle = this%issued==this%retired
     End Function Stream_idle

     !> @brief Draw one scalar from the owning stream, including when a worker changes thread.
     Real(Kind=Kind(0.d0)) Function Stream_uniform(this)
       Class(legacy_rng_t), intent(inout) :: this
       Call Draw_intrinsic(Stream_uniform,rng=this)
     End Function Stream_uniform

     !> @brief Draw the legacy Box-Muller pair in order. Discard its sine component.
     Real(Kind=Kind(0.d0)) Function Stream_gaussian(this)
       Use Natural_Constants, only: twopi
       Class(legacy_rng_t), intent(inout) :: this
       Real(Kind=Kind(0.d0)) :: x,y,ranmod,theta
       Call Draw_intrinsic(x,y,this)
       ranmod = sqrt(-2.d0 * log(x))
       theta = twopi*y
       Stream_gaussian = ranmod*cos(theta)
     End Function Stream_gaussian

     !> @brief Pick an integer in 1..n with the legacy rounding and clamping.
     Integer Function Stream_choose(this,n)
       Class(legacy_rng_t), intent(inout) :: this
       Integer, intent(in) :: n
       Stream_choose = max(1,min(n,nint(this%uniform()*dble(n)+0.5d0)))
     End Function Stream_choose

     ! One owner uses a handle at a time. Hold the lock across PUT, every scalar
     ! draw in this variate and GET, even if the intrinsic state is thread-local.
     ! Analysis retains its original handle-free entry points.
     Subroutine Draw_intrinsic(x,y,rng)
       Real(Kind=Kind(0.d0)), intent(out) :: x
       Real(Kind=Kind(0.d0)), intent(out), optional :: y
       Class(legacy_rng_t), intent(inout), optional :: rng
       If (present(rng)) then
          If (.not.allocated(rng%words)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       Endif
       !$omp critical(alf_legacy_random)
       If (present(rng)) Call random_seed(put=rng%words)
       Call random_number(x)
       If (present(y)) Call random_number(y)
       If (present(rng)) then
          Call random_seed(get=rng%words)
          rng%offset = rng%offset + merge(2,1,present(y))
       Endif
       !$omp end critical(alf_legacy_random)
     End Subroutine Draw_intrinsic

     !> @brief Reserve a draw after the proposal gate, before grouped or device decisions.
     Subroutine Stream_prepare(this,ticket)
       Class(legacy_rng_t), intent(inout) :: this
       Type(legacy_draw_t), intent(out) :: ticket
       ticket%draw = this%uniform()
       this%issued = this%issued+1
       ticket%parameter_group = this%parameter_group
       ticket%logical_id = this%logical_id
       ticket%generation = this%generation
       ticket%ordinal = this%issued
       ticket%position = this%offset
     End Subroutine Stream_prepare

     !> @brief Check a pending decision before assigning its outcome to an owner.
     Logical Function Stream_next(this,ticket)
       Class(legacy_rng_t), intent(in) :: this
       Type(legacy_draw_t), intent(in) :: ticket
       Stream_next = this%owns(ticket%parameter_group,ticket%logical_id) .and. ticket%generation==this%generation &
            & .and. ticket%ordinal==this%retired+1 .and. ticket%ordinal<=this%issued .and. ticket%position<=this%offset
     End Function Stream_next

     !> @brief Retire a prepared decision exactly once. Never draw again on replay or rejection.
     Subroutine Stream_consume(this,ticket,value)
       Class(legacy_rng_t), intent(inout) :: this
       Type(legacy_draw_t), intent(in) :: ticket
       Real(Kind=Kind(0.d0)), optional, intent(out) :: value
       If (.not.this%next(ticket)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       If (present(value)) value = ticket%draw
       this%retired = ticket%ordinal
     End Subroutine Stream_consume

     !> @brief Return the original variate for a deferred decision, before replay forcing.
     Real(Kind=Kind(0.d0)) Function Draw_value(this)
       Class(legacy_draw_t), intent(in) :: this
       Draw_value = this%draw
     End Function Draw_value

     !> @brief Return the scalar draw position at which this decision was prepared.
     Integer(int64) Function Draw_offset(this)
       Class(legacy_draw_t), intent(in) :: this
       Draw_offset = this%position
     End Function Draw_offset

     !> @brief Number of words in the current runtime's intrinsic state.
     Subroutine Get_seed_Len(k)
       Integer :: k
       !$omp critical(alf_legacy_random)
       Call random_seed(size=k)
       !$omp end critical(alf_legacy_random)
     End Subroutine Get_seed_Len

     !> @brief Set the shared Analysis generator using the original expansion convention.
     Subroutine Ranset(Iseed_vec)
       Integer, intent(in) :: Iseed_vec(:)
       Integer :: k
       Integer, allocatable :: words(:)
       Call Get_seed_Len(k)
       Allocate(words(k))
       Call Expand_seed(Iseed_vec,words)
       !$omp critical(alf_legacy_random)
       Call random_seed(put=words)
       !$omp end critical(alf_legacy_random)
     End Subroutine Ranset

     !> @brief Read the shared Analysis generator in the original seed-vector format.
     Subroutine Ranget(Iseed_vec)
       Implicit none
       Integer, Dimension(:) :: Iseed_vec

       Integer :: K, N, i, Iseed
       Integer, allocatable :: Seed_end(:)
       Real (Kind=Kind(0.d0)) :: X

       N = size(Iseed_vec) 
       Call Get_seed_Len(K)
       Allocate         (SEED_end(K) ) 
       !$omp critical(alf_legacy_random)
       CALL RANDOM_SEED (GET = SEED_end(1:K))
       !$omp end critical(alf_legacy_random)
       ! Setup SEED_start
       If (N > K) Iseed = Iseed_vec(1)
       do i = 1,N
          if (i <= K) then 
             Iseed_vec(i)  =  SEED_end(i)
          else
             X = lcg(Iseed)
             Iseed_vec(i) = Iseed
          endif
       enddo
       !Write(6,*) 'End seeds ', SEED_end

     end Subroutine Ranget

!--------------------------------------------------------------------
!> @author
!> Florian Goth
!
!> @brief 
!> This function returns a real Pseudo-Random Number using a Linear congrential
!> Random number generator. The range of the returned values is [0.0, 1.0).
!> Note that the value 1.0 will not be returned.
!
!> @param[in] seed An integer to seed the LCG.
!-------------------------------------------------------------------- 

     real (Kind=Kind(0.D0)) function lcg(seed)
       use, intrinsic :: iso_fortran_env
       implicit none
       integer :: seed
       integer(INT64) :: res, norm
       
       res = seed ! convert type
       res = 62089911*res + 4349
       norm = 2147483648_INT64 !specify 8 byte integer
       lcg = DBLE(MODULO(res, norm))/DBLE(norm)
       seed = Int(res,kind(0)) ! convert back
     end function lcg



     !> @brief Draw one uniform for Analysis.
     real (Kind=Kind(0.D0))  function  ranf_wrap(iq)
       implicit none
       integer, optional ::  iq
       Real (Kind=Kind(0.D0)) :: X
       Call Draw_intrinsic(X)
       ranf_wrap = X
     end function ranf_wrap
     

     !> @brief Draw one normal variate for Analysis.
     real (kind=kind(0.D0))  function  rang_wrap(iq)
        
       ! Random variable according to the distribution:  exp(-x**2/2)/(sqrt(2*3.1415927))
       Use Natural_Constants, only: twopi
       Implicit none
     
       integer, optional :: iq
       real (Kind=kind(0.D0)) ::  ranmod, theta, x, y
       
       Call Draw_intrinsic(x,y)
       RANMOD = SQRT(-2.D0 * log(x))
       THETA  = twopi * y
       rang_wrap = RANMOD * COS(THETA)
       
     end function rang_wrap
     
     !> @brief Pick a legacy integer for Analysis.
     integer function nranf(N)
       implicit none
       integer :: N
       
       nranf  = nint(ranf_wrap()*dble(N) + 0.5D0)
       
       if (nranf .lt. 1 ) nranf = 1
       if (nranf .gt. N ) nranf = N 
       
     end function nranf
     
   end Module Random_Wrap
