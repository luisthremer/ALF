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

!--------------------------------------------------------------------
!> @brief
!> Slot time_displaced: the steps of the finite-temperature time-displaced pass (TAU_M) that touch the four Green
!> functions G00, GT0, GTT, G0T.  TAU_M (tau_m_mod) holds the control flow once; a variant holds the arrays and computes.
!>
!> @details
!> Four operations, chosen together (acceleration key time_displaced):
!>  * Tau_step_begin(GR, GT0, G0T, G00, GTT): G00 = GT0 = GTT = G, G0T = -(1 - G) of every computed flavour, fresh right
!>    propagation; the four pointers are set to the variant's arrays (TAU_M hands them to the slot measure, whose device
!>    variant recognises device arrays by their address).
!>  * Tau_step_slice(nt1, gtt): GT0 = B(nt1) GT0, G0T = G0T B(nt1)^-1 and, if gtt, GTT = B(nt1) GTT B(nt1)^-1
!>    (Langevin/HMC propagate GTT with the forces instead).
!>  * Tau_step_stab(GR, udvst, nst, ntst, nt1, chk): stabilisation point: right propagation from ntst to nt1, CGR2_2 with
!>    the stored left state udvst(nst, :), and chk(k, nf) = (max, mean) of |old - new| for the pairs k = (GR, G00), (GTT),
!>    (GT0), (G0T) as Control_Precision_tau compares them (GR = the G that begin received). TAU_M books chk
!>    (Control_Precision_tau_vals).
!>  * Tau_step_end(): releases what begin set up.
!> Host variant: tau_m_mod (host). Device variant: gpu_tau_mod (openmp_offload, GPU builds), on device arrays.
!> The slot sits in Prog (not Libraries/accelerate/slots): its arguments are UDV_State objects.
!--------------------------------------------------------------------
module time_displaced_mod
  Use UDV_State_mod, only: UDV_State
  Use accel_slot_mod, only: accel_variants_t, ACCEL_MAX_VARIANTS
  Use accel_config_mod, only: Accel_declare_slot, Accel_get_str
  Implicit none
  private

  public :: tau_check_t, tau_begin_if, tau_slice_if, tau_stab_if, tau_end_if
  public :: Tau_step_add, Tau_step_declare, Tau_step_pick, Tau_step_on_device
  public :: Tau_step_begin, Tau_step_slice, Tau_step_stab, Tau_step_end

  !> Precision numbers of one pair at a stabilisation point (Control_Precision_tau_vals).
  type :: tau_check_t
     Real (Kind=Kind(0.d0)) :: xmax = 0.d0, xmean = 0.d0
  end type tau_check_t

  abstract interface
     subroutine tau_begin_if(GR, GT0, G0T, G00, GTT)
       Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
       Complex (Kind=Kind(0.d0)), pointer, contiguous, intent(out) :: GT0(:,:,:), G0T(:,:,:), G00(:,:,:), GTT(:,:,:)
     end subroutine tau_begin_if
     subroutine tau_slice_if(nsigma, nt1, gtt)
       Use Fields_mod, only: Fields
       Type(Fields), intent(in) :: nsigma
       Integer, intent(in) :: nt1
       Logical, intent(in) :: gtt
     end subroutine tau_slice_if
     subroutine tau_stab_if(nsigma, GR, udvst, nst, ntst, nt1, chk)
       Use Fields_mod, only: Fields
       import :: UDV_State, tau_check_t
       Type(Fields), intent(in) :: nsigma
       Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
       Class (UDV_State), intent(in) :: udvst(:,:)
       Integer, intent(in) :: nst, ntst, nt1
       Type (tau_check_t), intent(out) :: chk(:,:)
     end subroutine tau_stab_if
     subroutine tau_end_if()
     end subroutine tau_end_if
  end interface

  procedure(tau_begin_if), pointer, protected :: Tau_step_begin => null()
  procedure(tau_slice_if), pointer, protected :: Tau_step_slice => null()
  procedure(tau_stab_if),  pointer, protected :: Tau_step_stab  => null()
  procedure(tau_end_if),   pointer, protected :: Tau_step_end   => null()

  type :: proc_t
     procedure(tau_begin_if), pointer, nopass :: begin => null()
     procedure(tau_slice_if), pointer, nopass :: slice => null()
     procedure(tau_stab_if),  pointer, nopass :: stab  => null()
     procedure(tau_end_if),   pointer, nopass :: end   => null()
  end type proc_t
  type(accel_variants_t), save :: variants
  type(proc_t), save :: procs(ACCEL_MAX_VARIANTS)

contains

  !> @brief Offers variant \p name (its four operations) to the slot.
  subroutine Tau_step_add(name, begin, slice, stab, end, status, on_device)
    Character (len=*), intent(in) :: name
    procedure(tau_begin_if) :: begin
    procedure(tau_slice_if) :: slice
    procedure(tau_stab_if)  :: stab
    procedure(tau_end_if)   :: end
    Integer, intent(in) :: status
    Logical, intent(in) :: on_device
    Integer :: i
    i = variants%add('time_displaced', name, status, on_device)
    procs(i)%begin => begin
    procs(i)%slice => slice
    procs(i)%stab  => stab
    procs(i)%end   => end
  end subroutine Tau_step_add

  !> @brief Declares the key time_displaced (default: the first variant offered that works on the device, else the first).
  subroutine Tau_step_declare()
    call Accel_declare_slot('time_displaced', trim(variants%default_name('time_displaced')))
    call variants%declare('time_displaced')
  end subroutine Tau_step_declare

  !> @brief Points the slot at the chosen variant (\p name for tests, else the acceleration file).
  subroutine Tau_step_pick(name)
    Character (len=*), intent(in), optional :: name
    Integer :: i
    if (present(name)) then
       i = variants%find('time_displaced', name)
    else
       i = variants%find('time_displaced', trim(Accel_get_str('time_displaced')))
    endif
    Tau_step_begin => procs(i)%begin
    Tau_step_slice => procs(i)%slice
    Tau_step_stab  => procs(i)%stab
    Tau_step_end   => procs(i)%end
  end subroutine Tau_step_pick

  !> @brief .true. if the chosen variant works on the device.
  Logical function Tau_step_on_device()
    Tau_step_on_device = .false.
    if (variants%chosen > 0) Tau_step_on_device = variants%on_device(variants%chosen)
  end function Tau_step_on_device

end module time_displaced_mod
