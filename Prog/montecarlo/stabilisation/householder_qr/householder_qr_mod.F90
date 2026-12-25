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
!> Stabilisation scheme householder_qr: UDV propagation with Householder QR decompositions (WRAPUR, WRAPUL) and the
!> Green function from a UDV pair (CGR). Its host variant is the reference of every other variant.
!>
!> @details
!> Supports every storage layout (default, STAB1, STAB2, STAB3, LOG). Householder_qr_declare_settings offers the scheme
!> and its host variant to the dispatcher (stabilisation_mod); Setup_accel calls it. The host variant carries out the
!> operations of the slot (Householder_qr_walker) for each walker of a group. Their order is not decided here
!> (Stab_step_ops).
!--------------------------------------------------------------------
module householder_qr_mod
  Use stabilisation_mod, only: g_check_t, stab_op_t, STAB_RESET, STAB_RESET_STORED, STAB_ADVANCE, STAB_STORE, STAB_GREEN, &
       &                       Stab_scheme_add, Stab_variant_add, Stab_apply_add, Stab_each_walker, Stab_step_ops, &
       &                       Stab_begin_ops
  Use qmc_walker_mod, only: qmc_walker_t, Reset_udv
  Use qmc_group_mod, only: walker_group_t
  Use Hamiltonian_main, only: Ndim, N_FL_eff, Calc_Fl_map
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR
  Use Control, only: Control_G_deviation
  Use accel_config_mod, only: ACCEL_STABLE
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none
  private

  public :: Householder_qr_declare_settings, Householder_qr_begin_host, Householder_qr_step_host
  public :: Householder_qr_apply_host, Householder_qr_walker

contains

  !> @brief Offers the scheme householder_qr and its host variant to the stabilisation dispatcher (Setup_accel).
  subroutine Householder_qr_declare_settings()
    call Stab_scheme_add('householder_qr', ACCEL_STABLE, 'default STAB1 STAB2 STAB3 LOG')
    call Stab_variant_add('householder_qr', 'host', Householder_qr_begin_host, Householder_qr_step_host, .false.)
    call Stab_apply_add('householder_qr', 'host', Householder_qr_apply_host)
  end subroutine Householder_qr_declare_settings

  !> @brief Host variant of the slot (stab_apply_if).
  subroutine Householder_qr_apply_host(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    call Stab_each_walker(group, Householder_qr_walker, ops, chk)
  end subroutine Householder_qr_apply_host

  !> @brief Carries out the operations \p ops for one walker (walker_ops_if).
  subroutine Householder_qr_walker(walker, ops, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:)
    Integer :: i
    Do i = 1, size(ops)
       Select case (ops(i)%what)
       case (STAB_RESET)
          If (ops(i)%side == 'r') call Reset_udv(walker%udvr, 'r')
          If (ops(i)%side == 'l') call Reset_udv(walker%udvl, 'l')
       case (STAB_RESET_STORED)
          call Reset_udv(walker%udvst(walker%NSTM,:), ops(i)%side)
       case (STAB_ADVANCE)
          call advance_walker(walker, ops(i))
       case (STAB_STORE)
          call store_walker(walker, ops(i))
       case (STAB_GREEN)
          call green_walker(walker, ops(i), chk)
       case default
          write(error_unit,'(A,I0)') ' Error: householder_qr: unknown stabilisation operation ', ops(i)%what
          call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
       end select
    Enddo
  end subroutine Householder_qr_walker

  subroutine advance_walker(walker, op)
    Type (qmc_walker_t), intent(inout) :: walker
    Type (stab_op_t), intent(in) :: op
    If (op%side == 'r') then
       call WRAPUR(walker%sigma, walker%Stab_nt(op%from), walker%Stab_nt(op%to), walker%udvr)
    else
       call WRAPUL(walker%sigma, walker%Stab_nt(op%from), walker%Stab_nt(op%to), walker%udvl)
    endif
  end subroutine advance_walker

  subroutine store_walker(walker, op)
    Type (qmc_walker_t), intent(inout) :: walker
    Type (stab_op_t), intent(in) :: op
    Integer :: nf_eff
    Do nf_eff = 1, N_FL_eff
       If (op%side == 'r') then
          call walker%udvl(nf_eff)%assign(walker%udvst(op%to, nf_eff))   ! left propagation from Ltrot down, from storage
          call walker%udvst(op%to, nf_eff)%assign(walker%udvr(nf_eff))   ! right propagation from 0 up, into storage
       else
          call walker%udvr(nf_eff)%assign(walker%udvst(op%to, nf_eff))   ! right propagation from 0 up, from storage
          call walker%udvst(op%to, nf_eff)%assign(walker%udvl(nf_eff))   ! left propagation from Ltrot down, into storage
       endif
    Enddo
  end subroutine store_walker

  subroutine green_walker(walker, op, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Type (stab_op_t), intent(in) :: op
    Type (g_check_t), intent(inout) :: chk(:)
    Integer :: nf, nf_eff
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       walker%Test(:,:) = walker%GR(:,:,nf)
       call CGR(walker%Phase_array(nf), op%nvar, walker%GR(:,:,nf), walker%udvr(nf_eff), walker%udvl(nf_eff), walker%cgr)
       call Control_G_deviation(walker%GR(:,:,nf), walker%Test, Ndim, chk(nf)%xmax, chk(nf)%xsum, &
            &                   chk(nf)%n_bad_new, chk(nf)%n_bad_old)
    Enddo
  end subroutine green_walker

  !> @brief Start of a sweep for one walker (stab_begin_if), as the device variant and tests call it (#513).
  subroutine Householder_qr_begin_host(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    Type (stab_op_t) :: ops(1)
    Type (g_check_t) :: unused(1)
    ops = Stab_begin_ops(dir)
    call Householder_qr_walker(walker, ops, unused)
  end subroutine Householder_qr_begin_host

  !> @brief Stabilisation step of one walker (stab_step_if), as the device variant and tests call it (#513).
  subroutine Householder_qr_step_host(walker, nst, dir, chk)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t), intent(inout) :: chk(:)
    Type (stab_op_t), allocatable :: ops(:)
    ops = Stab_step_ops(walker%Stab_nt, nst, dir)
    call Householder_qr_walker(walker, ops, chk)
  end subroutine Householder_qr_step_host

end module householder_qr_mod
