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
!> @brief
!> Device variant of the slot time_displaced: the four Green functions of a walk, for all lanes of a pass at once.
!> @details
!> Finite temperature: GT0 = B(t,0) G, G0T = -(1-G) B(t,0)^-1, both recomputed at every stabilisation slice from the stored
!> left side and a right side of their own (ST). Projector: at a stabilisation slice G is recomputed from the right side ST
!> and the stored left side, and GT0, G0T are multiplied with it from the side of the new time.
#ifdef ALF_GPU
Module dev_tau_mod
  Use field_state_mod, only: field_view_t
  Use time_displaced_mod, only: tau_pass_t, tau_spec_t, tau_check_t, TAU_GREEN
  Use dev_kernels_mod, only: Ker_copy_flavours, Ker_shift_diagonal, Ker_store_green, Ker_add_green
  Use dev_group_mod, only: dev_group_t, model, Dev_find, Dev_begin, Dev_end, Dev_error, Dev_slice_fields, Dev_vertices, Dev_hop, &
       &                   Dev_vertex_left, Dev_vertex_right, SR, ST, HOP, HOP_INV, Dev_stage, AT_TAU
  Use dev_stack_mod, only: Dev_reset, Dev_advance, Dev_copy_side, Dev_green, Dev_tau_solve, Dev_gemm
  Use, intrinsic :: iso_fortran_env, only: int64
  Implicit none
  Private
  Public :: Dev_tau_begin, Dev_tau_open, Dev_tau_slice, Dev_tau_stab, Dev_tau_end

  Integer, parameter :: dp = kind(0.d0)
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)

Contains

  Subroutine Dev_tau_begin(pass, spec)
    Type (tau_pass_t), intent(inout) :: pass
    Type (tau_spec_t), intent(in) :: spec
    Type (dev_group_t), pointer :: d
    Integer :: before, w0, w1, nn
    Call Dev_find(pass%lanes, d, w0)
    Call Dev_stage(d, AT_TAU, before)
    If (.not. allocated(d%GT0)) Call Dev_error('time-displaced walk without its arrays (Ltau = 0)')
    w1 = w0+size(pass%lanes)-1
    nn = model%nfl*size(pass%lanes)
    pass%GT0 => d%GT0(:,:,:,w0:w1)
    pass%G0T => d%G0T(:,:,:,w0:w1)
    pass%G00 => d%G00(:,:,:,w0:w1)
    pass%GTT => d%GTT(:,:,:,w0:w1)
    Call Ker_copy_flavours(model%n, nn, one, pass%GR, pass%GTT)
    d%launches = d%launches+1
    d%taus = d%taus+1
    If (spec%refresh == TAU_GREEN) then
       Call Dev_copy_side(d, w0, size(pass%lanes), SR, ST)
    else
       Call Dev_reset(d, w0, size(pass%lanes), ST)
       Call Dev_tau_open(pass, spec)
    Endif
    Call Dev_stage(d, before)
  End Subroutine Dev_tau_begin

  !> G00 = GT0 = GTT, G0T = GTT - 1: the reference slice.
  Subroutine Dev_tau_open(pass, spec)
    Type (tau_pass_t), intent(inout) :: pass
    Type (tau_spec_t), intent(in) :: spec
    Integer :: nn
    nn = model%nfl*size(pass%lanes)
    Call Ker_copy_flavours(model%n, nn, one, pass%GTT, pass%G00)
    Call Ker_copy_flavours(model%n, nn, one, pass%GTT, pass%GT0)
    Call Ker_copy_flavours(model%n, nn, one, pass%GTT, pass%G0T)
    Call Ker_shift_diagonal(model%n, nn, -one, pass%G0T)
  End Subroutine Dev_tau_open

  Subroutine Dev_tau_slice(pass, t, displaced, gtt)
    Type (tau_pass_t), intent(inout) :: pass
    Integer, intent(in) :: t
    Logical, intent(in) :: displaced, gtt
    Type (dev_group_t), pointer :: d
    Integer :: before, w0
    Call Dev_find(pass%lanes, d, w0)
    Call Dev_stage(d, AT_TAU, before)
    Call Dev_slice_fields(d, w0, pass%lanes, t)
    Call one_slice(d, w0, size(pass%lanes), t, displaced, gtt, pass%GT0, pass%G0T, pass%GTT)
    Call Dev_stage(d, before)
  End Subroutine Dev_tau_slice

  !> GT0 <- B GT0, G0T <- G0T B^-1, GTT <- B GTT B^-1 with the factor B of slice t.
  Subroutine one_slice(d, w0, nw, t, displaced, gtt, GT0, G0T, GT)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, t
    Logical, intent(in) :: displaced, gtt
    Complex (dp), intent(inout) :: GT0(model%n,model%n,model%nfl,nw), G0T(model%n,model%n,model%nfl,nw), &
         &                         GT(model%n,model%n,model%nfl,nw)
    Integer :: fe, f, n, nop, sa
    n = model%n
    nop = model%nop
    sa = model%nfl
    Do fe = 1, model%nfe
       f = model%fl(fe)
       If (displaced) then
          Call Dev_hop(d, nw, fe, HOP, t, 0, t, n, sa, GT0(1,1,f,1), d%a)
          Call Dev_hop(d, nw, fe, 0, t, HOP_INV, t, n, sa, G0T(1,1,f,1), d%a)
       Endif
       If (gtt) then
          Call Dev_hop(d, nw, fe, HOP, t, HOP_INV, t, n, sa, GT(1,1,f,1), d%a)
       Endif
       If (nop == 0) cycle
       Call Dev_vertices(d, w0, nw, fe, t, 1)
       If (displaced) Call Dev_vertex_left(d, nw, fe, 1, nop, n, sa, GT0(1,1,f,1), d%a)
       If (gtt) Call Dev_vertex_left(d, nw, fe, 1, nop, n, sa, GT(1,1,f,1), d%a)
       Call Dev_vertices(d, w0, nw, fe, t, 3)
       If (displaced) Call Dev_vertex_right(d, nw, fe, 1, nop, n, sa, G0T(1,1,f,1), d%a)
       If (gtt) Call Dev_vertex_right(d, nw, fe, 1, nop, n, sa, GT(1,1,f,1), d%a)
    Enddo
  End Subroutine one_slice

  Subroutine Dev_tau_stab(pass, spec, stab_nt, nst, chk)
    Type (tau_pass_t), intent(inout) :: pass
    Type (tau_spec_t), intent(in) :: spec
    Integer, intent(in) :: stab_nt(0:), nst
    Type (tau_check_t), intent(inout) :: chk(:,:,:)
    Type (dev_group_t), pointer :: d
    Complex (dp) :: phase(model%nfe,size(pass%lanes))
    Real (dp) :: logdet(model%nfe,size(pass%lanes)), solve(2,4,model%nfe,size(pass%lanes)), check(4,model%nfe,size(pass%lanes)), nn
    Integer :: before, w0, nw, fe, w, k, t, n
    Call Dev_find(pass%lanes, d, w0)
    Call Dev_stage(d, AT_TAU, before)
    Call Dev_begin(d)
    nw = size(pass%lanes)
    n = model%n
    nn = real(n,dp)*n
    t = stab_nt(nst)
    Call Dev_advance(d, w0, pass%lanes, ST, stab_nt(nst-1), t)
    If (spec%refresh /= TAU_GREEN) then
       Call Dev_tau_solve(d, w0, nw, nst, solve)
       Do w = 1, nw
          Do fe = 1, model%nfe
             Do k = 1, 4
                chk(k,model%fl(fe),w) = tau_check_t(solve(1,k,fe,w), solve(2,k,fe,w)/nn)
             Enddo
          Enddo
       Enddo
       Call Dev_stage(d, before)
       Call Dev_end()
       Return
    Endif
    Call Dev_green(d, w0, nw, ST, nst, .true., pass%GTT, phase, logdet, check)
    Do w = 1, nw
       Do fe = 1, model%nfe
          chk(1,model%fl(fe),w) = tau_check_t(check(1,fe,w), check(2,fe,w)/nn)
       Enddo
    Enddo
    If (t > spec%origin .and. t < spec%last_tau) Call from_new_time(d, n, model%nfl, nw, pass%GTT, pass%GT0, pass%G0T)
    Call Dev_stage(d, before)
    Call Dev_end()
  End Subroutine Dev_tau_stab

  !> GT0 <- G GT0, G0T <- G0T (1 - G)
  Subroutine from_new_time(d, n, nfl, nw, G, GT0, G0T)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: n, nfl, nw
    Complex (dp), intent(in) :: G(n,n,nfl,nw)
    Complex (dp), intent(inout) :: GT0(n,n,nfl,nw), G0T(n,n,nfl,nw)
    Integer :: fe, f
    Integer (int64) :: s1, sf
    s1 = int(n,int64)*n
    sf = s1*nfl
    Do fe = 1, model%nfe
       f = model%fl(fe)
       Call Dev_gemm(d, 'N', 'N', n, n, n, one, G(1,1,f,1), n, sf, GT0(1,1,f,1), n, sf, zero, d%a, n, s1, nw)
       Call Ker_store_green(n, nw, nfl, d%a, GT0(1,1,f,1))
       Call Dev_gemm(d, 'N', 'N', n, n, n, -one, G0T(1,1,f,1), n, sf, G(1,1,f,1), n, sf, zero, d%a, n, s1, nw)
       Call Ker_add_green(n, nw, nfl, d%a, G0T(1,1,f,1))
    Enddo
  End Subroutine from_new_time

  Subroutine Dev_tau_end(pass, spec)
    Type (tau_pass_t), intent(inout) :: pass
    Type (tau_spec_t), intent(in) :: spec
    Nullify (pass%GT0, pass%G0T, pass%G00, pass%GTT)
  End Subroutine Dev_tau_end

End Module dev_tau_mod
#endif
