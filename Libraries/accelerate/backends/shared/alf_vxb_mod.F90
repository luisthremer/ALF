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
!     along with Foobar.  If not, see http://www.gnu.org/licenses/.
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
!> Fortran interface of the native vertex-block kernel (alf_vxb_body.h), built by the host (alf_vxb_host.cpp), CUDA
!> (alf_vxb_cuda.cu, or the stub alf_vxb_none.c) and SYCL (alf_vxb_sycl.cpp in libalfsb.so) backends.
!>
!> @details
!> Moved unchanged from gpu_vxb_mod (Prog/montecarlo/update/local/gpu_vxblock_mod.F90) by ticket #19. alf_vxb_init exists only in the SYCL
!> build and is called only there. Interfaces only: no code, no state.
!> alf_vxb_block_host (alf_vxb_hostexec.cpp, every GPU build): the same body on one host thread (experimental gpu_vxb_host).
!> alf_vxb_block_host_fast (same file): the same chain with the host-only loops of alf_vxb_body_hostfast.h (gpu_vxb_host_fast).
!--------------------------------------------------------------------
Module alf_vxb_mod
  Use iso_c_binding, only: c_ptr, c_int, c_double, c_double_complex
  Implicit none
  Private
  Public :: alf_vxb_maxm, alf_vxb_init, alf_vxb_block_c, alf_vxb_block_host, alf_vxb_block_host_fast

  Interface
    Integer (c_int) Function alf_vxb_maxm(nw, nvn) Bind(C, name='alf_vxb_maxm')
      Import :: c_int
      Integer (c_int), Value :: nw, nvn
    End Function
    Integer (c_int) Function alf_vxb_init(q) Bind(C, name='alf_vxb_init')
      Import :: c_ptr, c_int
      Type (c_ptr), Value :: q
    End Function
    Integer (c_int) Function alf_vxb_block_c(strm, b, m, nt, nd, mb, nvx, nw, nvn, nsun, fault, ldns, nth, nvb, vn, vact, vacc, vpl, &
         & bv, bS, WI, vrk, vex, vhs, vrw, C, WM, ph, Gs, Bm, KA, nsig) Bind(C, name='alf_vxb_block_c')
      Import :: c_ptr, c_int
      Type (c_ptr), Value :: strm
      Integer (c_int), Value :: b, m, nt, nd, mb, nvx, nw, nvn, nsun, fault, ldns, nth, nvb
      Type (c_ptr), Value :: vn, vact, vacc, vpl, bv, bS, WI, vrk, vex, vhs, vrw, C, WM, ph, Gs, Bm, KA, nsig
    End Function
    Integer (c_int) Function alf_vxb_block_host(m, v1, v2, nt, mb, nvx, nw, nvn, nsun, fault, ldns, vn, vact, vacc, vpl, WI, vrk, &
         & vex, vhs, vrw, G0, WM, ph, Gs, Bm, KA, nsig) Bind(C, name='alf_vxb_block_host')
      Import :: c_int, c_double, c_double_complex
      Integer (c_int), Value :: m, v1, v2, nt, mb, nvx, nw, nvn, nsun, fault, ldns
      Integer (c_int), intent(in) :: vn(*), vact(*), vpl(*), WI(*), vrk(*)
      Integer (c_int), intent(inout) :: vacc(*)
      Complex (c_double_complex), intent(in) :: vex(*), vhs(*), G0(*), WM(*)
      Real (c_double), intent(in) :: vrw(*)
      Complex (c_double_complex), intent(inout) :: ph(*), Gs(*), Bm(*), KA(*), nsig(*)
    End Function
    Integer (c_int) Function alf_vxb_block_host_fast(m, v1, v2, nt, mb, nvx, nw, nvn, nsun, fault, ldns, vn, vact, vacc, vpl, WI, vrk, &
         & vex, vhs, vrw, G0, WM, ph, Gs, Bm, KA, nsig) Bind(C, name='alf_vxb_block_host_fast')
      Import :: c_int, c_double, c_double_complex
      Integer (c_int), Value :: m, v1, v2, nt, mb, nvx, nw, nvn, nsun, fault, ldns
      Integer (c_int), intent(in) :: vn(*), vact(*), vpl(*), WI(*), vrk(*)
      Integer (c_int), intent(inout) :: vacc(*)
      Complex (c_double_complex), intent(in) :: vex(*), vhs(*), G0(*), WM(*)
      Real (c_double), intent(in) :: vrw(*)
      Complex (c_double_complex), intent(inout) :: ph(*), Gs(*), Bm(*), KA(*), nsig(*)
    End Function
  End Interface

End Module alf_vxb_mod
