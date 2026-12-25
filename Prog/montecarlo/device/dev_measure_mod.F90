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
!> Device variant of the slot measure.
!> @details
!> The half step of the symmetric Trotter splitting runs on the device. The observables are formulas of the model (ham%Obser,
!> ham%ObserT, written by the user for one walker and Green functions on the host): their Green functions are brought to the
!> host once per measured slice. Reconstructed flavours are filled there too, by the model.
#ifdef ALF_GPU
Module dev_measure_mod
  Use model_turn_mod, only: Model_enter, Model_leave
  Use Hamiltonian_main, only: Ltrot, ham, reconstruction_needed
  Use field_state_mod, only: field_view_t
  Use slot_measure_mod, only: Measure_workspace
  Use measure_mod, only: Observe_eq, Observe_tau
  Use dev_kernels_mod, only: Ker_copy_flavours
  Use dev_group_mod, only: dev_group_t, model, Dev_find, Dev_need, Dev_get_z, Dev_hop_left, Dev_hop_right, HOP_HALF, HOP_HALF_INV
  Implicit none
  Private
  Public :: Dev_measure_eq, Dev_measure_tau

  Integer, parameter :: dp = kind(0.d0)

Contains

  !> @brief G with the half steps at slice t1 (left) and t2 (right) in d%Gsym(:,:,:,:,k), on the device and on the host.
  Subroutine prepare(d, w0, nw, k, t1, t2, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, k, t1, t2
    Complex (dp), intent(in) :: G(model%n,model%n,model%nfl,nw)
    Call Dev_need(d, 'symm')
    Call Ker_copy_flavours(model%n, model%nfl*nw, (1.d0,0.d0), G, d%Gsym(1,1,1,w0,k))
    Call half_step(d, nw, t1, t2, d%Gsym(1,1,1,w0,k))
    d%launches = d%launches+1
    Call Dev_get_z(size(G), d%Gsym(1,1,1,w0,k))
  End Subroutine prepare

  !> G <- e^{-Dtau T(t1)/2} G e^{Dtau T(t2)/2}
  Subroutine half_step(d, nw, t1, t2, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, t1, t2
    Complex (dp), intent(inout) :: G(model%n,model%n,model%nfl,nw)
    Integer :: fe, f
    Do fe = 1, model%nfe
       f = model%fl(fe)
       Call Dev_hop_left(d, nw, fe, HOP_HALF, t1, model%nhop, 1, model%n, model%nfl, G(1,1,f,1), d%a)
       Call Dev_hop_right(d, nw, fe, HOP_HALF_INV, t2, model%nhop, 1, model%n, model%nfl, G(1,1,f,1), d%a)
    Enddo
  End Subroutine half_step

  Subroutine Dev_measure_eq(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Type (dev_group_t), pointer :: d
    Integer :: w0
    Call Dev_find(lanes, d, w0)
    d%measures = d%measures+1
    If (model%symm) then
       Call prepare(d, w0, nw, 1, ntau, ntau, G)
       Call observe_eq_group(lanes, n, nfl, nw, d%Gsym(1,1,1,w0,1), phase, ntau, weight)
    else
       Call Dev_get_z(size(G), G)
       Call observe_eq_group(lanes, n, nfl, nw, G, phase, ntau, weight)
    Endif
  End Subroutine Dev_measure_eq

  Subroutine observe_eq_group(lanes, n, nfl, nw, G, phase, ntau, weight)
    Integer, intent(in) :: n, nfl, nw, ntau
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: G(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Integer :: w
    Do w = 1, nw
       Call Model_enter()
       If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma, G(:,:,:,w))
       Call Model_leave()
       Call Observe_eq(lanes(w), G(:,:,:,w), phase(w), ntau, weight)
    Enddo
  End Subroutine observe_eq_group

  Subroutine Dev_measure_tau(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Type (Measure_workspace), intent(inout) :: measure
    Type (field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (dp), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), GTT(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Type (dev_group_t), pointer :: d
    Integer :: w0, s0, te
    Call Dev_find(lanes, d, w0)
    d%measures = d%measures+1
    s0 = merge(t, t0, nt == 0)
    te = merge(Ltrot, s0, s0 == 0)
    If (model%symm) then
       Call prepare(d, w0, nw, 1, t, te, GT0)
       Call prepare(d, w0, nw, 2, te, t, G0T)
       Call prepare(d, w0, nw, 3, s0, s0, G00)
       Call prepare(d, w0, nw, 4, t, t, GTT)
       Call observe_tau_group(lanes, n, nfl, nw, d%Gsym(1,1,1,w0,1), d%Gsym(1,1,1,w0,2), d%Gsym(1,1,1,w0,3), d%Gsym(1,1,1,w0,4), &
            & phase, nt, t, weight, with_eq)
    else
       Call Dev_get_z(size(GT0), GT0)
       Call Dev_get_z(size(G0T), G0T)
       Call Dev_get_z(size(G00), G00)
       Call Dev_get_z(size(GTT), GTT)
       Call observe_tau_group(lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, t, weight, with_eq)
    Endif
  End Subroutine Dev_measure_tau

  Subroutine observe_tau_group(lanes, n, nfl, nw, GT0, G0T, G00, GTT, phase, nt, t, weight, with_eq)
    Integer, intent(in) :: n, nfl, nw, nt, t
    Type (field_view_t), intent(in) :: lanes(nw)
    Complex (dp), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), GTT(n, n, nfl, nw)
    Complex (dp), intent(in) :: phase(nw)
    Real (dp), intent(in) :: weight
    Logical, intent(in) :: with_eq
    Integer :: w
    Do w = 1, nw
       If (reconstruction_needed) then
          Call Model_enter()
          Call ham%GR_reconstruction(lanes(w)%sigma, G00(:,:,:,w))
          Call Model_leave()
          Call Model_enter()
          Call ham%GR_reconstruction(lanes(w)%sigma, GTT(:,:,:,w))
          Call Model_leave()
          Call Model_enter()
          Call ham%GRT_reconstruction(lanes(w)%sigma, GT0(:,:,:,w), G0T(:,:,:,w))
          Call Model_leave()
       Endif
       Call Observe_tau(lanes(w), nt, GT0(:,:,:,w), G0T(:,:,:,w), G00(:,:,:,w), GTT(:,:,:,w), phase(w), weight)
       If (with_eq) Call Observe_eq(lanes(w), GTT(:,:,:,w), phase(w), t, weight)
    Enddo
  End Subroutine observe_tau_group

End Module dev_measure_mod
#endif
