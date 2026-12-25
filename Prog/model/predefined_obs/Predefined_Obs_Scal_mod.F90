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
!>
!> @brief
!> Scalar and local building blocks of the equal-time measurements: the formulas that models wrote inline in Obser
!> (ticket luisthremer/ALF#28). One definition per formula; the device variant of the slot measure evaluates the same
!> calls (Predefined_Obs_device).
!>
!> @details
!> GRC(i,j,nf) = delta_ij - GR(j,i,nf) = < c^dagger_{i,nf} c_{j,nf} >. The host code of every routine is the loop the
!> models had, unchanged in order and arithmetic. In the device modes the routines record (RECORD) or evaluate (RUN)
!> their formula as Wick terms: sum_k c_k E1_k E2_k + const with E = GRC or GR elements.
!> The routines do not count the measurement (N, Ave_sign): the model does.
!--------------------------------------------------------------------
module Predefined_Obs_Scal
  use Lattices_v3, only: Lattice, Unit_cell
  use Observables, only: Obser_Latt_local
  use Operator_mod, only: Operator
  use Predefined_Obs_device, only: obs_mode, OBS_HOST, OBS_GRC, OBS_GR, OBS_ONE, Obs_dev_grc, Obs_dev_scal, &
       &                           Obs_dev_vec, Obs_dev_term, Obs_dev_const, Obs_dev_target
  implicit none
  private
  public :: Predefined_Obs_GRC, Predefined_Obs_density, Predefined_Obs_onsite_pair, Predefined_Obs_onsite_ph, &
       &    Predefined_Obs_spin_exchange, Predefined_Obs_density_interaction, Predefined_Obs_OpV_energy, &
       &    Predefined_Obs_bond_sum, Predefined_Obs_local_diff

  complex(kind=kind(0.d0)), parameter :: ONE = (1.d0, 0.d0)

contains

!--------------------------------------------------------------------
!> @brief GRC(i,j,nf) = delta_ij - GR(j,i,nf) (the first line of an Obser).
!--------------------------------------------------------------------
  subroutine Predefined_Obs_GRC(GR, GRC)
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:)
    complex(kind=kind(0.d0)), intent(inout), contiguous :: GRC(:,:,:)
    integer :: I, J, nf

    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_grc()) return
    endif
    Do nf = 1, size(GR, 3)
       Do I = 1, size(GR, 1)
          Do J = 1, size(GR, 1)
             GRC(I, J, nf) = -GR(J, I, nf)
          Enddo
          GRC(I, I, nf) = 1.D0 + GRC(I, I, nf)
       Enddo
    Enddo
  end subroutine Predefined_Obs_GRC

!--------------------------------------------------------------------
!> @brief Particle number without the factor N_SUN.
!> @details Without fl: sum_{nf} sum_{i = 1..n} GRC(i,i,nf) (flavours outer; n = size(GRC,1) if absent). With fl (two
!> flavours, sites outer): sum_{i = 1..n} GRC(i,i,fl(1)) + GRC(i,i,fl(2)).
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_density(GRC, n, fl, owner_slot) result(Z)
    integer, intent(in), optional :: owner_slot
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    integer, intent(in), optional :: n, fl(2)
    integer :: nf, I, nn

    nn = size(GRC, 1)
    if (present(n)) nn = n
    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('density', Z, owner_slot)) return
       if (present(fl)) then
          Do I = 1, nn
             call Obs_dev_term(ONE, I, I, fl(1), OBS_GRC)
             call Obs_dev_term(ONE, I, I, fl(2), OBS_GRC)
          enddo
       else
          Do nf = 1, size(GRC, 3)
             Do I = 1, nn
                call Obs_dev_term(ONE, I, I, nf, OBS_GRC)
             enddo
          enddo
       endif
       return
    endif
    Z = cmplx(0.d0, 0.d0, kind(0.D0))
    if (present(fl)) then
       Do I = 1, nn
          Z = Z + GRC(I, I, fl(1)) + GRC(I, I, fl(2))
       enddo
    else
       Do nf = 1, size(GRC, 3)
          Do I = 1, nn
             Z = Z + GRC(I, I, nf)
          enddo
       enddo
    endif
  end function Predefined_Obs_density

!--------------------------------------------------------------------
!> @brief On-site product sum GRC(i,i,f1) GRC(i,i,f2) (density-density of two flavours, e.g. the Hubbard interaction).
!> @details With Invlist and w: sum over unit cells I (outer) and orbitals no (inner) of i = Invlist(I,no), each term times
!> w(no). Without them: sum over i = 1..size(GRC,1), no weight.
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_onsite_pair(GRC, f1, f2, Latt, Latt_unit, Invlist, w, owner_slot) result(Z)
    integer, intent(in), optional :: owner_slot
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    integer, intent(in) :: f1, f2
    type(Lattice), intent(in), optional :: Latt
    type(Unit_cell), intent(in), optional :: Latt_unit
    integer, intent(in), optional :: Invlist(:,:)
    real(kind=kind(0.d0)), intent(in), optional :: w(:)
    integer :: I, no_I, I1

    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('onsite pair', Z, owner_slot)) return
       if (present(Invlist)) then
          Do I = 1, Latt%N
             do no_I = 1, Latt_unit%Norb
                I1 = Invlist(I, no_I)
                call Obs_dev_term(cmplx(w(no_I), 0.d0, kind(0.d0)), I1, I1, f1, OBS_GRC, I1, I1, f2, OBS_GRC)
             enddo
          Enddo
       else
          Do I = 1, size(GRC, 1)
             call Obs_dev_term(ONE, I, I, f1, OBS_GRC, I, I, f2, OBS_GRC)
          Enddo
       endif
       return
    endif
    Z = cmplx(0.d0, 0.d0, kind(0.D0))
    if (present(Invlist)) then
       Do I = 1, Latt%N
          do no_I = 1, Latt_unit%Norb
             I1 = Invlist(I, no_I)
             Z = Z + GRC(I1, I1, f1) * GRC(I1, I1, f2) * w(no_I)
          enddo
       Enddo
    else
       Do I = 1, size(GRC, 1)
          Z = Z + GRC(I, I, f1) * GRC(I, I, f2)
       Enddo
    endif
  end function Predefined_Obs_onsite_pair

!--------------------------------------------------------------------
!> @brief SU(N) on-site term sum_{I, no} N_SUN (GRC(i,i,1) - 1/2)^2 + GRC(i,i,1) GR(i,i,1), i = Invlist(I, no + no_off),
!> no = 1..n_orb (flavour 1; e.g. the Hubbard U of the conduction orbitals of the Kondo model, or its constraint).
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_onsite_ph(GR, GRC, N_SUN, Latt, Invlist, n_orb, no_off) result(ZH)
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    integer, intent(in) :: N_SUN, Invlist(:,:), n_orb, no_off
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)) :: Z
    integer :: I, no, I_c

    Z = cmplx(real(N_SUN, kind(0.d0)), 0.d0, Kind(0.d0))
    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('onsite ph', ZH)) return
       Do I = 1, Latt%N
          Do no = 1, n_orb
             I_c = Invlist(I, no + no_off)
             ! Z (GRC - 1/2)^2 = Z GRC GRC - Z GRC + Z/4
             call Obs_dev_term(Z, I_c, I_c, 1, OBS_GRC, I_c, I_c, 1, OBS_GRC)
             call Obs_dev_term(-Z, I_c, I_c, 1, OBS_GRC)
             call Obs_dev_const(0.25d0*Z)
             call Obs_dev_term(ONE, I_c, I_c, 1, OBS_GRC, I_c, I_c, 1, OBS_GR)
          Enddo
       Enddo
       return
    endif
    ZH = cmplx(0.d0, 0.d0, kind(0.D0))
    Do I = 1, Latt%N
       Do no = 1, n_orb
          I_c = Invlist(I, no + no_off)
          ZH = ZH + Z*(GRC(I_c, I_c, 1) - 0.5d0)**2 + GRC(I_c, I_c, 1)*GR(I_c, I_c, 1)
       Enddo
    Enddo
  end function Predefined_Obs_onsite_ph

!--------------------------------------------------------------------
!> @brief SU(N) spin exchange of two orbitals, sum_{I, no} 2 N_SUN GRC(c,f,1) GRC(f,c,1) + GRC(c,c,1) GR(f,f,1)
!> + GR(c,c,1) GRC(f,f,1), c = Invlist(I, no), f = Invlist(I, no + no_off), no = 1..n_orb (flavour 1).
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_spin_exchange(GR, GRC, N_SUN, Latt, Invlist, n_orb, no_off) result(ZJ)
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    integer, intent(in) :: N_SUN, Invlist(:,:), n_orb, no_off
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)) :: Z
    integer :: I, no, I_c, I_f

    Z = cmplx(real(N_SUN, kind(0.d0)), 0.d0, Kind(0.d0))
    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('spin exchange', ZJ)) return
       Do I = 1, Latt%N
          Do no = 1, n_orb
             I_c = Invlist(I, no)
             I_f = Invlist(I, no + no_off)
             call Obs_dev_term(Z*2.d0, I_c, I_f, 1, OBS_GRC, I_f, I_c, 1, OBS_GRC)
             call Obs_dev_term(ONE, I_c, I_c, 1, OBS_GRC, I_f, I_f, 1, OBS_GR)
             call Obs_dev_term(ONE, I_c, I_c, 1, OBS_GR, I_f, I_f, 1, OBS_GRC)
          Enddo
       Enddo
       return
    endif
    ZJ = cmplx(0.d0, 0.d0, kind(0.D0))
    Do I = 1, Latt%N
       Do no = 1, n_orb
          I_c = Invlist(I, no)
          I_f = Invlist(I, no + no_off)
          ZJ = ZJ + Z*2.d0*GRC(I_c, I_f, 1)*GRC(I_f, I_c, 1) + GRC(I_c, I_c, 1)*GR(I_f, I_f, 1) + &
               &    GR(I_c, I_c, 1)*GRC(I_f, I_f, 1)
       Enddo
    Enddo
  end function Predefined_Obs_spin_exchange

!--------------------------------------------------------------------
!> @brief Density-density interaction energy of a matrix V (flavour 1, SU(N)): sum_i (N-1) V(i,i) GRC(i,i)^2 +
!> sum_{j > i} 2 V(i,j) (N GRC(i,i) GRC(j,j) + GRC(i,j) GR(i,j)), N = N_SUN.
!> @details The two-body part of (1/N) sum_ij (n_i - N/2) V(i,j) (n_j - N/2): on one site (1/N) V sum_{s /= s'} n_s n_s', between
!> two sites (1/N) V n_i n_j, with <n_i n_j> = N^2 GRC(i,i) GRC(j,j) + N GRC(i,j) GR(i,j).
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_density_interaction(GR, GRC, V, N_SUN) result(ZPot)
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    real(kind=kind(0.d0)), intent(in) :: V(:,:)
    integer, intent(in) :: N_SUN
    complex(kind=kind(0.d0)) :: Z, Z_pair
    real(kind=kind(0.d0)) :: x_site
    integer :: I, J, Ndim

    Ndim = size(GRC, 1)
    Z = cmplx(dble(N_SUN), 0.d0, kind(0.D0))
    Z_pair = cmplx(2.d0, 0.d0, kind(0.D0))
    x_site = dble(N_SUN - 1)
    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('density interaction', ZPot)) return
       Do I = 1, Ndim
          call Obs_dev_term(cmplx(V(I, I)*x_site, 0.d0, kind(0.d0)), I, I, 1, OBS_GRC, I, I, 1, OBS_GRC)
          Do J = I + 1, Ndim
             call Obs_dev_term(Z_pair*V(I, J)*Z, I, I, 1, OBS_GRC, J, J, 1, OBS_GRC)
             call Obs_dev_term(Z_pair*V(I, J), I, J, 1, OBS_GRC, I, J, 1, OBS_GR)
          Enddo
       Enddo
       return
    endif
    ZPot = cmplx(0.d0, 0.d0, kind(0.D0))
    Do I = 1, Ndim
       ZPot = ZPot + V(I, I)*x_site* Grc(i, i, 1)* Grc(i, i, 1)
       Do J = I + 1, Ndim
          ZPot = ZPot + Z_pair*V(I, J)*(Z * Grc(i, i, 1)* Grc(j, j, 1) + Grc(i, j, 1)*Gr(i, j, 1))
       Enddo
    Enddo
  end function Predefined_Obs_density_interaction

!--------------------------------------------------------------------
!> @brief Energy of the interaction vertices Op_V, sum_n -g_n^2/dtau <(c^dagger O_n c + alpha_n)^2> (SU(N), Wick),
!> elements |O(i,j)| below 1e-5 skipped.
!--------------------------------------------------------------------
  complex(kind=kind(0.d0)) function Predefined_Obs_OpV_energy(Op_V, GR, GRC, N_SUN, dtau) result(ZPot)
    type(Operator), intent(in) :: Op_V(:,:)
    complex(kind=kind(0.d0)), intent(in), contiguous :: GR(:,:,:), GRC(:,:,:)
    integer, intent(in) :: N_SUN
    real(kind=kind(0.d0)), intent(in) :: dtau
    complex(kind=kind(0.d0)) :: Zn, weight, delta, tmp
    integer :: I, J, nf, I1, J1, n, nf2, k, k1, l, l1, N_FL
    logical :: rec

    N_FL = size(Op_V, 2)
    Zn = cmplx(dble(N_sun), 0.d0, kind(0.d0))
    rec = .false.
    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('Op_V energy', ZPot)) return
       rec = .true.
    endif
    ZPot = cmplx(0.d0, 0.d0, kind(0.D0))
    if (rec) then           ! the loop below with each term recorded, times the final factor Zn
       Do nf = 1, N_FL
          Do n = 1, size(OP_V, 1)
             weight = -Op_V(n, nf)%g**2 /dtau
             Do J = 1, Op_V(n, nf)%N
                J1 = Op_V(n, nf)%P(J)
                DO I = 1, Op_V(n, nf)%N
                   if (abs(Op_V(n, nf)%O(i, j)) >= 0.00001) then
                      I1 = Op_V(n, nf)%P(I)
                      call Obs_dev_term(Zn*N_FL*2.d0*Zn*Op_V(n, nf)%alpha*weight*Op_V(n, nf)%O(i, j), I1, J1, nf, OBS_GRC)
                      Do nf2 = 1, N_FL
                         Do K = 1, Op_V(n, nf)%N
                            K1 = Op_V(n, nf)%P(K)
                            DO L = 1, Op_V(n, nf)%N
                               if (abs(Op_V(n, nf)%O(k, l)) >= 0.00001) then
                                  L1 = Op_V(n, nf)%P(L)
                                  if (nf == nf2) call Obs_dev_term(Zn*weight*Op_V(n, nf)%O(i, j)*Op_V(n, nf)%O(k, l), &
                                       &                           I1, L1, nf, OBS_GRC, J1, K1, nf, OBS_GR)
                                  call Obs_dev_term(Zn*weight*Op_V(n, nf)%O(i, j)*Op_V(n, nf)%O(k, l)*Zn, &
                                       &            I1, J1, nf, OBS_GRC, K1, L1, nf2, OBS_GRC)
                               endif
                            Enddo
                         ENddo
                      enddo
                   endif
                Enddo
             ENddo
             call Obs_dev_const(Zn*N_FL*weight*(Op_V(n, nf)%alpha**2)*Zn)
          Enddo
       Enddo
       return
    endif
    Do nf = 1, N_FL
       Do n = 1, size(OP_V, 1)
          weight = -Op_V(n, nf)%g**2 /dtau
          Do J = 1, Op_V(n, nf)%N
             J1 = Op_V(n, nf)%P(J)
             DO I = 1, Op_V(n, nf)%N
                if (abs(Op_V(n, nf)%O(i, j)) >= 0.00001) then
                   I1 = Op_V(n, nf)%P(I)
                   ZPot  = ZPot  + N_FL*2.d0*Zn*Op_V(n, nf)%alpha*weight*Op_V(n, nf)%O(i, j)*GRC(I1, J1, nf)

                   Do nf2 = 1, N_FL
                      Delta = 0.d0
                      if (nf == nf2) Delta = 1.d0
                      Do K = 1, Op_V(n, nf)%N
                         K1 = Op_V(n, nf)%P(K)
                         DO L = 1, Op_V(n, nf)%N
                            if (abs(Op_V(n, nf)%O(k, l)) >= 0.00001) then
                               L1 = Op_V(n, nf)%P(L)
                               tmp =  (   delta*GRC(I1, L1, nf) * GR (J1, K1, nf)      +  &
                                    &    Zn * GRC(I1, J1, nf) * GRC(K1, L1, nf2)         )
                               ZPot  = ZPot  + weight*Op_V(n, nf)%O(i, j)*Op_V(n, nf)%O(k, l)*tmp
                            endif
                         Enddo
                      ENddo
                   enddo
                endif
             Enddo
          ENddo
          ZPot  = ZPot  + N_FL*weight*(Op_V(n, nf)%alpha**2)*Zn
       Enddo
    Enddo
    Zpot = Zn*Zpot
  end function Predefined_Obs_OpV_energy

!--------------------------------------------------------------------
!> @brief Bond sum Z = Z + sum_I sum_{f = fl(1), fl(2)} GRC(I,J,f) + GRC(J,I,f), J = Latt%nnlist(I, n1, n2) (one orbital
!> per unit cell, Ndim = Latt%N; the kinetic energy of a nearest-neighbour hopping without its factor).
!--------------------------------------------------------------------
  subroutine Predefined_Obs_bond_sum(Latt, GRC, n1, n2, fl, Z, owner_slot)
    integer, intent(in), optional :: owner_slot
    type(Lattice), intent(in) :: Latt
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    integer, intent(in) :: n1, n2, fl(2)
    complex(kind=kind(0.d0)), intent(inout) :: Z
    complex(kind=kind(0.d0)) :: S
    integer :: I, Ix

    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_scal('bond sum', S, owner_slot)) then
          Z = Z + S
          return
       endif
       Do I = 1, Latt%N
          Ix = Latt%nnlist(I, n1, n2)
          call Obs_dev_term(ONE, I, Ix, fl(1), OBS_GRC)
          call Obs_dev_term(ONE, Ix, I, fl(1), OBS_GRC)
          call Obs_dev_term(ONE, I, Ix, fl(2), OBS_GRC)
          call Obs_dev_term(ONE, Ix, I, fl(2), OBS_GRC)
       Enddo
       return
    endif
    Do I = 1, Latt%N
       Ix = Latt%nnlist(I, n1, n2)
       Z = Z  + GRC(I, Ix, fl(1))  + GRC(Ix, I, fl(1))  &
            & + GRC(I, Ix, fl(2))  + GRC(Ix, I, fl(2))
    Enddo
  end subroutine Predefined_Obs_bond_sum

!--------------------------------------------------------------------
!> @brief Local observable Obs%Obs_Latt(I,1,no) += (GRC(i,i,f1) - GRC(i,i,f2)) ZP ZS, i = Invlist(I,no) (e.g. the local
!> magnetisation of two flavours). The model counts the measurement.
!--------------------------------------------------------------------
  subroutine Predefined_Obs_local_diff(Latt, Latt_unit, Invlist, GRC, f1, f2, ZS, ZP, Obs)
    type(Lattice), intent(in) :: Latt
    type(Unit_cell), intent(in) :: Latt_unit
    integer, intent(in) :: Invlist(:,:), f1, f2
    complex(kind=kind(0.d0)), intent(in), contiguous :: GRC(:,:,:)
    complex(kind=kind(0.d0)), intent(in) :: ZS, ZP
    type(Obser_Latt_local), intent(inout) :: Obs
    integer :: I, no_I, I1

    if (obs_mode /= OBS_HOST) then
       if (Obs_dev_vec('local difference', ZS, ZP, Obs%owner_slot)) return
       Do I = 1, Latt%N
          do no_I = 1, Latt_unit%Norb
             I1 = Invlist(I, no_I)
             call Obs_dev_target(Obs, I, 1, no_I)
             call Obs_dev_term(ONE, I1, I1, f1, OBS_GRC)
             call Obs_dev_term(-ONE, I1, I1, f2, OBS_GRC)
          enddo
       Enddo
       return
    endif
    Do I = 1, Latt%N
       do no_I = 1, Latt_unit%Norb
          I1 = Invlist(I, no_I)
          Obs%Obs_Latt(I, 1, no_I) = Obs%Obs_Latt(I, 1, no_I)  + &
               &       (Grc(i1, i1, f1)  -  Grc(i1, i1, f2))*ZP*ZS
       enddo
    Enddo
  end subroutine Predefined_Obs_local_diff

end module Predefined_Obs_Scal
