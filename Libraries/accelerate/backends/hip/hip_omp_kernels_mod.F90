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
!> OpenMP forms of device kernels that the HIP backend (GPU=amd, experimental, KNOWN_ISSUES R2) must use instead of the
!> generic ones: tcorr (gpu_measure_mod k_tcorr without the nested parallel reduction) and lu_rhs (the LU of the CGR
!> right-hand side on host LAPACK).
!>
!> @details
!> Moved unchanged from the former ALF_LA_HIP blocks of Prog/observables/gpu_measure_mod.F90 (k_tcorr) and
!> Prog/montecarlo/stabilisation/householder_qr/gpu_stab_mod.F90 (host_lu) by ticket #35. Installed in the kernel table
!> (accel_kernels_mod) by Backend_install, so they also run with generic_kernels = .true. (as before: they were not
!> HIP-kernel replacements). Device arrays: those of device_memory_mod.
!--------------------------------------------------------------------
module hip_omp_kernels_mod
  Use linalg_mod, only: la_zgetrf
  Use device_memory_mod, only: o_jc, tacc, tacc0, sA, st_ipiv, Sync_to_host, Sync_to_device, Sync_to_device_i
  Implicit none
  Private
  Public :: hp_tcorr, hp_lu_rhs

contains

  !> tcorr: time-displaced correlators of kind kind_k at slice nt into tacc(:,nt+1,:,:,k..), HIP form: one flat
  !> parallel loop per kind, the sum over I sequential in each thread (no nested parallel reduction on gfortran amdgcn)
  Subroutine hp_tcorr(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, nd, GT0, G0T, G00, GTT, inv)
    Implicit none
    Integer, intent(in) :: k, kind_k, nt, N, Norb, NFL, NSUN, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,NFL), G0T(nd,nd,NFL), G00(nd,nd,NFL), GTT(nd,nd,NFL)
    Integer, intent(in) :: inv(N,Norb)        ! inv(I,no): the row of List of unit cell I, orbital no
    Integer :: m, imj, no, no2, I, J, i1, j1, nf, it
    Complex (Kind=Kind(0.d0)) :: s1, s2, s3, z, zi, zj, zxy, zz, zs0
    Real (Kind=Kind(0.d0)) :: ns, rn, sq3

    it = nt + 1
    ns = dble(NSUN); rn = 1.d0/dble(NFL); sq3 = sqrt(3.d0)
    if (kind_k == 1) then            ! Green: sum_nf GT0 / N_FL
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1,nf,z)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             z = (0.d0, 0.d0)
             do nf = 1, NFL
                z = z + GT0(i1,j1,nf)
             enddo
             s1 = s1 + z*rn
          enddo
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 2) then        ! SpinSUN (N_FL = 1): - N_SUN G0T(J1,I1,1) GT0(I1,J1,1)
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             s1 = s1 - ns*G0T(j1,i1,1)*GT0(i1,j1,1)
          enddo
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
    elseif (kind_k == 3) then        ! Den
       !$omp target teams distribute parallel do private(imj,no,no2,s1,I,J,i1,j1,nf,z,zi,zj)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             zi = (0.d0, 0.d0); zj = (0.d0, 0.d0); z = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf))
                zj = zj + ((1.d0, 0.d0) - G00(j1,j1,nf))
                z = z - G0T(j1,i1,nf)*GT0(i1,j1,nf)
             enddo
             s1 = s1 + (zi*ns)*(zj*ns) + z*ns
          enddo
          tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute parallel do private(I,i1,zi,nf,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = inv(I,no); zi = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf))
             enddo
             zs0 = zs0 + zi*ns
          enddo
          tacc0(no,k) = tacc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
       enddo
    else                             ! SpinMz (N_FL = 2): k = SpinZ, k+1 = SpinXY, k+2 = SpinT
       !$omp target teams distribute parallel do private(imj,no,no2,s1,s2,s3,I,J,i1,j1,zxy,zz)
       do m = 0, N*Norb*Norb - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = m/(N*Norb) + 1
          s1 = (0.d0, 0.d0); s2 = (0.d0, 0.d0); s3 = (0.d0, 0.d0)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             zz  = (GTT(i1,i1,1) - GTT(i1,i1,2))*(G00(j1,j1,1) - G00(j1,j1,2)) &
                  &  - G0T(j1,i1,1)*GT0(i1,j1,1) - G0T(j1,i1,2)*GT0(i1,j1,2)
             zxy = - G0T(j1,i1,1)*GT0(i1,j1,2) - G0T(j1,i1,2)*GT0(i1,j1,1)
             s1 = s1 + zz
             s2 = s2 + zxy
             s3 = s3 + (2.d0*zxy + zz)/3.d0
          enddo
          tacc(imj,it,no,no2,k)   = tacc(imj,it,no,no2,k)   + s1*cmplx(wr,wi,kind(0.d0))
          tacc(imj,it,no,no2,k+1) = tacc(imj,it,no,no2,k+1) + s2*cmplx(wr,wi,kind(0.d0))
          tacc(imj,it,no,no2,k+2) = tacc(imj,it,no,no2,k+2) + s3*cmplx(wr,wi,kind(0.d0))
       enddo
       !$omp target teams distribute parallel do private(I,i1,zs0)
       do no = 1, Norb
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = inv(I,no)
             zs0 = zs0 + (GTT(i1,i1,2) - GTT(i1,i1,1))
          enddo
          tacc0(no,k)   = tacc0(no,k)   + zs0*cmplx(wr,wi,kind(0.d0))
          tacc0(no,k+2) = tacc0(no,k+2) + zs0*cmplx(wr,wi,kind(0.d0))/sq3
       enddo
    endif
  End Subroutine hp_tcorr

  !> lu_rhs: GPU=amd, modes cgr_phase = lu, cgr_phase_check: LU of the RHS sA on host LAPACK (KNOWN_ISSUES R2); sA and st_ipiv end as after
  !> la_zgetrf on the device.  The copies are not mapped, so linalg_mod's presence dispatch takes the host path.
  Subroutine hp_lu_rhs(n, info)
    Implicit none
    Integer, intent(in) :: n
    Integer, intent(out) :: info
    Complex (Kind=Kind(0.d0)), Allocatable :: hA(:,:)
    Integer, Allocatable :: hp(:)
    allocate(hA(n,n), hp(n))
    call Sync_to_host('host LU of the stabilisation', size(sA), sA)
    hA = sA
    call la_zgetrf(n, n, hA, n, hp, info)
    sA = hA
    st_ipiv(1:n) = hp
    call Sync_to_device('host LU of the stabilisation', size(sA), sA)
    call Sync_to_device_i('host LU of the stabilisation', size(st_ipiv), st_ipiv)
    deallocate(hA, hp)
  end subroutine hp_lu_rhs

end module hip_omp_kernels_mod
