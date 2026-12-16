!  Copyright (C) 2016 - 2020 The ALF project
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
!> This module computes and stores the exponential of the hopping matrix.  It also provide routines to carry out multiplications  with
!> \f$  e^{ - \Delta \tau  H_t  }   = \prod_{n=1}^{N} e^{ - \Delta \tau_n  H_t(n) }   \f$,
!> \f$  e^{   \Delta \tau  H_t  }   = \prod_{n=N}^{1} e^{   \Delta \tau_n  H_t(n) }   \f$,
!> \f$  e^{ - \Delta \tau  H_t/2  }   = \prod_{n=1}^{N} e^{ - \Delta \tau_n  H_t(n)/2 }   \f$, and
!> \f$  e^{   \Delta \tau  H_t/2  }   = \prod_{n=N}^{1} e^{   \Delta \tau_n  H_t(n)/2 }   \f$.
!> The last equality are important for the symmetric Trotter option. (See variable: Symm in the Hamiltonian module)
!
!>
!--------------------------------------------------------------------


    Module Hop_mod

      Use Hamiltonian_main, only: Op_T, N_FL, N_FL_eff, Calc_Fl_map, Symm
      Use Operator_mod, only: Operator, Op_is_real
      Use DynamicMatrixArray_mod, only: DynamicMatrixArray
      Use ContainerElementBase_mod, only: ContainerElementBase
      Use OpTTypes_mod, only: RealExpOpT, CmplxExpOpT
      Use OpT_time_dependent_mod, only: OpT_time_dependent
      use iso_fortran_env, only: output_unit, error_unit
      Use accelerate_mod, only: Propagate_slice_add
      Use accel_config_mod, only: ACCEL_STABLE, ACCEL_EXPERIMENTAL
      Implicit none

      ! Private variables
      Type(DynamicMatrixArray), private, allocatable :: ExpOpT_vec(:) ! for now we have for simplicity for each flavour a vector
      Integer, private, save ::  Ncheck

      !> The bonds of one flavour as flat tables, for the multiplications with all bonds in one call (Hop_fused_setup).
      Type, private :: Fused_bonds
         Logical :: fused                              !< every element of the flavour is a real two-site bond: the tables are used
         Integer :: nb                                 !< number of bonds that are applied (g*g > Zero), in the order of ExpOpT_vec
         Integer, allocatable :: P(:,:)                !< (2, nb) the two sites of a bond
         Real (Kind=Kind(0.d0)), allocatable :: W(:,:,:), Winv(:,:,:)   !< (2, 2, nb) the array WORK of ZDSLSYMM for mat, invmat
         Real (Kind=Kind(0.d0)), allocatable :: Whalf(:,:,:), Winvhalf(:,:,:)   !< the same for mat_1D2, invmat_1D2
         Integer :: nblk                               !< number of blocks: runs of consecutive bonds that share no site
         Integer, allocatable :: blo(:), bhi(:)        !< (nblk) first and last bond of a block
      end type Fused_bonds
      Type(Fused_bonds), private, allocatable :: Fused(:)   ! one per flavour, set by Hop_mod_init

      Private :: Hop_fused_setup, Hop_fused_left, Hop_fused_right, Hop_fused_symm

      Contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function serves as a central entry point to collect the 
!> processing that occurs in mapping an OpT input matrix to the internal
!> matrix-like data structure.
!
!> @param ExpOpT_vec[inout] a DynamicMatrixArray structure to which we append new elements.
!> @param op[in] an Operator that describes an OpT hopping matrix.
!
!--------------------------------------------------------------------
        subroutine OpT_postprocess(ExpOpT_vec, op)
            use Operator_mod, only: Operator, Op_is_real
            implicit none
            
            Type(DynamicMatrixArray), intent(inout) :: ExpOpT_vec
            Type(Operator), intent(in) :: op
            
            Class(CmplxExpOpT), pointer :: cmplxexp => null()
            Class(RealExpOpT), pointer :: realexp => null()
            Class(OpT_time_dependent), pointer :: time_dependent => null()
            
            if (op%get_g_t_alloc()) then
                allocate(time_dependent)
                call time_dependent%init(op,symm)
                call ExpOpT_vec%pushback(time_dependent)
            else
                if (Op_is_real(op)) then
                    ! branch for real operators
                        allocate(realexp) ! Yep, this is a manifest memory leak. Using the ptr we can allocate onto the same variable
                        call realexp%init(op)
                        call ExpOpT_vec%pushback(realexp)
                    else
                    ! branch for complex operators
                        allocate(cmplxexp)
                        call cmplxexp%init(op)
                        call ExpOpT_vec%pushback(cmplxexp)
                    endif
            endif
        end subroutine
        
      
!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This functions sets up the exponentiated matrices.
!> We symmetrize the upper part of those matrices.
!
!--------------------------------------------------------------------
        subroutine Hop_mod_init
          use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
          Implicit none

          Integer :: nc, nf

          Ncheck = size(Op_T,1)
          If ( size(Op_T,2) /= N_FL ) then
             Write(error_unit,*) 'Hop_mod_init: Error in the number of flavors.'
             CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          Endif

          allocate(ExpOpT_vec(N_FL))

          allocate(Fused(N_FL))
          do nf = 1,N_FL
             call ExpOpT_vec(nf)%init()
             do nc = 1,Ncheck
                call OpT_postprocess(ExpOpT_vec(nf), Op_T(nc, nf))
             enddo
             call Hop_fused_setup(Fused(nf), ExpOpT_vec(nf), Ncheck)
          enddo

        end subroutine Hop_mod_init

!--------------------------------------------------------------------
!> @brief
!> Builds the flat tables of the bonds of one flavour for the multiplications with all bonds in one call.
!> @details
!> A checkerboard hopping is a long list of two-site bonds. One call per bond (RealExpOpT_lmult and the others, each a
!> call of ZDSLSYMM) pays for every bond a type-bound call, an allocation and the copy of the 2 x 2 matrix; and a
!> multiplication from the left runs for every bond through two rows of a matrix that is stored by columns. If every
!> element of the flavour is a RealExpOpT on two sites, Hop_mod_mmthr, _mmthr_m1, _mmthl, _mmthl_m1 and _mmthlc
!> therefore use these tables: the sites and, for mat and invmat, the array WORK exactly as ZDSLSYMM('.', 'U', 2, ...)
!> forms it (the upper triangle, WORK(2,1) = WORK(1,2)), of the bonds that the element routines apply
!> (g*g > Zero), in the order of ExpOpT_vec. The result is bit for bit that of the calls per bond: the same expression
!> for every matrix element, the bonds in the same order (test 84-hop-checkerboard). One limit: a compiler that fuses
!> a*b + c*d into a multiply-add chooses per routine which product it fuses; such a build can differ from the calls per
!> bond in the last bit (docs/adr/0009-correctness-host-bitwise-devices-replay.md, amendment).
!> Hop_mod_Symm uses the tables of mat_1D2 and invmat_1D2 and the blocks (Hop_fused_symm).
!> Every other flavour (an element that is complex, time dependent or not on two sites, or a bond whose two sites are
!> the same) keeps the calls per element.
!> @param[out] tab  the tables; tab%fused = .false. if the flavour keeps the calls per element
!> @param[in]  vec  the elements of the flavour
!> @param[in]  n    number of elements
!--------------------------------------------------------------------
        subroutine Hop_fused_setup(tab, vec, n)
          Implicit none
          Type(Fused_bonds), intent(out) :: tab
          Type(DynamicMatrixArray), intent(in) :: vec
          Integer, intent(in) :: n

          Integer :: nc, pass, nb
          Integer, allocatable :: block_of(:)
          class(ContainerElementBase), pointer :: dummy

          tab%fused = .true.
          tab%nb = 0
          tab%nblk = 0
          do pass = 1, 2          ! 1: all real two-site bonds? how many are applied?  2: fill the tables
             If (pass == 2) then
                allocate(tab%P(2, tab%nb), tab%W(2, 2, tab%nb), tab%Winv(2, 2, tab%nb))
                allocate(tab%Whalf(2, 2, tab%nb), tab%Winvhalf(2, 2, tab%nb))
                tab%nb = 0
             endif
             do nc = 1, n
                dummy => vec%at(nc)
                select type (dummy)
                type is (RealExpOpT)
                   If (dummy%Ndim_hop /= 2) then
                      tab%fused = .false.
                   elseif (dummy%P(1) == dummy%P(2)) then
                      tab%fused = .false.
                   elseif ( dummy%g*dummy%g > dummy%Zero ) then
                      tab%nb = tab%nb + 1
                      If (pass == 2) then
                         tab%P(:, tab%nb) = dummy%P
                         tab%W   (1, 1, tab%nb) = dummy%mat(1, 1)
                         tab%W   (1, 2, tab%nb) = dummy%mat(1, 2)
                         tab%W   (2, 1, tab%nb) = dummy%mat(1, 2)
                         tab%W   (2, 2, tab%nb) = dummy%mat(2, 2)
                         tab%Winv(1, 1, tab%nb) = dummy%invmat(1, 1)
                         tab%Winv(1, 2, tab%nb) = dummy%invmat(1, 2)
                         tab%Winv(2, 1, tab%nb) = dummy%invmat(1, 2)
                         tab%Winv(2, 2, tab%nb) = dummy%invmat(2, 2)
                         tab%Whalf   (1, 1, tab%nb) = dummy%mat_1D2(1, 1)
                         tab%Whalf   (1, 2, tab%nb) = dummy%mat_1D2(1, 2)
                         tab%Whalf   (2, 1, tab%nb) = dummy%mat_1D2(1, 2)
                         tab%Whalf   (2, 2, tab%nb) = dummy%mat_1D2(2, 2)
                         tab%Winvhalf(1, 1, tab%nb) = dummy%invmat_1D2(1, 1)
                         tab%Winvhalf(1, 2, tab%nb) = dummy%invmat_1D2(1, 2)
                         tab%Winvhalf(2, 1, tab%nb) = dummy%invmat_1D2(1, 2)
                         tab%Winvhalf(2, 2, tab%nb) = dummy%invmat_1D2(2, 2)
                      endif
                   endif
                class default
                   tab%fused = .false.
                end select
             enddo
             If (.not. tab%fused) then
                tab%nb = 0
                return
             endif
          enddo

          ! The blocks: a bond opens a new block if one of its sites is already on a bond of the current block.
          allocate(tab%blo(tab%nb), tab%bhi(tab%nb))
          If (tab%nb == 0) return
          allocate(block_of(maxval(tab%P)))
          block_of = 0
          do nb = 1, tab%nb
             If (tab%nblk == 0 .or. block_of(tab%P(1, nb)) == tab%nblk .or. block_of(tab%P(2, nb)) == tab%nblk) then
                tab%nblk = tab%nblk + 1
                tab%blo(tab%nblk) = nb
             endif
             tab%bhi(tab%nblk) = nb
             block_of(tab%P(:, nb)) = tab%nblk
          enddo
          deallocate(block_of)
        end subroutine Hop_fused_setup

!--------------------------------------------------------------------
!> @brief
!> Mat = B Mat for the bonds n0, n0+nstep, ..., n1 of the tables (the first one is applied first), all in one call.
!> @details
!> The columns of Mat are the outer loop: a bond changes only the two elements Mat(P(1,n),I), Mat(P(2,n),I) of column I,
!> so every element sees the same bonds in the same order as with one call of ZDSLSYMM('L', ...) per bond, and the
!> statements are those of its case N = 2. A column stays in the cache while all bonds run over it. Two columns are
!> taken per pass over the bonds (they share the look-up of the sites and of the 2 x 2 matrix: measured a tenth less time
!> than one column per pass); they do not touch each other.
!> @param[inout] Mat  M1 x M2
!> @param[in] nb, P, W  the tables of Hop_fused_setup (W for mat, Winv for invmat)
!--------------------------------------------------------------------
        Subroutine Hop_fused_left(Mat, M1, M2, nb, P, W, n0, n1, nstep)
          Implicit none
          Integer, intent(in) :: M1, M2, nb, n0, n1, nstep
          Complex (Kind=Kind(0.d0)), intent(inout) :: Mat(M1, M2)
          Integer, intent(in) :: P(2, nb)
          Real (Kind=Kind(0.d0)), intent(in) :: W(2, 2, nb)

          Complex (Kind=Kind(0.d0)) :: Z(4)
          Integer :: I, n, P1, P2

          Do I = 1, M2 - 1, 2
             Do n = n0, n1, nstep
                P1 = P(1,n)
                P2 = P(2,n)
                Z(1) = Mat(P1, I)
                Z(2) = Mat(P2, I)
                Z(3) = Mat(P1, I+1)
                Z(4) = Mat(P2, I+1)
                Mat(P1, I)   = W(1,1,n)*Z(1) + W(1,2,n)*Z(2)
                Mat(P2, I)   = W(2,1,n)*Z(1) + W(2,2,n)*Z(2)
                Mat(P1, I+1) = W(1,1,n)*Z(3) + W(1,2,n)*Z(4)
                Mat(P2, I+1) = W(2,1,n)*Z(3) + W(2,2,n)*Z(4)
             Enddo
          Enddo
          If (Mod(M2, 2) == 1) then       ! the last column of an odd number
             Do n = n0, n1, nstep
                Z(1) = Mat(P(1,n), M2)
                Z(2) = Mat(P(2,n), M2)
                Mat(P(1,n), M2) = W(1,1,n)*Z(1) + W(1,2,n)*Z(2)
                Mat(P(2,n), M2) = W(2,1,n)*Z(1) + W(2,2,n)*Z(2)
             Enddo
          endif
        end Subroutine Hop_fused_left

!--------------------------------------------------------------------
!> @brief
!> Mat = Mat B for the bonds n0, n0+nstep, ..., n1 of the tables (the first one is applied first), all in one call.
!> @details
!> Bond after bond the two columns of its sites, with the statements of the case N = 2 of ZDSLSYMM('R', ...).
!> @param[inout] Mat  M1 x M2
!> @param[in] nb, P, W  the tables of Hop_fused_setup (W for mat, Winv for invmat)
!--------------------------------------------------------------------
        Subroutine Hop_fused_right(Mat, M1, M2, nb, P, W, n0, n1, nstep)
          Implicit none
          Integer, intent(in) :: M1, M2, nb, n0, n1, nstep
          Complex (Kind=Kind(0.d0)), intent(inout) :: Mat(M1, M2)
          Integer, intent(in) :: P(2, nb)
          Real (Kind=Kind(0.d0)), intent(in) :: W(2, 2, nb)

          Complex (Kind=Kind(0.d0)) :: Z(2)
          Integer :: I, n

          Do n = n0, n1, nstep
             Do I = 1, M1
                Z(1) = Mat(I, P(1,n))
                Z(2) = Mat(I, P(2,n))
                Mat(I, P(1,n)) = W(1,1,n)*Z(1) + W(2,1,n)*Z(2)
                Mat(I, P(2,n)) = W(1,2,n)*Z(1) + W(2,2,n)*Z(2)
             Enddo
          Enddo
        end Subroutine Hop_fused_right

!--------------------------------------------------------------------
!> @brief
!> Mat = B_1 ... B_nb Mat C_nb ... C_1: for the bonds nb, ..., 1 the half step from the left (WL), then the inverse half step
!> from the right (WR), as Hop_mod_Symm does with one call of adjointaction per bond; all bonds in one call.
!> @details
!> The left and the right multiplication alternate per bond, and they do not commute bit for bit, so the bonds cannot be
!> taken column by column as in Hop_fused_left. But the bonds of a block share no site (Hop_fused_setup; for a
!> checkerboard a block is a family). Within a block the right multiplication of bond m changes only the two columns of its
!> sites, and no other right multiplication of the block touches them. The left multiplications act on every column by
!> itself. So within a block every column sees the same steps in the same order if it is taken alone: the two columns of
!> bond m get the left multiplications of the bonds hi..m of the block, then the right multiplication of bond m (the
!> statements of ZDSLSYMM('R', ...), N = 2), then the left multiplications of the bonds m-1..lo; a column that is on no bond
!> of the block gets the left multiplications hi..lo. The statements of the left multiplication are those of
!> ZDSLSYMM('L', ...), N = 2. Bit for bit the result of the calls per bond (test 84-hop-checkerboard), with the columns
!> in the cache while the bonds run over them.
!> @param[inout] Mat  M1 x M2
!> @param[in] nb, P  the bonds (Hop_fused_setup);  WL, WR  the tables of mat_1D2 and invmat_1D2
!> @param[in] nblk, blo, bhi  the blocks
!--------------------------------------------------------------------
        Subroutine Hop_fused_symm(Mat, M1, M2, nb, P, WL, WR, nblk, blo, bhi)
          Implicit none
          Integer, intent(in) :: M1, M2, nb, nblk
          Complex (Kind=Kind(0.d0)), intent(inout) :: Mat(M1, M2)
          Integer, intent(in) :: P(2, nb), blo(nblk), bhi(nblk)
          Real (Kind=Kind(0.d0)), intent(in) :: WL(2, 2, nb), WR(2, 2, nb)

          Complex (Kind=Kind(0.d0)) :: Z(4)
          Integer :: I, n, m, k, lo, hi, C1, C2, P1, P2, pass, k0, k1
          Integer :: block_of(M2)     ! the block that last had a bond on this column

          block_of = 0
          Do n = nblk, 1, -1
             lo = blo(n)
             hi = bhi(n)
             Do m = hi, lo, -1
                C1 = P(1,m)
                C2 = P(2,m)
                block_of(C1) = n
                block_of(C2) = n
                Do pass = 1, 2
                   If (pass == 1) then       ! the left multiplications before the right multiplication of bond m
                      k0 = hi
                      k1 = m
                   else                      ! and those after it
                      k0 = m - 1
                      k1 = lo
                   endif
                   Do k = k0, k1, -1
                      P1 = P(1,k)
                      P2 = P(2,k)
                      Z(1) = Mat(P1, C1)
                      Z(2) = Mat(P2, C1)
                      Z(3) = Mat(P1, C2)
                      Z(4) = Mat(P2, C2)
                      Mat(P1, C1) = WL(1,1,k)*Z(1) + WL(1,2,k)*Z(2)
                      Mat(P2, C1) = WL(2,1,k)*Z(1) + WL(2,2,k)*Z(2)
                      Mat(P1, C2) = WL(1,1,k)*Z(3) + WL(1,2,k)*Z(4)
                      Mat(P2, C2) = WL(2,1,k)*Z(3) + WL(2,2,k)*Z(4)
                   Enddo
                   If (pass == 1) then
                      Do I = 1, M1
                         Z(1) = Mat(I, C1)
                         Z(2) = Mat(I, C2)
                         Mat(I, C1) = WR(1,1,m)*Z(1) + WR(2,1,m)*Z(2)
                         Mat(I, C2) = WR(1,2,m)*Z(1) + WR(2,2,m)*Z(2)
                      Enddo
                   endif
                Enddo
             Enddo
             Do I = 1, M2                    ! the columns that are on no bond of the block
                If (block_of(I) == n) cycle
                Do k = hi, lo, -1
                   Z(1) = Mat(P(1,k), I)
                   Z(2) = Mat(P(2,k), I)
                   Mat(P(1,k), I) = WL(1,1,k)*Z(1) + WL(1,2,k)*Z(2)
                   Mat(P(2,k), I) = WL(2,1,k)*Z(1) + WL(2,2,k)*Z(2)
                Enddo
             Enddo
          Enddo
        end Subroutine Hop_fused_symm

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthr(In,nf, t)


          ! InOut:  In = e^{ -dtau T }.IN
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer, intent(IN) :: nf, t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          If (Fused(nf)%fused) then
             Call Hop_fused_left(In, size(In,1), size(In,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%W, Fused(nf)%nb, 1, -1)
             return
          endif
          do nc =  Ncheck,1,-1
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmult(In, t)
          Enddo
        end Subroutine Hop_mod_mmthr

        Subroutine Hop_mod_mmthr_m1(In,nf,t)


          ! InOut:  In = e^{  dtau T }.IN
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          If (Fused(nf)%fused) then
             Call Hop_fused_left(In, size(In,1), size(In,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%Winv, 1, Fused(nf)%nb, 1)
             return
          endif
          do nc =  1,Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmultinv(In, t)
          Enddo

        end Subroutine Hop_mod_mmthr_m1

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthl (In,nf,t)


          ! InOut:  In = IN * e^{ -dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          If (Fused(nf)%fused) then
             Call Hop_fused_right(In, size(In,1), size(In,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%W, 1, Fused(nf)%nb, 1)
             return
          endif
          do nc = 1, Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%rmult(In, t)
          Enddo

        end Subroutine Hop_mod_mmthl

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthlc (In,nf,t)


          ! InOut:  In = IN * e^{ -dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          If (Fused(nf)%fused) then
             Call Hop_fused_left(In, size(In,1), size(In,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%W, 1, Fused(nf)%nb, 1)
             return
          endif
          do nc =  1, Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmult(In, t)
          Enddo

        end Subroutine Hop_mod_mmthlc

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthl_m1 (In, nf,t)


          ! InOut:  In = IN * e^{ dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          If (Fused(nf)%fused) then
             Call Hop_fused_right(In, size(In,1), size(In,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%Winv, Fused(nf)%nb, 1, -1)
             return
          endif
          do nc =  Ncheck,1,-1
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%rmultinv(In, t)
          Enddo

        end Subroutine Hop_mod_mmthl_m1

!--------------------------------------------------------------------
!> @brief
!> Host variant of the slot propagate_slice (slot_propagate_mod): G(:,:,nf,w) of every walker w and computed flavour nf
!> through the hopping of slice t: B_T(t) G B_T(t)^-1 (dir = +1, Hop_mod_mmthr, Hop_mod_mmthl_m1) or B_T(t)^-1 G B_T(t)
!> (dir = -1, Hop_mod_mmthl, Hop_mod_mmthr_m1). The reference of every other variant.
!--------------------------------------------------------------------
        Subroutine Propagate_slice_host(G, n, nfl, nw, t, dir)
          Implicit none
          Integer, intent(in) :: n, nfl, nw, t, dir
          Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
          Integer :: iw, nf_eff, nf

          Do iw = 1, nw
             Do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                If (dir > 0) then
                   Call Hop_mod_mmthr   (G(:,:,nf,iw), nf, t)
                   Call Hop_mod_mmthl_m1(G(:,:,nf,iw), nf, t)
                else
                   Call Hop_mod_mmthl   (G(:,:,nf,iw), nf, t)
                   Call Hop_mod_mmthr_m1(G(:,:,nf,iw), nf, t)
                endif
             Enddo
          Enddo
        end Subroutine Propagate_slice_host

!> @brief Example variant of the experiment protocol (docs/ai/EXPERIMENT_PROTOCOL.md): does what the host variant does
!> (it calls it), so it is bitwise equal to it. Experimental, host data only.
        Subroutine Propagate_slice_noop(G, n, nfl, nw, t, dir)
          Implicit none
          Integer, intent(in) :: n, nfl, nw, t, dir
          Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
          Call Propagate_slice_host(G, n, nfl, nw, t, dir)
        end Subroutine Propagate_slice_noop

!> @brief Offers the host variant of propagate_slice and the experimental example variant noop (called by Setup_accel;
!> tests without Setup_accel call it and Propagate_slice_pick('host')). The host variant takes a walker group (it loops
!> over nw); noop is offered as a variant for one walker per call, so a run with it keeps the loop over the walkers.
        Subroutine Hop_declare_settings()
          Call Propagate_slice_add('host', Propagate_slice_host, ACCEL_STABLE, .false., takes_group=.true.)
          Call Propagate_slice_add('noop', Propagate_slice_noop, ACCEL_EXPERIMENTAL, .false.)
        end Subroutine Hop_declare_settings

!!$        Subroutine  Hop_mod_test
!!$
!!$          Implicit none
!!$
!!$          Complex (Kind=Kind(0.d0)) ::  IN(Ndim,Ndim),Out(Ndim,Ndim)
!!$          Complex (Kind=Kind(0.d0)) ::  Test(Ndim,Ndim)
!!$
!!$          Integer :: I,J
!!$
!!$          DO I = 1,Ndim
!!$             DO J = 1,Ndim
!!$                IN(J,I) = cmplx(Ranf(),Ranf())
!!$             ENDDO
!!$          ENDDO
!!$
!!$          !Write(6,*) IN
!!$        end Subroutine Hop_mod_test

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Out = exp(-Delta tau /2 T) In exp( Delta tau /2 T)
!>
!
!--------------------------------------------------------------------
        Subroutine Hop_mod_Symm(Out,In,t1,t2)

          Implicit none
          COMPLEX (Kind=Kind(0.d0)), Dimension(:,:,:), Intent(Out):: Out
          COMPLEX (Kind=Kind(0.d0)), Dimension(:,:,:), Intent(IN):: In
          integer, intent(in) :: t1
          integer, optional, intent(in) :: t2

          Integer :: nf, nc, nf_eff
          class(ContainerElementBase), pointer :: dummy

          Out = In
          Do nf_eff = 1, N_FL_eff !size(In,3)
             nf=Calc_Fl_map(nf_eff)
             If (Fused(nf)%fused) then
                Call Hop_fused_symm(Out(:, :, nf), size(Out,1), size(Out,2), Fused(nf)%nb, Fused(nf)%P, Fused(nf)%Whalf, &
                     &              Fused(nf)%Winvhalf, Fused(nf)%nblk, Fused(nf)%blo, Fused(nf)%bhi)
                cycle
             endif
             do nc =  Ncheck,1,-1
                dummy => ExpOpT_vec(nf)%at(nc)
                call dummy%adjointaction(Out(:, :, nf), t1,t2)
             enddo
          enddo

        End Subroutine Hop_mod_Symm
!--------------------------------------------------------------------
!> Device mirror (P2.4 step 1b): read-only accessors used by gpu_state_mod (no caller without a device path).
!> Hop_mod_gpu_ncheck: number of hopping elements per flavour (size(Op_T,1)).
!--------------------------------------------------------------------
        Integer function Hop_mod_gpu_ncheck()
          Implicit none
          Hop_mod_gpu_ncheck = Ncheck
        end function Hop_mod_gpu_ncheck

!--------------------------------------------------------------------
!> Returns the element nc of flavour nf exactly as stored in ExpOpT_vec.
!> ekind = 1 real, 2 complex, 3 not supported (time dependent or unknown type).
!> active = the routines of this module apply the element (g*g > Zero), otherwise they skip it.
!> P(1:nh) projector; rmat or cmat (nh,nh,4) = mat, invmat, mat_1D2, invmat_1D2 (the one matching ekind is allocated).
!--------------------------------------------------------------------
        subroutine Hop_mod_gpu_element(nf, nc, ekind, nh, active, P, rmat, cmat)
          Implicit none
          Integer, intent(in)  :: nf, nc
          Integer, intent(out) :: ekind, nh
          Logical, intent(out) :: active
          Integer, allocatable, intent(out) :: P(:)
          Real    (Kind=Kind(0.d0)), allocatable, intent(out) :: rmat(:,:,:)
          Complex (Kind=Kind(0.d0)), allocatable, intent(out) :: cmat(:,:,:)

          class(ContainerElementBase), pointer :: dummy

          ekind = 3; nh = 0; active = .false.
          dummy => ExpOpT_vec(nf)%at(nc)
          select type (dummy)
          type is (RealExpOpT)
             ekind = 1
             nh = dummy%Ndim_hop
             active = ( dummy%g*dummy%g > dummy%Zero )
             allocate(P(nh), rmat(nh,nh,4))
             P = dummy%P
             rmat(:,:,1) = dummy%mat
             rmat(:,:,2) = dummy%invmat
             rmat(:,:,3) = dummy%mat_1D2
             rmat(:,:,4) = dummy%invmat_1D2
          type is (CmplxExpOpT)
             ekind = 2
             nh = dummy%Ndim_hop
             active = ( dble(dummy%g*conjg(dummy%g)) > dummy%Zero )
             allocate(P(nh), cmat(nh,nh,4))
             P = dummy%P
             cmat(:,:,1) = dummy%mat
             cmat(:,:,2) = dummy%invmat
             cmat(:,:,3) = dummy%mat_1D2
             cmat(:,:,4) = dummy%invmat_1D2
          class default
             ekind = 3
          end select
        end subroutine Hop_mod_gpu_element

!--------------------------------------------------------------------
!> Time-dependent hopping element (OpT_time_dependent) nc of flavour nf, as stored in ExpOpT_vec.
!> is_td = .false. for every other element type (all other outputs are then unallocated / 0).
!> T = U diag(E) U^dagger on the sites P(1:nh); gt(1:Ltrot) = g_t; symm_el = the element's Symm flag (set at init from Symm).
!> The host routines apply  exp(g E) in the U basis, i.e. the matrix A(g) = U exp(g E) U^dagger, with
!>   lmult / rmult      g = g_t(t)  (symm: 0.5*(g_t(t) + g_t(t-1)), t-1 = Ltrot for t = 1)
!>   lmultinv / rmultinv: A(-g);   adjointaction: A(g_t(t)/2) from the left, A(-g_t(t')/2) from the right.
!--------------------------------------------------------------------
        subroutine Hop_mod_gpu_td_element(nf, nc, is_td, nh, symm_el, zero, P, U, E, gt)
          Implicit none
          Integer, intent(in)  :: nf, nc
          Logical, intent(out) :: is_td, symm_el
          Integer, intent(out) :: nh
          Real    (Kind=Kind(0.d0)), intent(out) :: zero
          Integer, allocatable, intent(out) :: P(:)
          Complex (Kind=Kind(0.d0)), allocatable, intent(out) :: U(:,:), gt(:)
          Real    (Kind=Kind(0.d0)), allocatable, intent(out) :: E(:)

          class(ContainerElementBase), pointer :: dummy

          is_td = .false.; nh = 0; symm_el = .false.; zero = 0.d0
          dummy => ExpOpT_vec(nf)%at(nc)
          select type (dummy)
          type is (OpT_time_dependent)
             is_td = .true.
             nh = dummy%Ndim_hop
             symm_el = dummy%symm
             zero = dummy%Zero
             P = dummy%P
             U = dummy%U
             E = dummy%E
             gt = dummy%g_t
          class default
             continue
          end select
        end subroutine Hop_mod_gpu_td_element
      end Module Hop_mod
