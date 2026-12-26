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
!> The hopping of a time slice as a short list of passes over whole matrices.
!> @details
!> The factors F(1) ... F(nh) of a slice (one dense Op_T, the bonds of a checkerboard, ...) are cut into units. Neighbouring factors
!> join a unit as long as the sites that they connect stay in blocks of at most QMERGE sites. A unit is one pass: every block of
!> sites times its own matrix. A block of a dense factor may be large; then the plan looks for a permutation of its sites that
!> commutes with the hopping and moves every site around in cycles of one length (a translation, found from the matrix alone). In the
!> modes of the cycles the matrix falls into small blocks, and the unit becomes three passes: modes, blocks, modes back. The cheapest
!> of the forms is taken. The new blocks are compared with the full matrix, so a wrong guess costs speed and never a digit.
!> A pass whose blocks all have one of the lengths 4, 8, ..., 48 works in place with a kernel of its own for every length
!> (Ker_blocks), any other pass reads one array and writes another (Ker_lines). Matrices without imaginary part are stored and
!> multiplied as real ones.
#ifdef ALF_GPU
Module dev_hop_mod
  Use iso_fortran_env, only: int64
  Use linalg_mod, only: la_zgemm_grid, la_grid_min
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Implicit none
  Private
  Public :: hop_plan_t, Hop_plan_begin, Hop_plan_flavour, Hop_plan_end, Hop_plan_text, Ker_lines, Ker_blocks, Hop_by_products, HOP, HOP_INV, HOP_HALF, HOP_HALF_INV, HOP_ADJ

  Integer, parameter :: dp = kind(0.d0)
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)
  Integer, parameter :: HOP = 1, HOP_INV = 2, HOP_HALF = 3, HOP_HALF_INV = 4, HOP_ADJ = 5, KINDS = 5   !< ADJ: factors in reverse order
  Integer, parameter :: QMERGE = 48                  !< largest block made by joining factors
  Integer, parameter :: TRIES = 40                   !< images of the first site that the search for a cycle tries
  Real (dp), parameter :: TOL = 1.d-13               !< relative size of what may be left outside of the blocks
#include "omp_capabilities.inc"

  !> one pass: tiles t1+1 ... t1+nt; its matrices start at the offset of the block + (kind-1)*sk + (slice-1)*st
  Type :: pass_t
     Integer :: t1 = 0, nt = 0, sk = 0, st = 0, q = 0
     Integer :: b1 = 0, nb = 0, line = 0             !< blocks b1+1 ... b1+nb; line: their common length for Ker_blocks, 0: none
     Logical :: one = .false.                        !< with line > 0: all blocks share one matrix
     Integer :: sites = 0, vz = 0                     !< with line > 0: AS_RUNS, AS_STEPS or 0; offset of a complex copy of the matrices (AS_*)
     Integer :: tr = 0                               !< with line > 0: offset of the transposed matrices, for the products from the right
     Logical :: is_real = .false.
     Logical, allocatable :: idle(:,:)               !< (kind,slice), one element if all are the same: the matrices are 1, nothing to do
  End Type pass_t

  Type :: hop_plan_t
     Integer :: n = 0, lt = 0
     Type (pass_t), allocatable :: pass(:)
     Integer, allocatable :: npass(:), units(:), unit1(:,:)     !< (fe) passes before flavour fe, units; (u,fe) first pass of a unit
     Integer, allocatable :: tile(:,:)                          !< (3,:) block, rows before, rows (at most 4)
     Integer, allocatable :: blk(:,:)                           !< (3,:) sites of the block, offset in site, offset of the matrix
     Integer, allocatable :: site(:)
     Real (dp), allocatable :: rm(:)
     Complex (dp), allocatable :: cm(:)
     Integer :: nps = 0, ntile = 0, nblk = 0, nsite = 0, nrm = 0, ncm = 0
  End Type hop_plan_t

  Integer, parameter :: B = 4                          !< lines and rows of a tile of Ker_lines
  Integer, parameter :: AS_RUNS = 1, AS_STEPS = 2       !< block c has the sites (c-1)q+1 ... cq, or c, c+nb, c+2nb, ...
  Integer, parameter :: LONGEST = 48                   !< longest line of Ker_blocks
Contains

  Subroutine Hop_plan_begin(p, n, nfe, nhop, lt)
    Type (hop_plan_t), intent(inout) :: p
    Integer, intent(in) :: n, nfe, nhop, lt
    p%n = n
    p%lt = lt
    p%nps = 0
    p%ntile = 0
    p%nblk = 0
    p%nsite = 0
    p%nrm = 0
    p%ncm = 0
    Allocate (p%pass(3*max(nhop,1)*nfe), p%npass(nfe+1), p%units(nfe), p%unit1(nhop+1,nfe), p%tile(3,n), p%blk(3,n), p%site(n), p%rm(n), p%cm(n))
    p%npass = 0
    p%units = 0
  End Subroutine Hop_plan_begin

  !> The units of flavour fe. np(k), ps(k): order and offset in sites of factor k, ms(k): offset of its matrices for the kinds 1..4,
  !> step(k): distance of two slices (0: one matrix for all slices).
  Subroutine Hop_plan_flavour(p, fe, nhop, np, ps, sites, ms, step, hmat)
    Type (hop_plan_t), intent(inout) :: p
    Integer, intent(in) :: fe, nhop, np(nhop), ps(nhop), sites(*), ms(nhop), step(nhop)
    Complex (dp), intent(in) :: hmat(*)
    Integer :: root(p%n), try(p%n), size_(p%n), k, k0, a, i, u
    Logical :: fits
    p%npass(fe) = p%nps
    k0 = 1
    u = 0
    root = [(i, i = 1, p%n)]
    Do k = 1, nhop
       try = root
       Do a = 2, np(k)
          Call join(try, sites(ps(k)+1), sites(ps(k)+a))
       Enddo
       size_ = 0
       Do i = 1, p%n
          size_(top(try, i)) = size_(top(try, i))+1
       Enddo
       fits = k == k0 .or. maxval(size_) <= QMERGE
       If (.not. fits) then
          Call close_unit(k0, k-1)
          k0 = k
          root = [(i, i = 1, p%n)]
          try = root
          Do a = 2, np(k)
             Call join(try, sites(ps(k)+1), sites(ps(k)+a))
          Enddo
       Endif
       root = try
    Enddo
    If (nhop > 0) Call close_unit(k0, nhop)
    p%units(fe) = u
    p%unit1(u+1,fe) = p%nps+1
    p%npass(fe+1) = p%nps
  Contains
    Subroutine close_unit(k1, k2)
      Integer, intent(in) :: k1, k2
      u = u+1
      p%unit1(u,fe) = p%nps+1
      Call make_unit(p, k1, k2, root, nhop, np, ps, sites, ms, step, hmat)
    End Subroutine close_unit
  End Subroutine Hop_plan_flavour

  Integer Function top(root, i)
    Integer, intent(in) :: root(:), i
    top = i
    Do while (root(top) /= top)
       top = root(top)
    Enddo
  End Function top

  Subroutine join(root, i, j)
    Integer, intent(inout) :: root(:)
    Integer, intent(in) :: i, j
    Integer :: a, b
    a = top(root, i)
    b = top(root, j)
    root(max(a,b)) = min(a,b)
  End Subroutine join

  !> Tables to their final size.
  Subroutine Hop_plan_end(p)
    Type (hop_plan_t), intent(inout) :: p
    ! the shorter copies by hand: nvfortran 26.11 loses the data in a = a(:,:n) with a new size
    Integer, allocatable :: i2(:,:), i1(:)
    Real (dp), allocatable :: r1(:)
    Complex (dp), allocatable :: c1(:)
    Allocate (i2(3,max(p%ntile,1)))
    i2 = p%tile(:,:size(i2,2))
    Call move_alloc(i2, p%tile)
    Allocate (i2(3,max(p%nblk,1)))
    i2 = p%blk(:,:size(i2,2))
    Call move_alloc(i2, p%blk)
    Allocate (i1(max(p%nsite,1)))
    i1 = p%site(:size(i1))
    Call move_alloc(i1, p%site)
    Allocate (r1(max(p%nrm,1)))
    r1 = p%rm(:size(r1))
    Call move_alloc(r1, p%rm)
    Allocate (c1(max(p%ncm,1)))
    c1 = p%cm(:size(c1))
    Call move_alloc(c1, p%cm)
  End Subroutine Hop_plan_end

  !> Passes of flavour 1 for the info file: largest block of every pass, r = real, * = by the batched product of the backend.
  Function Hop_plan_text(p) result(s)
    Type (hop_plan_t), intent(in) :: p
    Character (len=:), allocatable :: s
    Character (len=16) :: x
    Integer :: i
    s = ''
    Do i = 1, min(p%npass(2), 12)
       Write (x,'(I0)') p%pass(i)%q
       s = s//' '//trim(x)//merge('r', 'c', p%pass(i)%is_real)//trim(merge('*', ' ', p%pass(i)%sites > 0))
    Enddo
    If (p%npass(2) > 12) s = s//' ...'
  End Function Hop_plan_text

  ! ---- one unit -------------------------------------------------------------------------------------------------------------------
  Subroutine make_unit(p, k1, k2, root, nhop, np, ps, sites, ms, step, hmat)
    Type (hop_plan_t), intent(inout) :: p
    Integer, intent(in) :: k1, k2, nhop, np(nhop), ps(nhop), sites(*), ms(nhop), step(nhop)
    Integer, intent(inout) :: root(:)
    Complex (dp), intent(in) :: hmat(*)
    Integer :: n, i, a, b, c, kd, t, nt, nb, q, l, sz, od
    Integer :: num(p%n), place(p%n), list(p%n), first(p%n+1), nsub
    Integer, allocatable :: cyc(:), len_(:), msite(:), sub1(:)
    Complex (dp), allocatable :: M(:,:), F(:,:), D(:,:,:)
    Logical :: split, real_modes
    n = p%n
    ! blocks in the order of their first site
    nb = 0
    num = 0
    Do i = 1, n
       a = top(root, i)
       If (num(a) == 0) then
          nb = nb+1
          num(a) = nb
       Endif
    Enddo
    first = 0
    Do i = 1, n
       first(num(top(root, i))+1) = first(num(top(root, i))+1)+1
    Enddo
    Do b = 1, nb
       first(b+1) = first(b+1)+first(b)
    Enddo
    place = 0
    Do i = 1, n
       b = num(top(root, i))
       place(b) = place(b)+1
       list(first(b)+place(b)) = i
    Enddo
    Do b = 1, nb
       Do a = 1, first(b+1)-first(b)
          place(list(first(b)+a)) = a
       Enddo
    Enddo
    nt = merge(p%lt, 1, any(step(k1:k2) > 0))
    ! the cycles of the large blocks
    Allocate (len_(nb), cyc(n))
    len_ = 1
    split = .false.
    real_modes = .true.
    Do b = 1, nb
       q = first(b+1)-first(b)
       cyc(first(b)+1:first(b+1)) = [(a, a = 1, q)]
       If (q <= QMERGE .or. k1 /= k2) cycle
       Allocate (M(q,q))
       Call block_matrix(b, HOP, 1, M)
       Call find_cycles(q, M, cyc(first(b)+1:first(b+1)), len_(b))
       Deallocate (M)
       If (len_(b) > 1) split = .true.
    Enddo
    If (split) then
       Call test_modes(real_modes)
       If (.not. split) len_ = 1
    Endif
    ! sub-blocks of the middle pass: block b in modes has len_(b) blocks of size q/len_(b)
    nsub = sum(len_)
    Allocate (sub1(nsub+1), msite(n))
    sub1(1) = 0
    c = 0
    Do b = 1, nb
       q = (first(b+1)-first(b))/len_(b)
       Do l = 1, len_(b)
          c = c+1
          sub1(c+1) = sub1(c)+q
          Do a = 1, q                                  ! orbit a, mode l: place (a-1)*len+l of the cycle list
             msite(sub1(c)+a) = list(first(b)+cyc(first(b)+(a-1)*len_(b)+l))
          Enddo
       Enddo
    Enddo
    If (split) Call modes_pass(.false.)
    sz = 0
    Do c = 1, nsub
       sz = sz+(sub1(c+1)-sub1(c))**2
    Enddo
    Allocate (D(sz,KINDS,nt))
    D = zero
    Do t = 1, nt
       Do kd = 1, KINDS
          c = 0
          od = 0
          Do b = 1, nb
             q = first(b+1)-first(b)
             Allocate (M(q,q))
             Call block_matrix(b, kd, t, M)
             If (len_(b) > 1) Call to_modes(q, len_(b), cyc(first(b)+1:first(b+1)), real_modes, M)
             i = q/len_(b)
             Do l = 1, len_(b)
                Do a = 1, i
                   D(od+1+(a-1)*i:od+a*i,kd,t) = M((l-1)*i+1:l*i,(l-1)*i+a)
                Enddo
                od = od+i*i
             Enddo
             Deallocate (M)
          Enddo
       Enddo
    Enddo
    Call add_pass(p, nsub, sub1, msite, sz, KINDS, nt, D)
    If (split) Call modes_pass(.true.)

  Contains

    !> The matrix of block b: the product of the factors k1 ... k2 on its sites.
    Subroutine block_matrix(b, kd, t, M)
      Integer, intent(in) :: b, kd, t
      Complex (dp), intent(out) :: M(:,:)
      Complex (dp), allocatable :: H(:,:), Y(:,:)
      Integer, allocatable :: at(:)
      Integer :: i, k, m0, o
      M = zero
      Do i = 1, size(M,1)
         M(i,i) = one
      Enddo
      Do k = k1, k2
         If (np(k) == 0) cycle                              ! an inactive factor has no site
         If (num(top(root, sites(ps(k)+1))) /= b) cycle
         m0 = np(k)
         o = ms(k)+(merge(HOP, kd, kd == HOP_ADJ)-1)*m0*m0+merge((t-1)*step(k), 0, step(k) > 0)
         H = reshape(hmat(o+1:o+m0*m0), [m0,m0])
         at = place(sites(ps(k)+1:ps(k)+m0))
         If (kd == HOP .or. kd == HOP_HALF) then
            Y = matmul(M(:,at), H)
            M(:,at) = Y
         else
            Y = matmul(H, M(at,:))
            M(at,:) = Y
         Endif
      Enddo
    End Subroutine block_matrix

    !> Do the modes give blocks? First real modes, then complex ones; split = .false. if neither does.
    Subroutine test_modes(real_ok)
      Logical, intent(out) :: real_ok
      Integer :: b, q, i, l, trial
      Real (dp) :: rest, big
      Do trial = 1, 2
         real_ok = trial == 1
         rest = 0.d0
         big = 0.d0
         Do b = 1, nb
            If (len_(b) == 1) cycle
            q = first(b+1)-first(b)
            Allocate (M(q,q))
            Do l = HOP, HOP_INV
               Call block_matrix(b, l, 1, M)
               Call to_modes(q, len_(b), cyc(first(b)+1:first(b+1)), real_ok, M)
               big = max(big, maxval(abs(M)))
               Do i = 1, len_(b)
                  M((i-1)*(q/len_(b))+1:i*(q/len_(b)),(i-1)*(q/len_(b))+1:i*(q/len_(b))) = zero
               Enddo
               rest = max(rest, maxval(abs(M)))
            Enddo
            Deallocate (M)
         Enddo
         If (rest <= TOL*big) Return
      Enddo
      split = .false.
      real_ok = .true.
    End Subroutine test_modes

    !> The passes W (modes to sites) and W^H (back = .true.) around the blocks: unit = W D W^H for every kind.
    Subroutine modes_pass(back)
      Logical, intent(in) :: back
      Integer :: b, c, a, l, nc, z
      Integer, allocatable :: c1(:), s(:)
      Complex (dp), allocatable :: E(:,:,:)
      nc = 0
      z = 0
      Do b = 1, nb
         nc = nc+(first(b+1)-first(b))/len_(b)
         z = z+(first(b+1)-first(b))*len_(b)
      Enddo
      Allocate (c1(nc+1), s(n), E(z,1,1))
      c1(1) = 0
      c = 0
      z = 0
      Do b = 1, nb
         l = len_(b)
         F = modes(l, real_modes)
         If (back) F = conjg(transpose(F))
         Do a = 1, (first(b+1)-first(b))/l
            c = c+1
            c1(c+1) = c1(c)+l
            s(c1(c)+1:c1(c+1)) = list(first(b)+cyc(first(b)+(a-1)*l+1:first(b)+a*l))
            E(z+1:z+l*l,1,1) = reshape(F, [l*l])
            z = z+l*l
         Enddo
      Enddo
      Call add_pass(p, nc, c1, s, z, 1, 1, E)
    End Subroutine modes_pass
  End Subroutine make_unit

  !> F(s,k): mode k at step s of a cycle of length l.
  Function modes(l, real_modes) result(F)
    Integer, intent(in) :: l
    Logical, intent(in) :: real_modes
    Complex (dp) :: F(l,l)
    Real (dp), parameter :: twopi = 6.283185307179586476925286766559d0
    Real (dp) :: x
    Integer :: s, k
    Do k = 1, l
       Do s = 1, l
          If (.not. real_modes) then
             x = twopi*real(modulo((k-1)*(s-1), l),dp)/real(l,dp)
             F(s,k) = cmplx(cos(x), sin(x), dp)/sqrt(real(l,dp))
          elseif (k == 1) then
             F(s,k) = 1.d0/sqrt(real(l,dp))
          elseif (k == l .and. modulo(l,2) == 0) then
             F(s,k) = (1.d0-2.d0*modulo(s-1,2))/sqrt(real(l,dp))
          else
             x = twopi*real(modulo((k/2)*(s-1), l),dp)/real(l,dp)
             F(s,k) = merge(cos(x), sin(x), modulo(k,2) == 0)*sqrt(2.d0/real(l,dp))
          Endif
       Enddo
    Enddo
  End Function modes

  !> M in the modes of the cycles: rows and columns ordered by mode, then by cycle.
  Subroutine to_modes(q, l, cyc, real_modes, M)
    Integer, intent(in) :: q, l, cyc(q)
    Logical, intent(in) :: real_modes
    Complex (dp), intent(inout) :: M(q,q)
    Complex (dp) :: F(l,l), X(q,q), Y(q,l)
    Integer :: a, b, k
    F = modes(l, real_modes)
    b = q/l
    Do a = 1, b
       Y = matmul(M(:,cyc((a-1)*l+1:a*l)), F)
       Do k = 1, l
          X(:,(k-1)*b+a) = Y(:,k)
       Enddo
    Enddo
    F = conjg(transpose(F))
    Do a = 1, b
       M((a-1)*l+1:a*l,:) = matmul(F, X(cyc((a-1)*l+1:a*l),:))
    Enddo
    X = M
    Do a = 1, b
       Do k = 1, l
          M((k-1)*b+a,:) = X((a-1)*l+k,:)
       Enddo
    Enddo
  End Subroutine to_modes

  !> One more pass: blocks c with the sites s(c1(c)+1:c1(c+1)) and matrices E(:,kind,slice) one behind the other.
  Subroutine add_pass(p, nc, c1, s_, sz, nk, nt, E_)
    Type (hop_plan_t), intent(inout) :: p
    Integer, intent(in) :: nc, c1(nc+1), s_(p%n), sz, nk, nt
    Complex (dp), intent(in) :: E_(sz,nk,nt)
    Complex (dp), allocatable :: E(:,:,:)
    Integer :: s(p%n)
    Type (pass_t) :: x
    Complex (dp), allocatable :: ET(:,:,:)
    Integer :: c, r, q, z, ne, k, t, st, n1, lm
    q = c1(2)-c1(1)
    If (all(c1(2:nc+1)-c1(1:nc) == q) .and. mod(q,4) == 0 .and. q <= LONGEST) x%line = q
    s = s_
    E = E_
    If (x%line > 0) Call order_sites(p%n, q, nc, s, sz, nk*nt, E, x%sites)
    ! blocks with the same matrix share it: st = distance of the matrices of two blocks, n1 = how many are stored
    st = q*q
    n1 = nc
    If (x%line > 0) then
       x%one = .true.
       Do c = 1, nc-1
          If (any(E(c*q*q+1:(c+1)*q*q,:,:) /= E(:q*q,:,:))) x%one = .false.
       Enddo
       If (x%one) st = 0
       If (x%one) n1 = 1
       If (.not. x%one) x%sites = 0                    ! the products of different matrices would write interleaved members, which a library need not allow
    Endif
    lm = merge(n1*q*q, sz, x%line > 0)
    ne = lm*nk*nt
    x%is_real = maxval(abs(aimag(E))) <= TOL*maxval(abs(E))
    x%sk = merge(lm, 0, nk > 1)
    x%st = merge(lm*nk, 0, nt > 1)
    x%t1 = p%ntile
    x%b1 = p%nblk
    x%nb = nc
    z = merge(p%nrm, p%ncm, x%is_real)
    Do c = 1, nc
       q = c1(c+1)-c1(c)
       x%q = max(x%q, q)
       Call grow_i2(p%blk, p%nblk+1)
       p%nblk = p%nblk+1
       p%blk(:,p%nblk) = [q, p%nsite+c1(c), z]
       z = z+merge(st, q*q, x%line > 0)
       Do r = 0, q-1, 4
          Call grow_i2(p%tile, p%ntile+1)
          p%ntile = p%ntile+1
          p%tile(:,p%ntile) = [p%nblk, r, min(4,q-r)]
       Enddo
    Enddo
    x%nt = p%ntile-x%t1
    Allocate (x%idle(nk,nt))
    Do t = 1, nt
       Do k = 1, nk
          x%idle(k,t) = .true.
          z = 0
          Do c = 1, nc
             q = c1(c+1)-c1(c)
             Do r = 1, q*q
                If (E(z+r,k,t) /= merge(one, zero, mod(r-1,q+1) == 0)) x%idle(k,t) = .false.
             Enddo
             z = z+q*q
          Enddo
       Enddo
    Enddo
    p%site = [p%site(:p%nsite), s]
    p%nsite = p%nsite+p%n
    ! a product from the right takes one row of the matrix after the other: with the transposed matrix it lies in one piece
    Allocate (ET(lm,nk,nt))
    q = x%line
    If (q > 0) then
       x%tr = ne
       Do c = 0, n1-1
          Do r = 1, q
             Do z = 1, q
                ET(c*q*q+(r-1)*q+z,:,:) = E(c*q*q+(z-1)*q+r,:,:)
             Enddo
          Enddo
       Enddo
       ne = 2*ne
    Endif
    If (x%is_real) then
       p%rm = [p%rm(:p%nrm), reshape(real(E(:lm,:,:),dp), [lm*nk*nt]), reshape(real(ET,dp), [x%tr])]
       p%nrm = p%nrm+ne
    else
       p%cm = [p%cm(:p%ncm), reshape(E(:lm,:,:), [lm*nk*nt]), reshape(ET, [x%tr])]
       p%ncm = p%ncm+ne
    Endif
    ! the vendor product takes the matrices as complex ones
    If (real(x%line,dp)*p%n < la_grid_min()) x%sites = 0
    If (x%sites > 0) then
       x%vz = p%ncm
       p%cm = [p%cm(:p%ncm), reshape(E(:lm,:,:), [lm*nk*nt])]
       p%ncm = p%ncm+lm*nk*nt
    Endif
    p%nps = p%nps+1
    p%pass(p%nps) = x
  End Subroutine add_pass

  !> The sites of every block in ascending order and the blocks in the order of their first site, if they then lie as lines of a lattice
  !> do (form > 0); else nothing changes. E: the matrices, one block behind the other.
  Subroutine order_sites(n, q, nc, s, sz, m, E, form)
    Integer, intent(in) :: n, q, nc, sz, m
    Integer, intent(inout) :: s(q,nc)
    Complex (dp), intent(inout) :: E(q,q,nc,m)
    Integer, intent(out) :: form
    Integer :: t(q,nc), at(q,nc), from(nc), c, b, i, l
    Complex (dp), allocatable :: F(:,:,:,:)
    form = 0
    Do c = 1, nc
       Do i = 1, q
          l = count(s(:,c) <= s(i,c))
          t(l,c) = s(i,c)
          at(l,c) = i
       Enddo
    Enddo
    Do c = 1, nc
       from(count(t(1,:) <= t(1,c))) = c
    Enddo
    t = t(:,from)
    If (all(t == reshape([(i, i = 1, n)], [q,nc]))) then
       form = AS_RUNS
    elseif (all(t == transpose(reshape([(i, i = 1, n)], [nc,q])))) then
       form = AS_STEPS
    else
       Return
    Endif
    Allocate (F(q,q,nc,m))
    Do c = 1, nc
       b = from(c)
       F(:,:,c,:) = E(at(:,b),at(:,b),b,:)
    Enddo
    If (alike(E) .and. .not. alike(F)) then            ! one matrix for all blocks is worth more
       form = 0
       Return
    Endif
    E = F
    s = t
  Contains
    Logical Function alike(D)
      Complex (dp), intent(in) :: D(q,q,nc,m)
      Integer :: a
      alike = .true.
      Do a = 2, nc
         If (any(D(:,:,a,:) /= D(:,:,1,:))) alike = .false.
      Enddo
    End Function alike
  End Subroutine order_sites

  Subroutine grow_i2(a, n)
    Integer, allocatable, intent(inout) :: a(:,:)
    Integer, intent(in) :: n
    Integer, allocatable :: b(:,:)
    If (n <= size(a,2)) Return
    Allocate (b(size(a,1),2*n))
    b(:,:size(a,2)) = a
    Call move_alloc(b, a)
  End Subroutine grow_i2

  ! ---- the search for a cycle ---------------------------------------------------------------------------------------------------
  !> Time of a pass with blocks of q sites in units of 1 ps per element on a Max 1550 tile: reading and writing, then arithmetic.
  Real (dp) Function price(q)
    Integer, intent(in) :: q
    price = 100.d0+2.d0*q
  End Function price

  !> A permutation of the q sites that commutes with M and whose cycles all have the length l. cyc: the sites cycle by cycle; the start
  !> of a cycle is the site to which the start of an earlier one is linked most strongly, which makes the blocks real if they can be.
  !> l = 1: nothing cheaper than the full block was found.
  Subroutine find_cycles(q, M, cyc, l)
    Integer, intent(in) :: q
    Complex (dp), intent(in) :: M(q,q)
    Integer, intent(inout) :: cyc(q)
    Integer, intent(out) :: l
    Integer, parameter :: NEAR = 12
    Complex (dp), allocatable :: K(:,:)
    Integer :: nb(NEAR,q), nn(q), order(q), parent(q), map(q), inv(q), best(q), steps, i, j, a, m0, d, len0, dist(q), cand
    Real (dp) :: big, cut, cost, c0
    Logical :: ok
    l = 1
    cyc = [(i, i = 1, q)]
    ! the strongest links of every site; of the exponential of a short-ranged matrix only the bonds of the matrix itself matter, and
    ! any automorphism found with them is tested with the whole matrix
    Allocate (K(q,q))
    K = M
    big = 0.d0
    Do i = 1, q
       Do j = 1, q
          If (i /= j) big = max(big, abs(M(j,i)))
       Enddo
    Enddo
    If (big == 0.d0) Return
    cut = 0.2d0*big
    Do
       nn = 0
       ok = .true.
       Do i = 1, q
          Do j = 1, q
             If (i == j .or. abs(K(j,i)) <= cut) cycle
             If (nn(i) == NEAR) then
                ok = .false.
                exit
             Endif
             nn(i) = nn(i)+1
             nb(nn(i),i) = j
          Enddo
          If (.not. ok) exit
       Enddo
       If (.not. ok) Return
       Call breadth_first(a)
       If (a == q) exit                                ! connected
       cut = cut*0.25d0
       If (cut < 1.d-8*big) Return
    Enddo
    c0 = price(q)
    cand = 0
    Do a = 2, q
       If (cand == TRIES) exit
       If (dist(order(a)) > 4) exit
       cand = cand+1
       map = 0
       inv = 0
       steps = 0
       map(order(1)) = order(a)
       inv(order(a)) = order(1)
       If (.not. same(M(order(1),order(1)), M(order(a),order(a)))) cycle
       ok = extend(2)
       If (.not. ok) cycle
       ! cycle length
       len0 = 0
       i = 1
       Do
          i = map(i)
          len0 = len0+1
          If (i == 1) exit
       Enddo
       If (.not. commutes(map)) cycle
       Do d = 1, len0-1                                ! the powers of the permutation
          If (modulo(len0,d) /= 0) cycle
          m0 = len0/d
          cost = 2.d0*price(m0)+price(q/m0)
          If (cost >= c0 .or. modulo(q,m0) /= 0) cycle
          If (.not. free(map, d, m0)) cycle
          c0 = cost
          l = m0
          best = [(i, i = 1, q)]
          Do j = 1, d
             best = map(best)
          Enddo
       Enddo
       If (c0 <= 1.1d0*(2.d0*price(nint(sqrt(real(q,dp))))+price(nint(sqrt(real(q,dp)))))) exit
    Enddo
    If (l > 1) Call list_cycles()

  Contains

    Logical Function same(x, y)
      Complex (dp), intent(in) :: x, y
      same = abs(x-y) <= 1.d-11*big
    End Function same

    Subroutine breadth_first(found)
      Integer, intent(out) :: found
      Integer :: h, i, j
      dist = -1
      order(1) = 1
      dist(1) = 0
      parent(1) = 0
      found = 1
      h = 0
      Do while (h < found)
         h = h+1
         i = order(h)
         Do j = 1, nn(i)
            If (dist(nb(j,i)) >= 0) cycle
            found = found+1
            order(found) = nb(j,i)
            dist(nb(j,i)) = dist(i)+1
            parent(nb(j,i)) = i
         Enddo
      Enddo
    End Subroutine breadth_first

    !> The image of the sites order(i:) , each a neighbour of the image of its parent; first the one with the same step in the numbering.
    Recursive Logical Function extend(i) result(done)
      Integer, intent(in) :: i
      Integer :: y, x, z, c, j, r
      Logical :: fits
      done = i > q
      If (done) Return
      steps = steps+1
      If (steps > 20*q) Return
      y = order(i)
      x = map(parent(y))
      Do r = 1, 2
         Do c = 1, nn(x)
            z = nb(c,x)
            If ((z-x == y-parent(y)) .neqv. (r == 1)) cycle
            If (inv(z) /= 0 .or. nn(z) /= nn(y)) cycle
            fits = same(M(y,y), M(z,z))
            Do j = 1, nn(y)
               If (.not. fits) exit
               If (map(nb(j,y)) == 0) cycle
               fits = same(M(y,nb(j,y)), M(z,map(nb(j,y))))
            Enddo
            If (.not. fits) cycle
            map(y) = z
            inv(z) = y
            done = extend(i+1)
            If (done) Return
            map(y) = 0
            inv(z) = 0
            If (steps > 20*q) Return
         Enddo
      Enddo
    End Function extend

    Logical Function commutes(map)
      Integer, intent(in) :: map(q)
      Integer :: i, j
      commutes = .false.
      Do j = 1, q
         Do i = 1, q
            If (.not. same(M(i,j), M(map(i),map(j)))) Return
         Enddo
      Enddo
      commutes = .true.
    End Function commutes

    !> Does the d-th power move every site in a cycle of length m0?
    Logical Function free(map, d, m0)
      Integer, intent(in) :: map(q), d, m0
      Integer :: i, j, s, x
      free = .false.
      Do i = 1, q
         x = i
         Do s = 1, m0
            Do j = 1, d
               x = map(x)
            Enddo
            If ((x == i) .neqv. (s == m0)) Return
         Enddo
      Enddo
      free = .true.
    End Function free

    Subroutine list_cycles()
      Integer :: start(q), member(q), nc, c, i, j, s, x, y
      Real (dp) :: r, w
      nc = 0
      member = 0
      x = 1
      Do
         nc = nc+1
         start(nc) = x
         Do s = 1, l
            cyc((nc-1)*l+s) = x
            member(x) = nc
            x = best(x)
         Enddo
         If (nc*l == q) exit
         r = -1.d0
         Do c = nc, 1, -1                              ! the strongest link from a start to a site without a cycle
            i = start(c)
            w = 0.d0
            Do j = 1, q
               If (member(j) /= 0) cycle
               w = abs(M(j,i))
               If (w > r*(1.d0+1.d-9)) then
                  r = w
                  y = j
               Endif
            Enddo
            If (r > cut) exit
         Enddo
         x = y
      Enddo
    End Subroutine list_cycles
  End Subroutine find_cycles

  !> The pass x with the batched product of the backend: Y = M X or Y = X M, matrices from cm(x%vz+m0+1) on. scaled: the rows of Y times dv.
  Subroutine Hop_by_products(x, left, scaled, n, nc, nw, sx, sy, m0, cm, dv, A, Y)
    Type (pass_t), intent(in) :: x
    Logical, intent(in) :: left, scaled
    Integer, intent(in) :: n, nc, nw, sx, sy, m0
    Complex (dp), intent(in) :: cm(*), dv(n,nw), A(*)
    Complex (dp), intent(inout) :: Y(*)
    Integer :: q, nb, o
    Integer (int64) :: ma, my, i8
    i8 = 1
    q = x%line
    nb = x%nb
    o = x%vz+m0+1
    ma = i8*n*nc*sx                                    ! from walker to walker
    my = i8*n*nc*sy
    If (left .and. x%sites == AS_RUNS) then
       Call la_zgemm_grid('N', 'N', q, nc*nb, q, cm(o), q, 0*i8, 0*i8, A, q, ma, 0*i8, Y, q, my, 0*i8, nw, 1)
    elseif (left .and. sx == 1 .and. sy == 1) then     ! a column is a matrix (nb,q)
       Call la_zgemm_grid('N', 'T', nb, q, q, A, nb, n*i8, 0*i8, cm(o), q, 0*i8, 0*i8, Y, nb, n*i8, 0*i8, nc*nw, 1)
    elseif (left) then
       Call la_zgemm_grid('N', 'T', nb, q, q, A, nb, n*i8, ma, cm(o), q, 0*i8, 0*i8, Y, nb, n*i8, my, nc, nw)
    elseif (x%sites == AS_RUNS) then
       Call la_zgemm_grid('N', 'N', nc, q, q, A, nc, i8*nc*q, ma, cm(o), q, 0*i8, 0*i8, Y, nc, i8*nc*q, my, nb, nw)
    else
       Call la_zgemm_grid('N', 'N', nc*nb, q, q, A, nc*nb, ma, 0*i8, cm(o), q, 0*i8, 0*i8, Y, nc*nb, my, 0*i8, nw, 1)
    Endif
    If (scaled) Call Ker_scale_lines(n, nc, nw, sy, dv, Y)
  End Subroutine Hop_by_products

  !> Y <- diag(dv) Y
  Subroutine Ker_scale_lines(n, nc, nw, sy, dv, Y)
    Integer, intent(in) :: n, nc, nw, sy
    Complex (dp), intent(in) :: dv(n,nw)
    Complex (dp), intent(inout) :: Y(n,nc,1+(nw-1)*sy)
    Integer :: w, i, j
    !$omp target teams distribute parallel do simd collapse(3) map(OMP_DEV_ALLOC: dv,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, nc
          Do i = 1, n
             Y(i,j,1+(w-1)*sy) = dv(i,w)*Y(i,j,1+(w-1)*sy)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_scale_lines

  ! ---- the kernel -----------------------------------------------------------------------------------------------------------------
  !> left: Y(s,:) = M X(s,:), else Y(:,s) = X(:,s) M for every block s of the pass; nc = other dimension.
  !> scaled: the rows of Y times dv (left only).
  Subroutine Ker_lines(left, is_real, scaled, d1, d2, n, nc, nw, sx, sy, t1, nt, ntile, tile, nblk, blk, nsite, site, m0, nrm, rm, ncm, cm, dv, X, Y)
    Logical, intent(in) :: left, is_real, scaled
    Integer, intent(in) :: d1, d2                      !< (n,nc) from the left, (nc,n) from the right
    Integer, intent(in) :: n, nc, nw, sx, sy, t1, nt, ntile, tile(3,ntile), nblk, blk(3,nblk), nsite, site(nsite), m0, nrm, ncm
    Real (dp), intent(in) :: rm(nrm)
    Complex (dp), intent(in) :: cm(ncm)
    Complex (dp), intent(in) :: X(d1,d2,1+(nw-1)*sx), dv(n,nw)
    Complex (dp), intent(inout) :: Y(d1,d2,1+(nw-1)*sy)
    Integer :: w, j0, k
    If (left .and. is_real) then
       !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: tile,blk,site,rm,dv,X,Y)
       Do w = 1, nw
          Do j0 = 0, nc-1, B
             Do k = t1+1, t1+nt
                Call tile_left_real(scaled, d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile, nblk, blk, nsite, site, m0, nrm, rm, dv, X, Y)
             Enddo
          Enddo
       Enddo
    elseif (left) then
       !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: tile,blk,site,cm,dv,X,Y)
       Do w = 1, nw
          Do j0 = 0, nc-1, B
             Do k = t1+1, t1+nt
                Call tile_left(scaled, d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile, nblk, blk, nsite, site, m0, ncm, cm, dv, X, Y)
             Enddo
          Enddo
       Enddo
    elseif (is_real) then
       !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: tile,blk,site,rm,dv,X,Y)
       Do w = 1, nw
          Do j0 = 0, nc-1, B
             Do k = t1+1, t1+nt
                Call tile_right_real(scaled, d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile, nblk, blk, nsite, site, m0, nrm, rm, dv, X, Y)
             Enddo
          Enddo
       Enddo
    else
       !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL map(OMP_DEV_ALLOC: tile,blk,site,cm,dv,X,Y)
       Do w = 1, nw
          Do j0 = 0, nc-1, B
             Do k = t1+1, t1+nt
                Call tile_right(scaled, d1, d2, n, nc, nw, sx, sy, w, j0, k, ntile, tile, nblk, blk, nsite, site, m0, ncm, cm, dv, X, Y)
             Enddo
          Enddo
       Enddo
    Endif
  End Subroutine Ker_lines

#define HOP_TILE tile_left_real
#define HOP_LEFT
#define HOP_REAL
#include "dev_hop.inc"
#define HOP_TILE tile_left
#define HOP_LEFT
#include "dev_hop.inc"
#define HOP_TILE tile_right_real
#define HOP_REAL
#include "dev_hop.inc"
#define HOP_TILE tile_right
#include "dev_hop.inc"

  !> The same in place, for a pass whose blocks b1+1 ... b1+nb have q sites, q = 4, 8, ..., LONGEST.
#define HOP_ARGS left, is_real, one, scaled, d1, d2, n, nc, nw, sx, b1, nb, nblk, blk, nsite, site, m0, nrm, rm, ncm, cm, dv, X
  Subroutine Ker_blocks(left, is_real, one, scaled, q, d1, d2, n, nc, nw, sx, b1, nb, nblk, blk, nsite, site, m0, nrm, rm, ncm, cm, dv, X)
    Logical, intent(in) :: left, is_real, one, scaled
    Integer, intent(in) :: q, d1, d2, n, nc, nw, sx, b1, nb, nblk, blk(3,nblk), nsite, site(nsite), m0, nrm, ncm
    Real (dp), intent(in) :: rm(nrm)
    Complex (dp), intent(in) :: cm(ncm), dv(n,nw)
    Complex (dp), intent(inout) :: X(d1,d2,1+(nw-1)*sx)
    Select case (q)
    case (4)
       Call blocks_4(HOP_ARGS)
    case (8)
       Call blocks_8(HOP_ARGS)
    case (12)
       Call blocks_12(HOP_ARGS)
    case (16)
       Call blocks_16(HOP_ARGS)
    case (20)
       Call blocks_20(HOP_ARGS)
    case (24)
       Call blocks_24(HOP_ARGS)
    case (28)
       Call blocks_28(HOP_ARGS)
    case (32)
       Call blocks_32(HOP_ARGS)
    case (36)
       Call blocks_36(HOP_ARGS)
    case (40)
       Call blocks_40(HOP_ARGS)
    case (44)
       Call blocks_44(HOP_ARGS)
    case (48)
       Call blocks_48(HOP_ARGS)
    case default
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    End Select
  End Subroutine Ker_blocks

#define HOP_KERNEL blocks_4
#define HOP_Q 4
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_8
#define HOP_Q 8
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_12
#define HOP_Q 12
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_16
#define HOP_Q 16
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_20
#define HOP_Q 20
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_24
#define HOP_Q 24
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_28
#define HOP_Q 28
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_32
#define HOP_Q 32
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_36
#define HOP_Q 36
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_40
#define HOP_Q 40
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_44
#define HOP_Q 44
#include "dev_hop_kernel.inc"
#define HOP_KERNEL blocks_48
#define HOP_Q 48
#include "dev_hop_kernel.inc"

#define HOP_LINE line_left_real
#define HOP_LEFT
#define HOP_REAL
#include "dev_hop_line.inc"
#define HOP_LINE line_left
#define HOP_LEFT
#include "dev_hop_line.inc"
#define HOP_LINE line_right_real
#define HOP_REAL
#include "dev_hop_line.inc"
#define HOP_LINE line_right
#include "dev_hop_line.inc"

End Module dev_hop_mod
#endif
