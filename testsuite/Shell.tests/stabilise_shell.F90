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

!> @brief The stabilisation step of the sweep shell against the step as it was before the shell (luisthremer/ALF#504).
!> @details Usage: stabilise_shell <case>, one ctest per case. Four walkers with different fields go through all
!> stabilisation steps of a sweep up, a sweep down and a second sweep up (it reads the top of the storage that the end of
!> the sweep down resets). The reference stabilises them one at a time with the code of commit
!> d0b5d9f5 (old_* below: per-walker loops with the order, the CGR variant and the phase rule written out).
!>   compare  Groups of 1, 2 and 4 walkers through Stab_begin_group and Stabilise_group, and the stack built by
!>            Walker_init_stack and Walker_init_GR. After every step the Green functions and the G deviations must be
!>            identical, the phases and their deviations within 1e-14 (this program compiles the old phase product itself;
!>            the output says whether they are identical, which they are with strict flags).
!>   threads  The same with 2 and 4 threads (walker_parallel).
!>   rebuild  Rebuild_stack starts from the states it is given and resets nothing: with other start states than Reset_udv
!>            gives (as in a projector run whose trial states are not in Hamiltonian_main), the stored top stays bit for bit
!>            and the stack is that of the old loop from the same start. Control: the start states matter.
!>   order, half, swap  The comparison must see a fault: "store" before "advance"; the CGR variant of the other half;
!>            the phase of walker 3 written to walker 2 (only this phase may then differ).
!> Model: 4-site ring, two flavours, complex hopping, six vertices with type-2 fields, Ltrot = 10, Nwrap = 3 (the last
!> interval is shorter, Ltrot/2 lies between two stabilisation slices).
Module stabilise_shell_faults
  Use qmc_group_mod, only: walker_group_t
  Use weight_phase_mod, only: g_check_t
  Use stabilisation_mod, only: stab_op_t, STAB_STORE, STAB_GREEN
  Use householder_qr_mod, only: Householder_qr_apply_host
  Implicit none
  private
  public :: Order_apply, Half_apply, Swap_apply

contains

  !> Store before advance.
  Subroutine Order_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    Type (stab_op_t) :: other(size(ops))
    other = ops
    If (size(ops) == 3) then
       If (ops(2)%what /= STAB_STORE) Error stop 'the list has another form'
       other(1) = ops(2)
       other(2) = ops(1)
    Endif
    Call Householder_qr_apply_host(group, other, chk)
  End Subroutine Order_apply

  !> The CGR variant of the other half.
  Subroutine Half_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    Type (stab_op_t) :: other(size(ops))
    other = ops
    Where (other%what == STAB_GREEN) other%nvar = 3-other%nvar
    Call Householder_qr_apply_host(group, other, chk)
  End Subroutine Half_apply

  !> The phase of walker 3 written to walker 2.
  Subroutine Swap_apply(group, ops, chk)
    Type (walker_group_t), intent(inout) :: group
    Type (stab_op_t), intent(in) :: ops(:)
    Type (g_check_t), intent(inout) :: chk(:,:)
    Call Householder_qr_apply_host(group, ops, chk)
    group%walkers(2)%Phase_array = group%walkers(3)%Phase_array
  End Subroutine Swap_apply
End Module stabilise_shell_faults

Program stabilise_shell
  Use iso_fortran_env, only: error_unit
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Set_Group_Comm, ham, ham_base, Op_V, N_SUN
  Use Operator_mod, only: Operator, Op_make, Op_set, Op_phase
  Use Fields_mod, only: Fields_init
  Use QMC_runtime_var, only: set_QMC_runtime_default_var
  Use Control, only: Control_init, Control_G_deviation, Control_PrecisionG_vals, Control_PrecisionP
  Use Hop_mod, only: Hop_mod_init
  Use wrapul_mod, only: WRAPUL
  Use wrapur_mod, only: WRAPUR
  Use cgr1_mod, only: CGR
  Use weight_phase_mod, only: g_check_t
  Use householder_qr_mod, only: Householder_qr_declare_settings, Householder_qr_begin_host, Householder_qr_step_host
  Use stabilisation_mod, only: Stab_pick, Stab_variant_add, Stab_apply_add, host_workers
  Use qmc_walker_mod, only: qmc_walker_t, Walker_layout, Walker_alloc, Walker_dealloc, Walker_init_stack, Walker_init_GR
  Use qmc_group_mod, only: walker_group_t, Group_make, Group_free
  Use slice_stabilise_mod, only: Stab_begin_group, Stabilise_group
  Use stack_rebuild_mod, only: Rebuild_stack
  Use stabilise_shell_faults, only: Order_apply, Half_apply, Swap_apply
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), NS = 4, NOP = 6, L = 10, NFL = 2, NW = 4, NWRAP = 3, NSTEP = 13
  Integer, parameter :: bond(2,NS) = Reshape([1,2, 2,3, 3,4, 4,1], [2,NS])
  Character (len=16) :: arg

  Type :: result_t                       ! step 0: after the stack is built; 1 to 4 upwards, 5 to 8 downwards, 9 to 12 upwards
     Complex (dp) :: G(NS,NS,NFL,NW,0:NSTEP-1), phase(NW,0:NSTEP-1)
     Real (dp) :: dev(2,NW,0:NSTEP-1), devp(NW,0:NSTEP-1)
  End Type result_t
  Type (result_t), allocatable :: ref, res
  Integer :: n_g, n_phase(NW), width

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call get_command_argument(1, arg)
  Call setup()
  Allocate (ref, res)
  Call run(0, ref)
  Call controls()
  Select Case (trim(arg))
  Case ('compare')
     width = 1
     Do While (width <= NW)
        Call run(width, res)
        Call must_agree()
        width = 2*width
     Enddo
  Case ('threads')
     Do width = 2, 4, 2
        host_workers = width
        Call run(4, res)
        Call must_agree()
     Enddo
  Case ('rebuild')
     Call check_rebuild()
  Case ('order', 'half', 'swap')
     Call Stab_variant_add('householder_qr', arg, Householder_qr_begin_host, Householder_qr_step_host, .false.)
     Select Case (trim(arg))
     Case ('order')
        Call Stab_apply_add('householder_qr', arg, Order_apply)
     Case ('half')
        Call Stab_apply_add('householder_qr', arg, Half_apply)
     Case default
        Call Stab_apply_add('householder_qr', arg, Swap_apply)
     End Select
     Call Stab_pick('householder_qr', arg)
     Call run(4, res)
     Call compare()
     Write (*,'(A,I0,A,4(1X,I0))') 'steps x walkers with another G: ', n_g, ', steps with another phase per walker:', n_phase
     If (arg == 'swap') then
        If (n_g /= 0 .or. n_phase(2) == 0 .or. any(n_phase([1,3,4]) /= 0)) Call fail('NOT CAUGHT: swap')
     Else
        If (n_g == 0) Call fail('NOT CAUGHT: '//trim(arg))
     Endif
  Case default
     Call fail('usage: stabilise_shell compare|threads|rebuild|order|half|swap')
  End Select
  Write (*,'(3A)') 'stabilise_shell ', trim(arg), ': OK'
  Call comm_finalize()

Contains

  Subroutine fail(reason)
    Character (len=*), intent(in) :: reason
    Write (error_unit,'(2A)') 'stabilise_shell rejected: ', reason
    Error stop 1
  End Subroutine fail

  Subroutine setup()
    Type (Operator), allocatable :: Op_T(:,:), Op_Vin(:,:)
    Real (dp), parameter :: g(NOP,NFL) = Reshape([0.20d0, 0.12d0, 0.18d0, 0.15d0, 0.25d0, 0.22d0, &
         &                                       -0.12d0, 0.15d0,-0.10d0, 0.18d0, 0.15d0,-0.20d0], [NOP,NFL])
    Integer :: i, k, n, nf
    Complex (dp) :: z

    Call set_QMC_runtime_default_var()
    Call Control_init(comm_world())
    Call Fields_init(1.d0)
    Call Householder_qr_declare_settings()
    Call Stab_pick('householder_qr','host')
    Allocate (Op_T(1,NFL), Op_Vin(NOP,NFL))
    Do nf = 1, NFL
       Call Op_make(Op_T(1,nf), NS)
       Op_T(1,nf)%P = [(i, i=1,NS)]
       Op_T(1,nf)%O = (0.d0,0.d0)
       Do k = 1, NS
          z = -(0.8d0+0.1d0*k) * exp(cmplx(0.d0, merge(0.3d0*(3-2*nf),0.d0,k==1), dp))
          Op_T(1,nf)%O(bond(1,k),bond(2,k)) = z
          Op_T(1,nf)%O(bond(2,k),bond(1,k)) = conjg(z)
       Enddo
       Op_T(1,nf)%g = cmplx(-0.2d0, 0.d0, dp)
       Call Op_set(Op_T(1,nf))
       Do n = 1, NOP
          If (n <= NS) then
             Call Op_make(Op_Vin(n,nf), 2)
             Op_Vin(n,nf)%P = bond(:,n)
             Op_Vin(n,nf)%O(1,1) = (0.3d0,0.d0)
             Op_Vin(n,nf)%O(2,2) = (-0.2d0,0.d0)
             Op_Vin(n,nf)%O(1,2) = (1.d0,-0.4d0)
             Op_Vin(n,nf)%O(2,1) = (1.d0,0.4d0)
          Else
             Call Op_make(Op_Vin(n,nf), 1)
             Op_Vin(n,nf)%P = merge(1,3,n==5)
             Op_Vin(n,nf)%O = (1.d0,0.d0)
          Endif
          Op_Vin(n,nf)%g = cmplx(g(n,nf), 0.3d0*g(n,nf), dp)     ! imaginary part: the fields add to the phase (Op_phase)
          Op_Vin(n,nf)%alpha = cmplx(0.4d0, 0.d0, dp)
          Op_Vin(n,nf)%type = 2
          Call Op_set(Op_Vin(n,nf))
       Enddo
    Enddo
    Call Set_model_for_testing(NS, NFL, 2, L, 0, .false., .false., Op_T, Op_Vin)
    Call Setup_flavor_map()
    Call Hop_mod_init()
    Allocate (ham_base :: ham)
  End Subroutine setup

  !> Identity, stream, fields and layout of walker w.
  Subroutine prepare(walker, w)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: w
    Real (dp), parameter :: value(0:3) = [-2.d0, -1.d0, 1.d0, 2.d0]
    Integer :: n, t

    walker%logical_id = w-1
    walker%report%logical_id = w-1
    walker%report%parameter_group = 0
    Call walker%rng%fresh(4711+13*w, 0, w-1)
    Call walker%sigma%make(NOP, L)
    walker%sigma%local_type = 2
    walker%sigma%local_protocol = 1
    Do t = 1, L
       Do n = 1, NOP
          walker%sigma%f(n,t) = cmplx(value(mod(3*n+5*t+w+(n*t*w)/3,4)), 0.d0, dp)
       Enddo
    Enddo
    Call Walker_layout(walker, L, NWRAP)
  End Subroutine prepare

  !> All steps for the four walkers in groups of the given width; width 0: the reference, one walker at a time.
  Subroutine run(width, out)
    Integer, intent(in) :: width
    Type (result_t), intent(out) :: out
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Type (walker_group_t), allocatable :: groups(:)
    Integer :: ig, w, step, nst, dir

    Allocate (walkers(NW), groups(NW/merge(width,NW,width>0)))
    Do w = 1, NW
       Call prepare(walkers(w), w)
    Enddo
    If (width > 0) then
       Do ig = 1, size(groups)
          Call Group_make(groups(ig), (ig-1)*width+1, walkers((ig-1)*width+1:ig*width))
       Enddo
    Endif
    Do w = 1, NW
       Call Walker_alloc(walkers(w))
       If (width > 0) then
          Call Walker_init_stack(walkers(w))
          Call Walker_init_GR(walkers(w))
       Else
          Call old_init(walkers(w))
       Endif
       Call record(walkers(w), w, 0, out)
    Enddo
    If (walkers(1)%NSTM /= 4) Call fail('layout')
    Do step = 1, NSTEP-1
       dir = merge(-1, 1, step >= 5 .and. step <= 8)
       nst = merge(mod(step-1,8)+1, 8-step, dir == 1)
       If (width > 0) then
          Do ig = 1, size(groups)
             If (mod(step,4) == 1) Call Stab_begin_group(groups(ig), dir)
             Call Stabilise_group(groups(ig), nst, dir)
          Enddo
       Else
          Do w = 1, NW
             If (mod(step,4) == 1) Call old_begin(walkers(w), dir)
             Call old_stabilise(walkers(w), nst, dir)
          Enddo
       Endif
       Do w = 1, NW
          Call record(walkers(w), w, step, out)
       Enddo
    Enddo
    Do w = 1, NW
       Call Walker_dealloc(walkers(w))
    Enddo
    If (width > 0) then
       Do ig = 1, size(groups)
          Call Group_free(groups(ig))
       Enddo
    Endif
  End Subroutine run

  Subroutine record(walker, w, step, out)
    Type (qmc_walker_t), intent(in) :: walker
    Integer, intent(in) :: w, step
    Type (result_t), intent(inout) :: out
    out%G(:,:,:,w,step) = walker%GR
    out%phase(w,step) = walker%Phase
    out%dev(:,w,step) = [walker%report%stats%XMAXG, walker%report%stats%XMEANG]
    out%devp(w,step) = walker%report%stats%XMAXP
    If (walker%report%stats%NCG /= NFL*step) Call fail('number of precision checks')
  End Subroutine record

  Subroutine compare()
    Integer :: w, step
    n_g = 0
    n_phase = 0
    Do step = 0, NSTEP-1
       Do w = 1, NW
          If (any(res%G(:,:,:,w,step) /= ref%G(:,:,:,w,step)) .or. any(res%dev(:,w,step) /= ref%dev(:,w,step))) n_g = n_g + 1
          If (.not. abs(res%phase(w,step) - ref%phase(w,step)) <= 1.d-14) n_phase(w) = n_phase(w) + 1
       Enddo
    Enddo
  End Subroutine compare

  Subroutine must_agree()
    Logical :: same
    Call compare()
    same = all(res%phase == ref%phase) .and. all(res%devp == ref%devp)
    Write (*,'(A,I0,A,I0,A,4(1X,I0),A,L1)') 'case width/threads ', width, ': other G ', n_g, ', other phase', n_phase, &
         & ', phases bitwise ', same
    If (n_g > 0) Call fail('Green function or its deviation')
    If (any(n_phase > 0) .or. any(abs(res%devp - ref%devp) > 1.d-14)) Call fail('phase')
  End Subroutine must_agree

  !> The reference must tell walkers, steps and flavours apart, or the comparison shows nothing.
  Subroutine controls()
    Integer :: v, w
    Do w = 1, NW
       Do v = 1, w-1
          If (any(abs(ref%phase(v,:) - ref%phase(w,:)) < 1.d-6)) Call fail('control: two walkers with the same phase')
       Enddo
    Enddo
    If (any(ref%dev(1,:,1:) < 1.d-6)) Call fail('control: G does not change between slices')
  End Subroutine controls

  !> Walker 1: Rebuild_stack from marked start states; walker 2, the same fields: the old loop from the same states;
  !> walker 3, the same fields: the old loop from the usual start.
  Subroutine check_rebuild()
    Type (qmc_walker_t), allocatable, target :: walkers(:)
    Complex (dp) :: start(NS,NS,NFL)
    Integer :: w, n, i, nf
    Logical :: usual

    Allocate (walkers(3))
    start = (0.d0,0.d0)
    Do nf = 1, NFL
       Do i = 1, NS
          start(i,mod(i,NS)+1,nf) = exp(cmplx(0.d0, 0.4d0*i+nf, dp))       ! unitary, neither diagonal nor real
       Enddo
    Enddo
    Do w = 1, 3
       Call prepare(walkers(w), 1)
       Call Walker_alloc(walkers(w))
       If (w == 3) cycle
       Do nf = 1, NFL
          walkers(w)%udvl(nf)%U = start(:,:,nf)
          walkers(w)%udvst(walkers(w)%NSTM,nf)%U = start(:,:,nf)
       Enddo
    Enddo
    Call Rebuild_stack(walkers(1)%sigma, walkers(1)%Stab_nt, walkers(1)%udvl, walkers(1)%udvst)
    Call old_stack(walkers(2))
    Call old_stack(walkers(3))
    usual = .true.
    Do nf = 1, NFL
       If (any(walkers(1)%udvst(walkers(1)%NSTM,nf)%U /= start(:,:,nf))) Call fail('Rebuild_stack changed the stored top')
       Do n = 1, walkers(1)%NSTM
          If (any(walkers(1)%udvst(n,nf)%U /= walkers(2)%udvst(n,nf)%U) .or. &
               & any(walkers(1)%udvst(n,nf)%V /= walkers(2)%udvst(n,nf)%V)) Call fail('Rebuild_stack: stored state')
       Enddo
       If (any(walkers(1)%udvl(nf)%U /= walkers(2)%udvl(nf)%U) .or. &
            & any(walkers(1)%udvl(nf)%V /= walkers(2)%udvl(nf)%V)) Call fail('Rebuild_stack: left propagation')
       usual = usual .and. all(abs(walkers(1)%udvst(1,nf)%V - walkers(3)%udvst(1,nf)%V) < 1.d-6) &
            &  .and. all(abs(walkers(1)%udvst(1,nf)%U - walkers(3)%udvst(1,nf)%U) < 1.d-6)
    Enddo
    If (usual) Call fail('control: the start states make no difference')
    Do w = 1, 3
       Call Walker_dealloc(walkers(w))
    Enddo
  End Subroutine check_rebuild

  Subroutine old_begin(walker, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: dir
    Integer :: nf
    Do nf = 1, NFL
       If (dir > 0) Call walker%udvr(nf)%reset('r')
       If (dir < 0) Call walker%udvl(nf)%reset('l')
    Enddo
  End Subroutine old_begin

  Subroutine old_stack(walker)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer :: nst, nf
    Do nst = walker%NSTM-1, 1, -1
       Call WRAPUL(walker%sigma, walker%Stab_nt(nst+1), walker%Stab_nt(nst), walker%udvl)
       Do nf = 1, NFL
          Call walker%udvst(nst, nf)%assign(walker%udvl(nf))
       Enddo
    Enddo
    Call WRAPUL(walker%sigma, walker%Stab_nt(1), 0, walker%udvl)
  End Subroutine old_stack

  Subroutine old_init(walker)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer :: nf
    Complex (dp) :: z
    Call old_stack(walker)
    walker%Phase_array = (1.d0,0.d0)
    Do nf = 1, NFL
       Call CGR(z, 1, walker%GR(:,:,nf), walker%udvr(nf), walker%udvl(nf), walker%cgr)
       Call Op_phase(z, Op_V, walker%sigma, nf)
       walker%Phase_array(nf) = z
    Enddo
    walker%Phase = product(walker%Phase_array)
    walker%Phase = walker%Phase**N_SUN
  End Subroutine old_init

  Subroutine old_stabilise(walker, nst, dir)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: nst, dir
    Type (g_check_t) :: chk(NFL)
    Integer :: nt, nf, nvar
    Complex (dp) :: z

    walker%Phase_array = (1.d0,0.d0)
    nt = walker%Stab_nt(nst)
    If (dir > 0) then
       Call WRAPUR(walker%sigma, walker%Stab_nt(nst-1), nt, walker%udvr)
       Do nf = 1, NFL
          Call walker%udvl(nf)%assign(walker%udvst(nst, nf))
          Call walker%udvst(nst, nf)%assign(walker%udvr(nf))
       Enddo
    Elseif (nst > 0) then
       Call WRAPUL(walker%sigma, walker%Stab_nt(nst+1), nt, walker%udvl)
       Do nf = 1, NFL
          Call walker%udvr(nf)%assign(walker%udvst(nst, nf))
          Call walker%udvst(nst, nf)%assign(walker%udvl(nf))
       Enddo
    Else
       Call WRAPUL(walker%sigma, walker%Stab_nt(1), nt, walker%udvl)
       Do nf = 1, NFL
          Call walker%udvr(nf)%reset('r')
          Call walker%udvst(walker%NSTM, nf)%reset('l')
       Enddo
    Endif
    nvar = 1
    If (nt > L/2) nvar = 2
    Do nf = 1, NFL
       walker%Test(:,:) = walker%GR(:,:,nf)
       Call CGR(walker%Phase_array(nf), nvar, walker%GR(:,:,nf), walker%udvr(nf), walker%udvl(nf), walker%cgr)
       Call Control_G_deviation(walker%GR(:,:,nf), walker%Test, NS, chk(nf)%xmax, chk(nf)%xsum, chk(nf)%n_bad_new, &
            &                   chk(nf)%n_bad_old)
    Enddo
    Do nf = 1, NFL
       Call Control_PrecisionG_vals(walker%report%stats, chk(nf)%xmax, chk(nf)%xsum, chk(nf)%n_bad_new, chk(nf)%n_bad_old, NS)
       Call Op_phase(walker%Phase_array(nf), Op_V, walker%sigma, nf)
    Enddo
    z = product(walker%Phase_array)
    z = z**N_SUN
    Call Control_PrecisionP(walker%report%stats, z, walker%Phase)
    walker%Phase = z
  End Subroutine old_stabilise

End Program stabilise_shell
