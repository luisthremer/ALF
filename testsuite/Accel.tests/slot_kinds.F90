! The variant registry (luisthremer/ALF#507, ADR 0018): the kind of a variant, the growing list of a slot, a name
! registered twice and the report of a missing default. Expected kinds are written here: a host variant is CPU; a
! device variant is offload whatever backend the build has, and vendor only if its registration says so.
!   slot-kinds            the passing cases (prints "slot-kinds: OK")
!   slot-kinds duplicate  a name registered twice must stop
!   slot-kinds fixed      a ninth variant of a slot with a fixed table must stop
!   slot-kinds redeclare  a second declaration of a variant that does not agree with the first must stop
Program slot_kinds
  Use accel_slot_mod, only: accel_variants_t
  Use accel_config_mod, only: Accel_declare_slot, Accel_declare_variant, Accel_variant_kind, Accel_set_backend_label, &
       &                      ACCEL_STABLE, VK_CPU, VK_OFFLOAD, VK_VENDOR, &
       &                      Accel_slot_kinds, NLEN, MAXS
  Use accel_coverage_mod, only: Coverage_write
  Use slot_propagate_mod, only: Propagate_slice_add, Propagate_slice_declare
  Implicit none
  Type(accel_variants_t) :: many, twice, both
  Character (len=16) :: mode, name
  Character (len=16), parameter :: TAGS(5) = [character(len=16) :: 'OMP', 'CUDA', 'HIP', 'ONEMKL', '']
  Integer :: i, k, n_bad, n
  Character (len=NLEN) :: slots(MAXS)
  Logical :: has(VK_CPU:VK_VENDOR, MAXS), placed(MAXS)

  mode = ''
  If (command_argument_count() > 0) Call get_command_argument(1, mode)
  n_bad = 0
  If (mode == 'duplicate') then
     i = twice%add('dup_slot', 'host', ACCEL_STABLE, .false.)
     i = twice%add('dup_slot', 'host', ACCEL_STABLE, .false.)
     Write(*,*) 'NOT STOPPED'
     Stop
  Endif
  If (mode == 'redeclare') then
     Call Accel_declare_slot('slot_twice', 'a')
     Call Accel_declare_variant('slot_twice', 'a', ACCEL_STABLE, .true.)
     Call Accel_declare_variant('slot_twice', 'a', ACCEL_STABLE, .true.)       ! the same again: accepted
     Call Accel_declare_variant('slot_twice', 'a', ACCEL_STABLE, .false.)
     Write(*,*) 'NOT STOPPED'
     Stop
  Endif
  If (mode == 'fixed') then
     Do i = 1, 9
        Write(name,'(A,I0)') 'v', i
        k = twice%add('fixed_slot', trim(name), ACCEL_STABLE, .false.)
     Enddo
     Write(*,*) 'NOT STOPPED'
     Stop
  Endif

  ! more than eight variants of one slot, each found again under its index
  Do i = 1, 20
     Write(name,'(A,I0)') 'v', i
     k = many%add('many_slot', trim(name), ACCEL_STABLE, i == 20, takes_group = i == 19, grows = .true.)
     Call check(k == i, 'index of '//trim(name))
  Enddo
  Do i = 1, 20
     Write(name,'(A,I0)') 'v', i
     Call check(many%find('many_slot', trim(name)) == i, 'find '//trim(name))
     Call check(many%takes_group_chosen() .eqv. i == 19, 'takes_group of '//trim(name))
  Enddo
  Call check(trim(many%default_name('many_slot')) == 'v20', 'default is the device variant')
  Call Accel_declare_slot('many_slot', 'v20')
  Call many%declare('many_slot')

  ! through the registry of a slot module, and declared directly (as stabilisation_mod and cgr1_mod do)
  i = both%add('slot_both', 'host', ACCEL_STABLE, .false.)
  i = both%add('slot_both', 'dev', ACCEL_STABLE, .true.)
  Call Accel_declare_slot('slot_both', 'dev')
  Call both%declare('slot_both')
  Call Accel_declare_slot('slot_direct', 'a')
  Call Accel_declare_variant('slot_direct', 'a', ACCEL_STABLE, .true.)
  Call Accel_declare_slot('slot_plain', 'tracked')          ! no host/device meaning
  Call Accel_declare_variant('slot_plain', 'tracked', ACCEL_STABLE)
  Call Accel_declare_slot('slot_given', 'g')
  Call Accel_declare_variant('slot_given', 'g', ACCEL_STABLE, .true., VK_VENDOR)

  Call Accel_declare_slot('slot_both_places', 'a')           ! a device variant with a host implementation (stab_scheme)
  Call Accel_declare_variant('slot_both_places', 'a', ACCEL_STABLE, .true., host_also = .true.)

  ! a vendor kernel offered through a slot module, beside a host variant: its slot has no generic offload default
  Call Propagate_slice_add('host', no_propagation, ACCEL_STABLE, .false.)
  Call Propagate_slice_add('vendor_kernel', no_propagation, ACCEL_STABLE, .true., kind = VK_VENDOR)
  Call Propagate_slice_declare()
  Call check(Accel_variant_kind('propagate_slice', 'vendor_kernel') == VK_VENDOR, 'kind through a slot module')
  Call check(Accel_variant_kind('propagate_slice', 'host') == VK_CPU, 'host variant through a slot module')

  Do k = 1, size(TAGS)
     Call Accel_set_backend_label('test', TAGS(k))
     Call check(Accel_variant_kind('slot_both', 'host') == VK_CPU, 'host variant, backend '//TAGS(k))
     Call check(Accel_variant_kind('slot_both', 'dev') == VK_OFFLOAD, 'device variant, backend '//TAGS(k))
     Call check(Accel_variant_kind('slot_direct', 'a') == VK_OFFLOAD, 'declared directly, backend '//TAGS(k))
     Call check(Accel_variant_kind('slot_plain', 'tracked') == VK_CPU, 'no host/device meaning, backend '//TAGS(k))
     Call check(Accel_variant_kind('slot_given', 'g') == VK_VENDOR, 'kind given, backend '//TAGS(k))
  Enddo
  Call check(Accel_variant_kind('slot_both', 'nosuch') == 0, 'unknown variant')

  Call Accel_slot_kinds(n, slots, has, placed)
  Do i = 1, n
     If (slots(i) == 'slot_both_places') Call check(has(VK_CPU,i) .and. has(VK_OFFLOAD,i), 'host implementation seen')
     If (slots(i) == 'slot_plain') Call check(.not. placed(i), 'a selection slot has no place')
  Enddo

  Call Coverage_write(6, .true.)                            ! host backend: the SLOT KINDS box, read by ctest
  If (n_bad == 0) Write(*,'(A)') 'slot-kinds: OK'
contains
  Subroutine no_propagation(G, n, nfl, nw, t, dir)        ! offered only, never called
    Integer, intent(in) :: n, nfl, nw, t, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
  End Subroutine no_propagation

  Subroutine check(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    If (ok) return
    n_bad = n_bad + 1
    Write(*,'(A)') 'slot-kinds: FAILED '//what
  End Subroutine check
End Program slot_kinds
