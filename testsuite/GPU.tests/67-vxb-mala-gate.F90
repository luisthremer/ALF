! Seam S4 of the vertex-block gate (ticket luisthremer/ALF#51, KNOWN_ISSUES T39-1): gpu_vxb_on refuses sequential MALA by itself.
! A vertex block draws the proposals of a whole slice up front, which sequential MALA (a force-driven move of one vertex, made
! inside the sweep) cannot use. Today this is safe only because MALA sweeps run on the host and never reach the gate.
! The gate must say no when Sequential_MALA is set, with a reason, and must not say no for another reason than MALA when it is not.
Program Test_vxb_mala_gate
  Use QMC_runtime_var, only: set_QMC_runtime_default_var, set_Sequential_MALA
  Use gpu_vxb_mod, only: gpu_vxb_on, Vxb_refusal
  Implicit none
  Character (len=200) :: why
  Logical :: on
  Integer :: n_fail
  n_fail = 0
  Call set_QMC_runtime_default_var()
  ! without MALA the gate has no objection of its own
  If (Vxb_refusal(why)) then
     Write(*,*) 'FAIL: refusal without Sequential_MALA: ', trim(why); n_fail = n_fail + 1
  Endif
  ! with sequential MALA it refuses, whatever the other conditions are, and names the reason
  Call set_Sequential_MALA(.true.)
  If (.not. Vxb_refusal(why)) then
     Write(*,*) 'FAIL: no refusal with Sequential_MALA'; n_fail = n_fail + 1
  Else If (index(why, 'MALA') == 0) then
     Write(*,*) 'FAIL: reason does not name MALA: ', trim(why); n_fail = n_fail + 1
  Endif
  on = gpu_vxb_on(.true., 0)
  If (on) then
     Write(*,*) 'FAIL: gpu_vxb_on is .true. with Sequential_MALA'; n_fail = n_fail + 1
  Endif
  If (n_fail == 0) then
     Write(*,*) 'vxb-mala-gate OK'
  Else
     Write(*,*) 'vxb-mala-gate FAILED:', n_fail
     Stop 1
  Endif
end Program Test_vxb_mala_gate
