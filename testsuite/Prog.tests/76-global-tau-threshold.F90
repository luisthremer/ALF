! KNOWN_ISSUES M8 (ticket #107): the threshold below which Wrapgr_Random_update skips a global tau proposal.
! Expected values from ALF master (Prog/Wrapgr_mod.F90, Wrapgr_Random_update): "Zero = 10D-8" (= 1e-7) and
! "If ( T0_Proposal_ratio > Zero )": a proposal is attempted only for T0_Proposal_ratio > 1e-7.
! Code-modularity had Zero = Eps_small (1e-10), so ratios in (1e-10, 1e-7] were attempted (1e8333e3).
! usage: 76-global-tau-threshold
Program global_tau_threshold_test
  Use Wrapgr_mod, only: Wrapgr_tau_move_attempted
  Implicit none
  Integer, parameter :: n = 8
  Real (Kind=Kind(0.d0)) :: ratio(n)
  Logical :: expected(n)
  Integer :: i, nfail

  ratio    = [ 1.d0,   2.d-7,  1.0000001d-7, 1.d-7,   1.d-8,   2.d-10,  0.d0,    -1.d0 ]
  expected = [ .true., .true., .true.,       .false., .false., .false., .false., .false. ]
  nfail = 0
  do i = 1, n
     if (Wrapgr_tau_move_attempted(ratio(i)) .neqv. expected(i)) then
        write(*,'(A,ES14.7,A,L1,A,L1)') 'FAIL: T0_Proposal_ratio = ', ratio(i), ' attempted = ', &
             & Wrapgr_tau_move_attempted(ratio(i)), ', master: ', expected(i)
        nfail = nfail + 1
     endif
  enddo
  if (nfail > 0) error stop 1
  write(*,*) 'PASS: 76-global-tau-threshold'
end Program global_tau_threshold_test
