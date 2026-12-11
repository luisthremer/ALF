! #186: the analysis stops (non-zero exit) for N_skip = -1.
Program skip_rebin_fail
  Use ana_mod, only: Check_skip_rebin
  Implicit none
  Call Check_skip_rebin(-1, 1)
  write(*,*) 'ERROR: not stopped'
End Program skip_rebin_fail
