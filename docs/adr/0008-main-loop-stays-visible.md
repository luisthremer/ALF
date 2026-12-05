# The main loop stays visible in `main.F90`

To make the Monte Carlo algorithm obvious, all set-up moves into an init module (`QMC_init`, `QMC_finalize`), but the
bin and sweep loop stays in `main.F90` exactly as it is, with a comment per section. Hiding it behind a `Run_bin`
routine was rejected: the reader opens `main.F90` to see the algorithm. The final form is chosen by comparing two
prototypes side by side.
