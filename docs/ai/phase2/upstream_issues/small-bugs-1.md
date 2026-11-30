# Upstream issue drafts, small-bugs-1 (not filed)

All nine bugs exist on ALF-QMC/ALF master (224d0aa1, checked 2026-11-30). `gh issue list` / `gh pr list` (587 issues, 77 PRs): no issue or PR tracks any of them; #663 (tempering, odd number of parameter sets) is related to L5 but a different bug. Fixes: fork branch `cm/dev/small-bugs-1`.

## MK1: Makefile: test_compiler_set breaks when ALF_FC has two words

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Makefile:41 and :46 (master 224d0aa1)

`test_compiler_set` uses `[ -z ${ALF_FC} ]` and ``[ ! `command -v ${ALF_FC}` ]`` unquoted. configure.sh sets `ALF_FC="mpiifort -fc=ifx"` for ifx with MPI; the shell then prints `[: binary operator expected` and the compiler test does not test the compiler.

**Suggested fix:** Quote the first test; check only the first word of ALF_FC (`set -- ${ALF_FC}; command -v "$$1"`).

## W1: configure.sh: ifx -std08 prints ~150 warnings #5268

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** configure.sh:202 (INTELLLVMUSEFULFLAGS, used at 389, 474, 494)

With ifx, `-std08` warns `#5268: Extension: The line is longer than 132 characters` for every long source line.

**Suggested fix:** Add `-diag-disable=5268` to INTELLLVMUSEFULFLAGS (ifx only).

## CI1: Terminate_on_error: output lost before MPI_ABORT (flaky ctest 41-check-phase-fail)

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Libraries/Modules/runtime_error_mod.F90:125

`MPI_ABORT` ends the process without the Fortran I/O cleanup, so buffered output (stdout to a pipe) can be lost. The ctest that expects the phase message under mpiexec fails intermittently.

**Suggested fix:** `flush(error_unit)` and `flush(output_unit)` before `MPI_ABORT`.

## Z8: 'Switch to LOG is required.' for absurd but finite inputs

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Prog/udv_state_mod.F90:263 (check at 259-260)

ham_U = 1e5, ham_T = 1e200, ham_chem = 1e5 or a continuous field of 1e3 overflow the scales; the stop message points at the build (LOG) instead of the input.

**Suggested fix:** Name extreme parameters as the likely cause in the message (stop condition unchanged).

## Z10: Namelist read errors stop with the bare runtime message

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Prog/QMC_runtime_var_mod.F90:855, 905, 907; Prog/parse_ham_mod.py:301-302

`READ(5,NML=VAR_QMC)` etc. have no IOSTAT. A missing namelist stops with `End of file`, naming neither file nor namelist.

**Suggested fix:** Use IOSTAT/IOMSG and stop with file, namelist name and message.

## Z12: nint(Beta/Dtau), nint(Theta/Dtau) trap before the range checks

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Prog/Hamiltonians/Hamiltonian_{Hubbard,Kondo,Hubbard_Plain_Vanilla,LRC,tV,Z2_Matter,Spin_Peierls}_smod.F90 (e.g. Hubbard:243-244)

In builds with `-ffpe-trap=invalid,zero,overflow` Dtau = 0, Dtau = 1e-300 or Theta = 1e9 stop with SIGFPE in the `nint` before `Validate_Ham_Variables` can print its message.

**Suggested fix:** A helper that checks Dtau > 0 and the quotient range before the division and returns the same `nint` otherwise.

## Z13: Beta not a multiple of Dtau is accepted silently

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Prog/Hamiltonian_main_mod.F90:1100-1116 (no check anywhere)

Ltrot = nint(Beta/Dtau): Beta = 1, Dtau = 2 simulates beta = 2 with return code 0 and no warning.

**Suggested fix:** Warn (stderr and info file) if abs(Ltrot*Dtau - Beta) > 1e-10*Beta; same for Theta.

## L5: Tempering start-up messages

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Prog/main.F90:246-247

With 3 MPI processes and mpi_per_parameter_set = 2 the message says `mpi_per_parameter_set is not a multiple of total mpi processes`, the reverse of the problem. A missing Temp_<n> directory ends in a raw `Cannot open file`; extra Temp_ directories are ignored silently. (Related but different: #663.)

**Suggested fix:** Correct the message; stop naming the first missing Temp_<g>; warn about extra directories.

## L3: Default-integer overflow in COMPARE and in the tempering GR count

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** Libraries/Modules/mymats_mod.F90:703, 726; Prog/Global_mod.F90:381

`XMEAN/DBLE(N*M)` overflows for N*M > 2^31-1 (Ndim >= 46341); `n_GR = size(GR,1)*size(GR,2)*size(GR,3)` overflows for Ndim >= 32769 with N_FL = 2 and is passed as an MPI count. Sizes far above today's runs.

**Suggested fix:** `DBLE(N)*DBLE(M)`; compute the count in 8 bytes and stop with a message if it exceeds an MPI count.

