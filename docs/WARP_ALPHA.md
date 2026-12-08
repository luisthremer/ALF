# ALF Warp alpha notes

An alpha is a technical version of ALF Warp (the GPU work of this fork), tagged on `Code-modularity-GPU-luis` with the
development files still in (spec luisthremer/ALF#82). It is the base for fixing the known issues, the testsuite and the
pipeline. **It is not a release and not for production runs.** Later alphas (1.1, 1.2, ...) are added below.

## warp-1.0-alpha1 (2026-12-08)

The integration branch `cm/dev/coverage-integrate` (pull request luisthremer/ALF#68, spec #37 device coverage and
spec #49 ALF Warp 1.0) merged into `Code-modularity-GPU-luis`, not cleaned.

What was checked:
- The full ctest on the host build: GNU noMPI, GNU MPI and the host build of the device code (`GPU=host`), on a
  MacBook; counts and reruns in the text of pull request #68.
- Real devices by hand only (no GPU in CI, KNOWN_ISSUES CI-1): replay, end-to-end and coverage runs on the A30
  (nvfortran) and the Max 1550 (SuperMUC-NG Phase 2) per ticket, recorded in `docs/ai/readability/GPU_LEDGER.md`;
  release gate round 6 (pull request #78) at a9c4aa85, before the last merges.

Limits:
- The release gate is **not green** (round 6 verdict RED): `54-fuzz-baseline` fails with ifx and nvfortran (RG1),
  `exact-enum-vs-qmc` times out on the A30 (RG2), the testsuite does not build for the Max 1550 (T20-1), the A30
  exact-diagonalisation check was not run (RG3), and the gate's planted-defect runs must be repeated for the
  current gate version (RG4).
- **AMD is untested**: GPU=amd was only compiled for the last tickets, not run; its class A rows R2 (OpenMP target kernels wrong in full runs) and
  R4 (NaN in `SpinZ_tau` with `LOG`) stay open.
- Known issues are open: every row with status open in `KNOWN_ISSUES.md` holds for this alpha.
- GitHub CI did not run on the merge commit (CI exception until the release candidate, KNOWN_ISSUES CI-4).
- Not for production: use it to test and to fix, not for results to publish.
