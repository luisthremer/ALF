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
- Documented limits, kept for the speed spec #45 and to be named in the beta note as well (ticket #113):
  T37-1 (Langevin, HMC and global MALA not fully on the device), T39-1 (Z2_Matter and LRC have no fast vertex-block
  device update) and RG9 (Z2_Matter on the GPUs about 60x slower than one CPU core, a consequence of T39-1).
- Class C rows closed by a decision rather than a fix (ticket #113, reasons in their `KNOWN_ISSUES.md` rows): round-off of
  `-ffast-math` (T22-1, T28-2, accepted under the ADR 0009 amendment), the pre-pivoted QR shift (G7, G9), the 2-ulp shared-GPU
  difference (T19-1), the periodic L = 2 kinetic energy (T15-1), the phase update overflow (M7), the unused analysis modules (AN1)
  and the archive tags (G4); the speed and coverage rows T22-2, T38-1, T38-4, T38-5, T44-2 stay with specs #37, #40 and #45.
- GitHub CI did not run on the merge commit (CI exception until the release candidate, KNOWN_ISSUES CI-4).
- Not for production: use it to test and to fix, not for results to publish.
