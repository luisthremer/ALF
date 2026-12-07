# Replay test (seam S2), ticket #16 — notes for #17 and the slot tickets

Branch `cm/dev/readability-16`. Code: `Prog/replay_mod.F90` (new), harness `testsuite/GPU.tests/gpu_replay.py` (ctest
`gpu-replay`, GPU=host builds; tempering cases in CI job `gpu_host_tempering`), device job `testsuite/GPU.tests/replay_helma.sbatch`.

## How it works
- Switch: environment variable `ALF_REPLAY=record|replay`, read in `replay_mod` at the first decision (`Replay_init`).
  **Temporary** — ticket #17 moves it to the debug namelist: replace the `get_environment_variable` in `Replay_init` by the
  namelist value, keep `replay_mode` (−1 unread, 0 off, 1 record, 2 replay). It is the only env read of the module.
- Every Metropolis decision draws its random number `r` as before, then `if (replay_mode /= 0) call Replay_decision(site, Weight, r)`,
  then the old test `Weight > r`. Record: writes `site toggle weight` to `replay_decisions[_<rank>].txt`, `r` untouched. Replay:
  reads the next line, writes `site forced own weight` to `replay_check[_<rank>].txt`, sets `r = -huge` (accept) or `+huge`
  (reject). Off: one integer test per decision; S1 bitwise identical (checked on Start, GPU=host active/disabled and GPU=none).
- Device-side decisions (vertex blocks, `gpu_vxblock_mod`, weight only on the device): `Replay_force(site, vrw(5,v))` right after
  the draw replaces the uploaded random number; works unchanged for the native CUDA/SYCL block kernels (they compare against vrw(5,v)).
- Sites (code in the record): 1 local update (Upgrade2 for every variant of the slot local_update, gpu_update_mod site_update, vertex blocks), 2 sequential
  MALA, 3 global-tau MALA (Wrapgr_mod), 4 tempering exchange, 5 global move (Global_mod), 6 HMC / global MALA (Langevin_HMC_mod).
  A different site or end of file in replay = "decisions out of sync": the run stops.
- **A new slot variant that takes or moves a decision must call `Replay_decision`/`Replay_force` at the same point in the
  random-number order**, else the replay stops out of sync (that is the intended alarm).
- Harness per case: warm host run -> confout becomes confin (stored configuration); record (host, ALF_GPU_DISABLE=1); replay (GPU
  path); null (host, Nwrap halved, same decisions). One sweep per bin, so `*_scal` lines are sweeps; tolerance rule of
  `gpu_e2e.tolerance_rule`; confout byte-identical for discrete fields. Controls: `fault-upd*` (must be rejected), `abort-short`
  (cut record: run must stop), `invert-mz` (inverted decisions are taken: acceptance sums to 1).
- Langevin has no decision: the replay forces nothing there (chain kept short, confout under the rule).
- For #17: S4 should also test `ALF_REPLAY=bogus` -> clear stop (the module already stops with "ALF_REPLAY=... invalid").

## Known limit (fixed by #52: `configure.sh ... REPLAY` builds an optimised binary that reads `replay` only): the replay existed only in debug builds (PR #34 review, 2026-12-06; for the speed phase)
Since #17 the switch `replay` is a key of the debug namelist, which only a debug build (`configure.sh ... DEBUG`, `-DALF_DEBUG`)
reads; `gpu_replay.py` prints "skipped" without `--debug-build`. A production build cannot replay. Every device replay of
spec #2 ran on DEBUG builds (same optimisation flags, plus the `#ifdef ALF_DEBUG` hooks). The production build of the
integration tip c019aa12 was checked with `gpu_e2e.py` instead (device path against the host path of the same binary, same
seeds, confout byte-identical, tolerance rule): SuperMUC 572479 and A30, GPU_LEDGER.md. A speed-phase change that is only in
the production build (code under `#ifndef ALF_DEBUG`, or a kernel the debug hooks keep from being used) is not covered by the
replay: run `gpu_e2e.py` on a production build too.
