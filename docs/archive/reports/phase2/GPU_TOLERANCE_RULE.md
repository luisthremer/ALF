# GPU-vs-CPU tolerance rule (P2.4 step 3)

One rule for every GPU-vs-CPU comparison (`testsuite/GPU.tests/gpu_e2e.py`, `tolerance_rule()`; `docs/ai/phase2/p25_runs/p25_run.py` calls the same function):

$$\mathrm{tol} = \max\bigl(10^{-11},\; 100\,\overline{\mathrm{PG}}_{\mathrm{CPU}},\; 30\,\mathrm{null}\bigr), \qquad \text{compared quantity } \frac{|x-y|}{\max(1,|y|)}\ \text{per number of every output file except } \texttt{confout}.$$

- $\overline{\mathrm{PG}}_{\mathrm{CPU}}$: mean "Precision Green" of the CPU-only run (`ALF_GPU_DISABLE=1`), as before.
- null: largest scaled difference between two **CPU-only** runs of the same case, same binary and seeds, `Nwrap` halved (1 -> 2). The harness runs this extra CPU
  run itself (`null_edits()`, `null_level()`); with a projector and `Nwrap > Thtrot + 1` the null keeps `Nwrap >= Thtrot + 2`, because the other side of `Thtrot + 1`
  moves the host `Tau_p` (a different measurement, not round-off). It is the round-off floor of the case itself, so no per-case table is needed: `TOL_FLOOR` is gone.
- Cases without a numeric comparison (inactive, abort) run no null pair. The Precision Green *max* and the GPU run's own Precision Green are not used (they would hide a worse device path).
- Negative controls (`ALF_GPU_FAULT=upd|obs`, `ALF_GPU_FAULT_TAU=prop|blocks`) must be **rejected by this rule**: some file beyond the case's tol (they run the null pair too).
  Measured on GPU=host: scalar faults 1e-3 .. 6e-2 against tol 1.6e-8, tau faults beyond tol as well; stop-controls (`perm`, `det`) abort the run.

Why: the campaign (396 cells: H100, MI210, melmac GPU=host; Hubbard Mz/SU(2), Kondo, tV, Spin_Peierls; std/dly16/sub16; L = 4 .. 32) shows no clean size law, but the CPU
round-off floor of a case tracks the GPU-CPU difference. The previous `max(1e-11, 100 PG)` plus per-case floors failed 65/396 cells (worst 20x).
Data: `fork/rd/sim-campaign` 828c3cbd, `docs/ai/phase2/campaign/tol/*.tsv`; check script `campaign/tol_rule_check.py`, output `campaign/tol/rule_check.txt`.

Result on the 396 cells: 384 pass, **12 above (worst 2.6x)**, in 5 groups, all listed as G9 in `KNOWN_ISSUES.md` (GPU 43 .. 216x above the CPU null; cause: the pre-pivoted device QR, same family as G7), not hidden by a wider constant:
H100 hub-su2 L24 scal (x3 schemes), H100 kondo L8 scal (x3), H100 sp L12 scal sub16, melmac GPU=host kondo L8 scal (dly16, sub16), MI210 hub-mz L32 eq (x3).
In the CI e2e set (4x4 / 6x6 / 12x12, 40 numeric cases) every case passes; tol ranges 1e-11 (SU(2), tV, Kondo-small) .. 1.6e-8 (Mz) .. 2e-7 (pv-projector, null 6.9e-9) and 2e-3 for the unstable `su2-nwrap50` (as before: PG 2e-5).
Caveat: for Mz cases the rule is wider than the old one (1.6e-8 against 4.4e-9 at 4x4), because 30 x null exceeds 100 x PG there; it still rejects every injected fault.
