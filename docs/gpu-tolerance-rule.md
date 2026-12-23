# Tolerance rule for device runs against the host variant

Device results cannot be bit for bit equal to the host variant: vendor BLAS block their sums differently, device
reductions add in a tree and the device QR is pre-pivoted (ADR 0009). Every comparison of a device run (or a `GPU=host`
run of the device path) with the host variant therefore uses one rule, implemented once in
`testsuite/GPU.tests/gpu_e2e.py` (`tolerance_rule()`) and used by `gpu_e2e.py` and the replay test `gpu_replay.py`; the
case runner `gpu_cases.py` applies the same rule.

## The rule

Per number of every output file except `confout`, the compared quantity is $|x-y|/\max(1,|y|)$, and it must not exceed

$$\mathrm{tol} = \max\bigl(10^{-11},\; 100\,\overline{\mathrm{PG}},\; 30\,\mathrm{null}\bigr).$$

- $\overline{\mathrm{PG}}$: the mean "Precision Green" of the host run (device path disabled, `gpu_disable = .true.`).
- null: the largest scaled difference between two host runs of the same case, same binary and seeds, with `Nwrap`
  halved. It is the round-off floor of the case itself, so no per-case table is needed. With a projector and
  `Nwrap > Thtrot + 1` the null keeps `Nwrap >= Thtrot + 2`, because the other side of `Thtrot + 1` moves the host
  `Tau_p` (a different measurement, not round-off). The harness runs this extra pair itself.
- `confout` (the field configuration) must be byte-identical, since both runs take the same accept/reject decisions.
  HDF5 files are compared with `h5diff -d tol`, never byte by byte (they carry creation times).
- Cases without a numeric comparison (device path inactive, run stops) run no null pair. The maximum of Precision Green
  and the device run's own Precision Green are not used: they would hide a worse device path.

## Weights of single updates

The rule above is for the numbers of output files. A replay also records the weight (acceptance ratio) of every single
update, for the host run and for the device run of the same decisions. These weights are judged by their own rule,
decided by the owner on 2026-12-23 (issue #402). For every recorded update of every walker, with host weight $w_h$ and
device weight $w_d$, the raw error is $|w_h-w_d|/\max(1,|w_h|)$ and the clipped error is $|\min(1,w_h)-\min(1,w_d)|$
(the acceptance probability). The host pair is the pair of the null: the host run and the host run with `Nwrap` halved,
same decisions.

1. Largest value: the largest raw error must not exceed
   $\max\bigl(10^{-11},\; 100\,\overline{\mathrm{PG}},\; 30\,\mathrm{null}_w\bigr)$, where $\mathrm{null}_w$ is the
   largest raw error of the host pair. The largest clipped error has the same limit with the largest clipped error of
   the host pair.
2. Bulk: the 99 % quantile of the raw error must not exceed 10 times the 99 % quantile of the host pair. The quantile
   is taken over all recorded updates of all walkers of the run in one sorted list of $n$ values: the value at position
   $\lfloor 0.99\,n\rfloor$ counted from 0, without interpolation.

Unchanged next to it: no decision differs, the checkpoints are equal and the output files are within the rule above.

Why. Weights were first judged with the limit of the output files. That compared the largest of 20480 single values
(8x8 sites, 4 walkers, 2 sweeps) with 100 times a mean, and with the null of the observable files instead of the null
of the weights. The weight error grows by a factor 2 to 3 per time slice after a stabilisation and is reset by the next
one, so its largest value sits in the last slices before a stabilisation (in the 8x8 Mz cases on the card always the last one) and is a
rare tail value: in the case below the host run has a mean Precision Green of $1.8\cdot10^{-11}$ and a maximum of $4.2\cdot10^{-8}$. Measured:

- Job 580697 (Intel Max 1550, 4x4 and 8x8, Hubbard Mz and SU(2), both generators, fresh and warmed starts, four walkers
  in groups of 1, 2 and 4): the 8x8 Mz case with Philox and a fresh start missed the former limit, 1.21 of it at width 1
  and 1.26 at widths 2 and 4, in 1 or 2 of 20480 updates; the host pair reached 0.99. A second host build (GNU, another
  CPU) differs from the host of the job by 1.45 of that limit on the same trajectory, with identical decisions.
- Host runs alone (GNU, `GPU=host` build, the same 8x8 Mz case, 32 seed sets per generator): the host pair crossed the
  former limit in 7 of 32 sets with the Fortran generator and 9 of 32 with Philox (22 to 28 %).
- With the rule above, job 580697 has 192 of 192 trajectories within it: largest value at most 0.083 (raw) and 0.092
  (clipped) of the limit, bulk at most 1.69 of the allowed 10. The 192 are not independent: they are 16 different cases
  (the two `Ltau` settings give the same weights, forced and natural decisions too, and width 4 equals width 2). A wrong
  device update (`gpu_fault = "upd"`, same 8x8 case
  on `GPU=host`) gives a raw error of 0.16 against a limit of $1.3\cdot10^{-7}$.

- Seeds not seen before the rule was fixed (job 581018, Max 1550, the 8x8 Mz case, fresh start, four new seed sets, both
  generators, widths 1, 2 and 4, forced and natural decisions): 48 of 48 trajectories within the rule (16 different
  score rows), largest value at most 0.32 (raw) and 0.49 (clipped) of the limit, bulk at most 1.77 of the allowed 10; no
  decision differs. One of these sets, with the Fortran generator, is above the former limit again: 2.16 of it at width
  1 and 2.26 at widths 2 and 4 (6 of the 48 trajectories), where its host pair reached 0.24. So the former limit is
  missed with either generator, and there the device run carries the larger error.

What it costs. For the Mz cases of job 580697 the limit of the largest value is 2 to 30 times wider than the former one,
and it varies between seed sets, because the largest value of a host pair varies (by a factor of about 50 over 32 seed
sets). Condition 2 is there for that reason: the bulk is stable, so a general loss of accuracy of the device variant
stays visible. The constants 30 and 10 were chosen after the data of job 580697 had been seen; they are the owner's.

Where it is applied. To the kept weight records of the device comparisons of walker groups (issue #402), with a
scorer of that job package. In the test suite `gpu_replay.py` prints the largest weight difference only, and one test,
`gpu-resident-replay` (`testsuite/walkers/resident_science.py`, `check_forcing`), still judges the largest raw weight
error of its own small fixed-seed cases (4x4, Mz and SU(2)) with the limit of the output files. That is the former limit,
for the Mz cases the stricter one; the test passed on the Max 1550 (job 580697). It is kept as it is until it is moved to the rule of this section.

Open:

- 12x12 and 16x16 were not run with this rule.
- In the host-only runs Philox walkers crossed the former limit 1.4 to 1.75 times as often as walkers of the Fortran
  generator. It shows in host pairs too, so it is not the device arithmetic; it is not explained.
- The device variant is less accurate than the host variant: run on a CPU (`GPU=host`, GNU) its error alone is 1.7
  (width 1) to 2.2 (width 2) times the host's in the median of the last slice before a stabilisation; on the Max 1550
  the 99 % value of its error alone is 0.95 to 1.26 times the host's for the 8x8 Mz cases and up to 1.6 at 4x4 (each
  run measured against the run with `Nwrap` halved; this is not the factor of condition 2).

## Negative controls

Every check is shown to reject a wrong device path: the fault injections of the debug namelist (`gpu_fault = "upd"`,
`"obs"`, and `gpu_fault_tau = "prop"` or `"blocks"`) must give some file beyond the case's tolerance. Measured on `GPU=host`: scalar faults
$10^{-3}$ to $6\cdot10^{-2}$ against a tolerance of $1.6\cdot10^{-8}$; the tau faults are beyond it too; the faults that
must stop a run (`gpu_fault_stab = "perm"` or `"det"`) stop it.

## Why this form

A campaign of 396 cases (H100, MI210 and `GPU=host`; Hubbard with Mz and SU(2), Kondo, tV, Spin_Peierls; standard,
delayed and submatrix updates with `N_delay` 16; L = 4 to 32) showed no clean law in the system size, but the round-off
floor of the host run of a case follows the device-host difference. The earlier rule, $\max(10^{-11}, 100\,\overline{PG})$
with per-case floors, failed 65 of the 396 cases (worst by a factor 20). With this rule 384 pass and 12 lie above it (worst
by a factor 2.6), in five groups listed as G9 in `KNOWN_ISSUES.md` (H100 hub-su2 L24 scalar, 3 schemes; H100 kondo L8 scalar, 3 schemes; H100 Spin_Peierls L12 scalar submatrix 16; melmac `GPU=host` kondo L8 scalar, delayed 16 and submatrix 16; MI210 hub-mz L32 equal-time, 3 schemes): there the device is 43 to 216 times above the host
null, caused by the pre-pivoted device QR. They are reported, not hidden by a wider constant.

In the CI set (4x4, 6x6 and 12x12, 40 numeric cases) every case passes; the tolerance ranges from $10^{-11}$ (SU(2), tV,
small Kondo) over $1.6\cdot10^{-8}$ (Mz) to $2\cdot10^{-7}$ (projector) and $2\cdot10^{-3}$ for the deliberately
unstable case `su2-nwrap50` (Precision Green $2\cdot10^{-5}$). For Mz cases the rule is wider than the earlier one
($1.6\cdot10^{-8}$ against $4.4\cdot10^{-9}$ at 4x4) because $30\,\mathrm{null}$ exceeds $100\,\overline{PG}$ there; it still
rejects every injected fault.

Data: campaign `sim-campaign` 828c3cbd, tables `campaign/tol/*.tsv` and the check script `tol_rule_check.py` (tag `archive/docs-raw-results`, path `docs/ai/phase2/campaign/`); the campaign README is `docs/archive/reports/phase2/campaign/README.md`.
Earlier text of this rule (P2.4 step 3, same content): `docs/archive/reports/phase2/GPU_TOLERANCE_RULE.md`.
