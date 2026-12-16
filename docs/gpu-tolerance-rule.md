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
