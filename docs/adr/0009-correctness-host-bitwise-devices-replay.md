# Host path bitwise identical; other backends checked by replay within the tolerance rule

Device results cannot match the host bit for bit: vendor BLAS block their sums differently, device reductions add in
a tree, and the device QR is pre-pivoted. Changing the host summation order would not help and would break identity
with today's code. We decided: every change keeps the host path bitwise identical; other backends must meet
`docs/ai/phase2/GPU_TOLERANCE_RULE.md`, checked in three levels: each variant against the host variant (CI on
`GPU=host`, scheduled jobs on real devices); a replay test per model and simulation type that starts from a stored
configuration and forces the host run's accept/reject decisions, compared sweep by sweep; and a statistical
production check per changed backend before a merge.

## Amendment 2026-12-05: refactors that merge duplicated arithmetic

Status: accepted by the steering session in the owner's name 2026-12-05, for owner review on his return.

Under the production flags (`-O3 -ffast-math`) gcc contracts (FMA) and reassociates floating-point expressions
according to the code around them, so the same arithmetic gives different last bits once it sits in another routine
(ticket #22: one shared Upgrade2 replaced two copies of the decision code that gcc had compiled differently,
KNOWN_ISSUES T22-1). For refactors that merge duplicated arithmetic into one routine, the host check is:
- S1 bitwise with `-fno-fast-math -ffp-contract=off` on both builds (strict-flag S1:
  `testsuite/Build.tests/strict_s1.py`, CI job `strict_s1`), plus
- identical accept/reject decisions under the production flags (`ALF_TRACE_UPDATES` traces), plus
- production round-off of at most 1e-14 relative in every output.
Pure moves and renames stay bitwise under the production flags, with no exception.
Bitwise is checked with the gcc S1 (production flags for pure moves, strict flags otherwise); builds with other
compilers (nvfortran, ifx, the MI210 compiler) are checked by the tolerance rule (steering 2026-12-06, G12).
