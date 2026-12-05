# Host path bitwise identical; other backends checked by replay within the tolerance rule

Device results cannot match the host bit for bit: vendor BLAS block their sums differently, device reductions add in
a tree, and the device QR is pre-pivoted. Changing the host summation order would not help and would break identity
with today's code. We decided: every change keeps the host path bitwise identical; other backends must meet
`docs/ai/phase2/GPU_TOLERANCE_RULE.md`, checked in three levels: each variant against the host variant (CI on
`GPU=host`, scheduled jobs on real devices); a replay test per model and simulation type that starts from a stored
configuration and forces the host run's accept/reject decisions, compared sweep by sweep; and a statistical
production check per changed backend before a merge.
