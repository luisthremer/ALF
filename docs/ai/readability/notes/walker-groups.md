# Walker groups and ownership

`N_walkers` in `&VAR_QMC` counts the walkers in a process. `walker_group_size` in the acceleration
file sets how many advance together. Its default is one and it must divide `N_walkers`.
`Walker_group_count`, `Walker_group_first` and `Walker_group_last` give the consecutive sections
of the rank's walkers. A lane identifies a position in one call. The parameter group and logical
ID identify the walker through bin output and restart.

## Passing state

- `qmc_driver_mod` sends the owner directly to exchanges, global moves or continuous updates.
  The sweep's step modules (`slice_update_mod`, `slice_stabilise_mod`, `slice_measure_mod`, `tau_walk_mod`) loop over
  individual owners or call a group-capable slot once. Existing
  refusals for multiple walkers with tempering and continuous updates still apply.
- Bind `Walker_view` to a live target. `Walker_gather` reserves every member of a group and uses
  the first member's preallocated Green functions, phases and views. Keep the enclosing target
  alive in the same order until `Walker_scatter` checks all owners and nullifies the pointers.
  A second group may use disjoint members. Never queue a view for later use.
- Flush delayed and submatrix updates at slice end. `Walker_assert_ready` checks that the stream
  and report belong to this ID. Resolve every prepared draw, proposal, rollback snapshot and
  pending low-rank update before reuse. The check cannot complete copies or repair a missing flush.
- `qmc_hooks_mod` loads and stores the device slots and brackets host sweeps. The active device
  path still refuses group widths above one. See the [slot guide](../../codemap/accelerate.md).

## Shared state to review

| Resource | Lifetime and reason for sharing |
|---|---|
| Model operators, field layout, group size, replay mode | Common to the run after setup. Per-walker fields, proposals and continuous caches live with their owner. |
| Observable directory | One entry per local logical ID. It points at each owner's raw bins until teardown. A single walker uses the rank bin directly. Multiple walkers pool raw data before rank normalisation. |
| Intrinsic generator | The legacy wrapper restores, draws and saves inside one named critical section. Complete words and pending tickets belong to their walker. |
| Files, timers and totals | The rank owns I/O units and clocks. Each walker produces decisions, traces and raw counts. Check all writes at bin and shutdown boundaries. |
| Device arrays, library handles and queue | A serial slot leases the width-one mapping. Verify owner and revision, wait for queued users and finish restores before reuse, remap or teardown. Device launches and transfers count rank work. |

`walker-ownership` checks direct selectors and aliases. Review aliases passed through helpers,
pointer targets in derived types, asynchronous completions and all error paths by hand.
`345-walker-work-*`, `walkers-gate`, `walker-group-*` and the [reference comparisons](../../codemap/build.md)
exercise interleaving, refusal and restart. These checks do not certify concurrent sweeps.
