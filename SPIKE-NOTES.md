# Spike: remaining steps to the Hubbard bin in one go (throwaway, nothing is merged)

BASE = 887c794cabee6e816fe012b00a0d6864cb4e71f9 (origin tip b425eb63, already with #541, plus #539, #555, #554, #549, #548).
Started 2026-12-25 16:48. Merge conflicts: `qmc_sweep_mod` (Prepare_group: tip's call kept, Sweep_group_plan gone),
`Wrapgr_mod` (#554's file, the four Coverage_untraced calls of #548 put into it), two list files (both sides).

## Guesses, one line each
- S11: `device_memory_gb` lowers the backend's own number; without a query and without the setting one `omp_target_alloc` of the planned total decides.
- S11: the 80 % margin applies to a reported or set size, not to the trial allocation (the trial is the planned total itself).
- S11: GPU=offload loses its limits `walkers` and `philox` although neither has run on a card yet.

## S14 (blocks for a resident group)
- Guess: new optional slot operation `Local_block` with the query `Local_block_ready`; one call per slice, the blocks are inside the variant.
- Guess: block capacity is min(32, N) and fixed; no setting. The blocks depend on the vertices only, so they are cut once per direction.
- Guess: the model does not say how it reconstructs a flavour. Block_plan calls `weight_reconstruction` with three sets of test numbers and accepts only "copy" or "complex conjugate".
- Guess: a model without `S0_slice_local`, or with operators on more than 8 sites, keeps the update vertex by vertex (S15 deletes that route).
- Guess: with Philox the host computes the uniforms itself in block mode; no device window (the numbers are the same by construction, only slower).
- Guess: the tile tables are per walker (sizes, sites, positions repeated nw times), because the tile modules of S12/S13 want them so.
- Guess: the shell trace counts a block call as one call of the slot Sequential_scheme.
- Not measured: 5 launches per block, and the matrices E_row/F_col are sent for every visit and slice; a table by field value would be cheaper.

## S16 (stabilisation of a resident group through the shell)
- Guess: `Stab_run` = slot procedure if the variant has one, else its whole steps. Both branches of the shell are gone; `Stab_apply` stays null for a variant without it (test 69 asks for that).
- Guess: the phases go to the device through a new point `SYNC_PHASE` of the slot walker_sync, not inside the stabilisation.
- Guess: one module instance `stab_work` (type stab_work_t in the new group_work_mod), not one per group; two groups in flight need a second instance.
- Skipped: the interior check of the plan (advance copies of both factors, green into scratch), because it is test-only and tests were excluded.
- Left broken: tests 89-stab-group (uses the removed Stab_resident_begin / Stabilise_resident) and any test naming `gs_*`.

## S17a (measurement of a resident group)
- Guess: the slow default is all or nothing: if either the equal-time or the time-displaced plan has no device form, both are measured on the host.
- Guess: G is fetched into the host side of the resident arrays (no new buffer); four matrices per tau slice, also G00, which rarely changes.
- Guess: Langevin, HMC and global MALA still stop, because their measurements sit in another schedule.
- Width 1 was already one call after the merge of the open pull requests; only the comment changed.

## S15 (the per-vertex route of a resident group is gone)
- Guess: a model that the blocks refuse (no S0_slice_local, more than 8 sites per operator) has no resident route any more; it stops with the reason of Block_plan.
- Guess: the audit counts blocks and visits; the exact byte count of the three transfers per vertex goes without a replacement.
- Known broken, not repaired (tests are out of scope): testsuite/walkers/resident_gate.py, 62-slot-local-update-device, 85-resident, 91-rng-bench and philox_cases_mod still name gpu_vertex_uniforms or the removed counters.

## S17b (time-displaced walk of a resident group)
- The walk itself was already the shared Tau_walk after the merge; the step moved the scratch gt_* into tau_work_t (group_work_mod), owned by gpu_tau_mod.
- Guess: the two tau operations of the stabilisation (Stab_resident_tau_reset, _wrap) stay separate; they are not folded into STAB_RESET and STAB_ADVANCE.

## S19 (selection)
- Guess: one function, Execution_refusal (gpu_execution_mod), holds the list of properties. It names an issue number for each refusal; the numbers were matched by title and are not checked.
- Guess: the setting gpu_resident stays, with a new meaning: .true. demands the group route and stops with a reason; the default lets the properties choose.
- Guess: small lattices take the group route too, although the fused one-walker kernels may be faster there. The plan asks for the owner's agreement and a 4x4 measurement first; neither exists.
- Guess: MPI, projector, other Sequential_scheme values and the debug settings of the one-walker kernels keep the device mirror of one walker.
- Guess: a measurement helper without a grouped form now means the host measurement of S17a, not a stop.
- Not covered: a run whose group does not fit into device memory stops; it does not fall back to the mirror.
- Known broken, not repaired: tests that pass takes_group= or call Update_takes_group (now Update_one_call): measure_shell, shell_trace_hooks_mod, slot_kinds, 83-walker-group, 62-slot-local-update-device; accel_startup.py expects the old text for walker_group_size > 1.

## S20 (milestone run)
- No source change by the plan, so no commit. Nothing was run: phase 1 is build only, and the device part needs a card.
