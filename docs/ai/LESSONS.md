# Lessons: mistakes we made and the rule that prevents each one

Owner (2026-12-02): "we at least should learn from our mistakes, so note down the mistakes and that we don't repeat them
in the future." This file is a record: rows are never deleted, and a row is added when a mistake is found. The rules that apply
today are in `AGENTS.md` and [`WORKFLOW.md`](WORKFLOW.md); where a lesson names an older rule, those two files win. Each lesson has: what happened, what it cost, the rule now.

## L1. A scope limit for one step became a permanent gap (decision D3)

- **What happened.** D3 (26 Nov): "P2.4 step 1 covers Hubbard only; other models keep the CPU path through gpu_supported,
  they come in P2.6." P2.6 then ported the updates and features of the other models, but nobody put their observables and
  the tau pass on the plan. `gpu_tau_setup` switches the whole device tau pass off unless the model has device tau
  observables, so every model except Hubbard ran the time-displaced pass on the host, and every model except Hubbard (and
  Kondo equal-time since P2.11) downloaded G at every measured slice.
- **Cost.** GPU speed-ups held for Hubbard only; Kondo/t-V and the others stayed slow; benchmark claims were in effect
  Hubbard claims. Found only on 2 Dec. Fixed by D3.2 ("Do it for everything!", P2.17 inventory, P2.18).
- **Rule.** A decision that limits scope ("only X for now") must create, in the same step, a card for the rest with an owner
  and a phase. At every phase end the manager lists all such limits and checks each has a card. General mechanisms first:
  no per-model GPU code where a general one can do it.

## L2. A port was called done when it ran, not when it was fast (Q4d)

- **What happened.** Q4d (P2.6): "delayed/submatrix for every model first". It was implemented for non-diagonal vertices
  (Kondo, t-V, Spin_Peierls) as a per-vertex device path so slow that the GPU scheme rule (P2.6.2) made `auto` pick the
  standard update for them, while the CPU ran delayed.
- **Cost.** 27 Nov to 1 Dec Kondo/t-V ran the slowest scheme on the GPU (GPU node 0.03-0.56x a CPU node); P2.11 and P2.13
  were needed to fix it.
- **Rule (decision D5).** A GPU port or speed feature is done only when it is measured faster than the CPU path at the
  production layout (GPU node vs CPU node), or when the exception is written in the report and in KNOWN_ISSUES with a card
  to remove it. "Runs correctly" is necessary, not sufficient.

## L3. Silent host fallbacks

- **What happened.** Refused GPU features (STAB1/2, Global_moves, several AMD/Intel features) run on the CPU path, and
  Global moves / HMC / global MALA run as host sweeps with copies every sweep; only an info line says so.
- **Cost.** A user of a GPU build can run on the CPU without noticing; speed claims do not hold for these inputs.
- **Rule.** Every host fallback inside a GPU run is listed in one place (the P2.17 inventory, kept up to date) with its cost,
  printed in the info file AND to stderr once at start-up, and has a card to remove it.

## L4. `[skip ci]` on a commit that changed test input

- **What happened.** P2.12 (1 Dec) changed `Scripts_and_Parameters_files/Start/parameters` (added `N_walkers = 1`) with
  `[skip ci]` as "parameter files only". `walker_gate.py` builds its input from that template, so the gate ran one walker and
  failed. No CI ran on `-CPU`/`-GPU` until the Kondo merge found it.
- **Cost.** Both lines broken for a day; a false alarm on the Kondo merge; an extra fix and CI round.
- **Rule.** `[skip ci]` only when every changed file is under `docs/`, or is a `*.md` outside `Prog/`,
  `Libraries/`, `Analysis/`, `testsuite/`, `Scripts_and_Parameters_files/`. Anything else, including parameter templates,
  scripts and job files that tests read, needs a CI run. Never `[skip ci]` on the last commit of a push that changed code.

## L5. Docs landed directly on `-CPU` / `-GPU` instead of through `Code-modularity`

- **What happened.** Benchmark tables, AGENTS rules and parameter files were committed directly to the CPU and GPU lines
  while older `Code-modularity` commits still conflicted with them (AGENTS.md, Prog/main.F90, ROADMAP.md).
- **Cost.** The lines diverged; the next merge from `Code-modularity` will conflict and needs manual resolution.
- **Rule.** Changes meant for all lines go to `Code-modularity` first and flow down (CM -> CPU -> GPU), unless the manager
  records why not in NOTES and resolves the divergence within the same day.

## L6. Profiling hooks removed as "temporary"

- **What happened.** `Timers_mod` was removed in P2.4 step 4 (owner: temporary). P2.13 had to rebuild update timers
  (`ALF_GPU_UPROF`) to find where the time goes.
- **Cost.** A day of profiling work done twice.
- **Rule.** Keep opt-in profiling hooks (off by default, no result change) in the code; remove only measuring code that
  changes results or costs time when off.

## L7. Merging with no CI on the code

- **What happened.** The P2.11 worker's last push had `[skip ci]` on a docs commit, so the code commits before it never ran CI.
- **Rule.** Before every merge the manager checks that a green CI run exists for the last commit that changed code (`gh run
  list --branch`); if none, dispatch it (`gh workflow run tests.yml --ref <branch>`) and wait.

## L8. Destructive actions on shared clusters

- **What happened.** A copied build script deleted and rebuilt `ANTRAG_2026-11-27/build_pp` on SuperMUC (the proposal's
  build); same source, different binary (md5 changed).
- **Rule.** Workers never delete or overwrite an existing directory on a cluster; every build goes to a new directory named
  after the task and commit; build scripts refuse to write outside it.

## L9. Exceeding the WIP limit without saying so

- **What happened.** On 2 Dec three feature tasks (P2.14, P2.17, P2.18) were open at once against the owner's limit of two.
- **Rule.** Before starting a task that exceeds the WIP limit, the manager tells the owner and gets a yes for that task.

## L10. A speed trick built for one path stayed in that path

- **What happened.** Asynchronous submission, fused kernels and prefetch (`ALFSH_ASYNCBLK`, `ALFSH_BLKFUSE`, `ALFSH_BLKPF`) were
  built for the Intel submatrix update of the Hubbard model. The stabilisation and the tau pass of every model, and the update of
  Kondo, t-V and Spin_Peierls, still wait for the device at every step (P2.17: 38-43 % of the Hubbard auto sweep is sync wait).
- **Cost.** Speed-ups held for one model and one update path; found only on 3 Dec (owner question).
- **Rule.** A speed technique is built as a general mechanism (backend layer, used by every path that can use it), or in the
  same step it gets a card to make it general. Same rule as L1 for scope limits.

## D6. Observables keep their physics (owner, 2026-12-03)

Owner: "can we make sure to not change any physics in the observables?!" Every change to the GPU path, the measurement layer or
the update obeys:

1. **One definition.** An observable is defined only in the host code (`Predefined_Obs_*`, the model's `Obser`/`ObserT`). Device
   code evaluates the same formula; it never defines its own.
2. **Same chain, per model.** gpu_e2e compares device observables with the host evaluation on the same configurations
   (`ALF_GPU_NOOBS`), every covered model, Ltau 0 and 1, with the CPU-RNG setting where random numbers are drawn on the device.
3. **Thresholds fixed before the result.** Tolerances, file rules and negative controls are written in the acceptance file
   (`testsuite/gpu_reference/acceptance/NNN.json`) before the run; a change after a failing number needs the owner's OK.
4. **Every comparator has a negative control** that must fail (a planted defect at the size of a real error).
5. **CPU path unchanged.** GPU=none results byte-identical, unless the owner agreed to a rounding-level change.
6. **Production size.** Per model and release, one statistical comparison with the CPU code at a production size (acceptance,
   energy, observables within error bars), not only small-lattice tests.
