# Spike 2: all of M5 in one go (throwaway, branch spike2/m5-all-in, base 794ff5db)

Request (Luis, 2026-12-25), short: one sweep for every model and feature of the directive of 2026-12-25 at every width; every
step on the device in a generic version without vendor, no step falls back to the host; exactly one CPU path (the default), one
walker = group of one; acceptance, phase and order of steps each in one file; two groups really at the same time on the
device; old separate GPU route deleted; CPU default bit for bit, no physics changes. Just write; one commit per step, each must
build; no tests written; after each commit strict_s1.py (against 794ff5db) and cmp.py (GPU=host, all models) in the background;
on failure find the commit and fix it. Only this Mac, push nothing, nothing to GitHub, touch no other worktree.

Checks: `$WF/agent-work/spike2-m5-all-in/{tb.sh,cmp.py}`. GPU=host = OpenMP target regions on the CPU of this Mac: mapping errors,
real concurrency on a card and speed are INVISIBLE here. Say so in the report.

## Design: the engine in Prog/montecarlo/device/
- `dev_group_t`: everything of one walker group on the device, explicit object, no module arrays (two groups at once).
  G(n,n,nfl,nw); fields sig(nop,lt,nw); U(n,mc,nw,nfe,side), V, L (always LOG scales), det; stack SU,SV,SL,Sdet(..,nstm).
- Kernels get arrays as explicit-shape dummies, `map(OMP_DEV_ALLOC: ...)`, OMP_TARGET_TL on each target region.
- Propagation = chain of small factors; left products parallel over columns, right products over rows, any operator size.
- UDV: QR of the unscaled columns in the order of log norm + L. New L(i) = log|R_ii| + L(perm i). One device scheme for every
  STAB build (the flags choose the CPU storage only). Green: split scales as STAB3/LOG; gives phase and log|det| (global, HMC, MALA).
  Projector: U only (n x n_part), G = 1 - U_R (U_L^H U_R)^-1 U_L^H.
- Local update: tile blocks (gather, chain of decisions by vertex_rules.inc, flush). S0 not slice-local: blocks of one visit.
- Global tau / MALA on a slice: full-G kernels with a backup of G; whole-lattice moves: rebuild the stack, restore the rejected.
- Decisions of whole moves: one host function for all moves (shell), from the numbers of the device.
- One host thread per group in flight.

## State (2026-12-25, done; report given)
Commits: SP2-1/2 frame, SP2-3 one slot interface + engine behind every slot + old route deleted, SP2-4 acceptance only in
`move_decision_mod`, phase only in `weight_phase_mod`, SP2-5 every update at every width + MPI/tempering, SP2-6 groups at the same
time (`group_schedule_mod`), SP2-7 observables on the device, SP2-8 leftovers of the old route in Libraries deleted.
Reused from the first spike: 3030506b, 82b6649c, 624ab74d, the idea of group_schedule_mod (f413785e).

- The shell never knows a device: `group%ctx%G(n,n,nfl,nw)` is the mapped array; a device variant finds its `dev_group_t` by
  `lanes(1)%logical_id`. A GPU build offers only device variants, a CPU build only host ones.
- One LU of T' = D_R< V_R V_L D_L< + (1/D_R>) U_R^H U_L (1/D_L>) gives all four Green functions, phase and log|det|.
- Observables: the calls of the Predefined_Obs helpers are recorded at set-up. A formula that reads G itself: G of the group is
  copied to the host once per measured slice (reason in the coverage box).

Results (scripts and outputs in `$WF/agent-work/spike2-m5-all-in/`), GPU=host only:
- strict_s1 (no fast-math): 34 of 34 identical except the settings line `walker_sync` in `info` (slot deleted), so the tool says "differs".
  With ALF's normal flags 32 of 34: the weight of sequential and global-tau MALA changes in the last digit (shared rule), no output file changes.
- cmp.py: every model and width passes except hmc, hmc-ltau: `Det_vec` of the restart cache holds the total in entry 1, the CPU N parts; the sums agree.
- Mz U=8 beta=4 Ltau=1 (4x4, 8x8): over the own cap 1e-5 of cmp.py (3.4e-5, 1.4e-4), below the documented rule (7.9e-4, 3e-3). Against an accurate run
  (Nwrap=5) the device is closer than the CPU in 12 of 14 files on 4x4, in 4 of 14 on 8x8; its largest error is smaller in both.
- conc.py 68 of 68 identical, at_once >= 2.

Open: no real card, no GPU=offload build, vendor backends (cuda, oneMKL not even compiled); groups at the same time refused there
(`la_concurrent`). Collective moves (global, HMC, Langevin, global MALA) take the walkers of a group one after the other. One launch
per vertex step, no vertex blocks. 26 files of testsuite use deleted modules. USE without ONLY in dev_measure, dev_obs_plan, dev_stack.
