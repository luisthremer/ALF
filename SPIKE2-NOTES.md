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

## State
- KEY IDEA: the shell keeps its slots and never knows a device. `group%ctx%G(n,n,nfl,nw)` itself is the mapped array; a device
  variant of a slot gets it as an explicit-shape dummy (present), finds its dev_group_t by lanes(1)%logical_id (registry).
  So Wrapgr_* (PlaceGR, global tau, MALA), Upgrade2, tau walk, global moves, HMC run unchanged in order and rules; only
  the numerics behind Local_wrap/ratio/accept/flush/force, Propagate_slice, Stab_apply, Tau_step_*, Measure_* differ.
- One LU of T' = D_R< V_R V_L D_L< + (1/D_R>) U_R^H U_L (1/D_L>) (D> = max(D,1), D< = min(D,1), right B1 = U_R D_R V_R, left B2 = V_L D_L U_L^H):
  GTT = U_L/D_L> T'^-1 /D_R> U_R^H;  GT0 = U_L/D_L> T'^-1 D_R< V_R;  G0T = -V_L D_L< T'^-1 /D_R> U_R^H;  G00 = 1 - V_L D_L< T'^-1 D_R< V_R;
  det(1+B1B2) = det U_R conj(det U_L) prod D_R> D_L> det T'. det H_i = -tau/conj(tau). Projector: det = V_L D_L U_L^H U_R D_R V_R, V only as det phase.
- cmp.py 794ff5db (base): only Hubbard and Plain Vanilla take the group route, all others = old mirror at w=1, stop at w>1.
- Slots to extend: Local_copy/Local_force (MALA backup and forces, Wrapgr_mod), Forces_slice + Fermion_det (slot_forces_mod; Global_mod uses
  Forces_reset instead of its own CGR/WRAPUL/phase copy), tau walk: group-level begin/slice/open/refresh/end replaces `resident`.
  Device variants find (group, lane) by lanes(1)%logical_id. walker_sync slot disappears (no mirrors). HMC/MALA/global: lanes one after the other.
