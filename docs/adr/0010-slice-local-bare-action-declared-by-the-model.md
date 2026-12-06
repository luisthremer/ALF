# The model declares whether its bare action is slice-local

Status: accepted by the owner 2026-12-07 (ticket luisthremer/ALF#39, spec #37, proposed 2026-12-06). With it: the
vertex-block gate is to refuse sequential MALA explicitly (KNOWN_ISSUES T39-1).

The vertex-block update is the same Markov chain as the sequential single-field update: vertices are visited one after
another in the same order, each accept/reject uses the Green function of the current state, and only proposals, random
numbers and bare-action ratios are drawn before the slice (checked against the code 2026-12-07).

The device vertex-block update draws all proposals of one time slice, with their bare-action ratios `ham%S0`, before
any of its updates. That is exact only if the ratio of a proposal does not depend on other fields of the same slice;
a model with such a coupling (Z2_Matter: matter field and flux plaquettes of one slice; LRC: long-range Coulomb term
of all fields of one slice) needs the per-vertex update, where each ratio is computed after the earlier updates.
Until now general code chose the vertex blocks by the model names Kondo and tV. We decided: the model declares the
property, and general code reads only the declaration.

- **Name:** `S0_slice_local`, a public, protected logical of `Hamiltonian_main` (glossary: slice-local bare action).
- **Meaning:** `.true.` promises that `ham%S0(n,nt,Hs_new)` depends on no field of slice nt other than field n;
  fields of other slices may enter (Spin_Peierls couples a phonon field to the same field at nt ± 1).
  `nsigma%flip` needs no declaration: it depends on the field's own value for every field type (`Fields_flip`).
- **Default:** `.false.` (always correct, possibly slower). `Init_Ham_Variables` and `Clear_Ham_state` reset it, so
  a model that says nothing gets the per-vertex update.
- **Who sets it:** the model, in its `Ham_set`, with a comment that says why it holds. Set at 2026-12-06 in Hubbard
  (S0 of a field depends on that field only), Hubbard_Plain_Vanilla, Kondo, tV (no S0: `S0_base` = 1) and
  Spin_Peierls (nt ± 1 only); not set in Z2_Matter and LRC. Hubbard and Hubbard_Plain_Vanilla do not reach the vertex
  blocks today (diagonal vertices take the submatrix update, and flavour reconstruction is refused); the declaration
  records a fact about their bare action, not a path.
- **What else the vertex blocks rely on** (the declaration covers only S0; the rest holds for every model today, and a
  change to one of these points needs the vertex-block gate revisited):
  1. the proposal `nsigma%flip(n,nt)` depends only on field n's own value (`Fields_flip`, all field types);
  2. no per-vertex model hook other than S0 enters the ratio, except `weight_reconstruction`, which the gate refuses
     (flavour reconstruction keeps the per-vertex update);
  3. the sequential MALA move runs on the host, outside the vertex-block pass;
  4. the host `nsigma` holds the current fields of the other slices when the pass draws its proposals: an S0 that reads
     slices nt ± 1 (Spin_Peierls) reads them on the host (`gpu_vxb_pass`); true because the fields of a pass are written
     back to the host after the pass, before the next slice.
- **Who reads it:** the dispatcher of the device local update (`gpu_vxb_on` in `gpu_vxblock_mod`), together with the
  kernel limits (rank, operator size, flavours) that stay where they are.
  When it refuses the vertex blocks for this reason it says so in the info file ("GPU vertex blocks (P2.13): OFF, the
  bare action is not slice-local"), so the device coverage report (#40) can name it.
- **The probe:** test `testsuite/Prog.tests/70-S0-slice-local` (one ctest per model of `Hamiltonians.list`). On random
  fields and three slices, for every ordered pair (a, b) of fields of one slice it compares the ratio of a proposal for
  b before and after a has changed (the up-front order of the vertex blocks against the sequential order). A model
  that declares `.true.` and shows a relative difference above 1e-12 fails. Planted defect: declaring Z2_Matter
  slice-local makes the probe fail.

Considered and rejected: keeping the name list (a new model cannot get the fast update without editing general code,
and extending it needs reading every model's S0); a start-up probe instead of a declaration (data-dependent: a probe
can miss a coupling that appears only for some fields or parameters, so it can check a declaration but should not make
it); speculate-and-verify on the host with roll-back of the block (model-free and exact, but needs block-state
roll-back that is neither built nor measured; a candidate for Z2_Matter and LRC in the speed phase).

Consequence: the probe is test-only and data-dependent too; a model whose coupling vanishes at the default parameters
of the probe (as Spin_Peierls' S0 is 1 without phonon couplings) needs parameters that switch it on in the test.
