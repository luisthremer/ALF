# Continue with changed parameters and warn

Accepted for Phase B, 2026-12-22 (#340). Changes [ADR 0014](0014-random-stream-continuity.md) and
[ADR 0015](0015-continue-from-the-published-set.md) in one point: a changed model or update parameter no
longer stops a continuation.

**Context.** A restart set stores the identity of the model and of the update settings. Until now every
difference between the stored identity and the parameters of the new run refused the start. The owner's
decision is that users take responsibility for the scientific validity of continuing with different
parameters. This includes changing `Nwrap`.

**Decision.** Continue from a valid restart set with compatible fields, even across model or update changes.
Warn in the parameter set's `info` with old and new values. Keep the saved streams, owners and progress.
Rebuild dependent state as described in [Model and cache identities](../ai/DESIGN.md#model-and-cache-identities).
Retain the previous Langevin step when only the stabilisation interval changes. Refuse an incompatible
lattice or field layout, missing or surplus walkers, damaged or incomplete data and any conflict with the
existing random stream rules.

**Consequences.** The user decides which bins to analyse together and when to equilibrate again. A stored
force, determinant or other derived quantity that no longer fits the new parameters is never reused: it is
validated against the saved layout, dropped and computed again.
