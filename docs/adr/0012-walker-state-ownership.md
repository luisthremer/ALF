# Each walker owns its state and its measurements

Accepted for Phase A, 2026-12-18. Extends [ADR 0005](0005-walker-groups.md).

**Context.** Swapping fields into a module variable works only while one walker has exclusive use of the model.
A thread-local selector still ties a walker's identity to where it runs. A shared accumulator can hide two errors
that cancel in a pooled bin.

**Decision.** Pass the required state explicitly. A stable walker ID identifies the fields, generator state, Green
function, determinant phases, UDV stack, pending updates, rollback data, replay position and persistent caches.
Each walker allocates its own complete set of enabled observables, including signs, weights and counts, for the bin.
A group can store these in disjoint slices. Shared model data is read-only during parallel work. An execution
context may reuse temporary storage only after the last operation completes and pending updates have been applied.

**Consequences.** Model routines receive the fields and measurement destination they use. This changes the model
interface. Optional state costs memory only when enabled. Finish device writes before combining raw contributions
in stable ID order at bin end. Normalise once through the existing output path. Averaging walker means would give
the wrong answer for unequal counts. Keep the existing rank reduction and review any change in summation order
under [ADR 0009](0009-correctness-host-bitwise-devices-replay.md).
