# Extend the existing device variants across resident walkers

Accepted for Phase A, 2026-12-18. Extends [ADR 0001](0001-algorithm-written-once-behind-slots.md)
and [ADR 0011](0011-device-coverage-report-and-strict-setting.md).

**Context.** One call to a slot can still launch individual kernels for each walker. A separate grouped update
with a host copy of G at every slice duplicates the algorithm and makes the transfer part of every sweep.

**Decision.** Give the existing device state and numerical operations a walker dimension. Width one preserves
the single-walker behaviour. For supported groups, keep fields, G, phases, stacks and measurement buffers resident
through the bin. Propagation, updates, stabilisation and measurements use grouped kernels and suitable batched
linear algebra through the existing adapters. Keep the order of dependent operations within each walker.

**Consequences.** Budget the actual allocation shapes before starting. Track validity and outstanding operations
per walker and flavour or an equivalent disjoint range. Count named transfers through `device_memory_mod`.
Report execution width separately from host assistance. Only actual grouped device work counts as batching.
A supported loop remains labelled as such. Apply existing refusals and strict coverage semantics. Confirm each
claimed backend with real offload, replay and transfer evidence. Measure speed separately from correctness.
