# Preserve random streams across scheduling and restart

Accepted for Phase B, 2026-12-18. Extends [ADR 0004](0004-speed-settings-only-in-acceleration-file.md).

**Context.** Selecting a generator can change the trajectory at fixed seed. A restart needs enough information
to reproduce the next draw even when the walker moves to a different position in a group.

**Decision.** Phase A isolates the existing Fortran generator behind a compatibility adapter. Phase B adds
`rng` in the acceleration file because it selects an implementation. Record its effect on reproducibility.
For fresh runs `auto` initially selects `fortran`. Explicit `philox` uses Philox4x32-10 with a versioned mapping
from seed input and persistent ID to a disjoint stream. Any later change to `auto` requires a separate decision.
Continuation restores the recorded generator and state. A conflicting choice fails. Only an explicit configuration
import in the run input starts a new stream from saved fields and rebuilds dependent state.

**Consequences.** Validate the complete restart inventory before changing any walker. Keep legacy Fortran files
where the existing mapping and format suffice. Report legacy runtime compatibility limits. Otherwise use versioned
text or HDF5 with separate format and RNG versions, walker ID, complete state including any partially consumed
block or saved variate, fields and compatible caches. Reject unknown or damaged records. Never reseed on restore,
even for a valid leading zero. The format follows the state automatically.
