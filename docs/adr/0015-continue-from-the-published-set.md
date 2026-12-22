# Continue from the published restart set

Accepted for Phase B, 2026-12-22. Extends [ADR 0014](0014-random-stream-continuity.md).

**Context.** ALF commits all walkers together by publishing one manifest after a completed
bin. Requiring a script to move every file before the next start adds another sequence of
interruptible operations. Existing job folders can also hold older scripts that leave a
set untouched. Reading older inputs after such a move can repeat measurements.

**Decision.** In a run with `confout.manifest`, by default continue directly from the files it
names. Reject an invalid set collectively. Never select a backup automatically. Preserve
the starting set until the next segment publishes its first checkpoint. Keep the existing
scripts and startup rules for plain checkpoints.

**Consequences.** A fresh run needs a new folder. An explicit configuration import can
reuse a published set in place after removing measurements and plain checkpoints.
Only after acceptance does rank zero set aside both recovery copies, rename the
manifest to `confout.manifest.import` and sync the directory. This prevents a kill from
making the old run current again or allowing a fresh start.
A new published set wins even during rotation of the import
source to `.start`. Plain output keeps the source separate until the user retires it.
A temporary marker prevents ALF from reading a mixture of old and new inputs if a script
moves a partial plain checkpoint. The recovery commands in the
[publication protocol](../ai/DESIGN.md#checkpoint-selection-and-publication) leave later
measurement bins in place. The walker and manifest formats are unchanged.

**Reversal.** Revert the in-place import change first, then the later commits that
touch the direct start or its texts, newest first. PR 414 lists them. Revert the direct
restart merge with `git revert -m 1 b363700d`, keeping ADR 0014 and the codecs.
Older builds ignore `.import`. Finish recovery with this build first, then copy only the
desired complete checkpoint and matching measurements into a clean folder.
To resume with the script-based build (`ad514d70`), use its matching script on the
published set before launching that build. Work on a copy with the current manifest and its
listed files, parameters and matching measurements. Keep the recovery copies separately.
In the other direction, a published set from that build works directly. If its script
already moved the set, with ALF stopped rename the prefix `confin` back to `confout` on
each listed numbered file in its own folder, then on the root manifest last. Preserve
every suffix. Use a separate copy to avoid collisions and finish every rename before launch.
