# Continue from the published restart set

Accepted for Phase B, 2026-12-22. Extends [ADR 0014](0014-random-stream-continuity.md).

**Context.** ALF commits all walkers together by publishing one manifest after a completed
bin. Requiring a script to move every file before the next start adds another sequence of
interruptible operations. Existing job folders can also hold older scripts that leave a
set untouched. Reading older inputs after such a move can repeat measurements.

**Decision.** In a run with `confout.manifest`, always continue directly from the files it
names. Reject an invalid set collectively. Never select a backup automatically. Preserve
the starting set until the next segment publishes its first checkpoint. Keep the existing
scripts and startup rules for plain checkpoints.

**Consequences.** A fresh run needs a new folder. Import fields in a separate folder under
plain input names without the manifest. Otherwise plain output from an import and the
source set could both claim to be current after a kill. A published set always supersedes
plain inputs left by an earlier import. Both recovery commands in the
[publication protocol](../ai/DESIGN.md#checkpoint-selection-and-publication) leave later
measurement bins in place. The walker and manifest formats are unchanged.

**Reversal.** Revert the later commits that touch this start or its texts, newest first, then
the single merge commit for this decision with `git revert -m 1`. PR 414 lists them. Keep ADR
0014 and the codecs. To resume with the script-based build (`ad514d70`), use its matching script on the
published set before launching that build. Work on a copy with the current manifest and its
listed files, parameters and matching measurements. Keep the recovery copies separately.
In the other direction, a published set from that build works directly. If its script
already moved the set, with ALF stopped rename the prefix `confin` back to `confout` on
each listed numbered file in its own folder, then on the root manifest last. Preserve
every suffix. Use a separate copy to avoid collisions and finish every rename before launch.
