# Import a configuration in the same folder as the restart set

Accepted for Phase B, 2026-12-22. Amends the import rule of
[ADR 0015](0015-continue-from-the-published-set.md).

**Context.** A warm-up can leave a complete set in the folder where measurements will
start. Copying all its files takes space. Leaving the original manifest current would
make a later start select the warm-up over a newer plain checkpoint.

**Decision.** Continue the published set by default. Allow an explicit
`Restart_import_configuration = .true.` in the same folder if all parameter sets agree,
the source is complete and the walkers and fields are compatible. Ask for new seeds:
refuse seeds that would repeat the streams of an imported Philox run, and warn otherwise,
because ALF cannot verify them. Require every participating folder to be clear of
measurements and plain inputs and outputs. Import
only the fields. Start new streams, counters, caches, adaptation and statistics.

After validation and before measurements, set aside the recovery copies as
`confout.manifest.import.previous` and `confout.manifest.import.start`. Check both
moves for dangling links and collisions before moving either copy. Rename
`confout.manifest` to `confout.manifest.import` and sync the directory. A continuation
before that rename restores any copies already moved. The first new publication takes
precedence and saves the import source as `confout.manifest.start`. If both manifests
remain after a kill, continue the newer published set and finish the rotation. Refuse
another import, an equal or older publication, plain files or active recovery copies
beside both manifests.

**Consequences.** While only the import source remains, never start fresh. With the
switch off, require complete plain inputs and no unmoved plain output. With it on,
refuse to import beside plain files because they may be newer. Keep the source until
the user retires it after a verified plain continuation.

While `confout.manifest.import` remains, each group creates `confout.import.partial`
in its folder before writing plain checkpoints. Remove it only after the checkpoint
and step record renames finish. A marker in any participating folder blocks plain
continuation even after the move script. To retry the original import, move all plain
checkpoints and measurements aside. An accepted retry clears the marker.
The [publication protocol](../ai/DESIGN.md#checkpoint-selection-and-publication)
covers process interruption. Recovery does not undo measurement appends.

**Reversal.** Finish recovery with this build before reverting the in-place import
change. Older builds ignore `.import` and the marker. Give them a separate copy of the
desired complete checkpoint with matching parameters and measurements. Follow ADR 0015
for a separate configuration import.
