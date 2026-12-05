# Common brief for the slot tickets (#21-#30)

Read IMPLEMENTER_BRIEF.md (with its update section), STATE.md (cluster rules), slots.md (the slot pattern from #20:
copy it), settings.md, debug.md, replay.md, lib-layout.md and prog-layout.md in this folder. Read your ticket with
its comments (`gh issue view <n> -R luisthremer/ALF --comments`): several have real-device acceptance lines added
2026-12-05. Spec stories 21-31 and 54-60, "Slot call cost", docs/adr and docs/ai/DESIGN_PRINCIPLES.md apply.
Use the `tdd` skill (seam S3: each variant against the host variant through the slot).

Gates before you report:
- S1 bitwise on the host: noMPI, MPI, GPU=host, STAB3, LOG (+ Tempering/PP if you touch their path); options as
  separate words; MPI on loopback; GPU=host with OMP_NUM_THREADS=1.
- Host speed: time a Start run before/after (median of 5); report the ratio.
- If your ticket has a device line: replay (S2) on SuperMUC-NG Ph2 (SYCL) first, then the A30 (CUDA); HIP compile on
  the MI210; pure moves byte-identical before/after on the same machine. Ledger entries in GPU_LEDGER.md.
  SuperMUC testsuite CMake has T20-1 (AOT flag split): build S3 tests by hand there.
- Device jobs: wait for them with Monitor or an until-loop and read the result before you report; never report
  while a gate is still running.
Other slot tickets run in parallel on neighbouring code. Keep to your slot; shared registries (slot list, settings
declarations, Makefile SRCS): add lines, do not reorder. Merge the integration tip before you report and re-run the
gates if it brought code. Final message: at most 10 lines.

## Bitwise rule when a slot merges duplicated arithmetic (steering, 2026-12-05; ADR 0009 amendment from #22)
Pure moves and renames: S1 bitwise under the production flags, no exception. If your ticket merges two copies of
arithmetic into one: S1 bitwise under strict flags (-fno-fast-math -ffp-contract=off), identical accept/reject
decisions under the production flags, and production round-off <= 1e-14 relative. Report all three each time.

## After #21 and #22 (2026-12-05)
- Device memory: read device-memory.md. Every host/device copy goes through `Sync_to_device` / `Sync_to_host`
  (device_memory_mod); no raw `target update` / `enter|exit data` anywhere (CI check_device_memory.py). Replay compares
  bytes per sweep with testsuite/GPU.tests/sync_bytes.json: if your change moves fewer/more bytes, say why.
- Strict-flag S1 tool: testsuite/Build.tests/strict_s1.py (--ref <sha> --head HEAD). Use it whenever arithmetic moves.
- The SuperMUC ssh master is shared by several workers: plain ssh only, your own remote sub-folder (new, never
  overwrite), ledger lines appended.
