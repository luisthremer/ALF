# Brief for every implementer of spec luisthremer/ALF#2 (wave 1)

- Integration branch: `cm/dev/readability-integrate` (local branch in this repo, also on `origin` = the fork
  luisthremer/ALF). Its worktree is /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/readability-integrate - do not
  edit or check out anything there.
- Your branch: `cm/dev/readability-<ticket>`. Start: in your worktree, `git checkout -b cm/dev/readability-<ticket>
  cm/dev/readability-integrate` (or `git reset --hard cm/dev/readability-integrate` if your worktree is on
  another base). Confirm with `git merge-base --is-ancestor cm/dev/readability-integrate HEAD`.
- Read first: `AGENTS.md` (code rules, commit style, bug classes A/B/C, checks), the ticket
  (`gh issue view <n> -R luisthremer/ALF --comments`), the spec (#2) only where the ticket is unclear,
  `GLOSSARY.md`, `docs/adr/`, `docs/ai/DESIGN_PRINCIPLES.md`, `docs/ai/CODEMAP.md` as needed.
- Bitwise check (seam S1): `docs/ai/codemap/build.md` section 2. Reference = `cm/dev/readability-integrate` at the
  commit you started from.
- Coding style: `ponytail` skill, level `lite`. Build with the `tdd` skill unless your brief says otherwise.
- No canvas branch (owner removed it 2026-12-05). Commit on your branch; one thing per commit; commit style from
  AGENTS.md; docs-only commits carry `[skip ci]`. Do NOT push, do NOT merge into the integration branch, do NOT touch
  `Code-modularity-GPU-luis` or any other line, do NOT close or comment on issues. Never push to ALF-QMC/ALF.
- Bugs found on the way: classify and record in `KNOWN_ISSUES.md` per AGENTS.md. Class A: stop and report "blocked".
- Before you report done: `git merge cm/dev/readability-integrate` into your branch (it may have moved), resolve,
  rebuild, re-run the checks.
- Final message (short, this is the only thing the manager reads): branch, tip commit, what you ran (build variants,
  ctest, bitwise result), what you did NOT run or could not verify, open questions, any KNOWN_ISSUES entries.
- Shared notes for later implementers: write findings that others will need (e.g. how the build finds files) to
  /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.readability-notes/<topic>.md (outside the repo).

## Update 2026-12-05 (owner mandate)
- Report at most 10 lines.
- Builds/ctest may run on `ssh melmac` (at most 48 cores, shared, never delete or overwrite existing directories).
- Tickets with a real-device acceptance line: follow the cluster rules in STATE.md (same folder) and add every job
  to docs/ai/readability/GPU_LEDGER.md. Device order: Intel (SuperMUC-NG Ph2, SYCL), then NVIDIA, then AMD.
- Check the S1 variants a change touches: if you move or edit GPU code, include GPU=host; MPI code -> MPI,
  Tempering, PP; stabilisation -> STAB3 and LOG.
- macOS firewall dialog for MPI test binaries (owner away, nobody clicks it): run local MPI tests on loopback only
  (MPICH: `export MPIR_CVAR_NEMESIS_TCP_NETWORK_IFACE=lo0` / `-iface lo0`, host `localhost`), or run MPI ctest on
  melmac. If a test still hangs on it, record it as environment-blocked in KNOWN_ISSUES and say so. Never change
  firewall settings.
- melmac: copying code there with scp was refused by the permission classifier (#9). Run checks locally unless you have a way that is allowed; do not try to work around a refusal.
- configure: pass options as separate words (`source configure.sh GNU noMPI GPU=host NO-INTERACTIVE`); a quoted "noMPI GPU=host" silently builds plain noMPI. Check the build log for -DMPI / -DALF_GPU.
- Scratchpad: work only in your own sub-folder (scratchpad/t<ticket>); never delete or overwrite another folder there.
