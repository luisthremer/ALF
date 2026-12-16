# tools/

Helpers around ALF that are not part of the program, its build or its tests.

| Path | What it is |
|---|---|
| `alf-run.sh` | starts a detached, time-boxed job and records its log, exit code and notes under `$ALF_WORK` (default `.scratch/` in the main checkout) |
| `alf-wait.sh` | waits for a local job (`file`), a remote job (`remote`) or a PR head (`pr`, using the current checkout or `$ALF_RUNNER`) and prints a short result |
| `hooks/agent_guard.py` | hook for AI agent sessions (Claude Code: `.claude/settings.json`; Codex: `.codex/hooks.json`): refuses a new Markdown file outside the fixed list of `testsuite/Build.tests/check_ai_docs.py` and a push to `ALF-QMC/ALF`; `--selftest` is the ctest `agent-guard-selftest` |
| `Mathematica/` | Mathematica notebooks for the Wick decomposition of higher-order correlation functions (dimer-dimer, cotunnelling; Documentation appendix "Wick", `Prog/model/predefined_obs/Predefined_Obs_Dimer_mod.F90`) |
| `doxygen/Doxyfile` | Doxygen configuration; run from the repository root: `doxygen tools/doxygen/Doxyfile`, output in `build/doxygen/html` (CI job in `.github/workflows/doc.yml`) |
| `license_header.py` | writes the ALF license header into a new source file (`add`) and checks new files for it (`check`, CI job `license_headers`) |
| `fortitude.toml` | the Fortitude rule set (rules 1-5 of `docs/CODING_CONVENTIONS.md`), used by `lint_new_code.sh` |
| `lint_new_code.sh` | Fortitude lint of changed Fortran files, fails only on new hits (CI job `lint_fortitude`, `CODING_CONVENTIONS.md`) |
| `files_for_arxiv2.sh` | collects the documentation sources into an arXiv submission folder (old helper, "no warranties") |
