# tools/

Helpers around ALF that are not part of the program, its build or its tests.

| Path | What it is |
|---|---|
| `Mathematica/` | Mathematica notebooks for the Wick decomposition of higher-order correlation functions (dimer-dimer, cotunnelling; Documentation appendix "Wick", `Prog/model/predefined_obs/Predefined_Obs_Dimer_mod.F90`) |
| `doxygen/Doxyfile` | Doxygen configuration; run from the repository root: `doxygen tools/doxygen/Doxyfile`, output in `build/doxygen/html` (CI job in `.github/workflows/doc.yml`) |
| `license_header.py` | writes the ALF license header into a new source file (`add`) and checks new files for it (`check`, CI job `license_headers`) |
| `lint_new_code.sh` | Fortitude lint of changed Fortran files, fails only on new hits (CI job `lint_fortitude`, `CODING_CONVENTIONS.md`) |
| `files_for_arxiv2.sh` | collects the documentation sources into an arXiv submission folder (old helper, "no warranties") |
| `manager_tools/` | the owner's status and idea files and the network graph tool of the agent workflow (`AGENTS.md`) |
