# How the build finds sources in sub-folders (ticket #4, for #5 and #6)

Branch `cm/dev/readability-4` (tip 7ade727e, merged with integrate 9aedeecf). Short version: **`git mv` a source into any sub-folder and the build, the
dependency generator, the test suite and CI keep working, as long as file names stay unique.** Objects, `.mod`
files and archives stay where they are today (flat), so nothing that links objects needs to change.

## Makefiles

- `Prog/Makefile`: `VPATH := $(shell find . -type d ! -path '*/.*')`. `SRCS` names sources **without the folder**
  (`qmc_sweep_mod.F90`, not `montecarlo/sweep/qmc_sweep_mod.F90`); make finds them through VPATH. Objects
  (`qmc_sweep_mod.o`) and `.mod` files stay in `Prog/`. Do not add folders to `SRCS` entries.
  - The compile rule adds `-I.`, so a source in a sub-folder still finds the generated headers in `Prog/`
    (`git.h`, `git_status.h`, `Hamiltonians_interface.h`, `Hamiltonians_case.h`).
  - Other `#include`s are found only in the includer's own folder (cpp rule): keep `Predefined_Obs_mod.F90`
    and `Cotunneling_dimer_obs.F90` in the same folder (or the observables split removes the include).
  - `Hamiltonians/LRC_mod.F90` and the Hamiltonian smods keep their `Hamiltonians/` path (from `SRCS` and
    `parse_ham.py`); that still works. **Moving `Prog/Hamiltonians/` itself is NOT covered**: `parse_ham_mod.py`
    hard-codes `Hamiltonians/Hamiltonian_<name>_smod.F90`, `Prog/Makefile` cleans `Hamiltonians/*`, the
    testsuite globs `Prog/Hamiltonians/*.o` (Lowrank.tests) and names `Prog/Hamiltonians/...` (Lowrank.tests,
    Prog.tests e2e), and the docs/user scripts point there. Leave that folder where it is or plan that move
    separately.
  - `__FILE__` in a moved file becomes `sub/folder/x.F90` (error messages only, not results).
- `Libraries/Modules/Makefile`: `VPATH := $(shell find .. -type d ! -path '*/.*')`, i.e. **all of
  `Libraries/`** (siblings of `Modules/` like `Libraries/common/`, `Libraries/accelerate/backends/cuda/` work,
  and so do sub-folders of `Modules/`). `SRCS` and the special rules (`entanglement_mod.o`, `alf_vxb_*.o`,
  `alf_la_hip_shim.o`, `alf_hip_*.o`, `linalg_sycl_shim.o`, `libalfsb.so`, `libfakeintel.so`) name sources
  without folders. `modules_90.a`, `libalfsb.so`, `libfakeintel.so` and all `.mod` files stay in
  `Libraries/Modules/` (ALF_INC/ALF_LIB, testsuite, Analysis and job scripts point there; keep the Makefile there).
  - `SRCINC` (= `-I` every Libraries folder) is passed to the C/C++/CUDA/SYCL rules that include
    `alf_vxb_body.h`, so `backends/shared/alf_vxb_body.h` is found from `backends/<tech>/`.
  - Not adapted: the hand-run targets `lattices_x86-64.so` / `lattices_armv8.4-a.so` (literal file names in the
    recipe; not used by any build or CI). Fix them if you move those lattice files, or drop them.
- `Libraries/libqrref/Makefile`: same VPATH over `Libraries/`, so the reference QR `.f` files may move (e.g. to
  `Libraries/linalg/...`); `libqrref.a` stays in `Libraries/libqrref/`.
- `Analysis/Makefile`: only the one simulation source it compiles, `Predefined_Latt_mod.F90`, is found anywhere
  below `Prog/` (`vpath`). The Analysis sources themselves are NOT sub-folder aware yet (moving maxent /
  Fourier / histograms into `Analysis/jackknife|maxent/` needs the same two lines there: VPATH +
  `gen_deps.py --search .`). Note also `Analysis/Makefile` lists object/mod names explicitly in `tidy`.

## gen_deps.py

`Prog/gen_deps.py --search <dir> <sources...>`: a source given without a folder is looked up below `<dir>`
(hidden folders skipped); found 0 or 2+ times -> error, make stops (`.deps.mk` is written via `.deps.mk.tmp`, so a
failed run never leaves a half file). Output (OBJS, MODS, rules) uses the names as given, so `.deps.mk` is
byte-identical for today's files (checked for Prog, Libraries/Modules, Analysis) and does not change when a
file moves. Sources given with a folder (`Hamiltonians/...`) are used as-is. Test:
`testsuite/Build.tests/gen_deps_subfolders.py` (ctest `gen-deps-subfolders`).

**Name clash rule:** a copied-instead-of-moved file, or two files with the same name anywhere in the tree
(`Prog/` incl. `Hamiltonians/Not_supported/`, or `Libraries/`), stops the build. Use `git mv`.

## Test suite (CMake)

Unchanged and needs no change for moves: it links objects by flat path (`Prog/control_mod.o`, ...), reads `OBJS`
from `Prog/.deps.mk` (Exact, MALA, GPU, Prog e2e), globs `Prog/*.o`, and uses `-I Prog -I Libraries/Modules` for
`.mod` files; all stay flat. Only the `Prog/Hamiltonians/` paths above would break.

## CI (.github/workflows/tests.yml)

- Convention checks select files with `git ls-files -- 'Prog/*.F90' 'Libraries/*.F90'`; in git pathspecs `*`
  also matches `/`, so sub-folders are included. `Libraries/Modules/*.F90` was widened to `Libraries/*.F90`.
- Exclusions are folder-independent globs: `:(exclude,glob)Prog/**/Hamiltonians/**`,
  `Prog/**/Not_supported/**`, `Prog/**/Operator_mod.F90`, `Prog/**/matTypes_mod.F90`; the BLAS check adds
  `Libraries/**/Mat_subroutines_mod.F90` and `Libraries/**/mymats_mod.F90` (if #6 moves Mat_subroutines into
  `Prog/model/`, the `Prog/*.F90` set covers it). File sets checked identical to before for today's tree.
- STOP lint is `grep -r` over the repo: already recursive. Doxygen (`doxygen/Doxyfile`) is `RECURSIVE = YES`.
  (`Prog/Doxyfile` is a legacy local file with `RECURSIVE = NO`; not used by CI.)
- Hard paths still in CI: only `Prog/ALF.out` (binary stays).

## Local check hints (Mac)

- ctest -j6 under load is flaky: `43-prog-checks-fail-field0` (KNOWN_ISSUES CT1) and `gpu-state-e2e` (CT2);
  rerun alone before you suspect your move.
- GPU=host `ALF.out` runs on the Mac can hang with the default thread count (QCF1): use `OMP_NUM_THREADS=1`
  for the S1 Start-run comparison.
- After a move, `make cleanall` uses the new `.deps.mk`; delete stale objects of removed sources by hand
  (`Prog/*.o` is globbed by Lowrank.tests, a stale object breaks its link).

## Things #5 / #6 must still do themselves

- New CI check for #6 (linalg must not use accelerate): not added here.
- AGENTS.md "What goes where" still says "`Prog/` (flat, no sub-folders)"; #5 replaces that rule.
- `docs/ai/codemap/*` and READMEs name file paths; update after moving.
