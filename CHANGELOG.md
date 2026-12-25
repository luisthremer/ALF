# Log of backward compatibility changes and critical bugs

### 2026-12-25 Error bars of the analysis are smaller by sqrt((N-1)/N) (#274)

`ana.out`, `ana_hdf5.out` and the `cov_*.out` programs left out the factor $(N-1)/N$ of the jackknife variance
(Eq. `jack_error` in the documentation), with $N$ the number of bins after `N_skip` and `N_rebin`. **All error bars and
covariances they wrote before were too large**, by $\sqrt{N/(N-1)}$: 41 % for 2 bins, 12 % for 5, 2.6 % for 20, 1 % for 50.
Mean values are unchanged. To compare with old files multiply their errors by $\sqrt{(N-1)/N}$ or run the analysis again.
`Max_SAC.out` reads these errors: with new input, chi-squared is larger by $N/(N-1)$ for the same spectrum.

The analysis now also stops with a message if fewer than two bins are left, or if the average sign is zero (#275).

### 2026-12-25 `Max_SAC`: real-frequency Green function of the PH channel (#295)

The file `Green` (`Green_cl`) of channel `PH` was wrong: the part from negative frequencies had the factor
$e^{-\beta\omega}$ of the output frequency instead of $e^{-\beta\omega'}$. The spectra (`Aom*`) are correct and other
channels are not affected. Run `Max_SAC.out` again, or recompute the function from the spectrum.

### 2026-12-25 `Max_SAC`: classic spectra were shifted, continued runs repeated random numbers (#296)

- `Stochastic = .false.`: spectra were written one frequency step $(\Omega_{en}-\Omega_{st})/N_{dis}$ too low.
- `Checkpoint = .true.`: a continued stochastic run started again from the first random seed, so its bins were not
  independent of the earlier ones. It now continues the sequence and gives the numbers of one long run.
- `N_Cov = 1` with fewer bins than time slices gave NaN or meaningless spectra. The program now stops with a message.

### 2026-12-25 Renyi entropy with patches of different size for three or more flavours (#297)

`Calc_Renyi_Ent` and `Calc_Mutual_Inf` with patches that depend on the flavour (or on flavour and colour) could use one
patch twice and leave out another, if there are at least three of them and their sizes differ. **Such results are wrong**
and cannot be repaired from the bins. The same patch for all flavours, or two flavours, is not affected.

### 2026-12-25 A full disk no longer loses text bins silently (#417)

Builds without HDF5 did not check whether a bin reached the disk. On a full disk or quota **bins were lost or cut in the
middle, ALF ended with status 0** and the checkpoint counted them. ALF now takes the bin back in all files and stops with a
message; free some space, run `out_to_in.sh` and continue. The files of undisturbed runs are unchanged. To check old
data compare the number of bins of the observables.

### 2026-12-22 Changing `Nwrap` on continuation (#340)

When continuing a restart set, you may change `Nwrap`. ALF writes a warning with the
old and new values to `info` and rebuilds the stabilisation data. It still refuses any
other change to a stored model or update parameter, even alongside `Nwrap`.
Support for more general parameter changes remains open (#423).

### 2026-12-22 Restart sets continue in place (#373)

**With `confout.manifest`, ALF continues the published run by default.**
For a fresh simulation use a new folder. Philox runs and runs continuing a restart set publish
one checkpoint for all walkers at each completed bin. Start ALF directly, with no script.
Even if older plain inputs remain after an import, the published set takes precedence.
If the manifest or any file it names fails validation, ALF stops. It never silently selects
a backup or starts over.

Keep `confout.manifest` in the run root with every listed `confout_<id>.g<G>` file
(add `.h5` for HDF5). Here `id` is the walker number and `G` the generation. Leave files
in their original `Temp_<n>` folders where applicable. A higher number can mark an unfinished
write. Never mix runs or repack checkpoints. The manifest checks sizes and contents and
has no run identifier.

#### Going back

Leave the recovery copies and their files in place. With ALF stopped, to go back **one
completed checkpoint** after a normal run, use this command in the run root.

```sh
mv confout.manifest.previous confout.manifest
```

**Check the copy first.** For each file this prints name, format (`h5`: the name ends in `.h5`,
`-`: text), size in bytes and completed bins:

```sh
awk '$1=="owner" {print $5"/confout_"$3".g"$4,
     $6, $7, $9}' confout.manifest.previous
```

Every listed file must be there with that size (`ls -l`). At the start ALF also compares the
contents. If a file is missing or changed, it stops and leaves checkpoints and measurements as they are.

To return instead to the set used **at the start of the last segment** that published a
checkpoint, use `mv confout.manifest.start confout.manifest`. ALF keeps that input through
the first publication of the next segment. A fresh run has no starting set. After an
interruption check that the chosen copy names the desired bin and all its files are intact.
During publication `.previous` may be incomplete or identical to the current set.
If interrupted while replacing `.start`, look for the input in `.import` after an import
or in `.previous` after an ordinary continuation. The older `.start` may already be incomplete.

**Neither command rolls back measurements.** ALF will repeat and append the later bins.
Restore measurement files from the same checkpoint or move them aside before restarting.

#### Plain checkpoints still use the script

Without `confout.manifest` or `confout.manifest.import`, ALF continues from plain `confin_<id>` or `confin_<id>.h5`
files and starts fresh if there are none. If `confout.manifest` is missing but one of its
recovery copies is there, ALF stops instead. Default Fortran runs still write plain
`confout_<id>` or `confout_<id>.h5`. Move these to input before continuing.

| Run | Command in the run root |
|---|---|
| Serial or MPI with one parameter set | `bash ./out_to_in.sh` |
| Parallel tempering or parallel parameter sets | `bash ./out_to_in_temper.sh` |

Copy the script from `Scripts_and_Parameters_files/Start`, `Start_Tempering` or `Start_PP` into the
run root. These scripts leave numbered files alone. The supplied job templates and `Start_chain.c`
skip the move for published sets. Otherwise they prefer the tempering script if both are
present. A failed script stops the job, and a missing script does so only when plain
output needs moving. The driver skips failed entries in `Sims`, reports them and exits
with an error after processing the rest.

A continuation needs exactly the same walkers in each parameter set. Where multiple walkers per
process are supported, you can redistribute them. Two MPI ranks with `N_walkers = 2` can resume on
four ranks with one walker each or one rank with four walkers. Three ranks with one walker each
would leave a walker out and are refused. Changing the order of sums can affect the last digits of
observables. Runs writing restart sets require the same effective `NBin` across parameter sets and
stop together at the time limit.

For plain inputs ALF refuses missing or surplus walkers, leading zeroes such as
`confin_00` and both formats for the same walker. Check unused `Temp_<n>` folders for old inputs. A refused restart leaves no `RUNNING`
marker. A killed run does. Make sure that no job still uses the folder, then remove it with `rm RUNNING`. Starts may write `info` and, for builds from a Git checkout, `info_git`.

#### Continuing or starting new statistics

A continuation restores the saved generator and its state. Keep `rng = "auto"` in the acceleration
file (named by `Accel_file` in `&VAR_QMC`) or select the same generator explicitly. A conflicting request stops the run. The `seeds` file
is optional for continuation. If a model draws random numbers during initialisation, keeping the
original file preserves those draws. Without it ALF uses a fixed stream for that step and warns.

To start **new statistics from thermalised fields in the same folder**, keep `confout.manifest`
and its listed files in place.

1. Move the measurements (`data.h5`, `*_scal`, `*_eq`, `*_tau`) out of every participating
   folder. Move any plain `confin_<id>` or `confout_<id>` files, including `.h5` versions, away too.
2. Supply new `seeds` and change parameters as needed, keeping the walkers and field layout compatible.
3. Set `Restart_import_configuration = .true.` in `&VAR_QMC` and start ALF directly.
4. Switch back to `.false.` before continuing. Use the script only for plain output.

All parameter sets must agree. Parallel tempering reads this switch from the root `parameters` only.
ALF refuses the import if measurements remain. It discards the saved random stream, forces,
adaptive step and counters.

For a separate folder, for example after a warm-up with a different update scheme, supply
`parameters`, the acceleration file and new `seeds`. Copy the manifest and all listed files
unchanged, preserving subdirectories. Alternatively, leave the manifest and measurements
behind and copy just the files as plain inputs, e.g. `confout_0.g17.h5` becomes `confin_0.h5`.
Use the command under "Going back" with `confout.manifest` at its end to list the files.
Use the same switch for one run only.

Before measurements ALF sets aside the old backups as `confout.manifest.import.previous`
and `confout.manifest.import.start`, then renames `confout.manifest` to `confout.manifest.import`.
A new set takes precedence and saves the source as `.start`. Without a new set, ALF never
starts fresh beside `.import`.

* Fortran output stays plain. Check the bin and run the move script before continuing with
  the switch off. ALF refuses another import beside plain files and `.import` because those
  files can be newer. To import them, use a separate folder or archive the old set first.
* If `confout.import.partial` remains in any participating folder, the checkpoint write was
  interrupted. The script alone cannot establish matching bins. To retry the original import,
  leave the marker in place and move all measurements and plain checkpoints out of every
  participating folder. ALF removes the marker when it accepts the retry.
* To go back to the original set, stop ALF, set the switch off, put aside the new run's
  files and restore the old parameters and measurements. Then run

```sh
mv confout.manifest.import confout.manifest
```

See the [restart protocol](docs/ai/DESIGN.md#checkpoint-selection-and-publication)
for the order of recovery and how to archive the backup.

For Philox, change each walker's seed. ALF detects reuse of the corresponding seed from the Philox
run being imported. It has no list of earlier seeds. Never reuse them in later imports. Importing
the same fields twice with identical new seeds repeats the same random streams.

#### Langevin restarts after interruption

When only some parameter sets use Langevin, ALF now finishes without hanging and removes any old `Langevin_time_steps` without reading it.

Restart sets include the adaptive step. With plain checkpoints, keep `Langevin_step_<id>` beside
each walker's files. It records the steps for the starting input and the latest completed checkpoint.
**Back up the original `confin_<id>` files and step records before running the script after a kill.**
If ALF was killed after replacing `confout_<id>` but before updating the step record, it refuses the
new output because the step cannot be verified. The script can already have overwritten the old
input by then. Restore the matching original inputs and records from backup, or start new statistics
from the saved fields. A first run has no earlier input to restore. Check the measurements before
resuming from an older checkpoint.

ALF checks the file bytes. Rewriting an HDF5 file can break the match even if the data are unchanged.
Do not delete a damaged or mismatched record. Only when a record is absent does ALF use
`Langevin_time_steps`, written at normal completion. It needs one finite positive value per MPI rank,
one per line, with no blank lines, extra values or trailing commas. After a kill with older ALF
versions this file may be missing or stale. Use the import procedure above when the matching
step is unavailable.

### 2026-12-22 Philox random numbers (#373)

For fresh runs and imports, `rng = "auto"` still selects the Fortran generator on every backend.
To request Philox4x32-10, set `rng = "philox"` in the acceleration file. A restart set saves the
state needed for the next draw, including any unused Gaussian value, along with the adaptive step
and stored forces where needed. See [the restart format](docs/ai/DESIGN.md#version-2-restart-record).

* Philox requires a Hamiltonian that records its parameters for restart checks. Builds without
  a GPU backend and individual walkers with `GPU=host` support field types 1–4, MPI, tempering,
  parallel parameter sets, projector runs, `Propose_S0`, sequential, global and global-tau moves,
  Langevin, HMC and all three MALA updates. Sequential and global-tau MALA use host sweeps
  and fail strict device coverage. Multiple walkers per process remain unavailable with
  Langevin, HMC, MALA, tempering or parallel parameter sets.
* The `GPU=host` device path needs sequential sweeps, Langevin, HMC or global MALA to measure
  a bin. With sequential sweeps and device forces, HMC and global MALA rebuild the stack
  once per Philox bin so a restart gives the same proposals as an uninterrupted run.
* Resident groups and the `GPU=nvidia` device path still require a serial build, discrete
  fields and plain sequential sweeps at finite temperature. NVIDIA builds refuse continuous
  fields and continuous updates even with `gpu_disable`. AMD builds refuse Philox.
* `GPU=intel` runs Philox with one walker per process, on its host stream as with `GPU=host`
  (#421), in serial and MPI builds with plain files and the default stabilisation. Its builds
  with tempering, parallel parameter sets, HDF5, STAB1/2/3 or LOG refuse Philox before the
  generator starts.
  **On the Intel Max 1550 a build with `Devel` gives wrong results on the device**, with either
  generator (ifx run-time checks in offloaded code; jobs 580743 and 580863): use `DEBUG` or the
  production build there. What ran on that card with Philox and one walker per process,
  compiled ahead of time for the card, device against the host variant within the GPU
  tolerance rule: the whole-run cases that `restart-philox-device` registers for this backend,
  in a serial build and with 2 ranks. They are Hubbard Mz with sequential sweeps, the
  projector, `Propose_S0`, global and global-tau moves, the delayed and submatrix schemes,
  Langevin, HMC and the MALA kinds, as fresh starts and restarts; Hubbard SU(2) and
  Spin_Peierls (fields of type 4) ran with plain sequential sweeps only, no other update
  kind; an import of a configuration and a changed `Nwrap` ran with Hubbard Mz sequential
  sweeps only. Production build, job 580879: 32 serial and 31 MPI cases, 3 and 4 import and
  `Nwrap` cases, 25 pairs of a device and a host run in each layout. `DEBUG` build, job
  580878: the same 32 and 31 whole-run cases (no import case, and no changed `Nwrap` with 2
  ranks), also with the host decisions replayed on the device (no decision changed), the
  kernel checks and six fault controls; of the 671 tests of the
  complete serial ctest set 2 failed there (1 skipped). The two were no wrong result:
  `walker-replay-contract` ran two walkers with global moves, which this backend refuses,
  and `gpu-state-e2e` was cut at its 1200 s with every finished case correct; this change
  makes the first test require that refusal and gives the second 2400 s on this backend.
  Job 580863 before that: Hubbard Mz and SU(2) on a 4-site ladder and a 4×4 square lattice
  and Langevin on the ladder, serial, agreement 5e-14. Not run on the card, and not refused:
  models other than Hubbard and Spin_Peierls, `Sequential_scheme = "auto"`, an import or a
  changed `Nwrap` with anything but Hubbard Mz sequential sweeps, more than 2 ranks, a
  `REPLAY` build with one walker, a build without `ALF_INTEL_AOT=pvc` and other Intel cards:
  check such a run against `gpu_disable = .true.` first. No NVIDIA card was run.
* `GPU=intel` runs several walkers per process (`N_walkers > 1`, #402) in the serial build with
  plain files and the default stabilisation: resident groups, and individual walkers with the
  same plain sequential sweeps at finite temperature, with either generator: the scheme
  `standard` and discrete fields (types 1 and 2) on single sites. Its MPI, HDF5, STAB1/2/3
  and LOG builds refuse several walkers; without resident groups so do projector runs,
  `Propose_S0`, global and global-tau moves, the schemes `delayed`, `submatrix` and `auto`,
  continuous fields and operators on more than one site. Each of these refusals comes before
  the start is accepted (fresh start, continuation, import), with either generator. Run on
  the Intel Max 1550 only: four walkers in groups of 1, 2 and 4, the Hubbard model (Mz and
  SU(2)) on 4×4 and 8×8 sites, `DEBUG` and `REPLAY` builds. No other model, no import of a
  configuration with several walkers, no production build and no other Intel card was run.
  In that comparison (job 580697) the weights of single updates of the 8×8 Mz case with Philox
  and a fresh start missed the raw weight bound used until then: 1.21 of it with groups of 1
  and 1.26 with groups of 2 and 4, where the host run against itself reached 0.99. Host runs
  alone miss that bound in 22 to 28 % of seed sets. Weights of single updates are now judged
  by their own rule (owner's decision of 2026-12-23, section "Weights of single updates" of
  [`docs/gpu-tolerance-rule.md`](docs/gpu-tolerance-rule.md)): all 192 trajectories of job
  580697 are within it, the missed case at 0.04 of the limit. Unchanged in all 192: no
  decision differs, the checkpoints are equal and the observables are within the tolerance
  rule. Four new seed sets of the 8×8 Mz case, fresh start, both generators, groups of 1, 2
  and 4 (job 581018, same card model): 48 of 48 trajectories within the rule, largest value
  at most 0.32 (raw) and 0.49 (clipped) of the limit, bulk at most 1.77 of the allowed 10.
  One of these sets, with the Fortran generator, is above the former bound again (2.16 and
  2.26 of it). The test `gpu-resident-replay` still uses the former bound for its own small
  cases and passed on the card.
  12×12 and 16×16 sites were not run with that rule.

### 2026-12-22 Failed measurement writes and restart limits (#266, #417)

A reported failure appending a bin to `data.h5` now stops the run with an error and keeps the
previous checkpoint. ALF tries to undo the bin across all affected datasets and ranks, including
removing newly created groups. If this also fails, the message names the file, dataset and target
bin count. With parallel parameter sets and plain checkpoints, other parameter sets finish their
bins before the job returns an error. With restart sets all ranks stop together.

* ALF requires 8-byte floating-point datasets and refuses unequal bin counts **within** an observable.
  The start message gives no target bin count for observables written earlier with a different measurement history.
  It cannot detect an earlier observable that still has one extra bin after a failed append. Check
  all observables against the checkpoint with `h5ls -r data.h5`, allowing for different measurement
  histories. A full disk can also damage the HDF5 file itself.
* A kill after writing measurements but before publishing the checkpoint, including during an
  attempted rollback, can duplicate a bin on restart in either format. Check the last bin first.
* **A full disk can silently lose text measurement bins** even when ALF exits successfully and
  publishes a checkpoint ([#417](https://github.com/luisthremer/ALF/issues/417)). An HDF5 build
  with `-DOBS_LEGACY` cannot undo its text output either.

### 2026-12-22 Checked HDF5 checkpoints (#372, #265)

A failed HDF5 write of `confout_*.h5` could replace the previous checkpoint with an incomplete
file and report success. Such a failure now stops the run and keeps the previous checkpoint.
The written datasets are unchanged. Reading `confin_*.h5` is stricter: files with extra
members or attributes, soft or external links, unwritten data, or a configuration or cache
that is not stored as double precision are refused. Remove the additions, or continue from a
checkpoint written by ALF.

A run killed while it writes a checkpoint can leave `confout_*.h5.tmp.<number>`. ALF never reads
or reuses such a file; it is safe to delete.

### 2026-12-20 Random generator selection (#340)

This release introduced `rng = "auto"` (default) and `rng = "fortran"` in the acceleration
file. Both selected the Fortran generator on every backend. The `info` file records the request,
effective generator, stream and state versions, input mode and selection reason. Philox became
available with restart sets on 2026-12-22 (#373). ALF rejects versioned markers in otherwise
legacy input to prevent a false continuation.

### 2026-12-20 Partial restart inventories (#368)

A missing `confin_0` could start a fresh run even when another expected walker
had a checkpoint. ALF now checks each expected walker before initialising any
stream. To continue, supply a complete set in one format per parameter folder.
For a fresh run, keep all previous inputs separately. The legacy checkpoint
formats and the mapping of complete input sets are unchanged.

Some runtimes accepted incomplete text seed words or repeated the previous
field after a null item. HDF5 could round or saturate a seed on conversion.
ALF now checks each text word and field, including the end of the record
and any optional cache. HDF5 seed values must be integers within the native
range. A zero-field HDF5 run no longer ignores a saved configuration with
incompatible dimensions. ALF stops before using an incompatible record.
To resume, use a complete, undamaged checkpoint from a compatible runtime.

### 2026-12-20 Text restart of type-4 fields (#382)

Some Fortran runtimes rounded the continuous imaginary part of type-4 fields when writing
text checkpoints. A resumed Spin_Peierls run could then differ from an uninterrupted run
even with identical random states. On affected runtimes the writer now uses 18 significant
digits for each part of the complex value. The reader still accepts earlier files, but it
cannot recover digits already lost. HDF5 checkpoints and seed records are unchanged.

### 2026-12-20 Explicit walker arguments (#360)

Custom drivers must pass a walker or a view of a live target to each step. The activation and
selection procedures are gone. Use `Walker_assert_ready` to check ownership and completion.
For grouped slots, keep the same owners and lane order from `Walker_gather` through `Walker_scatter`.
The [model migration example](docs/ai/codemap/model.md#migrating-an-existing-model-to-walker-owned-fields-343)
covers fields, RNG and measurement destinations. The generator and file formats are unchanged.

### 2026-12-20 Walker diagnostics and decision replay (#359)

The debug replay reader now rejects malformed, truncated and unconsumed records. Regenerate
multi-walker records with one file per logical ID. Multi-rank traces now carry the rank in the
filename. Single-walker decision files, serial trace names, row layouts, checkpoints and bin files
are unchanged. See [the build guide](docs/ai/codemap/build.md) for the suffixes.

### 2026-12-20 Random draws in Hamiltonian extensions (#358)

Recompile custom Hamiltonians. In overrides of `Hamiltonian_set_nsigma`, `Global_move`,
`Global_move_log_T0`, `Global_move_tau` and `Global_MALA_move`, add `rng` after `nsigma`.
Declare `Type(legacy_rng_t), intent(inout) :: rng` from `Random_Wrap`. Use `rng%uniform()`,
`rng%gaussian()` and `rng%choose(n)` in place of `ranf_wrap()`, `rang_wrap()` and `nranf(n)`.
Pass this handle to `nsigma%flip(n,nt,rng)` and `nsigma%set(rng)`. Keep conditional draws in
the original order. Analysis programs can keep their existing generator calls.

### 2026-12-20 Random stream after a restart (#358)

A text or HDF5 checkpoint with zero as the first word of the saved Fortran random state
used to restart from the default seed. For exact continuation, resume from the original
affected checkpoint using the same Fortran runtime. Previously written checkpoints need
no conversion. A fresh zero in the `seeds` file still selects the historical default.

### 2026-12-20 HMC and Langevin restart caches (#347, #264)

Check earlier runs that reused a checkpoint after changing the Hamiltonian or editing the fields.
A stale force can bias the first update. A stale or non-finite determinant can cause repeated HMC
rejections, even when the run finishes normally. Recompute affected runs from a trusted configuration.

The existing text and HDF5 formats are unchanged. The solver now verifies the optional cache against
the loaded fields and current model, taking one extra force pass at restart when needed. Missing or
inconsistent cache data trigger the uncached calculation. An invalid or incomplete
`Langevin_time_steps` file now stops the run. Supply one finite positive step per rank.

On device, a continuous restart rebuilds the stack with the same variant as the preceding update.
This removes the last-bit discrepancy seen in split `GPU=host` Langevin runs with `Ltau=0` (#273).
On runtimes that round continuous fields to 16 significant digits, the text writer now uses
the existing cache precision for type-3 fields. Old files remain readable. Digits already
lost when an earlier checkpoint was written cannot be recovered.

### 2026-12-19 Incorrect complex operator rotations with optimized GNU Fortran on Arm (#387)

**Check earlier calculations with complex, non-diagonal interactions.** GNU Fortran 14.3.0 on macOS
arm64 can drop complex conjugation during optimization. This can change the Green function, acceptance
decisions and measurements. A run can finish and write incorrect data. Examples include Kondo with
`N_SUN > 2` and nonzero exchange, and interacting tV with complex hopping phases from a twist or flux.
Both finite-temperature and projector runs can use these rotations. Other compiler builds may be affected.

Rebuild from a clean tree with the same compiler, target and optimization flags. Source `configure.sh`
again before building. If it reports T344-2, treat prior results from that configuration and those
interaction paths as suspect. Recompute affected runs from independently trusted initial conditions.
A saved state or a completed bin may already reflect different acceptance decisions.

The GNU configuration checks an exact complex product. If the check fails, it verifies the result again
with loop vectorization disabled and applies that option to `Operator_mod.o` alone. Configuration stops
if it cannot verify the result. Run `ctest -R '86-Op-wrap-dense|71-wrap-dense'` in the built test tree.
The correction leaves the input, output and restart formats unchanged. [Technical details](docs/KNOWN_ISSUES.md).

### 2026-12-18 Hamiltonian source interface for walker fields (#343)

Custom Hamiltonians must accept the walker's `Fields` argument on field-dependent bindings.
`Hamiltonian_main` no longer exports a mutable `nsigma`. Measurements also receive their destination
arrays. Restart helpers are now `Fields_in` and `Fields_out` in `Fields_mod`. See the
[migration example](docs/ai/codemap/model.md#migrating-an-existing-model-to-walker-owned-fields-343)
and the Hamiltonian template. Recompile custom models. Input parameters, seed and configuration file
mapping, restart formats and observable files stay the same.

### 2026-12-16 Critical bug: error bars in `*_tauJK` and `*_eq_eJK` (analysis)
Branch `cm/dev/known-issues-an2` (luisthremer/ALF#315, KNOWN_ISSUES AN2)

`ana.out` (`ana_tau` in `Analysis/jackknife/ana_mod.F90`) wrote wrong error bars in the files `<observable>_tauJK`
(columns 4 and 6, errors of the real and imaginary part of the susceptibility): it took the complex square root of
`var(Re) + i var(Im)` instead of `sqrt(var(Re))` and `sqrt(var(Im))`. The same error was in `ana_eq` with
`Extended_Zone = .true.` (files `<observable>_eq_eJK`, columns 4 and 6). The means (columns 3 and 5) and all other
output files were right and do not change. Rerun the analysis to get correct error bars for older `*_tauJK` and
`*_eq_eJK` files.

### 2026-12-16 Root cleanup: files and folders moved out of the repository root
Branch `cm/dev/root-cleanup` (root cleanup; HDF5 and license files: separate entries below)

| Old | New |
|---|---|
| `ROADMAP.md`, `BRAINSTORMING.md` | `docs/archive/` (upstream roadmap, archived) |
| `check_libs.f90`, `get_compiler_version.F90` | `config/` (compiled by `configure.sh`) |
| `Prog/ALF.out`, `Analysis/*.out` (programs) | built into `build/bin/` (not tracked); `Prog/ALF.out` and `Analysis/<name>.out` are links to them, so old paths still work |
| `Mathematica/` | `tools/Mathematica/` |
| `doxygen/Doxyfile` | `tools/doxygen/Doxyfile`; output in `build/doxygen/html` (was `doxygen/html`) |
| `manager_tools/` | removed: the owner's `IDEAS.md` and `QUESTIONS.md` are in `docs/archive/manager/`; the network-graph tool and `sync.sh` are gone |
| `files_for_arxiv2.sh`, `release_tools/lint_new_code.sh` | `tools/` |
| `release_tools/` (`warp_release.py` and its self-test, ctest `warp-release-selftest`) | removed: the release is cleaned up by hand |
| `CLAUDE.md` | `.claude/CLAUDE.md` (imports `AGENTS.md`); its "Agent skills" section moved into `AGENTS.md`; new `.codex/config.toml`, `.agents/` (prompts, overview) |
| `CITATION` | removed: section "Citing ALF" in `README.md` and `CITATION.cff` (now also with the journal of the 2.0 paper and the ALF 1.0 paper) |
| `ai/` (three files) | removed: `ai/DESIGN.md` and `docs/ai/DESIGN_PRINCIPLES.md` are one file `docs/ai/DESIGN.md`; the repository map is in `docs/ai/CODEMAP.md`; the rules are in `AGENTS.md` |
| `GLOSSARY.md`, `KNOWN_ISSUES.md`, `CODING_CONVENTIONS.md` | `docs/` |
| `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md` | `.github/` (GitHub shows them from there) |
| `docs/ai/BRANCHING.md`, `docs/ai/TOOLS.md` | rules now in `docs/ai/WORKFLOW.md` (new) and `docs/ai/CODEMAP.md`; the branch archive tables are `docs/archive/BRANCHING.md` |
| (none) | new `docs/ai/WHERE.md` (the full "what goes where" table, out of `AGENTS.md`), `testsuite/Build.tests/check_ai_docs.py` (fixed list of documentation files, CI workflow "Docs check") |
| (none) | new `.fortlsrc`: configuration of the Fortran language server `fortls` (go-to-definition, references, hover in VS Code's Modern Fortran extension and other editors) |

Scripts that call any of the old paths must be changed (except the program links, which still work).

`.fortlsrc` indexes `Prog/`, `Libraries/`, `Analysis/` and `testsuite/` with the `#if` blocks of the default build
(`GNU noMPI`; add e.g. `"MPI": ""` to `pp_defs` to browse the MPI branches). It leaves out the files that define a
module a second time (the `cuda`, `hip` and `sycl_onemkl` backends of `accel_backend_mod`, the `UDV_wrap_mod` copies in
`testsuite/Prog.tests/16-UDV` and `18-UDV`), so a jump goes to the code of the default build. A new file that defines
an existing module again needs a line in its `excl_paths`. Editors find it when the repository root is opened as the
workspace; it does not change the build.

### 2026-12-16 Start-up text shows the year of the last commit; license header check for new files
Branch `cm/dev/root-cleanup` (root cleanup; luisthremer/ALF#311, #312)

- The copyright years in the file headers are unchanged.
- The start-up text of `ALF.out` reads `ALF Copyright (C) 2016 - <year>`, where `<year>` is the year of the last commit,
  written into `Prog/git.h` by `Prog/Git_config.sh` at build time (without git: the current year).
- GPL headers said "along with Foobar" in 62 files (template placeholder): now "along with ALF". Seven GPU backend files
  said "GPL v3": now "GPL v3 or later", like the rest of ALF.
- New source files under `Prog/`, `Libraries/`, `Analysis/` must carry the ALF header: CI job `license_headers`
  (`tools/license_header.py check`); `tools/license_header.py add <file>` writes it.

### 2026-12-16 License files renamed (`LICENSE`, `LICENSES/`)
Branch `cm/dev/root-cleanup` (root cleanup; luisthremer/ALF#311)

The license texts follow the REUSE layout now; their content is unchanged:

| Old | New |
|---|---|
| `license.gpl` | `LICENSE` (GitHub now detects GPL-3.0; before it showed "Other") |
| `license.additional` | `LICENSES/LicenseRef-ALF-additional-terms.txt` |
| `license.lapack` | `LICENSES/BSD-3-Clause-Open-MPI.txt` (SPDX name of LAPACK's license) |
| `Documentation/license.CCBYSA` | `LICENSES/CC-BY-SA-4.0.txt` |

The start-up text of `ALF.out` says "for details see LICENSE" (was the non-existent `license.GPL`). `CITATION.cff` gives the
license as `GPL-3.0-or-later` (was the deprecated `GPL-3.0+`). README.md, Documentation/license.tex (also: LAPACK
version 3.7.0, was 3.6.1) and the header comments of the documentation name the new files. Scripts that copy or check
the old file names must be changed.

### 2026-12-16 Local HDF5 moved from `HDF5/` to `Libraries/HDF5/`
Branch `cm/dev/root-cleanup` (root cleanup)

`configure.sh ... HDF5` installs and uses the local HDF5 library only in `Libraries/HDF5/<compiler>/` now. An HDF5
built earlier in `HDF5/<compiler>/` is no longer used: delete the old `HDF5/` folder; the next
`. ./configure.sh ... HDF5` downloads and builds HDF5 again in the new place (about 5 minutes). Moving the old folder
with `mv` does not work: HDF5 keeps its absolute install path in `h5fc`. A custom location set with `ALF_HDF5_DIR` is not
affected. While an old `HDF5/` exists, `configure.sh ... HDF5` prints a one-line note saying so.

### 2026-12-09 `warp-1.0-alpha1.1`: what changed since alpha1
Branch `cm/doc/alpha-1-1-changelog` (spec luisthremer/ALF#82)

Summary of the fixes merged into `Code-modularity-GPU-luis` since `warp-1.0-alpha1`; the entries below give the details of
those that change results or behaviour. Still an alpha: release gate not green, AMD untested, not for production.

Changes of results or behaviour (details below):
- Spin_Peierls `Part_scal` is the particle number, half of what alpha1 wrote (class A bug T101-1); Spin_Peierls refuses
  every `N_SUN` / `N_FL` other than `N_SUN = 2`, `N_FL = 1` (T44-3).
- Global tau moves with `T0_Proposal_ratio <= 1e-7` are skipped again, as on master (M8).
- `GPU=host`: target regions run with one thread (no more macOS hang, QCF1); device scalar observables are no longer 0
  with GCC 11 (G13).

Tests and gate (no effect on results): unit tests can fail now and skipped tests never count as passed; failure rule for
statistical tests; tests of wrap routines, Upgrade2, TAU_M, Fourier, MALA (global MALA stays off on the device, T37-1)
and the weights of 7 models against dense or exact references; `testsuite/AUDIT.md` with its `audit-table` check;
machine gate (`release_gate.py machine`), pipeline manager, gate runs on A30, RTX 4060, B580, melmac, intel; Max 1550
testsuite build and ctest (T94-1); orphaned tests in the gate; independent CPU build as reference for device checks.
Known device failures are listed in `KNOWN_ISSUES.md` (MG1-MG13, RG14, RG15, T97-1, CT4, TA3, HE1); they are criteria for
the beta (#114).

### 2026-12-08 GPU=host: target regions run with one thread (no more hang on macOS)
Branch `cm/fix/109-qcf1-omp-deadlock` (spec luisthremer/ALF#82, ticket #109, KNOWN_ISSUES QCF1)

On macOS, a GPU=host `ALF.out` with more than one OpenMP thread (`OMP_NUM_THREADS=2`, or unset: libgomp then uses one
thread per core) hung at random in a libgomp team barrier: the host fallback of a target region that opens a parallel
region with two or more threads hangs after some thousand such regions (a 16-line program shows it; Linux libgomp does
not). A GPU=host build now gives every `target teams` region `thread_limit(1)` (`OMP_TARGET_TL`, set by
`configure.sh GPU=host`). With `OMP_NUM_THREADS=1` results are unchanged (bitwise on the host); with more threads the
device path's sums now run in one fixed order, so their last digits may differ from earlier multi-thread GPU=host runs
and no longer depend on the thread count. GPU=none and the device builds (`GPU=nvidia|intel|amd`) are not changed.

### 2026-12-08 GPU=host with GCC 11: device scalar observables were 0
Branch `cm/fix/108-g13-host-gcc11-scalars` (spec luisthremer/ALF#82, ticket #108, KNOWN_ISSUES G13)

Six device reductions (`gpu_measure_mod`: scalar observables and the parity sum; `gpu_stab_mod`: three stabilisation
checks) relied on the OpenMP 5.0 rule that a reduction variable of a combined `target` construct is mapped tofrom. GCC 11
follows OpenMP 4.5 and keeps it firstprivate, so the host never received the sum: with a GPU=host build by GCC 11 (e.g.
RHEL 9 system GCC 11.5) every device scalar observable (`Part_scal`, `Ener_scal`, `Kin_scal`, `Pot_scal`, ...) was written
as 0, and the stabilisation self-checks read zeros. The reductions now map their variable `tofrom` explicitly. Builds by
GCC 12 and newer, nvfortran and ifx already did this; their results are unchanged (bitwise on the host).

### 2026-12-08 Global tau moves: proposals with T0_Proposal_ratio <= 1e-7 are skipped again, as on master
Branch `cm/fix/107-m8-master-equivalence` (spec luisthremer/ALF#82, ticket #107, KNOWN_ISSUES M8)

`Wrapgr_Random_update` skips a global tau proposal whose `T0_Proposal_ratio` is at or below a threshold. Since 1e8333e3
this threshold was 1e-10 instead of master's 1e-7 (`Zero = 10D-8`), so proposals with a ratio in (1e-10, 1e-7] were
attempted. It is 1e-7 again. Only a model whose `Global_move_tau` returns such a ratio sees a change; the shipped models
return 1 (LRC) and their results are unchanged (bitwise on the host).

### 2026-12-08 Spin_Peierls: `Part_scal` is the particle number (was twice it)
Branch `cm/fix/101-model-weight-tests` (spec luisthremer/ALF#82, ticket #101, KNOWN_ISSUES T101-1)

The Spin_Peierls model counted every fermion twice in `Part_scal` (flavour 1 summed twice, then times N_SUN). The value
is now N_SUN sum_i <n_i>, half of what earlier versions (and upstream) wrote. The Markov chain and every other
observable are unchanged.

### 2026-12-08 Spin_Peierls refuses every N_SUN / N_FL set other than N_SUN = 2, N_FL = 1
Branch `cm/fix/t44-3-spin-peierls` (spec luisthremer/ALF#82, ticket #84, KNOWN_ISSUES T44-3)

The parameter check of the Spin_Peierls model joined its conditions with `.and.` where `.or.` is meant, so with SU(2)
symmetry (`Ham_h = 0`, the only case the model runs) it accepted N_FL = 2 with N_SUN = 2 and N_FL = 1 with N_SUN /= 2, and
measured a dimer that is not meaningful for these sets. Such a run now stops at start-up with the message of the check.
Results of the valid set N_SUN = 2, N_FL = 1 are unchanged (bitwise on the host).

### 2026-12-07 Device coverage names the local-update form and observables that nothing fills
Branch `cm/dev/warp-covmatrix` (spec luisthremer/ALF#37, ticket #41, ADR 0011)

The DEVICE COVERAGE box lists the form of the device local update (`local update: vertex blocks` or `local update: per-vertex`;
the host-assisted accept decision only with the per-vertex form). An observable that no Predefined_Obs helper call and no
code of the model fills is a host variant `not measured` (so `coverage_strict = .true.` stops such a run). The vertex-block
decision is taken at the end of the device set-up instead of at the first update; results are unchanged.

### 2026-12-06 Device coverage report in the info file; new setting `coverage_strict` (GPU builds)
Branch `cm/dev/coverage-report` (spec luisthremer/ALF#37, ticket #40, ADR 0011)

Every run now writes a DEVICE COVERAGE box into the info file: per slot and per observable device, host variant or
host-assisted, with the reason (host builds say that every slot is a host variant). GPU builds know the new setting
`coverage_strict = .true.` of the acceleration file: a device run that would use a host variant stops at start-up and
prints the list. Default: report only. Results and output files other than the info text are unchanged.

### 2026-12-07 `configure.sh ... REPLAY`: replay with optimised binaries
Branch `cm/dev/warp-replay` (spec luisthremer/ALF#49, ticket #52)

A build configured with `REPLAY` (macro `-DALF_REPLAY_BUILD`) reads the debug namelist for its key `replay` only, so that a device run of
an optimised binary can replay the accept/reject decisions of a host run. Any other key stops the run. `DEBUG` builds include it;
a build with neither still stops on a `Debug_file`. Results of every build are unchanged (checked bitwise on the Start case).

### 2026-12-06 Debug keys renamed: `hip_omp_kernels` is `generic_kernels`, `sycl_count` is `queue_count`
Branch `cm/dev/readability-35` (spec luisthremer/ALF#2, ticket #35)

The debug-namelist key that switches off the HIP kernels is now `generic_kernels = .true.` and acts on every backend: no
backend fills the kernel table (`Libraries/accelerate/accel_kernels_mod.F90`), so the device variants run their generic
OpenMP bodies. `sycl_count` is `queue_count`. `ALF_HIP_KERNELS=0` and `ALFSB_COUNT` in the environment stop the run with the
new names. Production results are unchanged (GPU=none bitwise; devices replay byte-identical).

### 2026-12-05 Remaining environment variables moved to the parameters file, the acceleration file and the debug namelist
Branch `cm/dev/readability-18` (spec luisthremer/ALF#2, ticket #18, ADR 0004)

`ALF_UNSTABLE_THRESHOLD` is now `Unstable_threshold` in `&VAR_QMC` (default 10; the `parameters` files of the repository carry it).
`ALF_GPU_DISABLE`, `ALF_GPU_TL/TR/VB`, `ALF_GPU_HOPD`, `ALF_GPU_HOSTFT`, `ALF_GPU_VXB*`, `ALFSH_*`, `ALF_HIP_QR`, `ALF_HIP_ASYNC`,
`ALF_SHM_CHUNK_SIZE_GB`, `ALF_CGR_LU` and `ALF_GPU_CGR_LU` (0/1) are settings of the acceleration file (`gpu_disable`, `gpu_tl`, ...,
`shm_chunk_gb`, slot `cgr_phase`); the GPU tuning ones are experimental and need `allow_experimental = .true.`. `ALFSB_COUNT` is
`sycl_count` of the debug namelist. Each old variable in the environment stops the run with the name of its new place. Production
results are unchanged (checked bitwise on the Start case in all build variants). Job scripts that set one of these variables must
set the acceleration-file key instead. CI now fails on any environment read outside `Libraries/accelerate/config/`.

### 2026-12-05 Debug switches moved from the environment to a debug namelist (debug build only)
Branch `Code-modularity-GPU-luis` (spec luisthremer/ALF#2, ticket #17, ADR 0004)

`ALF_REPLAY`, `ALF_GPU_SELFTEST`, `ALF_GPU_FAULT`, `ALF_GPU_FAULT_STAB`, `ALF_GPU_FAULT_TAU`, `ALF_GPU_NOUPDATE`,
`ALF_GPU_NOOBS`, `ALF_GPU_VXB_DBG`, `ALF_GPU_UPROF`, `ALF_CGR_FAULT`, `ALF_HIP_KERNELS=0` and the value 2 of `ALF_CGR_LU` /
`ALF_GPU_CGR_LU` are now settings of the debug namelist (`Scripts_and_Parameters_files/Debug_default` lists them), named by the
new optional key `Debug_file` of `&VAR_QMC` and read only by a build configured with `DEBUG`. Any of these variables in the
environment now stops the run with the new name; `ALF_GPU_DEBUG` is gone (the debug build replaces it); a `Debug_file` in a
build without `DEBUG` stops the run. Production results are unchanged.

### 2026-12-05 `Sequential_scheme` and `N_delay` moved to the acceleration file
Branch `Code-modularity-GPU-luis` (spec luisthremer/ALF#2, ticket #15, ADR 0004)

The update scheme and `N_delay` are no longer keys of `&VAR_QMC`; a `parameters` file that still sets them stops with
"cannot read namelist &VAR_QMC" and a hint. They live in the acceleration file, named by the new optional key
`Accel_file` of `&VAR_QMC` (relative to the folder of the parameters file; `""` = built-in defaults, standard
update, as before):

```
&VAR_QMC
...
Accel_file = "accel"
/
```
and the file `accel`:
```
&ACCEL
Sequential_scheme = "submatrix"
N_delay           = 32
/
```
The run stops at start-up on an unknown name, a value out of range, or a setting the chosen scheme does not use
(e.g. `N_delay` with the standard update). Ready-made files per machine: `Scripts_and_Parameters_files/Accel_*`. The
`info` file has a new "GPU INFO" box with every acceleration setting and its source. With the same settings the
results do not change.

### 2026-11-21 Model state in `Hamiltonian_main` is read-only outside the Hamiltonians
Branch `Code-modularity`

`Op_V`, `Op_T`, `WF_L`, `WF_R`, `Calc_Fl`, `Calc_Fl_map`, `Ndim`, `N_FL`, `N_FL_eff`, `N_SUN`,
`Ltrot`, `Thtrot`, `Projector`, `Group_Comm`, `Symm` and `reconstruction_needed` now have the
`protected` attribute. Hamiltonians are submodules of `Hamiltonian_main` and are not affected.
Code outside the Hamiltonians that assigned these variables no longer compiles and has to use:

1. `Setup_flavor_map()` to set the default of `Calc_Fl`, `N_FL_eff`, `Calc_Fl_map` and
   `reconstruction_needed` after `Ham_set` (previously done in `main`);
2. `Set_Group_Comm(comm)` to set the MPI group communicator;
3. `Clear_Ham_state()` to release `Op_V`, `Op_T`, `WF_L`, `WF_R` and `Calc_Fl_map`;
4. `Set_model_for_testing(...)` in unit tests that build a model without a Hamiltonian.

`nsigma`, `leap_frog_bulk` and `ham` stay writable. The results of a run do not change.
With nvfortran (PGI), the allocatable arrays (`Op_V`, `Op_T`, `WF_L`, `WF_R`, `Calc_Fl`,
`Calc_Fl_map`) are not protected, because that compiler wrongly rejects their allocation in the
Hamiltonian submodules. The other compilers still enforce the rule.

### 2026-10-30 MALA updates: new argument of `Overide_global_tau_sampling_parameters`
Author: A. Goetz, F. Assaad <br>
[GitHub](https://github.com/ALF-QMC/ALF/pull/592) | [Issue](https://github.com/ALF-QMC/ALF/issues/305)

This merge introduces Metropolis adjusted Langevin (MALA) updates for continuous fields
(`Sequential_MALA`, `Global_tau_MALA_moves`, `Global_MALA_moves`; see the documentation).
It changes the following for existing code and runs:

1. The subroutine `Overide_global_tau_sampling_parameters` has an additional argument,
   `N_Global_tau_MALA`. Hamiltonians that override this routine have to adapt the signature,
   otherwise they will not compile:
   ```fortran
   Subroutine Overide_global_tau_sampling_parameters(Nt_sequential_start, Nt_sequential_end, &
        &                                            N_Global_tau, N_Global_tau_MALA)
     Integer, Intent(INOUT) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA
   ```
2. Langevin, HMC and all MALA updates now stop with an error if the Hamiltonian requests the
   reconstruction of the Green function (`Calc_Fl` with at least one entry `.false.`).
   Previously, Langevin and HMC also stopped, but later in the setup.
3. Fix: in the `info` file, the HMC mean phase difference was not normalized by the number of
   measurements. With MPI, the mean and maximal phase differences of HMC and MALA are now
   averaged over all ranks instead of being reported for rank 0 only.
4. Fix: global MALA with `Sequential=.false.` and `Ltau=1` now measures equal-time
   observables after the acceptance/rejection decision, including the restored configuration
   on rejection. Previously these observables could contain NaNs. Rejected MALA proposals
   now restore their cached forces, and HMC invalidates its cache between sweeps when
   combined with global MALA, preventing reuse of forces or determinants from another
   configuration.

#### Optional changes
1) Hamiltonians with continuous fields can override `Ham_Langevin_HMC_S0_single`, which returns
   the bosonic force of a single field. Otherwise the base implementation computes all bosonic
   forces for each single-field MALA update, which is slower for larger systems.

### 2026-01-28 factors of pi in analytical continuation
Author F. Assaad <br>
Merge request [!257](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/257) | [GitHub](https://github.com/ALF-QMC/ALF/issues/587)

In the file Green, produced by the MaxEnt wrapper,  the real part of G is now multiplied by a factor -1/pi. 

### 2026-01-27 Intel ifx compiler without `-heap-arrays 1024`
Author: J. Schwab <br>
Merge request [!234](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/234) | [GitHub](https://github.com/ALF-QMC/ALF/issues/564)

The Intel compiler ifx is no longer used with the option `-heap-arrays 1024`,
since it produces some kind of memory leak.
As a result, lager arrays have to be allocated to avoid a stack overflow. 
This applies e.g. to the variable `GRC` in the subroutine `Obser`.

## ALF 2.6
ALF 2.6 released on 2025-11-05

### 2025-09-29 Renaming Delta_S0_global to Get_Delta_S0 global
Author: J. Hofmann <br>
Merge request [!213](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/213) | [GitHub](https://github.com/ALF-QMC/ALF/issues/296)

The function `Delta_S0_global` has been renamed to `Get_Delta_S0_global` as the new function now returns $\Delta S_0$ instead of $\exp(\Delta S_0)$. In case your model is using global moves, we advice to adapt your code accordingly. A fallback to `Delta_S0_global` is used for the time being such that backward compatibility is maintained

#### Optional changes
1) Modify and rename your implementation of `Delta_S0_global`

### 2024-07-10 Fix: Lattice in data.h5: Mixup of Norb and N_coord
Author: J. Schwab <br>
Merge request [!204](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/204) | [GitHub](https://github.com/ALF-QMC/ALF/issues/534)

The lattice quantities `Norb` and `N_coord` were mistakenly mixed up in the HDF5 results file `data.h5`.
This has been fixed and the script `Analysis/fix-latt.py` was added to repair existing result files.

### 2024-02-01  Implement new  function  $(F,A) = \int d \omega F(\omega) A(\omega)$ in the stochastic maxent.
Author:  F. Assaad <br>
Merge  request [!196](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/196) | [GitHub](https://github.com/ALF-QMC/ALF/issues/526)

1. Function F  is included in  parameter  list  of  the  stochastic maxent  routine


### 2024-01-25    Both  Classic MaxEnt  and  Stochastic  analytical continuation are  available <br>

Author:  J.Schwab and F. Assaad   <br>
Merge requests: [!190](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/190) | [GitHub](https://github.com/ALF-QMC/ALF/issues/520) and [!194](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/194) | [GitHub](https://github.com/ALF-QMC/ALF/issues/524)

1. Both  approaches  allow  to  specify a  default model

2. To toggle  between the  Stochastic  and Classic approaches  a  new  logical variable,   Stochastic, has  been  introduced  in  VAR_Max_Stoch  name  space.  The  default  value  is Stochastic=.True. such that the  code  functions as  in the previous  releases.

3. There  is a  new  channel index  available P_PH for  single  particle  Green  functions  that are   particle-hole  symmetric. 


### 2023-08-14 Hubbard Stratonovich fields have been updated to be complex

Author:  F. Assaad <br>
Merge request [!176](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/176) | [GitHub](https://github.com/ALF-QMC/ALF/issues/507)

#### Breaking changes 

1. `Fields\_mod.F90`
    1.  `sigma%f`       is now complex    rather than real 
    2.  `nsigma%phi`    is now complex    rather than real 
2. `Hamilton\_main\_mod.F90` 
      1. `Hamiltonian\_set\_nsigma\_base(Initial\_field)`: `Initial\_field`  is  now complex, not  real 
      2. `Delta\_S0\_global\_base(Nsigma\_old)`: `Nsigma\_old`  is  complex  rather  than real 
      3. `S0\_base(n,nt,Hs\_new)` : `Hs\_new` is  now  complex rather  than real
      4. `Global\_move\_tau\_base` : The array `Flip\_value` is  now  a  complex one-dimensional array    



---
## ALF 2.5
ALF 2.5 released on 2023-06-05

### 2023-05-09 Use a RUNNING file to avoid multiple instances running in the same directory 

Author : J. Hofmann <br>
Merge request [!155](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/155) | [GitHub](https://github.com/ALF-QMC/ALF/issues/486)

### 2023-03-13  Improved  support  for  automatic HDF5 cmplilation 

Author : J. Schwab <br>
Merge request [!151](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/151) | [GitHub](https://github.com/ALF-QMC/ALF/issues/482)



---
## ALF 2.4
ALF 2.4 released on 2022-11-29



---
## ALF 2.3
ALF 2.3 released on 2022-06-24



### 2022-06-13 Work-around for (likely) preprocessor bug

Author : J.Schwab <br>
Merge request [!139](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/139) | [GitHub](https://github.com/ALF-QMC/ALF/issues/470)

### 2022-03-21 Reset fields when no update is proposed in Global_Updates

Author : A. Goetz <br>
Merge request [!136](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/136) | [GitHub](https://github.com/ALF-QMC/ALF/issues/467)

### 2022-01-31 Write parameters to HDF5 file

Author : J.Schwab <br>
Merge request [!117](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/117) | [GitHub](https://github.com/ALF-QMC/ALF/issues/449)

#### Breaking changes
1) Parameters to be formulated in format for parsing as described in Sec. 5.6 of documentation.
   Strictly speaking, it's not necessary to do that, but it simplifies the Hamiltonian,
   since the subroutine for reading parameters and writing parameters to HDF5 will be written automatically.
2) With HDF5: Add typebound procedure `write_parameters_hdf5` to Hamiltonian.

### 2021-12-08 Solves projector code runtime error

Author :  F. Parisen Toldin <br>
Merge request [!129](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/129) | [GitHub](https://github.com/ALF-QMC/ALF/issues/460)


---
## ALF 2.2
ALF 2.2 released on 2021-12-07


### 2021-11-21 Implementing HDF5

Author : J.Schwab <br>
Merge request [!120](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/120) | [GitHub](https://github.com/ALF-QMC/ALF/issues/452)

#### Breaking changes
1) In script configure.sh: The argument DEVEL/DEVELOPMENT is no longer a MACHINE name, but an optional switch

#### Optional changes
1) Added option for compiling with HDF5 by handing argument HDF5 to configure.sh


### 2021-11-21  Automatic computation of Hopping_Matrix_Type%Multiplicity

Author : F. Parisen Toldin <br>
Merge request [!116](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/116) | [GitHub](https://github.com/ALF-QMC/ALF/issues/448)

#### Breaking changes
1) Hopping_Matrix_Type%Multiplicity is now a private member, automatically initialized


### 2021-11-21  Test the checkerboard decomposition

Author : F. Parisen Toldin <br>
Merge request [!124](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/124) | [GitHub](https://github.com/ALF-QMC/ALF/issues/456)



---
## ALF 2.1
ALF 2.1 released on 2021-06-03



### 2021-03-22  Implementing Submodule Hamiltonians / All hamiltonians in one binary

Author : J. Schwab <br>
Merge request [!107](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/107) | [GitHub](https://github.com/ALF-QMC/ALF/issues/439)

#### Breaking changes
1) **In Hamiltonians** You will have to adapt your Hamiltonians to the Submodule structure
2) You will have to add your Hamiltonian name to the **Hamiltonians.list** in the Prog directory



---
## ALF 2.0
ALF 2.0 released on 2020-12-22



### 2020-11-16   Implementing  Langevin 

Author : F.F. Assaad <br>
Merge request [!91](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/91)  | [GitHub](https://github.com/ALF-QMC/ALF/issues/424)

#### Breaking changes
1) **In Hamiltonians** 

a) Mc\_step\_weight  parameter in ObserT and Obser routines <br>
b) Add 
`Subroutine Ham_Langevin_HMC_S0(Forces_0)`  <br>
Returns Bosonic forces

#### Optional changes
1) **Parameters    VAR_Hubbard**

Continuous = .F.  ! Uses (T: continuous; F: discrete) HS transformation

2) **Parameters  VAR_QMC**

a) Langevin = .F.    ! Langevin update <br>
b) Delta\_t\_Langevin\_HMC = 0.01 ! Default time step for Langevin and HMC updates <br>
c) Max\_Force            = 1.5  ! Max Force for  Langevin <br>
d) HMC     = .F.   ! HMC update <br>
e) Leapfrog_steps = 0 !  Number of leapfrog steps


### 2020-09-25   Embedding lattice information in observables 

Author :  J. Schwab <br>
Merge request [!66](https://git.physik.uni-wuerzburg.de/ALF/ALF/-/merge_requests/66) | [GitHub](https://github.com/ALF-QMC/ALF/issues/399)

#### Breaking changes
**In Hamiltonians** 

Calls to `Obser_Latt_make` should be adjusted to the subroutine's new interface
