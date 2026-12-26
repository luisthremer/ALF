# Experiment protocol: adding a variant to a slot

For an agent that wants to try a speed-up on its own (spec #2, story 67; [`DESIGN.md`](DESIGN.md), part 2,
rules 13, 18, 19, 20, 23). A variant is a new implementation of one algorithm step behind an existing slot. The algorithm
does not change. Anything that changes the algorithm (slot boundaries, schemes, batching) is level L1 in
[`OPTIMIZATION.md`](OPTIMIZATION.md): write it there, do not start it here. A change that only needs another value of an
existing setting is level L3: no code, go to step 5.

The example uses the slot `propagate_slice`. The other slots (`Libraries/accelerate/slots/` and the Prog-type slots of
stabilisation, time-displaced step and forces) follow the same pattern; `docs/ai/codemap/accelerate.md` lists them with their variants.

## The example, and the order of work

The example is `noop`, an experimental variant of `propagate_slice` that calls the host variant: `Propagate_slice_noop` and
its `Propagate_slice_add('noop', ..., ACCEL_EXPERIMENTAL, .false.)` line in `Prog/montecarlo/propagation/Hop_mod.F90`; S3
lines in `testsuite/GPU.tests/58-slot-propagate.F90`, S4 cases `propagate-noop-*` and `cpu-propagate-noop-*` in
`testsuite/Accel.tests/accel_startup.py`. Copy that pattern. Do the steps in this order; write the test (steps 2, 3) before
the kernel.

## 1. Declare the variant (next to its code)

- Write the procedure with the exact interface of the slot (`<step>_if` in `Libraries/accelerate/slots/slot_<step>_mod.F90`;
  walker group: trailing walker dimension, a single walker is `nw = 1`; a variant serves any width).
- Offer it with `<Step>_add(name, proc, ACCEL_EXPERIMENTAL, on_device)` in the declare routine of the module that holds
  the code: `Hop_declare_settings` for host code; the device variants are offered by `Engine_declare`
  (`Prog/montecarlo/device/dev_engine_mod.F90`). `Setup_accel` (`Prog/init/qmc_setup_mod.F90`) calls the host routines in
  a CPU build and `Device_declare` in a GPU build, which offers no host variant; a variant that sits in a new module needs
  one new call there, before `Accel_declare_slots`.
- A new variant is always `ACCEL_EXPERIMENTAL`. Only a passed test (step 2, 3) and the owner's decision flip it to
  `ACCEL_STABLE`: that is a one-word change, the file stays where it is.
- Settings of the variant: `Accel_declare_int(slot, variant, name, default, lo, hi)` next to it, read with
  `Accel_get_int('<name>')`; the name and the slot are string literals, else `check_accel_settings.py` cannot see them.
  Never an environment variable, never a new `&VAR_QMC` key.
- A device variant works on the device-resident arrays of its walker group (`dev_group_t`; `group%ctx%G` is mapped).
- A variant that takes or moves an accept/reject decision calls `Replay_decision`/`Replay_force` at the same point in the
  random-number order (`Prog/debug/replay_mod.F90`), else the replay stops with "decisions out of sync".
- A short README line for the variant in the README of its folder (`Prog/montecarlo/propagation/README.md` for `noop`,
  `Libraries/accelerate/backends/<technology>/` for a backend-native one): what it does, status experimental, which test
  covers it. Library files also go into `SRCS` of `Libraries/Modules/Makefile`, program files into `Prog/Makefile`
  (AGENTS.md "What goes where").
- Vendor and machine names stay out of `Prog/` and `Libraries/` except in `accelerate/backends/` (rule 14).

## 2. Test against the host variant (seam S3)

- Copy the test of the slot: `testsuite/GPU.tests/58-slot-propagate.F90` (ctest `slot-propagate`, `-dense`, `-refuse`; GPU
  builds only). Per slot, one such file. Pick the variants by name with `<Step>_pick('host')` and `<Step>_pick('<name>')`.
- Required: the variant equals the host variant within 1e-12 relative Frobenius (a host variant: bit for bit); the
  test must be able to fail (the existing control: the opposite direction is detected; "another slice" is not a valid
  control for a hopping that does not depend on the slice).
- Do not weaken the tolerance. If the variant needs a looser one, that is a finding for the owner
  (`docs/gpu-tolerance-rule.md`), not a test edit.
- Run: `ctest -R slot-propagate --output-on-failure` in a GPU build (`GPU=host` is enough for host-side code; a real device
  for device kernels, see "Devices").

## 3. Start-up behaviour (seam S4)

- In `testsuite/Accel.tests/accel_startup.py`, for a host variant (`CPU_CASES`, plain build) or a device variant
  (`GPU_CASES`, GPU build): a case that selects it without `allow_experimental = .true.` must stop with
  "`<slot> = <name> is experimental; set allow_experimental = .true. ...`", and one with it must run and show the variant in
  the GPU INFO box as `(file)  experimental`. A setting of the variant gets a range case.
- Run: `ctest -R accel-startup --output-on-failure`; also `ctest -R accel-settings-read` (a declared setting that nothing reads
  fails it; same as `python3 testsuite/Build.tests/check_accel_settings.py .`).

## 4. Test against the host in the whole run (seam S2, replay)

Only for variants that touch device data or decisions; a host-only variant like `noop` is not a replay case.
- Build with `DEBUG` or `REPLAY` (the replay switch is in the debug namelist; other builds do not register the cases):
  `source configure.sh GNU noMPI GPU=host DEBUG NO-INTERACTIVE` (or the real device), then `ctest -R gpu-replay`.
- The harness is `testsuite/GPU.tests/gpu_replay.py`: warm host run, record (host), replay (GPU path), null. Add a case to
  `CASES` and to `ACCEL_ENV` in `gpu_e2e.py` a key for the variant (old-style environment name -> acceleration-file key;
  the cases still use those names, the program reads none of them). The case's `env` goes only into the replay run's
  acceleration file, so the record run stays on the host variant. Experimental entries get `allow_experimental`
  automatically (third field `True`).
- Add a negative control that must fail (see the `fault-*` cases), or the case proves nothing.
- Device jobs: `testsuite/GPU.tests/replay_helma.sbatch` (H100), `replay_smuc2.sbatch` (Max 1550). Rules, budget and ledger:
  `docs/ai/readability/GPU_LEDGER.md`.

## 5. Measure

- Same code and the same machine, only `propagate_slice = "<name>"` (or the setting) differs; one run directory per variant;
  the parameters file is identical (`Accel_file` names the acceleration file). Compare the `CPU Time` line of the `info` file
  and the sweep count, at the sizes of the machine's benchmark (`docs/benchmarks/`), more than one size, at least 3
  repetitions, thermalised start (`confin`) so every run does the same work. Report speed-up with its spread.
- The device engine prints its seconds by stage into the info file; end-to-end time per sweep is the number that counts
  (`OPTIMIZATION.md` L3.2). A kernel micro-benchmark alone is not evidence.
- Check `Precision Green` in the info file did not get worse (rule 19: the how must not break the what).
- Existing timing script as a model: `docs/ai/phase2/cpu_s1_timing.py`.

## 6. Entry in a machine file

- Machine files are `Scripts_and_Parameters_files/Accel_<machine>` (`&ACCEL ... /`, `!` comments). Add the line only when
  step 5 shows a gain on that machine; put the source of the value (benchmark, date, commit) into the header comment.
- A line that names an experimental variant also needs `allow_experimental = .true.` in that file. Prefer to leave the
  machine file alone until the variant is stable and the owner agrees.
- `accel-startup` runs every `Accel_*` file as case `machine-<name>` in every build, with a regex on `Sequential_scheme`.
  A variant that exists only in one kind of build therefore fails that case in the other kind. Keep machine files to settings that
  every build knows, or make the case build-dependent in `accel_startup.py` and say so in the commit.

## 7. A failed attempt goes into the optimisation list

- Do it in the same commit series, also when the result is "no gain", "wrong", or "slower". Do not delete the variant: keep
  it experimental (rule 18) unless the owner says otherwise.
- In `OPTIMIZATION.md`: if the idea has an entry (L1/L2/L3), set its Status to `rejected` and add the numbers; else add the
  entry at the right level. In the last section ("Done / measured already") add one line in the same style as the others:
  `- **<variant>** (<slot>, <machine>, <size>): <numbers, before -> after>. Rejected: <reason>. [branch/commit, test log]`.
- State what was not measured (sizes, machines, models); a rejection from one size is not a rejection everywhere.

## Checks before you say done

- Host path bitwise identical (`docs/ai/codemap/build.md` section 2): a new variant must not change the default run.
- `ctest` in `noMPI` and in `noMPI GPU=host` (add `DEBUG` for the replay cases); `MPI` too if MPI code changed.
- Commit style and reporting: AGENTS.md. The agent rules point here: AGENTS.md, "What goes where", row "A new slot variant".
