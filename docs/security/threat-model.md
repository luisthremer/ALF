# ALF security threat model

Scope: `luisthremer/ALF`, branch `Code-modularity-GPU-luis` and PRs targeting that branch.
Initial review baseline: `0a85dfe7c39ad0681efa1c864b489af3da25c612` (2026-12-16).
This is a repository-grounded, preliminary threat model for security reviews, not a penetration test,
a list of proven vulnerabilities, or a claim that deployment controls have been verified.

## System and trust assumptions

ALF is a native scientific simulation and analysis package (Fortran plus C/C++, Python and shell tooling).
It takes local model and run configuration, executes auxiliary-field QMC using CPU or GPU backends, and writes
observables, metadata, logs and restart state. It supports serial and MPI workloads, including tempering and parallel
parameter sets, and optional HDF5. The code normally runs as the invoking user in a local or HPC job working directory.

- There is no assumed network-facing ALF service, application login, or multi-tenant authorization system in the
  core executable. Do not infer the existence of one from pyALF or an external wrapper. A wrapper accepting uploads,
  a shared writeable run directory, or a privileged CI job changes the trust model and needs its own review.
- Operators control the chosen ALF executable, model implementation, compiler/backend and job environment.
  Hamiltonian Fortran modules and build scripts are executable code, not safely sandboxed model data.
- The scheduler, MPI fabric, HPC account isolation, filesystem permissions, vendor runtime and dependency sources are
  external trust dependencies. Their configuration has not been audited. Do not assume ALF can defend against an
  administrator or an already-compromised compiler, filesystem or runtime.
- Treat data read from outside a trusted run as potentially malformed or attacker-controlled. Scientific results,
  restart states, logs and resource availability are valuable even when the code is public.

## Assets and boundaries

| Asset | Protection goal |
| --- | --- |
| Observables, phases, bins, configuration and RNG restart state | Integrity, provenance, correct association with model, parameter set, walker and build; no silent replacement or corruption. |
| In-progress/unpublished research inputs, outputs and execution metadata | Confidentiality according to the operator's permissions; avoid unintended reads, publication or artifact disclosure. |
| HPC allocation, rank/device memory, run directory and files | Availability and isolation; bounded failure and no unintended writes/removals outside the selected run. |
| Source, executables, CI runner, build cache, release/mirror credentials | Integrity and least privilege; no credential disclosure, unauthorized execution in privileged contexts or tampering with trusted builds. |

Inputs cross distinct boundaries: the run directory into the parser and numerical engine; serialized configurations
and observations into the restart and analysis readers; host state into native library/GPU kernels and back;
rank-local state into MPI messages and shared memory; and repository content, third-party packages, workflows,
artifacts and build arguments into the build/CI environment. Files created by a previous process or other rank
are not inherently valid. Host/device and MPI boundaries are also important for integrity, even though ranks
within one job are normally mutually trusted, not hostile tenants.

## Review focus by entry point

| Entry point / relevant code | Risk to investigate in affected changes |
| --- | --- |
| `parameters`, `seeds`, per-group parameters and model declarations; `Prog/init/QMC_runtime_var_mod.F90`, `Prog/init/Set_random_mod.F90`, `Prog/Hamiltonians/` | Validate input status, required fields, types and bounds before allocation/indexing. Consider invalid dimensions/counts, integer overflow, malformed/short files, inconsistent rank state and collective-safe errors; a valid large simulation is not automatically a denial-of-service vulnerability. |
| `Accel_file`, `Debug_file`, environment; `Libraries/accelerate/config/`, `Prog/debug/replay_mod.F90` | Preserve separation of physics parameters, acceleration settings and debug features (ADR 0004). Verify unknown/out-of-range settings and unsupported variants are refused as intended; do not let untrusted configuration enable fault injection, silent skipped updates, replay of invalid records or diagnostic behavior outside the permitted build. REPLAY-only builds must not acquire general DEBUG powers. |
| Plain-text/HDF5 configurations and observation files; `Libraries/io/`, `Analysis/`, `Prog/observables/` | Check external sizes/dataset ranks, types, record lengths, numeric fields, allocation arithmetic, error handling, file paths and safe cleanup; reject corruption rather than emitting plausible bad data. Preserve checkpoint association, bin counts and consistent restart metadata. |
| Working directory and HPC tooling; `Prog/init/qmc_init_mod.F90`, `Scripts_and_Parameters_files/`, `configure.sh`, `HDF5/install_hdf5.sh` | Review lock ownership, concurrent runs, symlinks, path traversal, quoting, argument boundaries, temporary paths, subprocess invocation, permissions, and overwrite/delete targets when a less-trusted input can influence them. Do not assume shared writeable directories provide isolation. |
| Native CPU/GPU libraries and MPI; `Libraries/linalg/`, `Libraries/accelerate/backends/`, `Libraries/accelerate/device_memory_mod.F90`, `Libraries/parallel/` | Check untrusted-size arithmetic, ABI/kind/stride mismatches, out-of-bounds access, async lifetimes, failed calls, shared memory limits, mismatched counts and failure propagation across ranks. Prevent stale or uninitialised data from crossing a boundary or being accepted as valid results. |
| Source/build/release workflows; `.github/workflows/`, `.github/actions/`, `.gitlab-ci.yml`, dependency installation | Treat PR code, refs, input values, artifacts and dependency content as untrusted across a privilege boundary. Check shell injection, unsafe checkout with write tokens/secrets, unverified downloads/actions where integrity matters, cache/artifact poisoning, excessive permissions and secret leakage. The upstream-only mirror guard matters: do not expand secret access or enable privileged mirroring on the fork. |

## Existing design controls to preserve (not independently tested here)

- `QMC_init` claims the run directory and `QMC_finalize` performs cleanup; follow the
  [engine code map](../ai/codemap/engine.md) rather than assuming a lock defeats malicious local processes.
- The centralized `Terminate_on_error` path and MPI adapter are intended to fail coherently; do not replace them
  with rank-local success-looking exits or unchecked continuation.
- The acceleration/configuration layer declares and validates settings, backend capabilities and experimental
  opt-ins; the debug configuration enforces build restrictions. The device coverage report and strict mode
  follow [ADR 0011](../adr/0011-device-coverage-report-and-strict-setting.md).
- Numerical guards, independent reference tests, host S1 and device replay support scientific data integrity.
  They complement, not replace, validation of bytes, resource sizes and privileges at trust boundaries.
  Consult [testsuite/AUDIT.md](../../testsuite/AUDIT.md) and [KNOWN_ISSUES.md](../../KNOWN_ISSUES.md).

## Reporting and prioritisation

Report a security finding when the diff creates or worsens a reachable security failure across a realistic
boundary: unintended code execution, privilege/credential exposure, data access or overwrite outside the run,
corrupted trusted artifacts or deliberate result manipulation, exploitable memory safety, or disproportionate
resource exhaustion affecting other jobs/services. Explain the required input, permissions, affected build/paths,
impact and evidence; distinguish a vulnerability from an ordinary scientific bug. Do not invent web-service or
authentication findings. Predictable Monte Carlo seeds used for reproducibility are not cryptographic secrets.

A numerical issue with no adversarial boundary belongs in ordinary code review; silently corrupted scientific
results are still high priority under the project's A/B/C rules. Do not reproduce unchanged known issues, expose
credentials, or include destructive proof-of-concept instructions in public PR comments. Escalate sensitive
findings to the maintainers through an appropriate confidential channel; this model does not establish one.

## Assumptions to recheck

Revisit when ALF gains new input formats, remote services, execution privileges, a new accelerator/runtime,
new CI or publishing access, or changes to configuration/checkpoint paths. Verify actual cluster isolation and
repository/CI permissions with the owner before relying on them. Keep this document useful for PR review by
updating the applicable boundary, not by adding speculative vulnerabilities.
