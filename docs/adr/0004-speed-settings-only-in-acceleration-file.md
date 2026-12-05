# Every speed setting lives only in the acceleration file

Tuning knobs are spread over `VAR_QMC` (`Sequential_scheme`, `N_delay`), about 25 environment variables and
hard-coded constants, and today's defaults (e.g. which update scheme for Kondo or tV) are not trusted. We decided
that every setting that changes speed but not physics moves into one acceleration file (a Fortran namelist, named in
`parameters` with an optional `Accel_file`), with no backward compatibility in `VAR_QMC`. Each variant declares its
own parameters (name, type, default, range) next to its code; at start-up an unknown name, a value out of range, or a
setting the chosen variant does not use stops the run, and a CI test fails if a declared parameter is read by no
variant. File > built-in default; defaults are marked "untuned". The info file gets a GPU INFO box with the device and
every setting with its source. Debug switches go to a separate debug namelist that only a debug build reads, shown
with a red "DEBUG BUILD" banner.

## Consequences

- Existing `parameters` files that set `Sequential_scheme` or `N_delay` in `VAR_QMC` must be changed.
- Tuning is hierarchical: categorical choices first, each variant tuned to its own optimum before variants are
  compared (strategy still debatable, see `docs/ai/OPTIMIZATION.md`).
