# io

- `alf_hdf5_mod.F90`: HDF5 output of lattice, observables and configurations (compiled with `-DHDF5`).
- `io_adapter_mod.F90`: the HDF5 adapter of the simulation: observable bins, field configuration, model parameters; no-op without HDF5, `hdf5_enabled` tells the callers (ticket #10).
- `files_mod.F90`: small file helpers.
- `iso8601_datetime_mod.F90`: date and time in ISO 8601 format.
- `io_adapter_restart_smod.F90`: submodule of `io_adapter_mod`: legacy and v2 HDF5 checkpoints, staged and checked (docs/ai/DESIGN.md, B10).
- `restart_text_mod.F90`: legacy field I/O and staged v2 text checkpoints with checked readback.
