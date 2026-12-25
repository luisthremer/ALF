# host

- `accel_backend_host_mod.F90`: the host backend (`GPU=none`, `GPU=host`): installs no device variant, every `la_*` call is the host call.
- `fakeintel.c`: CPU MKL helper; `libfakeintel.so` makes MKL take the Intel code paths on AMD CPUs (used through `LD_PRELOAD`, see `Scripts_and_Parameters_files/JobfileHelma.sh`).
