# Debug build and debug namelist (ticket #17, branch cm/dev/readability-17) - notes for #18 and later

- Build: `source configure.sh GNU noMPI GPU=host DEBUG NO-INTERACTIVE` -> `-DALF_DEBUG` in ALF_FLAGS_MODULES and ALF_FLAGS_PROG. Switching
  needs `make clean` (no stamp). ctest decides by `FLAG_LIST MATCHES "-DALF_DEBUG"`.
- Code: `Libraries/accelerate/config/debug_config_mod.F90` (+ `config_text_mod.F90`, text helpers now shared with `accel_config_mod`).
  `Debug_get/Debug_is(key, ...)`, `Debug_build()`, `Debug_banner` (red, root rank, called from `Setup_accel`), `Debug_write_info`
  (before the GPU INFO box), `Debug_check_env` (env variables that moved: stop in every build). `Debug_file` key in `&VAR_QMC`
  (QMC_runtime_var_mod, read/broadcast like `Accel_file`; non-debug build stops in `Debug_read_file`).
- New debug switch: add the key to `key_name/key_kind/key_allowed` (and, if it replaces an env variable, `env_name/env_key/env_acts`) in
  debug_config_mod, a line to `Scripts_and_Parameters_files/Debug_default`.
- GPU code: `gpu_env_get/is/int` in gpu_state_mod still serve the A-class env switches; the D switches are redirected to the namelist
  inside `gpu_env_get` (`debug_key`), so the call sites did not change. The A-class env switches (TL, TR, VB, HOPD, VXB*, HOSTFT, CGR_LU 0/1)
  are refused by a non-debug build (message "GPU debug env refused"), accepted by a debug build - #18 moves them to the acceleration file;
  then `gpu_env_*` can go.
- Harnesses: the cases still name the old env variables; `gpu_e2e.run` (and `p25_run.run`) write them into `<dir>/debug` (and every Temp_*),
  `prepare` adds `Debug_file = "debug"` in a debug build (`--debug-build`), so `parameters` are identical across the runs of a case.
  Cases that need debug skip in other builds. Unit tests 50-54: env `ALF_TEST_DEBUG=key=value,...` -> `gpu_test_debug_mod.F90`; CMake macro
  `gpu_test_env_convert` converts the old `ALF_GPU_*=` strings. `cgr_phase_e2e.py` does the same for mode 2 / fault.
- Moving a switch in #18: delete it from `env_*` tables only if it is not a D switch; A switches simply disappear from the code.
- Not done: `ALFSB_COUNT` (C++ getenv in linalg_sycl_blk.cpp).
