# Prog/gpu

GPU modules, moved unchanged and not yet split (ticket #5). They are dissolved later: algorithm into the Monte Carlo folders, kernels into the Libraries backends.

- `gpu_state_mod.F90`: Device-resident copy of the data of a run. The device arrays of all modules here are declared,
  mapped and copied by `Libraries/accelerate/device_memory_mod.F90` (ticket #21): no `target update` / `target enter/exit data` here.
- `gpu_wrap_mod.F90`: Device versions of the hopping and vertex wraps.
- `gpu_update_mod.F90`: the device variants of the slot `local_update` (ticket #23): `standard`, `delayed`, `submatrix`, `auto` on the device-resident G, plus the optional op `Local_pass` (vertex blocks). The host variants are `standard_host`, ... (chosen with the GPU path active, start-up stops).
- `gpu_lowrank_mod.F90`: Delayed and submatrix local updates on the device.
- `gpu_vxblock_mod.F90`: Device vertex blocks for models with non-diagonal vertices; the kernel is `alf_vxb_body.h`, wrapped by every backend (no OpenMP copy).
- `gpu_stab_mod.F90`: Stabilisation on the device (kernels; the slot variant that calls them is
  `montecarlo/stabilisation/householder_qr/householder_qr_device_mod.F90`).
- `gpu_measure_mod.F90`: Device variant (`openmp_offload`) of the slot `measure` (ticket #28): records the model's plan of
  `Predefined_Obs` helper calls once and evaluates it on G_d / GT0_d; knows no model (CI `check_gpu_model_free.py`).
- `gpu_tau_mod.F90`: Device variant `openmp_offload` of the slot time_displaced (time-displaced pass on the device).
- `gpu_langevin_mod.F90`: Device variants (`openmp_offload`) of the slots `langevin_forces` (force pass and storage reset on the device) and `walker_sync`.
- `gpu_uprof_mod.F90`: Phase timers of the device update path (debug).
