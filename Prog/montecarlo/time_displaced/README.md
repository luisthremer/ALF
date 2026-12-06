# Prog/montecarlo/time_displaced

Time-displaced Green functions and their measurement.

- `time_displaced_mod.F90`: Slot time_displaced (begin, slice, stab, end of the pass TAU_M; key `time_displaced`).
- `tau_m_mod.F90`: Time-displaced measurement for finite temperature: TAU_M (control flow) and the host variant of the slot.
- `tau_p_mod.F90`: Time-displaced measurement for the projector code.
- `cgr2_2_mod.F90`: Time-displaced Green function from two UDV states (CGR2_2).
- `gpu_tau_mod.F90`: Device variant `openmp_offload` of the slot time_displaced (time-displaced pass on the device); also the switch to host sweeps of MALA.
