# parallel

- `comm_mod.F90`: the MPI wrapper (`is_root`, `comm_reduce_*`, `comm_bcast` for scalars and rank-1 arrays, `comm_send/recv/sendrecv_replace`, `comm_init/finalize/abort/split`, `comm_alltoall`, `comm_allreduce_prod`, `mpi_enabled`); with `mpi_shared_mem_mod_v2.F90` the only place with MPI calls for the simulation (ticket #10).
- `mpi_shared_mem_mod_v2.F90`: memory shared between the MPI ranks of one node.
- `check_omp_num_threads_mod.F90`: checks the OpenMP thread count at start-up.
