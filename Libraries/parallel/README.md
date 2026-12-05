# parallel

- `comm_mod.F90`: the MPI wrapper (`is_root`, `comm_reduce_*`, `comm_bcast`); the only module with MPI calls for the simulation.
- `mpi_shared_mem_mod_v2.F90`: memory shared between the MPI ranks of one node.
- `check_omp_num_threads_mod.F90`: checks the OpenMP thread count at start-up.
