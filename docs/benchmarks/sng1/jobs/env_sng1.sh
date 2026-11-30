# toolchain for the ALF CPU build / runs on SuperMUC-NG Phase 1 (same modules as the Phase-2 proposal build)
module load slurm_setup 2>/dev/null
module load intel/2025.3.0 intel-mpi/2021.15.0
module unload intel-mkl
module load intel-mkl/2025.3.0 hdf5/1.14.5-intel25
