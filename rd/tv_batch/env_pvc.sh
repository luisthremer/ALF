# Source this: oneAPI compiler + oneMKL on SuperMUC-NG Phase 2 (same versions as the ALF GPU=intel builds of P2.13).
module load slurm_setup 2>/dev/null
module load intel/2025.3.0
module unload intel-mkl
module load intel-mkl/2025.3.0
export OMP_TARGET_OFFLOAD=MANDATORY
