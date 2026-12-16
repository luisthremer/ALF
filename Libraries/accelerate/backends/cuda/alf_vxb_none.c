/* Copyright (C) 2026 The ALF project. GPL v3 or later (see the Fortran sources).
 * P2.13: stub of the native vertex-block kernel for GPU=nvidia builds without nvcc (Libraries/Modules/Makefile): reports
 * "not built", so gpu_vxblock_mod keeps the OpenMP block kernel and says so in the info file. */
int alf_vxb_maxm(int nw, int nvn) { (void)nw; (void)nvn; return -1; }
int alf_vxb_block_c(void) { return -9; }   /* never called when alf_vxb_maxm < 8 */
