# shared

- `alf_vxb_body.h`: the fused vertex-block kernel body, backend-neutral C++; included by `host`, `cuda`, `hip` and `sycl_onemkl`.
- `alf_vxb_mod.F90`: Fortran interface of that kernel (`alf_vxb_maxm`, `alf_vxb_init`, `alf_vxb_block_c`), used by `gpu_vxb_mod`.
