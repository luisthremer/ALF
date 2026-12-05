# Backends are named after technologies; machines are data

Vendor code today sits in `Libraries/Modules` and leaks into `Prog/` (`#if ALF_LA_HIP` 95 times, `#if ALF_LA_ONEMKL`
46 times, "STAB3 not on AMD" rules). We decided that backend folders are named after the technology the code is
written in (`host`, `openmp_offload`, `sycl_onemkl`, `cuda`, `hip`, future ones), never after a vendor or machine.
A machine is described only by its machine file (an acceleration file next to its job script), which picks a
variant per slot. A new library that replaces OpenMP offload completely is one new backend folder plus one machine
file. One build compiles one technology set; the dispatcher only chooses among variants that were built.
