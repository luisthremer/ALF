! OpenMP capabilities of the build's compiler (ticket #35, ADR 0007 "capability macros"). Included by the device-variant
! modules of Prog/ with #include "omp_capabilities.inc"; the build configuration (configure.sh) sets the capability macro
! for the compilers that have the capability. No technology or compiler name here or at the place of use.
!
! ALF_OMP_PRESENT_MAP: the compiler accepts the OpenMP 5.1 map-type modifier "present" and, with it, launches a target
!   region on explicit-shape dummies that are already mapped without copying their descriptors at each launch. Then
!   OMP_DEV_ALLOC is "present,alloc", else "alloc" (which moves no data for an array already mapped by enter data).
!   Use: !$omp target teams ... map(OMP_DEV_ALLOC: a, b)
#ifdef ALF_OMP_PRESENT_MAP
#define OMP_DEV_ALLOC present,alloc
#else
#define OMP_DEV_ALLOC alloc
#endif
