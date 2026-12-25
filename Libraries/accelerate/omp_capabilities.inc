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
!
! ALF_OMP_OFFLOAD: the build compiles and links with offload flags, so the device routines of the OpenMP runtime
!   (omp_target_is_present) exist at link time. Set by Libraries/Modules/Makefile for the two modules that call them.
!
! ALF_OMP_SERIAL_TARGET: target regions run on the host (GPU=host) and must use one thread. The macOS libgomp hangs at
!   random in a team barrier when the host fallback of a target region starts a parallel region with two or more threads
!   (KNOWN_ISSUES QCF1); one thread also makes the device path independent of OMP_NUM_THREADS. Then OMP_TARGET_TL is
!   "thread_limit(1)", else empty. Use: on every directive that starts a target region with teams or parallel inside,
!   !$omp target teams distribute parallel do OMP_TARGET_TL private(...)
#ifdef ALF_OMP_SERIAL_TARGET
#define OMP_TARGET_TL thread_limit(1)
#else
#define OMP_TARGET_TL
#endif
