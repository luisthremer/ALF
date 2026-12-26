! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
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
!
! Kernels in which one team works on one matrix and its threads share the rows (panels of the QR and of the LU, decisions of a
!   tile): OMP_TEAM_LIMIT on the target teams directive, OMP_TEAM_THREADS on the parallel directive in it. Without the
!   numbers a compiler may take fewer threads. TEAM_ROWS is also the size of the arrays of a team.
#define TEAM_ROWS 256
#ifdef ALF_OMP_SERIAL_TARGET
#define OMP_TEAM_LIMIT thread_limit(1)
#define OMP_TEAM_THREADS
#else
#define OMP_TEAM_LIMIT thread_limit(TEAM_ROWS)
#define OMP_TEAM_THREADS num_threads(TEAM_ROWS)
#endif
! ALF_OMP_FLAT_TEAMS: the compiler runs "teams distribute" with a parallel region inside in a mode in which barriers are loops
!   in software (ten times slower). Then such a kernel is one "teams distribute parallel do" with one
!   iteration for each thread of each team, OMP_FLAT_TEAMS(number of teams), and what a team shares is in device memory. It needs teams of
!   exactly TEAM_ROWS threads: linalg_offload_mod looks at the start of the run and stops if there are fewer.
#ifdef ALF_OMP_FLAT_TEAMS
#define OMP_FLAT_TEAMS(n) num_teams(n) thread_limit(TEAM_ROWS)
#endif
! OMP_FLUSH, a line of its own before a barrier: with some compilers the threads of a team see what another one wrote to global
!   memory only after it. ALF_OMP_NO_FLUSH: the compiler refuses the directive in a target region and does not need it.
#if defined(ALF_OMP_NO_FLUSH) || defined(ALF_OMP_SERIAL_TARGET)
#define OMP_FLUSH
#else
#define OMP_FLUSH !$omp flush
#endif
! ALF_OMP_LINE_PARTS: a line that is multiplied by a small matrix is made four elements at a time, else all at once.
#ifdef ALF_OMP_LINE_PARTS
#define OMP_LINE_PARTS
#endif
! ALF_OMP_TEAM_LINES: a team has one small matrix for this many neighbouring lines, else the loops are collapsed into one.
#ifdef ALF_OMP_TEAM_LINES
#define OMP_TEAM_LINES ALF_OMP_TEAM_LINES
#endif
! ALF_OMP_LAUNCHERS: the most host threads that may start target regions at the same time without wrong results, if the offload
!   runtime has such a limit; else any number. The walker groups that advance at the same time obey it (group_schedule_mod).
#ifdef ALF_OMP_LAUNCHERS
#define OMP_LAUNCHERS ALF_OMP_LAUNCHERS
#else
#define OMP_LAUNCHERS huge(0)
#endif
