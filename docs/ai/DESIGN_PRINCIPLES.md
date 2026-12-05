# ALF design principles

The rules every change must follow. Each rule is checkable in review or CI; the reason behind it is in the linked
decision record (`docs/adr/`). Words are used as defined in [`GLOSSARY.md`](../../GLOSSARY.md). Ideas for later live in
[`OPTIMIZATION.md`](OPTIMIZATION.md); the interview that produced these rules is in
[`readability/GRILL_NOTES.md`](readability/GRILL_NOTES.md).

Status: draft, 2026-12-05.

## Correctness

1. Every change keeps the host path bitwise identical. ([0009](../adr/0009-correctness-host-bitwise-devices-replay.md))
2. Every other backend meets `docs/ai/phase2/GPU_TOLERANCE_RULE.md`, shown by the replay test for each model and
   simulation type. ([0009](../adr/0009-correctness-host-bitwise-devices-replay.md))
3. Input files, output files and the Hamiltonian interfaces do not change, except where a decision record says so
   (the acceleration file, [0004](../adr/0004-speed-settings-only-in-acceleration-file.md)).
4. No measurable speed loss on the existing benchmarks.

## Structure

5. Files keep their names; they are grouped into folders by role, and each folder has a README with one line per
   file. ([0006](../adr/0006-group-files-do-not-rename.md))
6. `main.F90` contains the init call, the full bin and sweep loop with a comment per section, and the finalize call;
   nothing else. ([0008](../adr/0008-main-loop-stays-visible.md))
7. `#if` only in the module its class allows: platform switches in `Libraries/` adapters, program variants in their
   own module, numerical variants unchanged for now. None in `main.F90` or new code.
   ([0007](../adr/0007-preprocessor-switch-classes.md))
8. One file per independent unit (for example one predefined observable per file); a thin module re-exports them so
   callers do not change.
9. Dependency direction: common <- linalg <- accelerate <- Prog; Analysis <- linalg. Nothing in `linalg/` or
   `Analysis/` uses `accelerate/`. ([0003](../adr/0003-linalg-below-accelerate.md))

## No duplicate code

10. An algorithm's control flow exists exactly once, in `Prog/`. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
11. Code shared by several routines goes into one helper (for example `Predefined_Obs_helper_mod`), not into copies.
12. A fused kernel exists once per slot; backends wrap it, they do not copy it.

## Acceleration

13. The algorithm reaches the hardware only through slots, one slot per algorithm step; a variant may fuse only
    inside its slot. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
14. Backends are named after technologies; no vendor or machine name appears outside `accelerate/backends/` and the
    machine files. ([0002](../adr/0002-backends-by-technology.md))
15. The algorithm and the GPU code know about a model only what the host engine knows: no model names, no
    observable layouts. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
16. Walker data stays on the device between algorithm steps; every copy happens at a named synchronisation point,
    and bytes moved per sweep are counted and printed. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
17. Algorithm steps take a walker group; a single walker is a group of size one. Model data that may differ per
    walker is reached through the walker. ([0005](../adr/0005-walker-groups.md))
18. Every variant passes the same test against the host variant before it can be selected. New variants and schemes
    live at their final place with status `experimental`, each with a short README, and are selectable only when the
    acceleration file allows it. Alternatives that look useless stay experimental instead of being deleted.

## Settings

19. `parameters` (`VAR_QMC`) says *what* is simulated: model, physics, statistics and `Nwrap`. The acceleration file
    says *how* it is computed: every choice of method or implementation, even one that changes rounding. The
    precision guard checks that the how does not break the what.
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
20. Each variant declares its own settings next to its code. Unknown names, values out of range and settings the
    chosen variant does not use stop the run; a setting no variant reads fails CI.
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
21. No environment variable is read outside `accelerate/config/` (CI check). Debug switches live in the debug namelist, read only by a debug build, which says so in red.
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
22. The info file shows the device and every acceleration setting with its source (file or untuned default).

## Optimisation

23. A speed-up goes to the lowest level that solves it: tuning, then a new variant, then algorithm research. New
    ideas are added to [`OPTIMIZATION.md`](OPTIMIZATION.md), not lost in chat.
