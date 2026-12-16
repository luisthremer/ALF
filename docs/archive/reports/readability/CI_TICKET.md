> Ticket written by Claude (AI) at the repository owner's request, 2026-12-05.

## What

Design and implement a better CI pipeline with better tests for ALF.

## Why

The readability restructuring spec accepts four test seams for now: a whole run compared bit for bit with the old code; a whole run replayed on another backend against the host within the tolerance rule; one slot against the host variant; and start-up checks of the settings files. The owner wants a better pipeline and better tests than this minimum, but decided not to design it now.

## How to start

Do not implement anything from this ticket directly. When work on it starts, the first step is a new grilling session (`/grill-me` or `/grill-with-docs`) with the owner to design the pipeline and the tests. Points known to matter, as input for that session:
- most wall-clock time so far was CI queueing, and each push cancels and restarts a run of about 60 minutes;
- CI has no real GPU; the GPU code runs on the host in the GPU-on-host job, real devices only by hand or in scheduled jobs on the clusters;
- the replay test, the slot tests and the start-up tests from the readability spec;
- the dependency and environment-variable checks from the readability spec.

Related: #2 (readability restructuring spec).
