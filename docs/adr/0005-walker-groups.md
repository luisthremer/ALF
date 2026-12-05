# Algorithm steps take a walker group; the goal is batching level W2

Batching several walkers per GPU must happen (one walker is latency-bound; 8 independent walkers under MPS gave about
4x on the H100 at L=24). We decided that algorithm routines take a walker group (one walker = a group of size one,
bitwise identical on the host), rather than staying single-walker with one queue per walker, because only groups
reduce the number of launches at small sizes. Model data that may differ per walker is reached through the walker,
so the structure allows W2 (same model and size, different couplings); W1 is implemented first. W3 (different
models or sizes in one group) is dropped: those run as separate MPI groups with PARALLEL_PARAMS, each with its own
acceleration file and group size, so the Hamiltonian interface stays untouched.
