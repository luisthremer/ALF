# Upstream issue drafts, small-bugs-2 (not filed)

HE1 and T15-1 below. The manager decides whether to file them (HE1 may rather be a comment on ALF-QMC/ALF#664).

## T15-1: Hubbard on a periodic chain with L1 = 2: Kin_scal counts the bond twice

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master 224d0aa1):** `Prog/Predefined_Hop_mod.F90:1930-1944` (`Predefined_Hoppings_Compute_Kin`), called from `Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90:753`.

For every unit cell I the loop adds the bond I -> I + (n_1, n_2) once per bond-list entry. With `Lattice_type = "N_leg_ladder"`, `L1 = 2`, `L2 = 1` the lattice has two sites and the neighbour of site 1 in direction a_1 and of site 2 in direction a_1 is the other site, so the single bond 1-2 is added twice. The hopping matrix (`Op_T`) contains the bond once, so `Kin_scal` (and `Ener_scal`) is twice the value belonging to the simulated Hamiltonian.

**Reproduction (master, GNU noMPI):** `Start/parameters` with `Lattice_type = "N_leg_ladder"`, `L1 = 2`, `L2 = 1`, `Checkerboard = .F.`, `Mz = .F.`, `ham_U = 0`, `ham_T = 1`, `ham_chem = 0`, `Beta = 1`, `N_SUN = 2`, `N_FL = 1`. `Kin_scal` = -1.84846863 in every bin. Exact for one bond with eigenvalues +-1: N_SUN * (-f(-1) + f(1)) with f the Fermi function = -0.92423431.

**Impact:** only L = 2 periodic directions. Unphysical size, so low priority. Fix options: skip the second bond for L = 2, or document that L = 2 periodic is not supported.

## HE1: HMC alone is not ergodic on the continuous-field Hubbard model

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master 224d0aa1):** HMC update in `Prog/Langevin_HMC_mod.F90`; no start-up check in `Prog/main.F90` for the combination `HMC = .True.`, `Sequential = .False.`, `Global_moves = .False.`.

HMC with these settings samples one connected region of the continuous field space. Fermion determinant zeros separate the space, and molecular dynamics cannot cross them. Check on a fork (4x4, U = 4, beta = 4, dtau = 0.1, Continuous HS, Leapfrog_steps = 5, Delta_t_Langevin_HMC = 0.1, 6 seeds): energy differs from a run with sequential updates by z = 5.3; per-seed kinetic energies -20.72 .. -21.07 with errors about 0.015, so the seeds disagree with each other; one seed stopped with "unstable".

**Suggestion:** document that HMC needs Sequential or Global_moves for ergodicity, and print a warning at start-up when neither is set. The fork now warns (stderr and info file, no stop). Related: ALF-QMC/ALF#664.
