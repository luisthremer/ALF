# Files are grouped into folders by role; file names stay

File names in `Prog/` and `Libraries/` are not descriptive, but the ALF community knows them. We decided to keep every
name and group the files into folders by their role for the reader (`init/`, `monte_carlo/` with sub-folders that
follow the algorithm, `model/`, `observables/`; in `Libraries/`: `common/`, `parallel/`, `io/`, `lattice/`,
`linalg/`, `accelerate/`), with one README per folder that says in one line what each file does. This overrides the
old AGENTS.md rule "`Prog/` flat, no sub-folders". Analysis-only modules move to `Analysis/{jackknife,maxent}`.
Binaries stay at `Prog/ALF.out` and `Analysis/ana.out` (about 20 references plus pyALF).
