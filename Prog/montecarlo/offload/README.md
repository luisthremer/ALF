# Prog/montecarlo/offload

Generic device code of the sweep: OpenMP offload, no vendor library, for walker groups of any width.

- `gpu_tile_flush_mod.F90`: the storage of a block of vertex visits (`tile_work_t`), its gather from the Green functions of a group and its flush into them (`Tile_gather`, `Tile_flush`), and the capacity rule of a block (`Tile_visit_fits`).
- `gpu_tile_mod.F90`: the decisions of a block of vertex visits for a walker group (`tile_visits_t`, `Tile_check_visits`, `Tile_decide`), between the gather and the flush, one launch per block; the rules come from `vertex_rules_mod`.
