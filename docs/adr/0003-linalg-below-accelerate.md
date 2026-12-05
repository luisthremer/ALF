# Vendor-free linear algebra sits below `accelerate/`; Analysis never depends on `accelerate/`

`mymats_mod` and `Mat_subroutines_mod` call the `la_*` interface, and `Analysis/` uses `mymats_mod` and
`matrix_mod`. Putting `la_*` inside `accelerate/` would make every analysis build depend on dispatch, config and GPU
SDKs. We decided: `Libraries/linalg/` holds the `la_*` interface with its host implementation and the vendor-free
helpers; vendor `la_*` implementations live in `accelerate/backends/<technology>/` next to that technology's slots.
Dependency direction: common <- linalg <- accelerate <- Prog; Analysis <- linalg. A CI check fails if `linalg/` or
`Analysis/` uses an `accelerate/` module. (Ten independent opinions, 8 for this layout, 2 for `accelerate/linalg/`.)
