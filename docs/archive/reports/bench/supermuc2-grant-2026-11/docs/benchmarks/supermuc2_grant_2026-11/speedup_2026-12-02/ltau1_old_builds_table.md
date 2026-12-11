> Archived copy (#200, 2026-12-11) of docs/benchmarks/supermuc2_grant_2026-11/speedup_2026-12-02/ltau1_old_builds_table.md from tag archive/bench/supermuc2-grant-2026-11, commit 1bad1dddb54f68186b96ef59c92d3b51b26cd882, commit date 2026-12-02. Read-only record; the code it describes is not in the tip unless stated.

| code | layout | L=16 s/sweep | L=24 | L=32 | node sweeps/h L=16 | L=24 | L=32 | speedup over CPU node L=16 | L=24 | L=32 |
|---|---|---|---|---|---|---|---|---|---|---|
| ALF CPU 410c7b04 | 112x1 | 5.8 | 54.9 | 410.3 | 69517 | 7344 | 983 | 1.0 | 1.0 | 1.0 |
| ALF GPU 410c7b04 | 4/tile, 2 thr (L16, L24), 3 thr (L32) | 2.29 | 8.9 | 22.5 | 50306 | 12944 | 5120 | 0.7 | 1.8 | 5.2 |
| ALF GPU Intel-opt. d1060305 | 4/tile, 1 thr (L16), 3 thr (L24, L32) | 0.57 | 2.76 | 14.4 | 202105 | 41739 | 8000 | 2.9 | 5.7 | 8.1 |