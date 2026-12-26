# Single-thread benchmark results

Compare each pair within its own host. Times are median elapsed seconds. The ratios divide reference time by Darcy time. The solvers use their respective default convergence criteria and adaptive timesteps. See [accuracy by date](accuracy.md) before interpreting speed differences.

## Process time on Linux

For each Linux case, Darcy and Flow shared a Modal CPU worker. We alternated solver order for 3 trials per case with result files disabled. The builds used flow 2024.10 and rustc 1.85.1 (4eb161250 2025-03-15) (built from a source tarball). Reported hosts include AuthenticAMD family 25 model 1, AuthenticAMD family 25 model 17. SPE3 and SPE9 were remeasured after a change to well history at rate switches. Process times include startup, parsing and shutdown. RSS is the median peak resident memory. The raw [Flow](flow/) and [Darcy](darcy-flow/) files include kernel and user CPU time. See [the runner](../bench/flow/README.md).

| Deck | Darcy (s) | Flow (s) | Speedup | Darcy (MiB) | Flow (MiB) |
|---|---:|---:|---:|---:|---:|
| SPE1CASE1 | 0.1082 | 1.2314 | 11.38× | 4.7 | 196.7 |
| SPE1CASE2 | 0.1259 | 1.3621 | 10.82× | 4.7 | 196.7 |
| SPE1CASE2_ACTNUM | 0.0251 | 0.4891 | 19.46× | 4.6 | 195.7 |
| SPE1CASE2_FAMII | 0.1252 | 1.3757 | 10.99× | 4.7 | 196.8 |
| SPE1CASE2_NOWELLS | 0.0097 | 0.3550 | 36.46× | 4.2 | 195.4 |
| SPE1CASE2_OILGAS | 0.0480 | 0.6395 | 13.32× | 4.7 | 195.8 |
| SPE1CASE2_SLGOF | 0.1253 | 1.3445 | 10.73× | 4.7 | 196.7 |
| SPE3CASE1 | 0.1242 | 1.2930 | 10.41× | 4.8 | 197.6 |
| SPE3CASE2 | 0.1179 | 1.2711 | 10.78× | 4.8 | 197.7 |
| SPE9 | 2.6716 | 11.3631 | 4.25× | 27.6 | 292.4 |
| SPE10-MOD01-01 | 4.1892 | 18.2927 | 4.37× | 8.9 | 216.8 |

## Fresh Rust process and warm Julia call on macOS

Apple M1 Pro, 5 trials per case. rustc 1.92.0 (ded5c06cf 2025-12-08), Julia 1.11.6 and JutulDarcy 0.3.10. Darcy includes process startup. JutulDarcy excludes package loading and the initial warm-up. Both include parsing. JutulDarcy retains in-memory states and summary data. Darcy computes the report values and discards them. These runs were collected at different times on the same shared host. See [Jutul notes](../bench/JUTUL.md), [Julia trials](jutul/) and [Rust trials](darcy/).

SPE1CASE1 and SPE9 are diagnostic comparisons. JutulDarcy ignores DRSDT in the first and uses different grid connections in the second. SPE3 also has differences in initialization and idle well pressures.

| Deck | Darcy (s) | Jutul warm (s) | Ratio | Jutul first script (s) |
|---|---:|---:|---:|---:|
| SPE1CASE1 | 0.1061 | 0.9241 | 8.71× | 25.53 |
| SPE1CASE2 | 0.1325 | 1.2108 | 9.14× | 17.58 |
| SPE1CASE2_ACTNUM | 0.0217 | 0.2387 | 11.01× | 28.48 |
| SPE1CASE2_FAMII | 0.1193 | 0.8454 | 7.09× | 11.54 |
| SPE1CASE2_NOWELLS | 0.0048 | 0.0219 | 4.58× | 20.16 |
| SPE1CASE2_OILGAS | 0.0420 | 0.2627 | 6.26× | 55.04 |
| SPE1CASE2_SLGOF | 0.1175 | 0.4906 | 4.18× | 15.01 |
| SPE3CASE1 | 0.1249 | 1.1905 | 9.53× | 49.94 |
| SPE3CASE2 | 0.1320 | 0.9521 | 7.21× | 49.49 |
| SPE9 | 2.7167 | 15.1154 | 5.56× | 38.29 |
| SPE10-MOD01-01 | 4.4958 | 27.1124 | 6.03× | 70.72 |

## Internal solver timers

Each simulator defines its internal timer differently. Flow rounds to centiseconds. The short closed-grid case is sensitive to that rounding. Compilation is excluded.

| Deck | Linux Darcy (s) | Flow (s) | macOS Darcy (s) | Jutul (s) |
|---|---:|---:|---:|---:|
| SPE1CASE1 | 0.1012 | 0.91 | 0.1027 | 0.8451 |
| SPE1CASE2 | 0.1182 | 1.04 | 0.1261 | 1.0498 |
| SPE1CASE2_ACTNUM | 0.0184 | 0.17 | 0.0176 | 0.2049 |
| SPE1CASE2_FAMII | 0.1171 | 1.05 | 0.1160 | 0.7812 |
| SPE1CASE2_NOWELLS | 0.0017 | 0.04 | 0.0009 | 0.0088 |
| SPE1CASE2_OILGAS | 0.0403 | 0.31 | 0.0384 | 0.2270 |
| SPE1CASE2_SLGOF | 0.1173 | 1.03 | 0.1135 | 0.4339 |
| SPE3CASE1 | 0.1166 | 0.99 | 0.1217 | 1.0354 |
| SPE3CASE2 | 0.1117 | 0.97 | 0.1289 | 0.8623 |
| SPE9 | 2.6613 | 10.78 | 2.7071 | 12.7527 |
| SPE10-MOD01-01 | 4.1796 | 17.88 | 4.4890 | 24.4098 |

## CPU and memory

Linux CPU time is the median of user plus kernel seconds, measured with GNU time. Memory on macOS is peak RSS in MiB. Darcy reports the median across independent processes. Julia includes its runtime, loaded packages and the high-water mark over all repetitions in one process.

| Deck | Linux Darcy CPU (s) | Flow CPU (s) | macOS Darcy (MiB) | Julia process (MiB) |
|---|---:|---:|---:|---:|
| SPE1CASE1 | 0.10 | 1.11 | 2.5 | 816.3 |
| SPE1CASE2 | 0.12 | 1.24 | 2.6 | 782.6 |
| SPE1CASE2_ACTNUM | 0.02 | 0.38 | 2.4 | 854.9 |
| SPE1CASE2_FAMII | 0.12 | 1.26 | 2.4 | 871.2 |
| SPE1CASE2_NOWELLS | 0.01 | 0.25 | 2.1 | 822.2 |
| SPE1CASE2_OILGAS | 0.04 | 0.53 | 2.3 | 844.8 |
| SPE1CASE2_SLGOF | 0.12 | 1.23 | 2.4 | 902.3 |
| SPE3CASE1 | 0.12 | 1.18 | 2.5 | 943.7 |
| SPE3CASE2 | 0.12 | 1.15 | 2.5 | 928.6 |
| SPE9 | 2.63 | 11.10 | 28.0 | 1292.0 |
| SPE10-MOD01-01 | 4.12 | 17.90 | 6.9 | 1230.8 |

## Nonlinear and linear work

Each entry lists accepted steps / Newton updates / linear iterations in one trial. The reference counts come from each simulator's own counters. Counts on failed trials, stopping rules and work per iteration may differ. The last column is the largest absolute relative component inventory error in either Darcy run.

| Deck | Linux Darcy | Flow | macOS Darcy | Jutul | Inventory error |
|---|---:|---:|---:|---:|---:|
| SPE1CASE1 | 123 / 336 / 508 | 123 / 315 / 447 | 123 / 336 / 508 | 129 / 415 / 943 | 9.93e-07 |
| SPE1CASE2 | 123 / 407 / 589 | 123 / 385 / 505 | 123 / 407 / 589 | 129 / 415 / 943 | 4.73e-07 |
| SPE1CASE2_ACTNUM | 15 / 72 / 74 | 18 / 68 / 76 | 15 / 72 / 74 | 23 / 91 / 164 | 2.59e-07 |
| SPE1CASE2_FAMII | 123 / 404 / 585 | 123 / 391 / 514 | 123 / 404 / 585 | 128 / 408 / 929 | 4.08e-07 |
| SPE1CASE2_NOWELLS | 8 / 0 / 0 | 8 / 16 / 0 | 8 / 0 / 0 | 8 / 8 / 8 | 0.00e+00 |
| SPE1CASE2_OILGAS | 39 / 119 / 239 | 39 / 125 / 215 | 39 / 119 / 239 | 42 / 134 / 364 | 4.65e-08 |
| SPE1CASE2_SLGOF | 123 / 407 / 589 | 123 / 385 / 505 | 123 / 407 / 589 | 129 / 415 / 943 | 4.73e-07 |
| SPE3CASE1 | 181 / 398 / 398 | 179 / 383 / 382 | 181 / 398 / 398 | 180 / 420 / 1222 | 1.60e-06 |
| SPE3CASE2 | 181 / 394 / 394 | 179 / 375 / 394 | 181 / 394 / 394 | 181 / 397 / 1213 | 1.37e-06 |
| SPE9 | 93 / 330 / 1247 | 93 / 231 / 389 | 93 / 330 / 1247 | 97 / 316 / 1573 | 2.44e-06 |
| SPE10-MOD01-01 | 835 / 2454 / 4159 | 813 / 1947 / 3947 | 835 / 2454 / 4159 | 881 / 2843 / 12970 | 2.75e-06 |
