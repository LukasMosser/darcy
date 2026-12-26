# SPE10 model 2 CPU pressure solve

On an Apple M1 Pro, four threads reduced median time for one frozen pressure
solve from **8.00 s to 4.65 s**. All six runs reached the same measured
residual and solution error. This test covers a single scalar equation over
the entire active grid. It cannot establish the speed or the production
accuracy of a coupled reservoir simulation.

| Thread limit | Setup (s) | Solve (s) | Setup + solve (s) | CG iterations | Relative residual | Relative error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0.256 | 7.999 | 8.247 | 151 | 8.64e−9 | 3.26e−8 |
| 4 | 0.257 | 4.646 | 4.897 | 151 | 8.64e−9 | 3.26e−8 |

Each time column reports its own median over three runs. The solve speedup
was 1.72×, or 1.68× including hierarchy setup. The four-thread solves ranged
from 4.55 to 5.93 seconds on the shared host. See [all trials](amg.csv) for
timings and run order.

## Reproduce

Run at the repository root. [The fetch script](../../bench/spe10/fetch.py)
checks the deck and includes against pinned OPM Git blob identifiers. The
recorded host ran macOS 14.2.1 with Rust 1.92.0 and native CPU optimizations.

```sh
python3 bench/spe10/fetch.py
RUSTFLAGS="-C target-cpu=native" DARCY_AMG_CSV=amg-local.csv \
  cargo test --locked --release --lib --features amg-bench \
  amg::tests::spe10_pressure -- --ignored --nocapture
```

The [test](../../src/amg.rs) checks the active cells, well connections,
control targets and report count. It alternates which thread count runs
first. Set `DARCY_AMG_REPEATS` to change the number of pairs. Omitting
`DARCY_AMG_CSV` leaves the trial output on stderr only.

## What is timed

The input is SPE10-MOD02-01, with 1,094,421 active cells and 7,485,113
stored matrix entries. The symmetric operator uses harmonic face permeability,
arithmetic mean mobility frozen at the initial equilibrium and pressure
storage over five days, the maximum timestep in `TUNING`. The diagonal includes
the four producers with quarter well indices. Eliminating the fixed-rate
injector pressure couples its 84 active connections. This approximation
omits mobility derivatives and changes in gravity head.

The exact solution at normalized cell centers is
`cos(πx) + 0.5 cos(2πy) + 0.25 cos(πz)`. The right-hand side is its matrix
product. Each run starts from zero, applies one eight-level algebraic
multigrid V-cycle per conjugate gradient iteration and stops at relative
residual 1e−8. The test independently recomputes the Euclidean norms
`||b − Ax|| / ||b||` and `||x − x_exact|| / ||x_exact||`.

Setup includes building the hierarchy and factoring its smallest operator.
Input parsing, assembly of the fine matrix and copying that matrix for each
run are excluded. Solve time includes forming the right-hand side, allocating
work vectors, iterating and checking the result.

## Using AMG in the general CPU solver

Set `DARCY_AMG_THREADS=4` to enable algebraic multigrid for pressure systems
with upper half-bandwidth above 48. A value of 1 enables serial AMG. Unset
or zero leaves these systems on block ILU alone. Narrow bands retain their
direct solver. The feature flag above only adds the benchmark test.

The [coupled solver](../../src/linear.rs) uses BiCGSTAB with a pressure
correction followed by block ILU. It refreshes coarse coefficients across
Newton iterations and falls back to block ILU if AMG setup fails. Parallel
row operations use up to 64 threads with at least 24,000 rows per worker.
Coarse levels run serially. Iteration counts in the scalar test do not
predict the coupled system's iteration count.
