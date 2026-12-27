# Apple Metal history solver

Use `--metal` to run the three-by-three block sparse matrix products of
the METRIC corner-point history solver on a Mac GPU. This experimental
backend requires macOS, a Mac2-family Metal device and Xcode command
line tools. Build and run it from the Darcy root with

~~~sh
cargo build --release --locked --features metal --bin darcy-history
target/release/darcy-history CASE.DATA --metal --intervals 1 --completion-history > metal.json
target/release/darcy-history CASE.DATA --intervals 1 --completion-history > cpu.json
~~~

Substitute a supported METRIC history deck for `CASE.DATA`. For a
self-contained six-cell example, use the physical history test below.
The Rust entry point is `corner::history::simulate` with
`HistoryOptions { backend: Backend::Metal, ..Default::default() }`.
The CLI prints the selected device and graph size on stderr. The JSON
adds `metal_products` for completed dispatches and `metal_retries`
for solves repeated on the CPU. A static case can require zero products.
An unavailable device, a failed command or a missing build feature is an
error. The default build and the FIELD driver remain CPU-only unless
another supported backend is selected. Use just one backend per run.

## Numerical contract

Darcy assembles the Jacobian and residual, eliminates wells, computes
the preconditioner and updates the nonlinear state on the CPU. The
Metal kernel evaluates each row of `A x` during BiCGSTAB. Row and
column indices stay on the device. One matrix upload serves every
iteration of a linear solve. A synchronous dispatch writes the product
to shared memory before the CPU resumes the Krylov recurrence.

Each matrix and vector entry is represented by two floats. The leading
term is the nearest single-precision value and the trailing term
approximates the difference. The kernel uses fused multiply-add to
recover the leading product error, adds both cross terms and compensates
summation error. It omits the low-low product. The exponent range is
that of a float. The CPU recomputes the residual using the original
double-precision coefficients before accepting a solution,

~~~text
||b - A x||₂ ≤ linear_tolerance × ||b||₂ .
~~~

A failed iteration or an inaccurate residual triggers one CPU solve
from zero, with the same tolerance, iteration limit and residual check.
This check bounds the linear residual. It cannot guarantee identical
nonlinear iterations, phase changes, well allocations or timestep cuts.
Host transfers, synchronization and the second residual evaluation can
cost more than the kernel saves. Measure the complete simulation on the
target workload before drawing conclusions about speed.

## Comparing histories

Pass the same `--endpoints days.txt --endpoint-snapshots DIR` to each
backend using separate output directories. The text file contains
increasing elapsed days, including every scheduled report date up to
the requested horizon. `day-<day>.csv` includes pressure in bar absolute,
water and gas fractions and solution ratios with zero-based global cell
indices. Ordinary `--snapshots` continues to retain only scheduled dates.
The JSON includes additional accepted substeps. Compare by elapsed time,
cell address and well completion, and record any extra substeps. For
long histories, bound memory by splitting the replay at [native
checkpoints](restart.md). Snapshots remain in memory until a run finishes.

## Verification

The macOS CI build checks compilation, linking, shape validation, and
the CPU snapshot path. Normal CPU tests exercise rejection of the Metal
option in a build without Metal. On a Mac with a physical GPU, run

~~~sh
cargo test --release --locked --features metal --lib metal:: -- --include-ignored
cargo test --release --locked --features metal --test history metal_history -- --ignored
~~~

The first command covers mixed-sign cancellation, buffer reuse and an
out-of-range input that must retry in double precision. The second
compares a two-day production history at four half-day endpoints. It
requires actual dispatches, zero retries, and checks pressure, saturation,
dissolved gas, completion rates and component conservation. Hardware
verification so far covers an Apple M1 Pro. Larger field cases require
their own convergence and accuracy studies.
