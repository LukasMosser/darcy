# Three-phase black oil on CUDA

Build with stable Rust, an NVIDIA GPU and the CUDA Toolkit on Linux. The benchmark used Rust 1.88 and CUDA 12.8.1. Set `CUDA_HOME` for a nonstandard toolkit path. Set `CUDA_ARCH=sm_90` to build for H100 without a local device. Otherwise the build detects the local architecture.

```sh
cargo build --release --locked --features cuda --bin darcy-cuda
target/release/darcy-cuda tests/small.DATA
python3 bench/fetch.py
target/release/darcy-cuda .data/spe1/SPE1CASE1.DATA --output live.csv
target/release/darcy-cuda .data/spe3/SPE3CASE2.DATA --blocks 1,304 > wet.csv
target/release/darcy-cuda .data/spe9/SPE9.DATA 310 --verbose > first310days.csv
target/release/darcy-cuda .data/spe10/SPE10-MOD01-01.DATA --preconditioner cpr-amg > model1.csv
```

The optional positional argument stops at an elapsed day, shortening the last interval if needed. Gas cases use the three-equation backend automatically. A restricted class of waterfloods, including SPE10 model 2, uses a [two-equation specialization](cuda.md) with pressure multigrid. Use `--blackoil` to force the three-equation method. It accepts the CPU solver's timestep, tolerance, probe and output options and uses the same CSV units and JSON diagnostics. Both general solvers accept `--repeat N`. They reread the deck and rebuild all simulation state on each call, printing diagnostics for each and writing CSV only on the last.

## What runs where

The FIELD path below runs assembly and linear algebra on the device. The
[METRIC history path](corner-point.md#norne-history) uses the same CUDA
pressure setup and BiCGSTAB kernels. With `darcy-history --gpu`, its
[regional fluid laws](../cuda/metric.cuh) and [reservoir assembly](../cuda/metric_system.cuh)
run on the device along with [well constraints](../cuda/metric_wells.cuh),
damping, primary updates, phase switching and [seawater transport](../cuda/metric_tracer.cuh).
Use `--gpu-host-wells` for CPU well equations, damping and tracer transport.
Use `--gpu-host-tracer` to move just tracer transport to Rust. The
`--verify-assembly` option checks the normalized system, well solves,
damping, phase flags, primaries and concentrations against Rust.

The following details describe the FIELD path.

- [Rust](../src/blackoil.rs) reads the schedule, initializes the reservoir using the same [grid builder](../src/model.rs) as the CPU solver, and orders the active cells. It packs two-point transmissibilities, signed depth differences, well connections, probe indices and fluid tables once for each simulation.
- [Device fluid functions](../cuda/fluid.cuh) evaluate pressure-dependent phase properties, component accumulation, capillary pressure, relative permeability and three forward derivatives in double precision. The third primary variable is solution gas ratio in undersaturated oil, gas saturation when both hydrocarbons are present, or vaporized oil ratio in undersaturated gas. Switching, dissolution limits, condensation and the update bounds follow the [CPU equations](numerics.md).
- [CUDA kernels](../cuda/blackoil.cu) form one row per cell. Oil flux carries dissolved gas at the upstream oil composition. Gas flux carries vaporized oil at the upstream gas composition. Each perforated well solves its rate or bottom-hole pressure constraint, including pressure derivatives between perforations. The GPU evaluates component imbalance before transforming the Jacobian to reservoir volume rows.
- Rust receives a small convergence summary after each residual evaluation and well rates and requested probes after each accepted step. The cell state, history, sparse matrix and linear iterations stay on the device. Errors propagate to the caller. A failed GPU run never substitutes a CPU simulation.

## Choosing the GPU preconditioner

Use `--preconditioner` on `darcy-cuda` or pass a `Preconditioner` to
`blackoil::simulate_with`. Explicit selection also activates the general
three-phase solver. Omit the option for automatic waterflood dispatch.

| Option | Three-phase algorithm |
|---|---|
| `auto` (default) | CPR with reduction AMG above 512 active cells when the half-bandwidth is at most 32. Use block DILU elsewhere. |
| `dilu` | Block DILU alone |
| `cpr-amg` | Reduction AMG through half-bandwidth 32, aggregation AMG on wider graphs, then block DILU in both cases |
| `cpr-aggregation` | Force aggregation AMG followed by block DILU on any width |

The half-bandwidth is the largest distance between coupled active row indices
after grid ordering, including well connections. The limit of 32 allows one
CUDA block of up to 1,024 threads to process a square tile. Automatic selection
keeps the existing small-grid and wide-grid defaults. Use `--verbose` to
inspect the selection. The JSON field `gpu_cpr` records the method, tile width
(zero for aggregation), number of levels including the finest, and V-cycles
applied across all linear solves, including retries.

## Constrained pressure residual

Let `A` and `r` be the volume-scaled three-equation Jacobian and linear residual.
The preceding change of rows removes dissolved gas and vaporized oil using
the current cell's frozen composition and converts surface to reservoir
volumes. Let `S` sum the three rows per cell and `E` insert a scalar into
the pressure slot, leaving both transport slots zero. The GPU rebuilds
`H = S A E` at every Newton correction. Each right preconditioner application
performs a pressure stage followed by a full-system stage.

```text
p = V_cycle(H, S r)
z = E p + block_DILU(A, r - A E p)
```

All levels, temporary vectors and sparse operators remain on the GPU.
Both pressure methods keep all well couplings. They use double precision,
and an invalid pressure pivot is reported as an error. Neither method uses
pivoting or automatic regularization.

### Narrow pressure graphs

[Block reduction](../cuda/reduction.cuh) partitions consecutive pressure
rows into tiles of width equal to the half-bandwidth (at least one).
This yields a block tridiagonal matrix. Padding rows in the last tile are
independent identity equations with zero right-hand sides. Eliminate the
even blocks F and retain the odd blocks C. Each F diagonal block can be
inverted independently in shared memory. In F,C order the transfers and
coarse operator are

```text
P = [-inv(H_FF) H_FC ; I]          (vertical stack)
R = [-H_CF inv(H_FF), I]
H_c = R H P = H_CC - H_CF inv(H_FF) H_FC
```

This is reduction AMG with ideal transfers and exact F relaxation, equivalent
to block cyclic reduction. The V-cycle restricts the right-hand side,
solves the final tile and back-substitutes through all levels. With no
coefficient dropping it solves the scalar pressure system to roundoff.
The full three-component system still needs Krylov iterations. Model 1
uses 20-row tiles and seven levels with 100, 50, 25, 12, 6, 3 and 1 tiles.

### Wide pressure graphs

[Rust](../src/gpu_aggregation.rs) builds the hierarchy once using normalized
transmissibilities. Two pairings form aggregates of up to four rows.
Well-only edges participate in the operator but carry no pairing strength.
The [CUDA setup](../cuda/aggregation.cuh) gathers the current coefficients
into each Galerkin product `Pᵀ H P` using piecewise-constant interpolation.
The V-cycle uses two damped Jacobi sweeps before and after correction,
with a dense inverse on the last level of at most 64 rows. Convergence
depends on the strength of the connections and anisotropy. Test this mode
on the target grid before using it for large cases.

## Linear solve and nonlinear acceptance

The matrix has dense 3 × 3 blocks on a symmetric sparsity pattern. The coefficients can be nonsymmetric. For standalone DILU, Rust greedily colors the graph including edges between completions of a common well. With CPR, Rust colors only physical connections. The DILU stage then omits same-color well edges to avoid serializing layers of a long completion. The full matrix product still includes every edge. Colors determine the order of block diagonal incomplete LU (DILU) factorization and triangular sweeps. Every row of a color can run independently. The diagonal pivot is

```text
D_i = A_ii - sum over earlier neighbors j of A_ij inverse(D_j) A_ji
```

Each Newton correction runs right-preconditioned BiCGSTAB in a persistent kernel. Standalone DILU on graphs with at most 512 cells can cache the blocks, pivots, adjacency and work vectors in one thread block if they fit the device's shared memory. Larger systems launch a cooperative grid capped at resident capacity. A strided single-block kernel also handles devices without cooperative launch. Global reductions synchronize the iterations. The default relative residual target is 0.01. An exhausted iteration limit or numerical breakdown rejects the timestep.

Acceptance requires the same local volume and global component bounds as the general CPU solver, by default 1e-4 and 1e-7. After damping a difficult correction, CUDA restores full steps when the local residual falls by half. Iteration counts and internal timesteps may differ from CPU ILU and pressure correction. A retry restores the accepted primary variables, component masses, solution gas limit and well column history. Only accepted substeps contribute to cumulative production and injection.

## Coverage and tests

The [keyword limits](keywords.md) apply. The well layout, names, reference depths and injection or production direction must remain fixed. Rates, limits and productivity can change. The solver uses one region and one GPU. Large completion sets create dense couplings. The 1.1 million cell waterflood measurements apply only to the two-equation method.

```sh
# Test physical properties, state changes and derivatives without a GPU using C++17.
python3 bench/fetch.py
cargo test --locked --lib gpu_fluid -- --include-ignored

# Test real device solves, dissolved gas limits after a retry, rates and dispatch.
cargo test --release --locked --features cuda --test blackoil --test water
```

The [SPE10 model 1 study](../results/model1/README.md) measures GPU CPR-AMG on all 800 reports. The [full schedules and measured errors](../results/blackoil/README.md) include SPE1, wet-gas SPE3 and the stepped SPE9 grid.
