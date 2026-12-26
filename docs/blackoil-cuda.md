# Three-phase black oil on CUDA

Build with stable Rust, an NVIDIA GPU and the CUDA Toolkit on Linux. The benchmark used Rust 1.88 and CUDA 12.8.1. Set `CUDA_HOME` for a nonstandard toolkit path. Set `CUDA_ARCH=sm_90` to build for H100 without a local device. Otherwise the build detects the local architecture.

```sh
cargo build --release --locked --features cuda --bin darcy-cuda
target/release/darcy-cuda tests/small.DATA
python3 bench/fetch.py
target/release/darcy-cuda .data/spe1/SPE1CASE1.DATA --output live.csv
target/release/darcy-cuda .data/spe3/SPE3CASE2.DATA --blocks 1,304 > wet.csv
target/release/darcy-cuda .data/spe9/SPE9.DATA 310 --verbose > first310days.csv
```

The optional positional argument stops at an elapsed day, shortening the last interval if needed. Gas cases use the three-equation backend automatically. A restricted class of waterfloods, including SPE10 model 2, uses a [two-equation specialization](cuda.md) with pressure multigrid. Use `--blackoil` to force the three-equation method. It accepts the CPU solver's timestep, tolerance, probe and output options and uses the same CSV units and JSON diagnostics. Both general solvers accept `--repeat N`. They reread the deck and rebuild all simulation state on each call, printing diagnostics for each and writing CSV only on the last.

## What runs where

- [Rust](../src/blackoil.rs) reads the schedule, initializes the reservoir using the same [grid builder](../src/model.rs) as the CPU solver, and orders the active cells. It packs two-point transmissibilities, signed depth differences, well connections, probe indices and fluid tables once for each simulation.
- [Device fluid functions](../cuda/fluid.cuh) evaluate pressure-dependent phase properties, component accumulation, capillary pressure, relative permeability and three forward derivatives in double precision. The third primary variable is solution gas ratio in undersaturated oil, gas saturation when both hydrocarbons are present, or vaporized oil ratio in undersaturated gas. Switching, dissolution limits, condensation and the update bounds follow the [CPU equations](numerics.md).
- [CUDA kernels](../cuda/blackoil.cu) form one row per cell. Oil flux carries dissolved gas at the upstream oil composition. Gas flux carries vaporized oil at the upstream gas composition. Each perforated well solves its rate or bottom-hole pressure constraint, including pressure derivatives between perforations. The GPU evaluates component imbalance before transforming the Jacobian to reservoir volume rows.
- Rust receives a small convergence summary after each residual evaluation and well rates and requested probes after each accepted step. The cell state, history, sparse matrix and linear iterations stay on the device. Errors propagate to the caller. A failed GPU run never substitutes a CPU simulation.

## Linear solve and nonlinear acceptance

The matrix has dense 3 × 3 blocks on a symmetric sparsity pattern. The coefficients can be nonsymmetric. Rust greedily colors the graph including edges between completions of a common well. Colors determine the order of block diagonal incomplete LU (DILU) factorization and triangular sweeps. Every row of a color can run independently. The diagonal pivot is

```text
D_i = A_ii - sum over earlier neighbors j of A_ij inverse(D_j) A_ji
```

Each Newton correction runs right-preconditioned BiCGSTAB in a persistent kernel. Graphs with at most 512 cells can cache the blocks, pivots, adjacency and work vectors in one thread block if they fit the device's shared memory. Larger systems launch a cooperative grid capped at resident capacity. A strided single-block kernel also handles devices without cooperative launch. Global reductions synchronize the iterations. The default relative residual target is 0.01. An exhausted iteration limit or numerical breakdown rejects the timestep.

Acceptance requires the same local volume and global component bounds as the general CPU solver, by default 1e-4 and 1e-7. After damping a difficult correction, CUDA restores full steps when the local residual falls by half. Iteration counts and internal timesteps may differ from CPU ILU and pressure correction. A retry restores the accepted primary variables, component masses, solution gas limit and well column history. Only accepted substeps contribute to cumulative production and injection.

## Coverage and tests

The [keyword limits](keywords.md) apply. The well layout, names, reference depths and injection or production direction must remain fixed. Rates, limits and productivity can change. The solver uses one region and one GPU. It has no general three-phase GPU AMG preconditioner. Large completion sets create dense couplings. The 1.1 million cell waterflood measurements apply only to the two-equation method.

```sh
# Test physical properties, state changes and derivatives without a GPU using C++17.
python3 bench/fetch.py
cargo test --locked --lib gpu_fluid -- --include-ignored

# Test real device solves, dissolved gas limits after a retry, rates and dispatch.
cargo test --release --locked --features cuda --test blackoil --test water
```

The [full schedules and measured errors](../results/blackoil/README.md) include SPE1, wet-gas SPE3 and the stepped SPE9 grid.
