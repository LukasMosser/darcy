# OPM Flow 2026.10 on SPE10 Model 1

The [stock deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10/SPE10-MOD01-01.DATA)
requests 800 ten-day reports over 8,000 days. The benchmark checks both the main
deck and permeability include against [the pinned inputs](../fetch.py).

## Reproduction

Run these commands from the repository root with Modal authentication configured.
The second command allocates a paid H100 worker for up to 2,250 seconds. Pass
`--repeats 1` to request only one timed trial per mode. The runner saves each
completed full history and trial locally before launching further work.

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/model1/flow.py
```

The CPU and GPU use the same [official NVIDIA image](https://hub.docker.com/r/openporousmedia/opmreleases/tags)
tagged `2026.10_nvidia` on a single worker with four CPU cores and 8 GiB of
host RAM. The [strict H100 request](https://modal.com/docs/guide/gpu#automatic-upgrades-to-h200s)
prevents hardware substitution. The measured host reported AMD family 25
model 1, an H100 80 GB HBM3 and driver 620.70.10.

## Solver selection

Each process uses one MPI rank and one host thread for assembly. CPU Flow
uses [its default CPRW solver](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/FlowLinearSolverParameters.hpp).
The GPU mode accelerates linear algebra. It explicitly adds well contributions
to the matrix, as required by [the GPU backend](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/gpuistl/ISTLSolverGPUISTL.hpp).
Because the preconditioners differ, these numbers compare solver configurations
and cannot isolate the speedup from moving the same algorithm to the GPU.

A temporary copy with `799*10` replaced by `9*10` gives a 100-day test
including the last ten-day step. The benchmark first requests GPU CPR with
true IMPES weights. Flow reported that its build had no [GPU AMG backend](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/setupPropertyTree.cpp).
The remaining tests use a 300-iteration limit and a linear reduction of 0.01.

| GPU preconditioner | Test simulation (s) | Linear iterations |
| --- | ---: | ---: |
| cuSPARSE ILU0 | 9.35 | 6,144 |
| OPM ILU0 | 11.84 | 4,997 |
| OPM DILU | 15.31 | 6,165 |

The fastest successful test chose cuSPARSE ILU0. The JSON solver file selects
`ilu0` in [the GPU preconditioner registry](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/StandardPreconditioners_gpu_serial.hpp),
which maps to [the cuSPARSE implementation](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/gpuistl/GpuSeqILU0.cpp).
The command-line preset `--linear-solver=ilu0` instead selects OPM's own ILU0.
The GPU result JSON stores the exact configuration in `cusparse_json`.

## Verification and timings

A separate 100-day [CUPTI trace](../blackoil/flow_trace.cpp) recorded 12,414
lower and 12,414 upper FP64 block triangular solve kernels and 208 block ILU0
factorizations. The GPU JSON stores device execution times, kernel names and
counts in `cupti`. Every full GPU launch checks the H100 device message and
rejects reported CPU fallback. All 8,000-day runs use the original deck
and run without profiling.

The [CPU](../../results/model1/flow-cpu/) and [GPU](../../results/model1/flow-gpu/)
JSON files distinguish the normal deck outputs in `with_output` from timed
fresh processes in `runs` with `--output-mode=none --enable-ecl-output=false`.
Each median covers only the completed no-output trials. Process wall time
includes startup, parsing and exit. Internal simulation and linear solve
times come from Flow. Peak RSS measures host process memory only.

The [summary reader](../flow/run.py) extracts each report's final substep.
Oil uses STB, gas uses Mscf, rates are per day and pressures are psia.
The CSVs retain both well pressures, field pressure, production and injection
rates, and cumulative volumes.

## Full-deck performance

The CPU configuration finished in about one sixteenth of the GPU time.
The GPU configuration required 41 times as many linear iterations and spent
95% of its internal simulation time solving linear systems. Each row shows
independent time medians from three fresh no-output runs. Within each
configuration all iteration counts matched across the three trials and
the separate full-output run.

| Configuration | Wall (s) | Simulation (s) | Linear solve (s) | Steps | Newton iterations | Linear iterations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [CPU CPRW](../../results/model1/flow-cpu/SPE10-MOD01-01.json) | 14.570 | 13.63 | 5.89 | 820 | 1,998 | 4,051 |
| [H100 cuSPARSE ILU0](../../results/model1/flow-gpu/SPE10-MOD01-01.json) | 239.343 | 238.42 | 226.56 | 895 | 3,266 | 167,993 |

## History comparison

Both the [CPU history](../../results/model1/flow-cpu/SPE10-MOD01-01.csv)
and [H100 history](../../results/model1/flow-gpu/SPE10-MOD01-01.csv)
first exceed 0.0001 Mscf/day of gas production at the day 540 report.
The table compares GPU minus CPU at the 800 common reports, giving each
date equal weight. The cumulative injection, injection rate and producer
pressure agree exactly at the precision of the CSVs.

| Vector | Unit | CPU at day 8,000 | H100 at day 8,000 | RMSE | Largest absolute difference |
| --- | --- | ---: | ---: | ---: | ---: |
| FOPR | STB/day | 0.930666 | 0.931063 | 0.04214 | 0.75467 |
| FGPR | Mscf/day | 0.240875 | 0.240873 | 0.000395 | 0.008985 |
| FGIR | Mscf/day | 0.2461 | 0.2461 | 0 | 0 |
| FOPT | STB | 42,302.24 | 42,298.10 | 6.579 | 19.279 |
| FGPT | Mscf | 1,731.191 | 1,731.309 | 0.1132 | 0.1498 |
| FGIT | Mscf | 1,968.8 | 1,968.8 | 0 | 0 |
| FPR | psia | 115.530 | 115.532 | 0.377 | 4.337 |
| WBHP_GI01 | psia | 130.636 | 130.637 | 0.927 | 7.908 |
| WBHP_OP01 | psia | 95 | 95 | 0 | 0 |
