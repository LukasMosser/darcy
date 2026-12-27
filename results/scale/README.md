# Black-oil sectors from SPE10 and SPE1

The [gas startup regression](startup/README.md) repeats both sectors
with a revised Newton predictor. The results below retain the original
run, including the Upper Ness error that motivated the change.

These two **synthetic** FIELD cases use the Tarbert nearshore and Upper Ness
fluvial portions of the same SPE10 model. They test heterogeneous grids,
well controls and gas appearance over eight days. They do not constitute
independent field histories or a full SPE10 Model 2 result.

## Independent runs

Each solver took its own internal timesteps with daily reports. Times are
medians of three fresh processes with output disabled, after one untimed
export. They include startup, reading and initialization. RSS is the median
peak host resident set size across the three trials.

| Sector | Solver | Wall (s) | RSS (MiB) | Steps | Rejected | Newton | Linear |
|---|---|---:|---:|---:|---:|---:|---:|
| Tarbert | Darcy CPU | 5.128 | 159 | 11 | 1 | 66 | 269 |
| Tarbert | Darcy H100 | 0.612 | 1,172 | 11 | 1 | 66 | 264 |
| Tarbert | Flow CPU | 20.102 | 782 | 9 | — | 41 | 100 |
| Upper Ness | Darcy CPU | 9.827 | 161 | 12 | 3 | 105 | 495 |
| Upper Ness | Darcy H100 | 0.740 | 1,172 | 12 | 3 | 105 | 416 |
| Upper Ness | Flow CPU | 23.130 | 785 | 9 | — | 48 | 149 |

Work counts come from each solver's export run. Darcy reports accepted steps
and retries separately. Flow reports its timestep counter. The H100 process
finished 32.9× and 31.3× faster than single-threaded CPU Flow on different
hosts. It used more host memory. These runs do not measure GPU memory or
establish a ranking on equal hardware. JutulDarcy and GPU Flow were not
measured for these sectors.

- Darcy CPU ran on Apple M1 Pro, macOS 14.2.1, Rust 1.92.0, one AMG thread.
- Darcy GPU ran on a Modal H100 80 GB HBM3 with driver 620.70.10, four
  virtual CPUs, CUDA 12.8.93, Rust 1.88.0 and aggregation CPR-AMG.
- Flow 2024.10 ran in a one-vCPU Modal container on AMD family 25 model 1.
  The independent run used Flow defaults. Both Darcy binaries used a
  one-day cap, CNV 1e-4, balance 1e-7 and linear tolerance 0.01.
- See [cpu](cpu), [gpu](gpu) and [flow](flow) for deck digests, individual
  trials, work counts, solver errors and report CSVs. The Darcy binaries
  used development snapshots. Their JSON records include source and binary
  hashes. The CPU base was `edc599dd`. The GPU snapshot has no commit ID.

## Accuracy

The table compares daily Darcy H100 reports with the independent Flow
reports. Totals show signed final relative errors. The two rate columns
give RMSE normalized by the reference peak. The pressure and gas
saturation columns give maximum absolute errors over daily reports for
the field, five well BHPs and five grid blocks respectively.

| Sector | Oil total | Gas total | Oil rate | Gas rate | Field (psi) | BHP (psi) | Block (psi) | Block gas saturation |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Tarbert | −0.075% | −0.074% | 2.916% | 2.916% | 0.083 | 0.467 | 0.971 | 0.06362 |
| Upper Ness | +0.041% | +0.041% | 9.125% | 9.125% | 0.818 | 0.768 | 0.746 | 0.00382 |

**Upper Ness misses the 5% instantaneous rate screen on both Darcy
backends.** On day one the H100 oil rate is 80.63 STB/day and Flow reports
108.47 STB/day. Darcy took four steps through that date. Comparing daily
averages derived from cumulative volumes gives 0.351% and 2.800% oil rate
errors on Tarbert and Upper Ness. Gas injection totaled 800 Mscf per case.
The largest absolute reported component inventory error across all Darcy
runs was 4.92e-8 or less. The largest instantaneous gas saturations and
dissolved gas ratios are checked at the five probes only.

[The offline comparison](comparison.json) retains every failed screen in
`outside_limits`. Limits are 5% for final produced oil and gas and their
instantaneous rate errors, 0.1% for injected gas, 10 psi for field
pressure, 20 psi for BHP and block pressure, and 0.10 absolute block gas
saturation. Daily averages, dissolved gas ratio and water totals are
diagnostics. The checks do not cover all active cells.

## Timestep sensitivity

The [matched](matched) and [refined](refined) runs replace the single
`TSTEP` record with intervals from the logged Darcy CPU steps or with two
half steps per interval. Both use Flow CNV and relaxed CNV 1e-4, relaxed
material balance 1e-7. The checker aligns scheduled dates, validates each
interval to calendar-second and single-precision TIME resolution, and
preserves actual elapsed times in rate averages. Flow can still insert
substeps. Only the CPU Darcy trace was recorded. The comparison cannot
isolate temporal error from solver tolerance changes.

| Sector | Flow schedule | Requested reports | Actual steps | H100 oil rate NRMSE | H100 oil total error |
|---|---|---:|---:|---:|---:|
| Tarbert | CPU endpoints | 11 | 12 | 0.247% | +0.027% |
| Tarbert | Half steps | 22 | 22 | 0.603% | +0.516% |
| Upper Ness | CPU endpoints | 12 | 15 | 1.179% | −0.025% |
| Upper Ness | Half steps | 24 | 25 | 2.432% | −0.169% |

All four references satisfy the screens for both Darcy solvers. The daily
calendar offsets were at most 1.01 seconds. These comparisons are for
accuracy only. They leave the independent timings and failed screen intact.

## Model construction

[The generator](../../bench/scale/generate.py) takes porosity and all three
permeabilities from [SPE10 Model 2](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10)
and the fluid, rock compressibility and relative permeability tables from
[SPE1 Case 2](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe1/SPE1CASE2.DATA).
The input decks credit Christie and Blunt (2001) and Odeh (1981).
Copyright 2022 Equinor and 2015 Statoil. Inputs and derived databases
are subject to [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and individual contents to [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).
The input files remain local.

Each grid contains 60 × 220 × 5 blocks of 20 × 10 × 2 ft. Tarbert uses
layers 1–5 with 64,369 active cells. Upper Ness uses layers 56–60 with
64,713 active cells. Both sectors have a flat top at 8,395 ft, equilibrium
pressure 4,050 psia at 8,400 ft and initial dissolved gas ratio
1.270 Mscf/STB. Four producers operate at 4,025 psia. A central injector
targets 100 Mscf/day with a 6,000 psia limit. All wells penetrate five
layers. The generator fixes the well positions and probes the middle
layer at each well. At day eight the H100 injector probes have gas
saturations 0.499 and 0.020 respectively.

## Reproduce

The first two commands check this archive offline with Python 3.12.
`--check` verifies the comparison, including known exceptions.

```sh
python3.12 -m unittest discover -s bench/scale
python3.12 bench/scale/check.py --check
```

Run fresh experiments in a separate checkout to preserve the archive.
Use the repository root and a Unix host for the process resource counters.

```sh
python3.12 bench/fetch.py
python3.12 bench/spe10/fetch.py
python3.12 bench/scale/generate.py

export RUSTUP_TOOLCHAIN=1.92.0
cargo build --locked --release --bin darcy
python3.12 bench/scale/run.py --engine cpu --revision "$(git rev-parse HEAD)"

# On a CUDA host, set the architecture for the installed GPU.
CUDA_ARCH=sm_90 cargo build --locked --release --features cuda --bin darcy-cuda
DARCY_AMG_THREADS=1 python3.12 bench/scale/run.py --engine gpu --revision "$(git rev-parse HEAD)"
```

The CPU runner logs accepted steps in a separate untimed run and verifies
that the CSV matches the independent export byte for byte. To inspect
just a new CPU run use `python3.12 bench/scale/check.py --engines cpu --references`.

The following optional Flow launches use **paid Modal compute** and the
[Flow container](../../bench/flow/Dockerfile). They require authorization
and an available budget. Each launch requests one CPU and 2 GiB memory.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/scale/flow.py --repeats 3
uv run --no-project --with modal==1.6.4 modal run bench/scale/matched.py
uv run --no-project --with modal==1.6.4 modal run bench/scale/matched.py --refine
python3.12 bench/scale/check.py --write
```
