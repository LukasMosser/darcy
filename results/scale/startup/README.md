# Gas injection into live oil in the SPE10 sectors

The independent [CPU](cpu) and [H100](gpu) runs pass the original rate,
pressure, saturation and inventory checks on both eight-day cases.
On Upper Ness the normalized instantaneous oil rate error fell from
**9.125% to 1.050% on CPU and 1.051% on H100**.
The [original trials](../README.md) remain available. All comparisons
use the original [screening limits](../../../bench/scale/check.py).
The oil and gas rate errors use the RMS of report-end differences divided
by the reference peak. Oil total error is signed relative to Flow.

## Independent daily reports

Both simulators chose their internal steps. The [reference](../flow)
is the archived single-threaded OPM Flow 2024.10 run on the same decks.

| Sector | Day-one Darcy oil, STB/day | Day-one Flow oil, STB/day | Oil rate error | Gas rate error | Oil total error |
|---|---:|---:|---:|---:|---:|
| Tarbert CPU | 31.4701 | 31.4684 | 0.0207% | 0.0208% | +0.0237% |
| Tarbert H100 | 31.4699 | 31.4684 | 0.0224% | 0.0224% | +0.0251% |
| Upper Ness CPU | 108.4708 | 108.4664 | 1.050% | 1.050% | −0.0292% |
| Upper Ness H100 | 108.4645 | 108.4664 | 1.051% | 1.051% | −0.0312% |

| Solver | Sector | Wall time, s | Peak host RSS, MiB | Steps | Newton | Linear |
|---|---|---:|---:|---:|---:|---:|
| Darcy CPU | Tarbert | 6.534 | 158.9 | 9 | 44 | 229 |
| Darcy H100 | Tarbert | 0.596 | 1,155.5 | 9 | 42 | 201 |
| Flow CPU | Tarbert | 20.102 | 782 | 9 | 41 | 100 |
| Darcy CPU | Upper Ness | 6.462 | 159.6 | 8 | 36 | 226 |
| Darcy H100 | Upper Ness | 0.632 | 1,155.9 | 8 | 36 | 203 |
| Flow CPU | Upper Ness | 23.130 | 785 | 9 | 48 | 149 |

The Darcy CPU runs used Rust 1.92.0 on an Apple M1 Pro with macOS 14.2.1
and one AMG thread. The [CPU solver revision](https://github.com/LukasMosser/darcy/commit/98dfe38209c8802b04ea5917628a03e6d0cf2653)
has source SHA-256 starting `fc9229b362a1`. The benchmark metadata
records the parent commit `6c50447` in `base_revision`.
The GPU tests ran on one H100 80 GB HBM3, driver 620.70.10, with Rust
1.88.0, CUDA 12.8.1 and seven-level aggregation CPR-AMG. The GPU source
digest is `78969592a981413cee37ca10da04e0923647e7213cfd5c89e47f70e49e5db15c`.
It covers the combined development snapshot, including concurrent METRIC
changes. All five modified FIELD solver files matched revision `98dfe38`
byte for byte. The [benchmark runner](../../../bench/scale/run.py) hashes
a sorted JSON manifest of file paths and individual hashes. This differs
from the combined worker's digest of concatenated names and file bytes
starting `79c3a0a71ea0`.

The JSON records contain the complete source, binary and input hashes.
Each solver had one output run followed by three fresh processes with
output disabled. Times and peak resident memory are medians of those
three trials. Work counts come from the output runs. The Flow process
ran on a different host. The H100 process used more host memory than CPU
Flow. CPU Flow wall time was 33.7× the Darcy H100 time on Tarbert and
36.6× on Upper Ness.
No GPU memory samples were collected for the sectors. These numbers
do not establish an equal-hardware performance ranking.

Comparing the two Darcy backends directly, normalized oil and gas rate
differences stayed below 0.0068%. All well and probe pressures agreed
within 0.0025 psi.

## Why the error changed

The previous Upper Ness solve rejected its first three trial sizes and
took four steps through day one. The final substep produced 80.6323
STB/day. The daily total was 115.6251 STB. Flow took one implicit step
with a day-one rate of 108.4664 STB/day. A backward Euler rate at the
end of the day can differ substantially from the average when the
step lengths differ.

The [FIELD Newton update](../../../docs/numerics.md) now estimates a
bounded free-gas saturation when the solution ratio crosses the bubble
point. Two provisional corrections with extra accumulation improve the
first gas-injection solve. They use the initial component inventory
throughout and cannot contribute to production, injection or elapsed
time. The acceptance thresholds remain CNV 1e-4, material balance 1e-7
and relative linear tolerance 0.01. Both backends now take one full
first day in each case and finish without retries.

## Independent check on a finer schedule

We also ran the same CPU executable against the exact decks from the
[earlier refinement](../refined). The schedules split each step of
the original CPU solution in half. The timing comparisons exclude these
validation runs.

| Sector | Darcy steps | Flow steps | Reports | Oil rate error at all reports | Oil rate error at daily reports |
|---|---:|---:|---:|---:|---:|
| Tarbert | 22 | 22 | 22 | 0.0054% | 0.0044% |
| Upper Ness | 24 | 25 | 24 | 0.2380% | 0.2177% |

Flow added an internal step in Upper Ness. Day-one oil production on
this finer schedule was 76.4244 STB/day in Darcy and 75.9662 STB/day
in Flow. The coarse and fine Flow runs differ by 15.32% in daily
instantaneous oil rate NRMSE. Comparing coarse Darcy to fine Flow gives
15.62% and still exceeds the 5% rate screen. The [archive](comparison.json)
retains this difference. Both solvers remain sensitive to time
resolution during startup. Use short steps for a resolved transient.

## Reproduce

The first three commands check the two archives offline. Tests include
the original failing rate, a repeated transfer, a trial cutback and a
changed refinement input or build.

```sh
python3.12 -m unittest discover -s bench/scale
python3.12 bench/scale/check.py --check
python3.12 bench/scale/startup.py
```

For fresh CPU trials use a separate checkout, the [sector generation
instructions](../README.md#reproduce), and the repository root. A
[three-cell regression](../../../tests/gas_startup.rs) runs in ordinary
CI. The two larger tests use downloaded SPE and generated sector data.

```sh
export RUSTUP_TOOLCHAIN=1.92.0
export DARCY_AMG_THREADS=1
cargo test --release --locked --test gas_startup -- --include-ignored
cargo build --release --locked --bin darcy
python3.12 bench/scale/run.py --engine cpu --startup --revision "$(git rev-parse HEAD)"
python3.12 bench/scale/startup.py --collect-refined --engines cpu --write
```

On an H100 host, set the CUDA architecture and run the three-phase
solver with aggregation CPR. These commands write the new GPU outputs
under `startup/gpu` and check them alongside the local CPU results.

```sh
export CUDA_ARCH=sm_90 DARCY_AMG_THREADS=1
cargo test --release --locked --features cuda --test gas_startup
cargo build --release --locked --features cuda --bin darcy-cuda
python3.12 bench/scale/run.py --engine gpu --startup --revision "$(git rev-parse HEAD)"
python3.12 bench/scale/startup.py --engines cpu gpu --write
```

The archived GPU trials ran as part of a paid Modal experiment.
The [combined worker](../../../bench/norne/crossflow_gpu.py) requires
the local Norne and sector inputs and an authenticated, GPU-enabled
workspace. It stores the sector CSVs and JSON under
`.data/crossflow/<source digest prefix>/gpu/sectors`. The archive
contains the four files from that folder.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/crossflow_gpu.py \
  --root . --modes event,replay,shutdown,fast
```

The [sector data attribution and licenses](../README.md#model-construction)
apply here. The input decks remain local.
