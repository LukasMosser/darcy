# OPM Flow on CPU and H100

Median seconds over three fresh, no-output runs per configuration follow.
The H100 reduced SPE9 wall time by 4.3%. The CPU finished the four
smaller cases faster. Both configurations took the same number of
timesteps per case. Linear iteration counts differed slightly on SPE1.

| Case | Steps | CPU wall | H100 wall | CPU linear solve | H100 linear solve |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPE1CASE1 | 123 | 1.090 | 2.727 | 0.11 | 1.70 |
| SPE1CASE2 | 125 | 1.088 | 2.877 | 0.12 | 1.84 |
| SPE3CASE1 | 179 | 1.264 | 3.225 | 0.15 | 2.07 |
| SPE3CASE2 | 179 | 1.237 | 3.184 | 0.15 | 2.03 |
| SPE9 | 94 | 9.838 | 9.416 | 2.62 | 2.17 |

## Reproduction

Run from the repository root after configuring Modal. The second command
allocates a paid H100 worker with four CPU cores and 8 GiB host memory
for up to 900 seconds. The first image import pulls around 4.8 GB on Modal.

```sh
python3 bench/fetch.py
uv run --no-project --with modal==1.6.4 modal run bench/blackoil/flow.py
```

Use `--cases SPE1CASE2,SPE9` to select a subset. The default is three
fresh-process, no-output trials per configuration per case. The runner
uploads the selected OPM decks, the SPE9 includes if needed, the
[summary reader](../flow/run.py) and the [activity collector](flow_trace.cpp).

## Configurations

Both modes run the same OPM Flow 2026.10 executable in the official
[NVIDIA container](https://hub.docker.com/r/openporousmedia/opmreleases/tags)
on a single Modal host. The image tag is `2026.10_nvidia`, with published
digest `sha256:62357be564146bc534b83e04cd4afddc3c4099952f946281e11c2e6dc7974b29`.
The measured worker reported an Intel family 6 model 143 CPU, an NVIDIA
H100 80 GB HBM3 and driver 620.70.10.

Both runs set `--linear-solver=dilu` and
`--matrix-add-well-contributions=true` with one MPI process and one
host thread. The differing command-line argument is
`--linear-solver-accelerator=cpu` or `--linear-solver-accelerator=gpu`.
The GPU accelerates linear algebra. The simulator still assembles on CPU.
Using DILU on both sides isolates the accelerator choice. The default CPU CPRW
solver and other preconditioners could perform differently. Flow 2026.10's
[solver configuration code](https://github.com/OPM/opm-simulators/blob/release%2F2026.10%2Ffinal/opm/simulators/linalg/setupPropertyTree.cpp)
describes the extra GPU AMG backend needed for CPR. These measurements
apply to the five relatively small stock cases in this directory.

## Verifying GPU execution

Every GPU trial records Flow's device selection and DILU kernel tuning
messages in `runs[].gpu_log`. An additional full simulation with normal
deck output uses [NVIDIA CUPTI activity tracing](https://docs.nvidia.com/cupti/main/main.html)
to verify that the solver performs work on the H100. The `cupti` array in
each GPU JSON records demangled device kernel names, observed launch
counts and summed device time in nanoseconds. It includes OPM's lower and
upper triangular DILU solve kernels. Kernel totals include auto-tuning.
Durations may overlap. This trace is used only for verification.

## Timings and accuracy

See [CPU results](../../results/blackoil/flow-cpu/) and
[GPU results](../../results/blackoil/flow-gpu/). Each per-case JSON includes
the full set of process trials in `runs`. Both configurations first produce
a CSV with one row per report date using Flow's normal summary output.
Those launches appear separately as `with_output` and are excluded from
timing medians. Subsequent trials alternate the CPU/GPU launch order.
They disable binary output with `--output-mode=none --enable-ecl-output=false`
and run without CUPTI instrumentation. The simulator's own kernel tuning
and startup are included in process time.

- `median_wall_s` is the host monotonic wall time from launching Flow
  through exit, including startup, MPI/CUDA initialization and deck parsing.
  Worker provisioning, image build, input transfer and CSV extraction
  are outside this interval.
- `median_simulation_s` and `median_linear_s` come from Flow's own internal
  timers, rounded to centiseconds. Each median is independent.
- `median_peak_rss_kib` is host process RSS from Linux wait4. GPU device
  memory is separate. `user_s` and `kernel_s` refer to host CPU time.
- CSV vectors use FIELD units, with psia for pressure, STB for liquids,
  Mscf for gas, rates per day and dimensionless saturations. Summary times
  are single precision. The fractional dates in SPE3CASE2 need a small
  comparison tolerance. See the [summary notes](../flow/README.md) for
  report endpoint selection and field vector derivations.
