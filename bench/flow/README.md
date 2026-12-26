# OPM Flow reference and paired timings

Run the following from the repository root. Fetch the pinned OPM decks first
with `python3 bench/fetch.py`. The image uses Debian trixie with
[libopm-simulators-bin](https://packages.debian.org/trixie/libopm-simulators-bin),
GNU time, Python 3.12 and Rust. The reference solver used here is Flow 2024.10.

## Docker

```sh
docker build -t darcy-flow bench/flow
docker run --rm --cpus 1 -v "$PWD:/work" -w /work darcy-flow \
    python3 bench/flow/run.py --compare --repeats 3 \
    .data/spe1/SPE1CASE1.DATA .data/spe1/SPE1CASE2.DATA
```

## Modal

An authenticated Modal CLI is required. This uses paid CPU resources.
The single worker requests one physical CPU, 2 GiB RAM, and a 30-minute
timeout. The image is built from the same Dockerfile as above.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/flow/modal_run.py \
    --compare --repeats 3 --cases SPE1CASE1,SPE1CASE2
```

Drop `--compare` to run Flow alone. The Modal runner accepts comma-separated
case names without extensions. Omit `--cases` to run the SPE1 variants,
SPE3 cases 1 and 2, SPE9 and SPE10 model 1. Only the benchmark driver, selected decks, their
known include files, and, for paired runs, solver Rust sources are passed
to the worker. Authenticate with the normal local Modal CLI configuration.

## Measurements

The optional Rust build uses `rustc -C opt-level=3 -C target-cpu=native -C codegen-units=1`
and thin LTO. Compilation, worker startup and result transfer are excluded.
Every solver run starts a new process. The MPI size and OpenMP/BLAS thread
counts are one. Both solvers use the same machine and inputs in a paired
run. The [gVisor CPU info implementation](https://github.com/google/gvisor/blob/master/pkg/cpuid/cpuid_amd64.go#L350-L355)
can report the model name as unknown. In that case the runner records the
vendor, family and model numbers if available. Rust reports its own native
compiler target separately. Compare timings within a single paired run.

For each deck, one initial run per solver writes the accuracy data.
The output formats and volumes differ substantially. Flow writes its
normal deck-requested files, including restart data, while Darcy writes a
CSV. The initial runs are excluded from timing medians. Timed trials alternate
solver order, with Flow using `--output-mode=none --enable-ecl-output=false`
and Darcy using `--no-output`. Both flags are needed for Flow because the
first flag alone still writes binary results on this version. Other solver
settings use each simulator's defaults.

JSON files in `results/flow` and `results/darcy-flow` include the initial run
in `with_output` and all no-output trials in `runs`. Wall time uses Python
`perf_counter` around GNU time and covers process startup, input parsing,
simulation and exit. GNU time reports user and kernel CPU seconds and
peak resident memory in KiB. Flow's internal simulation seconds, assembly
and linear times and iteration counts come from its final report. Internal
times are rounded to centiseconds by Flow. Compare `median_wall_s` and
`median_peak_rss_kib` across processes.

## Curves

The reader handles unified, unformatted SMSPEC and UNSMRY files for these
FIELD decks. It selects the last PARAMS record of each report interval,
delimited by SEQHDR. Dates are elapsed days, pressure is psia, rates are
STB/day or Mscf/day, and cumulative volumes are STB or Mscf. The single
precision summary times can differ slightly from exact dates, especially
for SPE3CASE2's fractional report intervals. BRS is Mscf/STB. Cell indices
are global, one-based numbers. Field totals and rates come from native
field vectors or from sums of the corresponding well vectors when the
decks request all wells. SPE1CASE2_OILGAS only requests oil rate and GOR,
so FGPR there is the product of FOPR and FGOR. Columns without an available
vector are omitted. Flow's cumulative totals include all accepted internal
timesteps.

Run `python3 -m unittest discover -s bench/flow` to check the binary reader,
report interval selection and derived field quantities without Docker or Modal.
