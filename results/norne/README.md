# Norne ATW 2013 at day zero

Darcy built the full corner-point grid and initialized all five equilibrium
regions directly from the [Norne input](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA).
It matched **44,431 active cell IDs** and **132,151 positive connection
pairs** in OPM Flow 2024.10. In every active cell the initial pressure,
water saturation, gas saturation, dissolved gas ratio and vaporized oil
ratio agree at the precision of Flow's restart file.

This page covers CPU initialization. The [first history report](history/README.md)
extends the comparison to day 8 on CPU and GPU. See the [implementation
and limitations](../../docs/corner-point.md) and [remaining field simulation
work](../../docs/industry-benchmarks.md).

![Darcy's initial hydrocarbon saturation, fluid profiles by equilibrium region and pressure by depth](initial.svg)

The map combines layers in 100 m bins. The center profiles show the fractions
of each depth bin's pore space occupied by gas, oil and water. Region 4 is
water-filled. In the other regions, free gas occupies the shallowest part
of the column. The plot uses volumes after the initial rock pressure adjustment.

## Volumes and pressure

The [Flow print report](../model1/norne.json) rounds volumes to whole m³ and
pressure to one decimal place. All the following quantities agree at that
resolution. Component volumes are standard m³. Oil includes both the liquid
and vaporized components. Gas includes both free and dissolved components.

| Quantity | Darcy | Flow |
|---|---:|---:|
| Active reference pore volume, reservoir m³ | 673,148,278.04 | 673,148,278 |
| Hydrocarbon pore-volume weighted pressure, bar absolute | 271.79982 | 271.8 |
| Oil in place | 160,791,439.17 | 160,791,439 |
| Liquid oil | 160,231,046.91 | 160,231,047 |
| Vaporized oil | 560,392.26 | 560,392 |
| Water | 402,039,081.30 | 402,039,081 |
| Gas in place | 27,059,690,227.21 | 27,059,690,227 |
| Free gas | 9,745,184,126.36 | 9,745,184,126 |
| Dissolved gas | 17,314,506,100.85 | 17,314,506,101 |

`MINPV` removed 496 cells containing 100,450.01 reservoir m³. Darcy's
pressure-adjusted pore volume was 673,152,525.69 reservoir m³. The
[full comparison](comparison.json) includes volumes by equilibrium region.
Regional differences use sums of single-precision cell records, which can
differ slightly from the printed field totals.

## Geometry and per-cell comparison

The 46 × 112 × 22 grid contains 113,344 logical cells. The complete active
mask and equilibrium region IDs agree. The connection comparison uses
unordered logical cell pairs. It resolves each positive vertical coefficient
to the next active cell below. Of 39,905 vertical connections, 1,598 cross
one or more inactive layers. All 11,286 explicit EGRID non-neighbor pairs
are lateral contacts across different layers. These counts come from the
grid data, independently of the pinch message in the Flow log.

| Series | Entries | Maximum absolute difference | Maximum relative difference |
|---|---:|---:|---:|
| Depth, m | 44,431 | 1.21e−4 | 4.84e−8 |
| Reference pore volume, m³ | 44,431 | 3.90e−3 | 5.93e−8 |
| Pressure, bar | 44,431 | 1.53e−5 | 5.73e−8 |
| Water saturation | 44,431 | 5.96e−9 | 3.97e−8 |
| Gas saturation | 44,431 | 2.98e−8 | 4.10e−8 |
| Dissolved gas ratio, m³/m³ | 44,431 | 3.81e−6 | 4.05e−8 |
| Vaporized oil ratio, m³/m³ | 44,431 | 3.64e−12 | 5.95e−8 |
| Scaled maximum Pcow, bar | 44,431 | 9.53e−7 | 5.93e−8 |
| TRANX | 38,121 | 5.11e−5 | 5.93e−8 |
| TRANY | 42,839 | 2.29e−4 | 5.93e−8 |
| TRANZ | 39,905 | 4.84e−4 | 5.92e−8 |
| TRANNNC | 11,286 | 1.43e−5 | 5.83e−8 |

These differences compare double-precision Darcy calculations against the
stored Flow values. Transmissibilities use m³ cP/(bar day). Rounding Darcy
to binary32 matches every depth, pressure, saturation, ratio and maximum
capillary pressure value. There are small binary32 differences in four pore
volumes, 22 transmissibilities and 14 component inventory entries. All
16 checked numerical series have maximum relative differences below 6e−8,
with exact zeros required for zero references. The regression tolerance is
1.2e−7 for the element-wise comparison. These are checks for this input and
build, with no claim of general numerical equivalence.

## CPU time and memory

Both executables ran on the same one-core AMD family 25 model 1 worker
with 4 GiB RAM. Each configuration had one untimed warm-up followed by
three alternating fresh processes. The [raw measurements](timings.json)
include user and kernel time, host peak RSS, versions, commands, output
sizes and a digest of the [Rust source](https://github.com/LukasMosser/darcy/commit/a9b504a024d7a4326134e7075b7dbb71160305a5).
Compilation, provisioning and downloads are excluded.

| Program | Trial 1, s | Trial 2, s | Trial 3, s | Median, s | Median peak RSS, MiB |
|---|---:|---:|---:|---:|---:|
| Darcy, Rust 1.88.0 | 0.323 | 0.360 | 0.353 | **0.353** | **93.9** |
| Flow 2024.10 | 3.379 | 3.323 | 3.299 | 3.323 | 527.0 |

Flow's dry run took 9.42× the elapsed time of the Darcy initialization
command. **The programs perform different amounts of work.** Darcy reads
through the static sections, builds the grid, initializes the fluids and
prints the JSON summary. Flow also parses the schedule, sets up simulator
infrastructure and writes diagnostic files. Its ECL binary output was
disabled for timing. This ratio cannot predict the cost of time stepping
or GPU performance.

## Reproduction

Run these commands at the repository root with stable Rust and Python 3.10+.
The fetcher checks all 58 [input hashes](../../bench/norne/inputs.json).
With the inputs cached, the first comparison needs no network or Flow
installation. It checks the static summary, active mask, edge pairs and
eight field digests against the saved reference.

```sh
cargo build --release --locked --bin darcy-init
python3 bench/norne/fetch.py
python3 bench/norne/check.py
target/release/darcy-init .data/norne/NORNE_ATW2013.DATA --cells /tmp/darcy-norne-cells.csv
python3 bench/norne/plot.py /tmp/darcy-norne-cells.csv
```

To regenerate the binary reference and full comparison, use an authenticated
Modal account. The two Modal commands start paid CPU workers.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/norne/flow.py
python3 bench/norne/check.py --flow
uv run --no-project --with modal==1.6.4 modal run bench/norne/time_init.py
```

The [reference procedure](flow.json) uses the original deck for Flow's
dry-run EGRID, INIT and PRT files. Flow omits the restart in dry-run mode.
A second copy enables initial restart and inventory output and stops the
schedule after the first date. The runner keeps only the initial record
with `SEQNUM=0` and elapsed time zero. It discards the day-eight record.
Darcy reads the original deck in every run. The [checker](../../bench/norne/check.py)
compares all 16 series against the local Flow binaries, which remain in
`.data/norne-flow`.

Norne data © 2015 Statoil, [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/)
and [DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/). The repository
contains derived comparisons and a binned figure. Download the original
inputs separately.
