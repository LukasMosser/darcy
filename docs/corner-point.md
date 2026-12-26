# Metric corner-point initialization and history

`darcy-init` loads a trusted Eclipse-style METRIC deck, builds the grid and
the two-point transmissibility graph, and computes initial pressure, saturation,
composition and component volumes. It stops at `SUMMARY`, `SCHEDULE` or `END`.
The [Norne comparison](../results/norne/README.md) covers this static path.
The [first history interval](#first-history-interval) uses the same METRIC grid. The [Cartesian solvers](keywords.md) retain their FIELD input.

```sh
cargo build --locked --release --bin darcy-init
target/release/darcy-init tests/corner.DATA --cells /tmp/initial.csv --connections /tmp/edges.csv
```

The [six-cell fixture](../tests/corner.DATA) has sloping pillars and a 3 m
fault offset. Its nine connections include two cross-layer contacts. Use
`--grid-only` to skip fluid equilibration. All runs print JSON to standard
output. Both CSV exports are optional. Use separate output files.

## Rust API

```rust
use darcy::corner::{Inventory, Reservoir};

fn initial_oil(path: &str) -> Result<f64, String> {
    let model = Reservoir::read(path)?;
    let state = model.initialize()?;
    let totals = Inventory::sum(&state);
    Ok(totals.liquid_oil + totals.vaporized_oil)
}
```

The [reservoir](../src/corner/mod.rs) owns the static input, grid and connections.
`state[i]` corresponds to `model.grid.cells[i]`. Each active cell holds its
logical index, center, corners, bulk volume and reference pore volume. The
inverse lookup `grid.local[g]` is `usize::MAX` for an inactive cell.

| CSV field | Meaning |
|---|---|
| `global`, `a`, `b` | Zero-based logical indices, I fastest. For zero-based coordinates, g = i + nx (j + ny k). |
| `axis`, `trans` | 0, 1, 2 for I, J, K. One positive coefficient in m³ cP/(bar day) per pair, from the positive face of a to the negative face of b. Faulted neighbors can have b < a. |
| `x`, `y`, `depth` | Arithmetic corner means in the input coordinate system, metres, depth positive down |
| `bulk`, `pv`, `pore_volume` | Bulk, reference pore and pressure-adjusted pore volume in reservoir m³ |
| `eqlnum` | One-based equilibrium region |
| `pressure`, `water_pressure` | Oil and water pressure, bar absolute. Gas pressure equals oil pressure for the supported zero Pcgo curves. |
| `sw`, `sg` | Water and gas saturations. Oil saturation is 1 − sw − sg. |
| `rs`, `rv` | Standard m³ gas per standard m³ oil, and standard m³ oil per standard m³ gas |
| `pcow_scale`, `pcow_max` | Dimensionless multiplier on the scaled water capillary curve and its maximum in bar |
| `oil`, `vaporized_oil`, `water`, `free_gas`, `dissolved_gas` | Standard m³ per cell. The oil column measures liquid-phase oil only. |

## Numerical method

The [reader](../src/corner/input.rs) expands quoted includes, repetitions,
defaults and property edits in input order. `DIMENS` and `SPECGRID` must
agree. The [geometry code](../src/corner/geometry.rs) interpolates each
`ZCORN` depth along its `COORD` pillar. Two-point Gauss quadrature on each
axis integrates the trilinear hexahedron's Jacobian. Multiplication by
`PORO` and `NTG` gives the reference pore volume. The active map excludes
`ACTNUM` zeros and cells below `MINPV` or with zero pore volume.

The [connection builder](../src/corner/connections.rs) intersects lateral
faces along sloping pillars. A single face can meet several layers. The
area vector is accumulated from triangles in local coordinates. Each half
conductance uses the original cell face center, normal permeability and
the projected contact area. Lateral halves include net-to-gross. The
reciprocal sum of half resistances gives pair conductance before unit
conversion and fault, region and vertical multipliers. The implementation
was checked against Flow's [face geometry](https://github.com/OPM/opm-grid/blob/release%2F2024.10%2Ffinal/opm/grid/cpgrid/CpGrid.cpp#L1126-L1238),
[transmissibilities](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/Transmissibility_impl.hpp#L310-L399)
and [pinch handling](https://github.com/OPM/opm-grid/blob/release%2F2024.10%2Ffinal/opm/grid/MinpvProcessor.cpp#L105-L272).

The [initializer](../src/corner/equil.rs) integrates dP/dz = ρg in each
region with fourth-order Runge–Kutta and cubic Hermite interpolation.
Oil pressure starts at the gas-oil datum. Water pressure starts at the
water-oil contact. The gas column starts at the gas-oil contact.
`RSVD` supplies dissolved gas subject to saturation limits. Gas in
contact with oil carries saturated vaporized oil. The gas cap uses a
contact-based upper limit on Rv. `SWATINIT` scales the local capillary
curve to the hydrostatic pressure difference where possible. In water-only
cells, pressure follows the water column and endpoint capillarity.

For undersaturated metric oil, the code interpolates inverse formation
volume factors between adjacent Rs branches at the same absolute pressure.
The FIELD solver retains its overpressure interpolation. Pressure-adjusted
pore volume uses the quadratic `ROCK` multiplier. Initial component volumes
include both dissolved gas and vaporized oil. See Flow's
[equilibration implementation](https://github.com/OPM/opm-simulators/blob/release%2F2024.10%2Ffinal/opm/simulators/flow/equil/InitStateEquil_impl.hpp)
and [material law manager](https://github.com/OPM/opm-common/blob/release%2F2024.10%2Ffinal/opm/material/fluidmatrixinteractions/EclMaterialLawManager.cpp#L151-L221).

## Tested scope

- Use the [pinned Norne input](../bench/norne/inputs.json) as the compatibility
  target. Input is metric, with positive downward depths and full-grid
  arrays. `MAPAXES` is retained as metadata. No map transformation is
  applied. Use one record per line when including trailing annotations.
  `BOX` supports the full grid. `COPY`, `EQUALS`, `ADD` and `MULTIPLY`
  accept one-based inclusive subranges.
- Supported graph options include named `FAULTS` and `MULTFLT`, `MULTZ`,
  all-direction `MULTREGT` based on `FLUXNUM`, and `PINCH` with
  `GAP TOPBOT TOP`. Off-stride connections below 1e−6 in metric
  transmissibility units are dropped. The model requires diagonal
  permeability in grid directions.
- The fluid path requires three phases, `DISGAS`, `VAPOIL`, `PVTO`,
  `PVTG`, `PVTW`, `DENSITY`, `ROCK`, `SWOF`, `SGOF` and `SWATINIT`.
  Each equilibrium region uses one PVT region. The supported `EQUIL`
  convention places the datum at the gas-oil contact, uses cell-center
  evaluation, one `RSVD` table per region and contact-based Rv.
  The gas-oil capillary curve must be zero. The supported endpoints have
  SWU = 1, SGL = 0 and SGU = 1 − SWL.
- The initializer retains static metadata for hysteresis, tracers and
  `THPRES`. It does not evaluate displacement, wells, group or history
  controls, or generate a restart file. No CUDA kernels run on this path.

<a id="first-history-interval"></a>

## Norne history

The [history solver](../src/corner/history.rs) initializes directly from
the original deck. The default stops after the first `DATES` record on
14 November 1997. Use `--intervals 40` to advance through 23 March 1999.
See the [winter tracer study](../results/norne/winter/README.md).

```sh
python3 bench/norne/fetch.py
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 40 --snapshots .data/states
```

Call `darcy::corner::history::simulate(path, &options, &history_options)`
from Rust. `HistoryOptions` selects intervals, backend, snapshots and
optional substep endpoints. `first_interval` remains available for a single
date. The CLI prints JSON for every accepted substep with a `report` flag
on schedule dates. It includes final completions, counters and elapsed
seconds. Use `--cells FILE` for the last state and `--snapshots DIR` for
`day-<days>.csv` at each report. CSV rows contain zero-based global cell
IDs, absolute oil pressure in bar, Sw, Sg, Rs, Rv and the SEA
concentration. Completion coordinates
are one-based. Completion rates use signed standard m³/day with production
positive. Injection rates and totals FGIR, FGIT, FWIR and FWIT are positive.
Component arrays use oil, water, gas order.

### Equations and controls

- The three cell unknowns are oil pressure, Sw and one of Sg, Rs and Rv.
  The [metric properties](../src/corner/properties.rs) differentiate PVT,
  rock compressibility, capillarity and scaled permeability with respect
  to the current variables. Water-filled cells keep Sg as an unknown to
  avoid a singular solution-ratio column. History uses reversible,
  nondirectional three-point scaling (`SCALECRS YES`) and supports Carlson
  relative-permeability hysteresis (`SATOPTS HYSTER`, `EHYSTR` model 0, KR).
  Saturation extrema advance only on accepted steps. When free gas
  disappears, the next Newton iterate caps the initial Rs guess using
  the last accepted gas/oil component ratio to reduce repeated switches.
- Each explicit `THPRES` barrier applies to the phase potential difference
  including gravity across its `EQLNUM` pair. Inside the dead band the
  flux and derivative vanish. Outside, subtract the signed threshold.
  Unlisted region pairs have zero threshold. The shared
  [flux assembly](../src/model.rs) uses upstream phase mobility and
  carries solution gas with oil and vaporized oil with gas. At potential
  differences within 1e−10 bar of zero, CPU and GPU select the lower
  active cell index for upwinding to avoid roundoff-dependent Jacobians.
- The [schedule reader](../src/corner/wells/schedule.rs) expands includes
  after `SCHEDULE`. It requires `WELSPECS` and `COMPDAT` records
  with explicit positive connection factors. These already account for
  direction and skin. It does not calculate missing directional factors.
  The deck's `VAPPARS` supersedes the earlier `DRSDT`. An active `DRSDT`
  at the first date is unsupported. The requested prefix defines the union
  of reservoir and well matrix entries once. Controls change at interval
  boundaries and compatible wells retain their accepted pressure and
  segment flows across target changes.
- The [well equations](../src/corner/wells.rs) handle `WCONHIST RESV`
  production and zero-target `ORAT` wells with crossflow. Observed and
  predicted production convert independently to reservoir volume at
  the previous hydrocarbon-pore-volume-weighted conditions. The solver
  predicts initial hydrostatic heads from inflows, then uses the previous
  accepted segment rates. Zero-rate wells mix inflows and return them
  to lower-pressure cells, conserving each component. A bracketed Newton
  solve eliminates bottom-hole pressure. Differentiating the well constraint
  couples all completed cells in the reservoir matrix.
- `WCONINJE` in `RATE` mode specifies a gas or water target and a positive
  bottom-hole pressure ceiling. When the ceiling binds, the solver holds
  pressure fixed and solves for injection rate. With a connected injector
  at zero target the specified phase sets the column density. Evaluate it
  at the midpoint of the last accepted pressures bounding each segment.
  After a change of connections, retain the datum pressure and initialize
  each connection pressure from its reservoir cell. C-4H converts to gas
  injection after day 8. B-2H changes from zero ORAT to RESV after day 25.
  D-2H starts producing after day 41 with nine Y-direction connections.
- `WCONPROD SHUT` removes a well from the equations while preserving its
  connections. A shut well has zero reported rates, a zero BHP placeholder
  and a `SHUT_<name>` flag. A zero-target `ORAT` well can sustain
  internal crossflow. C-1H opens for water injection after day 252 and
  converts to gas after day 326. Each conversion starts a new well column.
- `WELOPEN` with default selectors changes whole-well status. Explicit
  coordinates and completion number ranges edit individual connections.
  Three explicit zeros select every connection. A repeated `COMPDAT`
  can change the connection factor and reopen just that interval.
  On Norne, `WCONHIST` resumes production on B-4H after day 168 with
  three open connections and on D-4H after day 220 with seven.
  On day 341, C-4H loses every connection. The producers and C-1H
  stay connected with zero targets. Stopped injectors mix and return
  internal flows while reporting zero surface injection. After day 345,
  C-4H reopens through two connections. A zero-to-positive rate change
  starts a new injection column, discarding the prior crossflow heads.
  After day 414, the C-4H workover adds three shallower completions.
  For hydrostatic pressure calculations, columns follow their first
  occurrence and open connections within each column follow increasing
  depth. This fits the vertical legs and short lateral offsets tested here.
  The schedule keeps its original connection numbers for later edits.
  `WRFTPLT` requests are parsed without generating RFT files.

### Passive water tracer

The parser checks `TRACERS`, `TRACER` and zero-valued `TVDPF*` depth
profiles. `WTRACER` sets the surface concentration for a water injector.
The value persists across target changes and applies only to the water
stream. Norne declares seven water tracers. Only SEA is injected through
day 502. C-1H returns to water injection on days 424–439, C-2H starts
after day 441, and C-4H injects water alongside C-2H on days 475–484.
The other species stay at zero. Nonzero initial profiles, active
species other than SEA, diffusion, decay and adsorption are outside this
implementation.

The reservoir and tracer use the same gravity correction on each face.
Both backends subtract phase pressures before applying the average-density
head. This avoids rounding two nearly equal heads at full reservoir
pressure, especially on highly conductive gas connections.

On convergence, solve a separate backward Euler transport equation for
the tracer concentration in each cell and the mixed water concentration in
each well. Let `V` be the standard water volume, `c` the concentration,
`q` positive directed water rates, and `s` tracer injected per day.

```text
(V_new[i] + dt Σ_j q[i,j]) c_new[i]
    = V_old[i] c_old[i] + dt (s[i] + Σ_j q[j,i] c_new[j])
```

Water rates use the same gravity, barrier and upwind conventions as
the reservoir. Wells have zero storage. Surface water production contributes
an outgoing rate on the left. Injection uses the realized water rate
after any pressure limit. Mixed tracer can leave a well through several
connections, including during internal crossflow. A rejected black-oil step
never advances the tracer. The [Rust solve](../src/corner/tracer.rs)
uses Gauss-Seidel and the [CUDA solve](../cuda/metric_tracer.cuh) uses
Jacobi. Both iterate on nonnegative residual amounts and check the remaining
mass against the right-hand side. The relative limits are 1e−15 in Rust
and 1e−14 in CUDA.

The JSON includes tracer injection and production rates (`FTIRSEA`,
`FTPRSEA`), totals (`FTITSEA`, `FTPTSEA`), production concentration
(`FTPCSEA`), `sea_in_place`, `sea_max` and `sea_balance_error`. For Norne
the injected concentration is one, so tracer amount represents standard m³
of seawater. Early arrival at producers is sensitive to timestep size.

### Timestep selection

The default controller uses the initial step, cap and growth factor in
`TUNING`. It carries its proposal across dates. A short report interval
can clip the actual step without shrinking the next proposal. When the
cap binds, the remaining time is split evenly into the fewest legal steps.
Otherwise, the controller divides the remaining time in half if taking
the proposed step would leave less than half a step.

| Newton corrections in the accepted step | Next step |
|---|---|
| 0–7 | Allow growth up to the deck factor |
| 8–9 | Limit growth to 1.5× |
| 10–12 | Reduce to 80% |
| 13–18 | Halve |

A failed Newton or Krylov solve restores accepted primary variables and
well state, halves the step and suppresses immediate regrowth. Hysteresis
and cumulative production advance only on acceptance. Default CNV, material
balance and relative linear tolerances are 1e-4, 1e-7 and 0.01.
`--max-dt` can reduce the cap. `--legacy-steps` reproduces the former
controller that restarted at the initial step on every date.

When a positive SEA source is scheduled, the independent controller
limits the coupled solve to a quarter day by default. This limit
stays active while the plume moves after injection stops. The global
material balance tolerance tightens to the smaller of 1e−9 and the
user setting. This limits accumulated inventory drift across short steps.

The accepted step supplies two dimensionless changes. The first is
the largest absolute cell concentration change (`sea_max_change`)
divided by 0.06. The second is the largest change in log concentration
across individual producing wells, divided by 0.16. The controller compares
consecutive accepted samples at the same well, adding 1e−12 to concentrations
before taking logs. It drops a sample when water production stops. The first
sample after reopening establishes a fresh baseline. This keeps two opposing
changes at different producers from cancelling each other in the field
average. The controller scales the current step by
the inverse square root of the larger change, limiting the factor to
0.5–1.5. The transport proposal has a 0.125-day floor, subject to the
user cap, Newton restrictions, retries and report boundaries.

Use `--tracer-max-dt DAYS` to change the transport cap.
`--field-tracer --tracer-max-dt 0.5` reproduces the day-360 controller
with field-average feedback, a retained shutdown sample and 0.04 and
0.12 change targets. `--newton-only` disables tracer feedback.
For the controlled comparison use
`--endpoints results/norne/winter/steps.txt`. These 58 end days come
from the Flow reference. The ordered list must include every requested
date and end at the last one. It replaces the deck's step sizes, including
the cap, while `--max-dt` and convergence failures can still split a step.
The list contains no solution values. It cannot be combined with
`--legacy-steps`, `--newton-only`, `--field-tracer` or `--tracer-max-dt`.

### CPU and CUDA options

The CPU block ILU(0) solver can use a pressure AMG stage on wide graphs
via `DARCY_AMG_THREADS`. The paired CPU runs used one thread. Build with
`--features cuda` to enable the following modes. A GPU request fails
explicitly when CUDA is unavailable.

| Flag | Reservoir assembly | Linear solve | Primary updates | Well solves and damping | SEA |
|---|---|---|---|---|---|
| `--gpu-linear` | Rust | CUDA | Rust | Rust | Rust |
| `--gpu-assembly` | CUDA | CUDA | Rust | Rust | Rust |
| `--gpu-host-wells` | CUDA | CUDA | CUDA | Rust | Rust |
| `--gpu-host-tracer` | CUDA | CUDA | CUDA | CUDA | Rust |
| `--gpu` | CUDA | CUDA | CUDA | CUDA | CUDA |
| `--verify-assembly` | Both | CUDA | Both | Both | Both |

Rust prepares the schedule, geometry, field-average conversion conditions,
accepted column heads and saturation history. It supplies controls once per
step attempt. Each CUDA well block solves a scalar pressure or rate equation,
then differentiates the constraint with respect to each completed cell.
The resulting couplings enter the same block matrix as the reservoir fluxes.
BiCGSTAB uses pressure AMG and block DILU.

In `--gpu` mode, the reservoir state, local well solutions, damping history
and linear correction stay on the device between Newton iterations. Rust
checks convergence, controls timesteps, updates accepted history and produces
reports. A retry reloads the accepted state and resets damping and wells.
Verification independently checks the normalized matrix and residual,
BHP limits, heads, completion rates, damping, primaries, phase flags and
tracer concentrations. The JSON exposes execution counts and maximum
scaled errors. The normal timing runs omit the independent CPU evaluation.

The 40-date benchmark ends on 23 March 1999. Later history remains
unvalidated. VFP tables, network settings and group definitions are consumed
without activating THP, network or group equations. Restart output remains open.
