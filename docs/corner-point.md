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
14 November 1997. Use `--intervals 19` to advance through 16 July 1998.
See the [shut-in and reopening study](../results/norne/events/README.md).

```sh
python3 bench/norne/fetch.py
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --intervals 19 --snapshots .data/states
```

Call `darcy::corner::history::simulate(path, &options, &history_options)`
from Rust. `HistoryOptions` selects intervals, backend, snapshots and
optional substep endpoints. `first_interval` remains available for a single
date. The CLI prints JSON for every accepted substep with a `report` flag
on schedule dates. It includes final completions, counters and elapsed
seconds. Use `--cells FILE` for the last state and `--snapshots DIR` for
`day-<days>.csv` at each report. CSV rows contain zero-based global cell
IDs, absolute oil pressure in bar, Sw, Sg, Rs and Rv. Completion coordinates
are one-based. Completion rates use signed standard m³/day with production
positive. Injection vectors FGIR and FGIT count injected gas as positive.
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
- `WCONINJE GAS RATE` specifies a surface gas target and a positive
  bottom-hole pressure ceiling. When the ceiling binds, the solver holds
  pressure fixed and solves for injection rate. C-4H converts to gas
  injection after day 8. B-2H changes from zero ORAT to RESV after day 25.
  D-2H starts producing after day 41 with nine Y-direction connections.
- `WCONPROD SHUT` removes a well from the equations while preserving its
  connections. A shut well has zero reported rates, a zero BHP placeholder
  and a `SHUT_<name>` flag. A zero-target `ORAT` well can sustain
  internal crossflow. A shut `WCONINJE WATER` is accepted for C-1H.
- `WELOPEN` with default selectors changes whole-well status. Explicit
  coordinates and completion number ranges edit individual connections.
  Three explicit zeros select every connection. A repeated `COMPDAT`
  can change the connection factor and reopen just that interval.
  On Norne, `WCONHIST` resumes production on B-4H after day 168 with
  three open connections and on D-4H after day 220 with seven.
  `WRFTPLT` requests are parsed without generating RFT files.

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

For the controlled comparison use
`--endpoints results/norne/events/steps.txt`. These 28 end days come
from the Flow reference. The ordered list must include every requested
date and end at the last one. It replaces the deck's step sizes, including
the cap, while `--max-dt` and convergence failures can still split a step.
The list contains no solution values. It cannot be combined with
`--legacy-steps`.

### CPU and CUDA options

The CPU block ILU(0) solver can use a pressure AMG stage on wide graphs
via `DARCY_AMG_THREADS`. The paired CPU runs used one thread. Build with
`--features cuda` to enable the following modes. A GPU request fails
explicitly when CUDA is unavailable.

| Flag | Reservoir assembly | Linear solve | Newton correction and phase switching |
|---|---|---|---|
| `--gpu-linear` | Rust | CUDA | Rust |
| `--gpu-assembly` | CUDA | CUDA | Rust |
| `--gpu` | CUDA | CUDA | CUDA |
| `--verify-assembly` | Both | CUDA | Both |

Rust uploads regional fluid tables, geometry and the union of scheduled
well slots once. Each step uploads saturation history and previous
component masses. CUDA evaluates regional properties, accumulation,
thresholded fluxes, the block Jacobian, residual and volume normalization.
BiCGSTAB uses pressure AMG and block DILU.

With `--gpu`, the current primary variables and linear correction remain
on the device between Newton iterations. Rust selects damping and solves
well constraints from the returned completion states. CUDA applies
the damped update, bounds saturations and switches between Sg, Rs and
Rv. On acceptance the full state, masses and solution ratios return for
history updates and reporting. A rejected step forces a fresh upload.
Verification checks the normalized system, every updated primary value
and the exact phase flag against Rust at the same iterate. JSON includes
the device update count, update time and maximum scaled differences.

The next event after day 252 opens C-1H for active water injection with
`WTRACER`. Both remain unsupported. VFP tables, network settings and group
definitions are consumed without activating THP, network or group equations.
The remaining schedule and restart output remain open.
