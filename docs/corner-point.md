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

## First history interval

The [history solver](../src/corner/history.rs) reads the original deck and
stops at the first `DATES` record. For the pinned Norne input this is
14 November 1997. It takes no initial data from Flow. The
[comparison](../results/norne/history/README.md) uses Flow solely as a reference.

```sh
python3 bench/norne/fetch.py
cargo build --release --locked --bin darcy-history
DARCY_AMG_THREADS=1 target/release/darcy-history .data/norne/NORNE_ATW2013.DATA --cells .data/final.csv
```

The library entry point is `darcy::corner::history::first_interval(path, &options, gpu)`.
The CLI prints JSON with a report per accepted substep, final completions,
solver counters and timings in seconds. The optional CSV gives zero-based
global IDs, oil pressure in bar absolute, Sw, Sg, Rs and Rv. Completion
coordinates are one-based. Rates are signed standard m³/day, positive
for production. Component arrays use oil, water, gas order.

### Equations and controls

- The three cell unknowns are oil pressure, Sw and one of Sg, Rs and Rv.
  The [metric properties](../src/corner/properties.rs) differentiate PVT,
  rock compressibility, capillarity and scaled permeability with respect
  to the current variables. Water-filled cells keep Sg as an unknown to
  avoid a singular solution-ratio column. History uses reversible,
  nondirectional three-point scaling (`SCALECRS YES`) and supports Carlson
  relative-permeability hysteresis (`SATOPTS HYSTER`, `EHYSTR` model 0, KR).
  Saturation extrema advance only on accepted steps.
- Each explicit `THPRES` barrier applies to the phase potential difference
  including gravity across its `EQLNUM` pair. Inside the dead band the
  flux and derivative vanish. Outside, subtract the signed threshold.
  Unlisted region pairs have zero threshold. The shared
  [flux assembly](../src/model.rs) uses upstream phase mobility and
  carries solution gas with oil and vaporized oil with gas.
- The [schedule reader](../src/corner/wells/schedule.rs) expands includes
  after `SCHEDULE`. It requires open `WELSPECS` and `COMPDAT` completions
  with explicit positive connection factors. These already account for
  direction and skin. It does not calculate missing directional factors.
  The deck's `VAPPARS` supersedes the earlier `DRSDT`. An active `DRSDT`
  at the first date is unsupported.
- The [well equations](../src/corner/wells.rs) handle `WCONHIST RESV`
  production and zero-target `ORAT` wells with crossflow. Observed and
  predicted production convert independently to reservoir volume at
  the previous hydrocarbon-pore-volume-weighted conditions. The solver
  predicts initial hydrostatic heads from inflows, then uses the previous
  accepted segment rates. Zero-rate wells mix inflows and return them
  to lower-pressure cells, conserving each component. A bracketed Newton
  solve eliminates bottom-hole pressure. Differentiating the well constraint
  couples all completed cells in the reservoir matrix.
- `TUNING` supplies initial step size, maximum step size and growth factor.
  Other iteration limits and tolerances use Darcy defaults. A failed
  Newton or Krylov iteration restores the accepted primary variables and
  well state and halves the timestep. Invalid productivity, unreachable
  targets and CUDA setup errors stop the run. Use `--max-dt 1` for daily
  substeps. Default CNV, material balance and relative linear tolerances
  are 1e-4, 1e-7 and 0.01.

On the CPU, the default block ILU(0) solver can use a pressure AMG stage
on wide graphs via `DARCY_AMG_THREADS`. The paired CPU benchmarks used one
thread. With `--features cuda` and `--gpu`, the host builds the graph once
and sends normalized 3 × 3 blocks and residuals at each Newton iteration.
CUDA updates Galerkin operators, applies aggregation AMG and block DILU,
and solves the full system with BiCGSTAB. Only the correction and counters
return to the host. A GPU request fails explicitly if CUDA is unavailable.

This path covers the first Norne interval only. VFP tables, network
settings and group definitions are consumed without activating THP,
network or group equations. Later schedule events, tracer transport,
general injection controls and restart file output remain unsupported.
