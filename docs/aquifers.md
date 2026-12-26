# Water aquifers on the FIELD CPU solver

The Cartesian CPU path supports Fetkovich storage and prescribed surface
fluxes. Both enter the water equation at each Newton iteration. Each
aquifer has a separate signed ledger. A positive rate adds water to the
reservoir, a negative rate returns water to the aquifer. The field well
vectors `FWIR`, `FWIT`, `FWPR` and `FWPT` exclude these transfers.

## Deck input

- Declare `WATER` with the normal FIELD fluid data. `AQUDIMS` is optional
  size metadata. Storage is allocated from the actual records.
- `AQUANCON` accepts ID, inclusive I/J/K pairs, face, optional area
  coefficient and optional multiplier. Specify all six indices outside
  a `BOX`. Use X/Y/Z or I/J/K with an optional sign. Omit the sign for
  the positive face. Inactive cells and faces adjoining active grid
  neighbors are skipped. Each aquifer needs at least one positive-area
  contact. Multiple connections to one cell and forced interior contacts
  are unsupported.
- `AQUFETP` accepts ID, datum depth in ft, initial pressure in psia or
  `*`, volume in STB, total compressibility in 1/psi and productivity
  in STB/(day psi). Use the first water table and default salinity and
  temperature. Specify the tank and its connections before `SCHEDULE`.
- `AQUFLUX` accepts ID and surface flux in STB/(day ft²), with default
  salinity, temperature and pressure. Its area is the geometric face
  area times the multiplier. A scheduled change takes effect at the
  next interval and persists until replaced. An aquifer first activated
  in the schedule starts at zero flux.

The [Fetkovich law in Flow 2024.10](https://github.com/OPM/opm-simulators/blob/release/2024.10/opm/simulators/aquifers/AquiferFetkovich.hpp)
uses storage `C = V₀ cₜ`, productivity `J` and step length `dt`.
For each contact Darcy applies the following surface rate.

```text
qᵢ = αᵢ (C/dt) (1 − exp(−J dt/C)) (pₐ + ρₐ (zᵢ − zₐ)/144 − pᵥᵢ)
```

Here `pᵥᵢ` is the cell water pressure including capillarity at the
current Newton iterate. The normalized weights `αᵢ` use the supplied
area coefficient or the geometric area, multiplied by the connection
multiplier. For a default initial pressure Darcy averages the initial
water potentials at the aquifer datum with the same weights. The aquifer
density uses a [linearized water formation volume factor](https://github.com/OPM/opm-common/blob/release/2024.10/opm/input/eclipse/EclipseState/Aquifer/Aquifetp.cpp)
at that pressure. Reservoir cells retain their regular water PVT law.
Reverse flow follows the signed Flow 2024.10 pressure law without
relative permeability scaling.

Only an accepted step changes cumulative influx or tank pressure.
After acceptance the latter is `p₀ − cumulative influx / C`. CSV
columns `AAQP_<id>`, `AAQR_<id>` and `AAQT_<id>` report datum pressure,
last accepted surface rate and net cumulative influx. Prescribed flux
uses zero for pressure, consistent with [Flow's flux model](https://github.com/OPM/opm-simulators/blob/release/2024.10/opm/simulators/aquifers/AquiferConstantFlux.hpp).
The Rust API returns the same values in `Report.aquifers`.

## Verification

```sh
cargo run --locked --bin darcy -- tests/aquifer.DATA --cnv 1e-12 --balance 1e-12
cargo test --locked --test aquifers
cargo test --locked --lib aquifer
```

The [one-cell deck](../tests/aquifer.DATA) has 10,000 bbl of pore volume,
unit water formation volume factor and compressible rock. For a pressure
rise `u` in psi its water inventory increases by `u + 0.00005 u²` STB.
Equating this expression to cumulative tank depletion gives a scalar
quadratic at each report. The [independent test](../tests/aquifers.rs)
checks the analytical roots, pressure, rates and integrated transfers
through days 1, 3 and 6 within 2e-8 in the corresponding FIELD units.
At day 6 the reservoir reaches 2,185.70155 psia with 187.42581 STB of
net influx. A [separate cross-check against Flow 2024.10](../results/aquifers/README.md)
uses six daily reports for each of two FIELD fixtures. All 48 sampled
quantities match after conversion to Flow's single-precision output.

CUDA, METRIC corner-point aquifers, Carter–Tracy models and numerical
aquifer grids remain outside this coverage.
