# Industry benchmark readiness

**Prioritize Norne for field-scale black oil.** Start by reproducing its grid
and initial fluids in place, then match its first history interval. The
other cases below isolate different modeling requirements. The measurements
here cover OPM Flow initialization on Norne only. Darcy has no accuracy
or runtime results for these four cases in this audit.

From the repository root, run `python3 bench/model1/scan.py`. The
[scanner](../bench/model1/scan.py) checks Git blob IDs for seven small
upstream text files, prints selected keyword counts and source lines, and
expands the listed `TSTEP` intervals. It skips the large grids and does
not recursively parse includes. Counts refer to keyword occurrences, so
34 `WELSPECS` occurrences do not imply 34 wells.

## Norne ATW 2013

### Measured Flow reference at day zero

Flow 2024.10 initialized the 46 × 112 × 22 [Norne deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA#L1-L60)
on one CPU with `--enable-dry-run=true`. No history steps ran. The
[reference JSON](../results/model1/norne.json) records the initial field
report, active mask digest, positive transmissibility counts, five input
contact pairs and active cell counts by equilibrium region.

| Quantity | Initial value |
|---|---:|
| Active / logical cells | 44,431 / 113,344 |
| Non-neighbor connections in EGRID | 11,286 |
| Active reference pore volume | 673,148,278 reservoir m³ |
| Hydrocarbon pore-volume weighted pressure | 271.8 bar absolute |
| Oil in place, including 560,392 m³ vaporized | 160,791,439 standard m³ |
| Gas in place, including 17,314,506,101 m³ dissolved | 27,059,690,227 standard m³ |
| Water in place | 402,039,081 standard m³ |

The grid log reports 673,248,728 reservoir m³ before `MINPV` removes
496 cells and 100,450 m³. Compare Darcy to the active volume in the
`.PRT` field totals. Flow printed volumes to whole cubic metres and
flagged several unavailable summary and network keys listed in the JSON.

To reproduce, run the [initialization script](../bench/model1/norne.py)
from the repository root with an authenticated Modal account. This uses
paid CPU time. It verifies the combined digest of all 58 inputs and keeps
only the numeric summary and provenance. Norne data © 2015 Statoil,
[ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/) and
[DbCL 1.0](https://opendatacommons.org/licenses/dbcl/1-0/).

```sh
uv run --no-project --with modal==1.6.4 modal run bench/model1/norne.py
```

### Darcy implementation plan

Darcy currently assumes [Cartesian geometry, FIELD units and one region](keywords.md).
The [CUDA backend](blackoil-cuda.md) also fixes the well layout.

Implement and validate Norne in three stages.

1. **Grid and units.** Read `METRIC`, corner-point [pillars and corner depths](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/INCLUDE/GRID/IRAP_1005.GRDECL#L39-L5379),
   [pinchouts, faults and net-to-gross](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA#L135-L177),
   [transmissibility multipliers and minimum pore volume](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA#L222-L250).
   Match active global IDs and connection pairs exactly. Compare depths,
   pore volumes and transmissibilities by cell or face, including connections
   across faults and collapsed layers.
2. **Initialization and displacement.** The [five equilibrium records](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/INCLUDE/PETRO/E3.prop#L16-L41)
   use separate solution-ratio tables. Implement the mixed oil/gas column
   with `DISGAS` and `VAPOIL`, [endpoint scaling, hysteresis, tracers and
   regional pressure thresholds](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/NORNE_ATW2013.DATA#L266-L396).
   Compare initial pressure, saturations, dissolved gas and vaporized oil
   by depth, plus regional component inventories. Check saturation reversals
   and flux across each threshold before using field totals.
3. **History controls.** The [schedule](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/INCLUDE/BC0407_HIST01122006.SCH#L124-L214)
   starts with directional completions, connection-specific factors and
   `WCONHIST` reservoir-volume control. First match 6–14 November 1997.
   Then handle changing completions, shut-ins, tracer injection and
   [group injection control](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/INCLUDE/BC0407_HIST01122006.SCH#L8691-L8698).
   The history has 58 `COMPDAT`, 47 `WELOPEN` and 247 `DATES` blocks through
   [1 December 2006](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/norne/INCLUDE/BC0407_HIST01122006.SCH#L9538-L9569).
   Compare active controls, bottom-hole pressures, unconstrained phase rates,
   water cut, gas/oil ratios and breakthrough dates. Matching a prescribed
   rate alone gives little evidence about the predicted response.

## Other cases in suggested order

| Case and pinned input | Implementation needed | First comparisons |
|---|---|---|
| [SPE02-RADIAL-01](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe02/SPE02-RADIAL-01.DATA#L66-L181) | A small black-oil test with 10 × 1 × 15 cells. Add radial volumes and conductances, gas-cap initialization, two distinct [completion factors, repeated tuning and target changes](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe02/SPE02-RADIAL-01.DATA#L436-L599). | Check ring pore volumes, pressure drawdown, layer inflows and gas/oil ratio over 11 intervals and 900 days. Completion and control support transfers to Norne. |
| [SPE5CASE1](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe5/SPE5CASE1.DATA#L25-L81) | The 7 × 7 × 3 [base deck](https://github.com/OPM/opm-tests/blob/9707edc3cc965f107bd00234b61dd8f4b180f586/spe5/SPE5.BASE#L18-L258) requests a separate solvent component with `PVDS`, `SSFN`, `PMISC` and `TLMIXPAR`. Implement solvent transport, mixing and alternating injector status. | Check injected, produced and retained solvent separately from hydrocarbon gas, phase rates and recovery over all 264 intervals. |
| [SPE11B, OPM R1 Cartesian 10 m](https://github.com/OPM/pyopmspe11/blob/47f2b44fd6b8bebe7ac8392a1e92ae3b4f885bf7/tests/decks/spe11b/r1_Cart_10m/R1_CART_10M.DATA#L4-L210) | Separate CO₂ storage effort. This 842 × 1 × 120 deck uses `CO2STORE`, `DISGASW`, `VAPWAT`, diffusion, energy conservation, thermal boundaries and mass sources. | Use the [project evaluation scripts](https://github.com/Simulation-Benchmarks/11thSPE-CSP/blob/9fe8050500826d7327f056c5b800ac7dfa714612/evaluation/spe11b_assemble_time_series.py#L72-L90) for mobile, immobile and dissolved CO₂ in boxes A and B. Also compare pressure, temperature and total mass and energy balance. |

## When to time a case

Pin all includes, solver versions, units and output settings. Start with CPU
Flow and compare JutulDarcy wherever it supports the same physics. Record any
ignored controls or changed geometry separately. Require every report date
and control transition. Report signed final totals, peak-normalized rate
RMSE, maximum pressure and saturation errors with location and date, and
component balance including rejected-step rollback. Use absolute errors for
zero reference peaks. Set tolerances before comparing runtimes, using
reference timestep refinement to quantify discretization differences.
Compare CPU and GPU on the same inputs and report startup, solve, output,
memory, accepted steps and iterations separately.
