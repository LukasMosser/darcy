# SPE10 model 2

Darcy completed **2,000 days in 24.60 s on one B200 and 35.56 s on one H100**. These are medians of three fresh processes per GPU. The closest timestep comparison is OPM Flow with the same five-day maximum. That run took 809.62 s. Darcy differed by **−0.0094% in cumulative oil** and **+0.0034% in cumulative water production**.

![Measured process times and differences in cumulative oil relative to Flow with a five-day cap](comparison.svg)

The [pinned OPM case](https://github.com/OPM/opm-tests/tree/9707edc3cc965f107bd00234b61dd8f4b180f586/spe10) is `SPE10-MOD02-01.DATA`. All runs used the entire 60 × 220 × 85 grid and all 33 report dates. Of 1,122,000 cells, 27,579 have zero porosity. This leaves 1,094,421 active cells, 13,636,601 reservoir barrels of pore volume and 414 active completions. No coarsening was applied to the flow model.

## Wall time and solver work

| Run | Seconds | Time / B200 | Accepted | Rejected | Newton | Linear |
|---|---:|---:|---:|---:|---:|---:|
| [Darcy B200](b200.json) | 24.605 | 1.00× | 420 | 3 | 1,886 | 19,636 |
| [Darcy H100](cuda.json) | 35.557 | 1.45× | 420 | 3 | 1,886 | 19,636 |
| [OPM Flow adaptive](flow.json) | 369.169 | 15.00× | 52 | 11 | 301 | 1,772 |
| [OPM Flow five-day cap](flow5.json) | 809.615 | 32.90× | 409 | 0 | 866 | 5,602 |
| [JutulDarcy adaptive](jutul.jsonl) | 1,143.583 | 46.48× | 78 | 0 | 413 | 4,138 |

The GPU trials took 24.522, 24.605 and 25.560 seconds on B200, and 35.544, 35.557 and 37.099 seconds on H100, in sorted order. Trial 2 was the median for both. [B200](b200.csv) and [H100](cuda.csv) histories correspond to those trials. The other histories are [B200 1](b200-1.csv), [B200 3](b200-3.csv), [H100 1](cuda-1.csv) and [H100 3](cuda-3.csv). Each CPU configuration ran once.

- The clock covers process start through exit on a Modal worker, including deck parsing, initialization, rejected steps and summary collection. Downloads, image builds, compilation of Darcy and smoke tests are outside the timer. Julia startup and JIT compilation inside the process are included. The runners suppress full state histories and periodic restarts. Flow still reports an initial restart write.
- Darcy used four requested host cores, one GPU, Rust 1.88 and CUDA 12.8.1. Solver-owned device buffers totaled 1,355,290,640 bytes. This excludes CUDA runtime, graph and cuBLAS allocations. Host peak RSS in the median processes was 1.47 GiB on H100 and 1.55 GiB on B200.
- [OPM Flow 2024.10](../../bench/spe10/flow.md) used 16 MPI ranks on 16 requested CPU cores, CPR and one thread per rank. Its adaptive run follows the case parameter file and took steps up to 100 days. The second run honored TUNING and capped steps at five days. Flow ignored OLDTRAN on this uniform grid. See the [adaptive](flow.log) and [capped](flow5.log) step logs.
- [JutulDarcy 0.3.10](../../bench/spe10/jutul.md) used Julia 1.11.6, 16 threads on 16 requested CPU cores and adaptive steps. Its driver converts RESV to an equivalent surface target with PVTW at the preceding report pressure, preserving the BHP limit. Native RESV limit handling failed in this version. The well model includes storage, which is consistent with about 252 extra STB of initial water production by day 3 relative to Flow.
- The GPU path exploits the absence of mobile gas in this waterflood. Flow and JutulDarcy retain three phases. Darcy uses FP64 GMRES with a GPU AMG pressure stage. The references use different numerical methods and convergence tests. Linear iteration counts represent different amounts of work. These timings compare complete configurations and do not measure a hardware-only speedup, GPU versions of the references or performance on mobile-gas decks.

## Accuracy

The table gives signed final differences for cumulative volumes and unweighted root mean square errors over the 33 report endpoints for rates and pressures. The two Darcy median histories agree within 0.000001 in native units on every compared value. The [full comparison](comparison.csv) covers 20 vectors per reference and GPU, including individual producer rates.

| Reference | Oil total | Water total | Oil rate RMSE (STB/d) | Water rate RMSE (STB/d) | Field pressure RMSE (psi) | Injector BHP RMSE (psi) |
|---|---:|---:|---:|---:|---:|---:|
| [Flow adaptive](flow.csv) | +0.7699% | −0.3226% | 42.75 | 39.88 | 16.62 | 19.57 |
| [Flow five-day cap](flow5.csv) | −0.0094% | +0.0034% | 5.87 | 1.11 | 1.31 | 2.20 |
| [JutulDarcy](jutul.csv) | +0.4101% | -0.1783% | 23.50 | 22.08 | 8.94 | 10.45 |

At day 2,000 Darcy produced 2,888,119 STB of oil and 7,031,800 STB of water, with field pressure 4,567.18 psia. Flow with the five-day cap produced 2,888,389 STB of oil and 7,031,562 STB of water at 4,567.33 psia. The two Flow runs themselves differ by 22,337 STB of oil. Report dates match exactly, but internal timestep sequences differ.

Darcy's peak accepted component imbalance was 4.98e-9. The largest local normalized volume residual was 0.00990. At most 0.00096% of the pore volume exceeded 0.001 at any accepted step. Final inventory errors relative to initial oil and water were +4.73e-8 and −4.41e-6. See [numerics and limitations](../../docs/cuda.md). Summary agreement does not establish cellwise saturation agreement.

## Reproduction

From the repository root, use Python 3.10+ and an authenticated Modal SDK. These commands launch paid workers. Use the two final commands alone for offline validation of the committed histories.

```sh
uv run --no-project --with modal==1.6.4 modal run bench/spe10/gpu.py --gpu H100 --repeats 3 --smoke --seconds 150
uv run --no-project --with modal==1.6.4 modal run bench/spe10/gpu.py --gpu B200 --repeats 3 --smoke --seconds 150
uv run --no-project --with modal==1.6.4 modal run bench/spe10/flow.py
uv run --no-project --with modal==1.6.4 modal run bench/spe10/flow.py --tuning
uv run --no-project --with modal==1.6.4 modal run bench/spe10/jutul_modal.py
python3 bench/spe10/compare.py
python3 bench/spe10/plot.py
```

The GPU builds used the solver at [c94df4c](https://github.com/LukasMosser/darcy/commit/c94df4c). The [comparison script](../../bench/spe10/compare.py) rejects incomplete schedules, nonfinite results, missing vectors and excessive conservation error. Regression checks against five-day Flow bound cumulative differences at 0.1%, field-rate RMSE at 0.25% of reference peak and pressure RMSE at 5 psi. These are project regression thresholds for this case.

For the independent multithreaded CPU test, see the [pressure benchmark](amg.md). On this grid, increasing the thread limit from one to four reduced median time for the same manufactured scalar pressure solve from 8.00 s to 4.65 s on an Apple M1 Pro.
