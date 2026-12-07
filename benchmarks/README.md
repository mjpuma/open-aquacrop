# FAO AquaCrop benchmarks

`fao_benchmark.py` runs open-aquacrop on cases for which official FAO AquaCrop
output exists, with the same crop, soil, weather, CO₂, initial-condition and
management inputs, and reports RMSE, NSE, bias and percent bias against the
reference. It uses only the Python standard library.

```bash
python3 benchmarks/fao_benchmark.py            # print the report
python3 benchmarks/fao_benchmark.py --write    # rewrite RESULTS.md and results/fao_benchmark.json
```

- [`RESULTS.md`](RESULTS.md): the generated report (per-case tables and listed gaps).
- [`results/fao_benchmark.json`](results/fao_benchmark.json): every season and day, simulated and reference.
- [`fao/reference/`](fao/reference/): the vendored reference files; sources and licences in
  [`NOTICE.md`](fao/reference/NOTICE.md).
- `tests/test_fao_benchmark.py` runs the harness in the unit-test suite. It checks that the
  forcing and GDD phenology line up with the reference runs and that mass balance closes. It
  does **not** assert agreement of yield or water fluxes, so the validation status stays
  *alpha / unverified*.

## Cases

| Case | Reference | Kind |
|---|---|---|
| Tunis winter wheat, Training Handbook Ex. 7.1 (local layered soil; sandy loam), 7.2 (long-cycle variety), 7.3 (dry start, 30 % TAW), 7.6 (1 Dec sowing, net irrigation) | AquaCrop 6.1 Windows, 22-23 seasons each, 1979-2002 | seasonal |
| Brussels potato, Ex. 9.1 | AquaCrop 6.1 Windows, 30 seasons, 1976-2005 | seasonal |
| Ottawa seeded alfalfa, sowing to first cut | AquaCrop v7.3 open-source reference test case | daily (54 days) |
| Tunis winter wheat on sandy loam (wet start and 30 % TAW start) and on the layered local soil | official AquaCrop v7 build, 23 seasons each | daily |
| Champion (Nebraska) maize on loam, sown 1 May | official AquaCrop v7 build, 36 seasons, 1982-2017 | daily |
| Hyderabad kharif sorghum on loam, sown 15 June | official AquaCrop v7 build, 10 seasons, 2000-2009 | daily |

No parameter was calibrated. FAO inputs are mapped one-to-one (see
`fao_crop_to_params`); where the engine cannot represent an input, the report
says so instead of tuning another parameter to compensate.

### Daily references from the official AquaCrop build

[`aquacrop_v7/`](aquacrop_v7/) generates daily references with the official
open-source AquaCrop of KU Leuven (Fortran, BSD-3). `run_reference.sh` clones and
builds it, checks that the build reproduces the reference output of its own test
case bit for bit, writes the projects (`make_projects.py`, from `cases.py`), runs
them and condenses the daily output into
[`fao/reference/aquacrop_v7/`](fao/reference/aquacrop_v7/) (`extract_reference.py`).
It needs `gfortran` and `make`:

```bash
benchmarks/aquacrop_v7/run_reference.sh            # clone, build and regenerate
benchmarks/aquacrop_v7/run_reference.sh /path/to/AquaCrop   # use an existing checkout
```

The Tunis cases repeat the Training Handbook set-up; on the sandy loam the v7 runs
give a mean yield of 8.70 t/ha against 8.65 t/ha from AquaCrop 6.1, which checks
the reconstruction.

## Findings (open-aquacrop 0.1.0, December 2026)

The AquaCrop algorithms below were ported one at a time, and each was measured
against the daily references before it was kept: the ETo adjustment of the
stress thresholds p, the top-soil stress rule, AquaCrop canopy senescence
(episode-based early senescence, dormancy, protected seedling, natural decline),
ageing of KcTr,x with the CO₂ effect and the withered-canopy transpiration factor,
curve-number runoff with AquaCrop's CN I/III polynomials, and the two-stage soil
evaporation with an expanding evaporating layer and the late-season canopy effect.
They also include AquaCrop's canopy expansion (ending at mid-flowering for
determinate crops, on a stretched curve after stress), the germination check for
sown crops, the power-law root deepening with its stress reductions, and the
logistic harvest-index build-up with the yield-formation WP switch.
See [`RESULTS.md`](RESULTS.md) for the current numbers.

**What agrees.** Forcing and GDD phenology match the references exactly. Daily mass
balance closes to ~1e-13 mm in every run. Against the daily v7 references, outside
the layered-soil case, canopy cover has NSE 0.83-1.00, transpiration 0.92-0.99,
profile soil water 0.98-0.99, soil evaporation 0.87-0.95 and root depth 1.00, and
seasonal runoff is within 6 % except for maize (−34 %). Yield is within ±8 % for
the Tunis wheat, Hyderabad sorghum and Brussels potato cases, including the
v7 dry start.

**Unexplained.** Runoff against the AquaCrop 6.1 seasonal outputs is +7 % to +43 %,
and +340 % on the layered Tunis soil, although the same set-ups agree within 6 %
with the v7 runs. The cause (the 6.1 soil files or a change between versions) has
not been found.

**Remaining structural gaps, in order of impact.**

1. **Layered soils.** The engine has one soil; the layered Tunis soil becomes a
   thickness-weighted uniform soil. That case has the largest errors (yield +30 %,
   top-soil water NSE −0.2).
2. **Root water uptake.** The engine takes transpiration from a fixed 40-30-20-10
   pattern and moves any shortfall to other compartments, so after rain it empties
   the top soil. AquaCrop extracts compartment by compartment, limited by each
   compartment's water content. In Champion maize this keeps the simulated stress
   too high in dry mid-seasons: the canopy collapses in some years where AquaCrop's
   holds, the harvest index then freezes, and yield is −12 % (HI −15 %).
3. **HI water stress.** AquaCrop adjusts HI for stress before flowering and during
   yield formation; the engine does not. This is the likely cause of the remaining
   +11 % on the AquaCrop 6.1 dry-start case (Ex. 7.3).
5. **Net irrigation**: the engine refills to field capacity whenever the threshold is
   crossed; AquaCrop adds only what holds the root zone at the threshold. Ex. 7.6
   still has about +30 % drainage.
6. **Soil fertility**: AquaCrop's fertility stress also reduces CGC and CCx and adds a
   canopy decline; the engine scales WP only. Ottawa canopy cover is ~26 points
   too high for this reason.
7. **Infiltration**: one Ksat-limited cascade, instead of AquaCrop's
   compartment-by-compartment infiltration with surface storage; this likely
   explains the remaining maize runoff gap.
