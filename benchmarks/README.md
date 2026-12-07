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

No parameter was calibrated. FAO inputs are mapped one-to-one (see
`fao_crop_to_params`); where the engine cannot represent an input, the report
says so instead of tuning another parameter to compensate.

The Davis maize and Hyderabad sorghum cases in the original roadmap have no
official reference output in the public sources used here. They can be added the
same way once AquaCrop v7.x daily `.OUT` files are produced for them.

## Findings (open-aquacrop 0.1.0, December 2026)

**What already agrees.** Forcing is aligned exactly (season rain and ETo match the
AquaCrop totals). GDD phenology is identical: maturity dates match the reference in
every Tunis season, and daily GDD in the Ottawa run matches to 0.03 °C·d RMSE.
Daily mass balance closes to ~1e-13 mm in every benchmark run. Deep percolation on
the sandy loam is close (PBIAS 2-4 %, NSE 0.99). Harvest index matches when the
crop is not stressed.

**Main structural gaps, in order of impact.**

1. **No ETo adjustment of the stress thresholds p** (FAO-66 / AquaCrop
   `ETadj`: p_adj = p + 0.04 (5 − ETo) log10(10 − 9p)). In the Tunis winter
   (ETo ≈ 1-2 mm/d) AquaCrop's thresholds are ~0.1 higher, so the crop tolerates far
   more depletion. Without it, a dry start (Ex. 7.3) triggers early senescence at
   emergence and the canopy never recovers: yield PBIAS is −50 %, and several wet
   years yield almost nothing. A trial run of the adjustment (not committed) moved Ex.
   7.3 to −12 % and the layered-soil case from −17 % to +6 %, while the well-watered
   cases moved by only one percentage point.
2. **Transpiration and biomass ~15 % too high under no stress** (Ex. 7.1 sandy
   loam, Ex. 7.6). Likely causes: no ageing decline of KcTr,x (fage) and no reduction
   of transpiration after senescence starts, and no temperature stress on biomass
   (AquaCrop reports 5-12 % "TempStr" in these runs). The reference yields vary little
   between years here, so NSE is strongly negative even though r ≈ 0.87.
3. **Soil evaporation too high** (PBIAS +20 % when well watered, up to +90 % on dry
   starts). The evaporating layer is fixed at 0.15 m, and there is no late-season
   canopy-shading adjustment.
4. **Runoff**: −75 to −90 % on the sandy loam and loam (CN 46-61), +97 % on the CN 72
   Tunis soil. The antecedent-moisture adjustment of CN differs from AquaCrop's.
5. **Net irrigation**: the engine refills to field capacity whenever the threshold is
   crossed; AquaCrop adds only what holds the root zone at the threshold. This gives
   +45 % irrigation and +45 % drainage in Ex. 7.6.
6. **Inputs that cannot be represented**: layered soils, soil-fertility response
   curves (Ottawa canopy cover is +26 points too high), the separate yield-formation
   duration (YldForm), water-stress effects on HI, and cold-stress pollination
   failure.
