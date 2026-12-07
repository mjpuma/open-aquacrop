# open-aquacrop

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Formulation](https://img.shields.io/badge/docs-Mathematical%20Formulation-informational.svg)](docs/FORMULATION.md)
[![Web demo](https://img.shields.io/badge/demo-Interactive%20Web%20Studio-brightgreen.svg)](https://mjpuma.github.io/open-aquacrop/)
[![Validation status](https://img.shields.io/badge/validation-Alpha%20%2F%20Unverified%20against%20FAO%20AquaCrop%20v7.x%20.OUT-orange.svg)](#validation-status-and-roadmap)
![Python](https://img.shields.io/badge/python-3.9%2B%20%7C%20stdlib%20only-blue.svg)

**open-aquacrop** is a dependency-free, clean-room implementation of the daily
crop-water productivity model described in **FAO Irrigation and Drainage Paper
No. 66** (Steduto et al., 2012), known as AquaCrop. It simulates a 10-compartment
soil water balance, thermal-time phenology, canopy development, water, cold, heat
and salinity stress, transpiration-driven biomass growth and harvest index, and
converts season outcomes into food-system production shocks.

It was developed within the **Food for Humanity Initiative** at the **Columbia
Climate School** to connect daily agro-hydrological stress (root-zone soil moisture
depletion, actual evapotranspiration $`ET_a`$, and compound heat and drought anomalies)
to national and global food-system shock propagation models
(`FoodShockCascadeModel` / `FSC-WorldModelers`). Its small, pure-Python core also
makes it usable as a teaching tool and as a Model Context Protocol (MCP) or LLM
tool-calling engine.

- **Mathematical specification:** [`docs/FORMULATION.md`](docs/FORMULATION.md) (LaTeX, ready for manuscript methods and appendices)
- **Interactive web studio:** <https://mjpuma.github.io/open-aquacrop/> (`index.html`, the same physics ported to JavaScript)
- **Guidance for AI coding agents:** [`AGENTS.md`](AGENTS.md)

> [!IMPORTANT]
> **Scientific disclaimer.** open-aquacrop is an *independent* implementation
> written from the equations published in FAO Paper No. 66 and the associated
> peer-reviewed literature. It is **not affiliated with, endorsed by, or derived
> from the source code of** the Food and Agriculture Organization of the United
> Nations (FAO) or the official AquaCrop software. It simplifies several AquaCrop
> v7 algorithms (listed in [FORMULATION.md §11](docs/FORMULATION.md#11-simplifications-relative-to-fao-aquacrop-and-validation-status)),
> and its numerical agreement with official FAO AquaCrop has **not** yet been
> tested. Crop and soil presets are illustrative, not calibrated. Do not use the
> outputs for operational or policy decisions without independent validation.

## Features

| Component | Implementation |
|---|---|
| Soil water | 10 equal compartments; USDA-SCS curve-number runoff with antecedent-moisture adjustment; exponential gravity drainage with $`\tau = 0.0866\,K_{sat}^{0.35}`$; deep percolation |
| Phenology | Thermal time (FAO-66 Method 3) with $`T_{base}`$ / $`T_{upper}`$; AquaCrop germination check and power-law root deepening |
| Canopy | Exponential and logistic growth, stress-accelerated senescence (Steduto et al., 2009) |
| Stress | $`K_{s,exp}`$, $`K_{s,sto}`$, $`K_{s,sen}`$ (Hsiao et al., 2009 shape curves), cold transpiration stress, salinity ($`EC_e`$) osmotic stress, heat-induced pollination failure |
| ET partitioning | Micro-advection $`CC^*`$; transpiration with AquaCrop's compartment-wise root water uptake; Stage 1 / Stage 2 soil evaporation with mulch ($`\alpha_m = 0.5`$) and wetted fraction |
| Growth and yield | $`ET_o`$- and CO₂-normalised water productivity $`WP^*`$ (CO₂ response after Vanuytrecht et al.); logistic harvest-index build-up with AquaCrop's water-stress effects on HI; $`Y = B \cdot HI`$ |
| Management | `rainfed`, `net_requirement`, `deficit_50` irrigation; mulch; wetted fraction; soil fertility; salinity |
| Coupling | `simulate_shock_scenario()` emits JSON-serialisable `fsc-shock-v1` records |
| Verification | Daily mass-balance closure < 1e-6 mm and $`0.5\,\theta_{PWP} \le \theta \le \theta_{SAT}`$ asserted for every preset combination; JS/Python parity test |

Presets: crops `maize`, `wheat`, `rice`, `sorghum` (each paired with a regional
synthetic climate in `CLIMATE_PRESETS`); soils `silt_loam`, `sandy_loam`, `clay_loam`.

## Installation

No installation or third-party packages are required; the engine uses only the
Python 3.9+ standard library.

```bash
git clone https://github.com/mjpuma/open-aquacrop.git
cd open-aquacrop
python3 -m unittest discover -s tests -v   # verify
```

## Python quickstart

```python
from open_aquacrop import OpenAquaCropEngine, ManagementOptions, generate_synthetic_weather

weather = generate_synthetic_weather(climate="maize", seed=42)  # list of WeatherDay
engine = OpenAquaCropEngine(
    crop="maize",
    soil="silt_loam",
    management=ManagementOptions(irrigation="rainfed", mulch_cover=0.3),
    co2_ppm=420.0,
    initial_rel_wc=0.8,          # 80 % of the PWP-to-FC range at sowing
)
result = engine.simulate(weather)

print(result.summary["yield_t_ha"], result.summary["biomass_t_ha"])
print(result.summary["max_abs_balance_error_mm"])   # ~1e-13 mm
day = result.daily[60]                              # per-day diagnostics
print(day["cc"], day["d_rel"], day["ks_sto"], day["transpiration"], day["evaporation"])
```

Weather can also be supplied as a list of dicts with keys `tmin`, `tmax`,
`precip` and `eto` (FAO-56 reference evapotranspiration, mm d⁻¹), with day 0 the
sowing date.

## FSC-WorldModelers shock scenarios

`simulate_shock_scenario()` runs a baseline and a scenario season and returns an
`fsc-shock-v1` record whose fractional production shock
$`(Y_{\text{scen}} - Y_{\text{base}})/Y_{\text{base}}`$ can be passed directly to
food-system shock propagation models (assuming unchanged harvested area).

```python
import json
from open_aquacrop import OpenAquaCropEngine, generate_synthetic_weather

seed = 7
baseline = generate_synthetic_weather(climate="wheat", seed=seed)
scenario = generate_synthetic_weather(
    climate="wheat", seed=seed,            # same noise, so only the anomalies differ
    rain_anomaly=-0.40,                    # 40 % less rain on every wet day
    temp_anomaly=+1.5,                     # degC, also raises Hargreaves ETo
    drought_window=(90, 150),              # no rain on days 90-150 after sowing
    drought_heat_anomaly=+4.0,             # compound heat during the dry spell
)

engine = OpenAquaCropEngine("wheat", "clay_loam", initial_rel_wc=0.6)
shock = engine.simulate_shock_scenario(scenario, region_code="TUN", commodity="wheat",
                                       baseline_weather=baseline)
print(json.dumps(shock, indent=2))
```

The record contains:

```text
schema                      "fsc-shock-v1"
model, model_version        "open-aquacrop", "0.1.0"
validation_status           "alpha-unverified-against-FAO-AquaCrop-v7"
region_code, commodity      e.g. "TUN", "wheat"
crop, soil, management, co2_ppm
baseline_yield_t_ha         dry yield, t/ha
scenario_yield_t_ha         dry yield, t/ha
production_shock_fraction   (Y_scen - Y_base) / Y_base, or null if Y_base = 0
diagnostics                 baseline/scenario biomass, HI, pollination factor,
                            P, I, RO, DP, E, Tr, ETa (mm), transpiration deficit,
                            maximum daily mass-balance error
```

To build a multi-region shock table, loop over regions with region-specific
weather and presets and collect the records into a list; each record is plain
JSON.

## Interactive web studio

`index.html` is a single self-contained page (Tailwind CSS and Chart.js from CDNs)
running the same 10-layer physics in JavaScript. It offers regional crop presets,
soil, rainfall and temperature anomalies, a drought window with optional compound
heat, irrigation mode, mulch, CO₂ and initial soil water, and plots baseline versus
scenario canopy cover, root-zone water content, cumulative biomass and yield. The
current scenario can be copied or downloaded as an `fsc-shock-v1` JSON record.

Open it locally in a browser, or publish it with GitHub Pages (Settings → Pages →
Deploy from branch `main`, folder `/`), which serves it at
<https://mjpuma.github.io/open-aquacrop/>.

The synthetic weather generator uses the same 32-bit `mulberry32` random number
generator in both languages, so a given seed yields identical weather in Python and
in the browser; `tests/test_js_parity.py` checks that the two engines produce the
same daily trajectories (run when Node.js is installed).

## Repository layout

```text
open_aquacrop/engine.py      core engine (stdlib only)
open_aquacrop/__init__.py    public API
tests/test_water_balance.py  mass-balance, bounds, irrigation and fsc-shock-v1 tests
tests/test_js_parity.py      Python vs JavaScript engine parity (needs node)
tests/test_fao_benchmark.py  runs the FAO benchmark harness (alignment and invariants)
benchmarks/                  FAO AquaCrop benchmark harness, reference data and results
docs/FORMULATION.md          full mathematical specification
index.html                   interactive web studio (GitHub Pages)
AGENTS.md                    physical invariants for AI coding agents
```

## Validation status and roadmap

| Item | Status |
|---|---|
| Daily soil-water mass-balance closure (< 1e-6 mm, all presets) | Verified by unit tests (errors ~1e-13 mm) |
| Compartment bounds $`0.5\,\theta_{PWP} \le \theta \le \theta_{SAT}`$ | Verified by unit tests |
| Python / JavaScript parity | Verified by unit test (when Node.js is available) |
| Benchmark harness vs official FAO AquaCrop output ([`benchmarks/`](benchmarks/README.md)) | Added: runs and reports, agreement not yet achieved |
| Benchmark: Tunis wheat, FAO Training Handbook Ex. 7.1-7.6 (AquaCrop 6.1, 22-23 seasons each) | Phenology and forcing match; yield bias −6 % to +8 % ([results](benchmarks/RESULTS.md)) |
| Benchmark: Brussels potato, Ex. 9.1 (AquaCrop 6.1, 30 seasons) | Yield bias −7 %, NSE 0.81 ([results](benchmarks/RESULTS.md)) |
| Benchmark: Ottawa alfalfa, daily (AquaCrop v7.3 reference test case) | Canopy cover too high (soil fertility not represented) ([results](benchmarks/RESULTS.md)) |
| Benchmark: daily runs of the official AquaCrop v7 build (Tunis wheat ×3, Champion maize, Hyderabad sorghum) | Canopy cover NSE 0.97-1.00 (0.91 on the layered soil); transpiration NSE 0.97-0.99; yield bias +2 % to +5 % in all five cases ([results](benchmarks/RESULTS.md)) |
| Groundwater capillary rise, ponding/bunds, salt transport | Not implemented |

The benchmarks show structural gaps that are listed in
[`benchmarks/README.md`](benchmarks/README.md#findings-open-aquacrop-010-december-2026).
Until they are closed, treat results as illustrative.

## Citation

If you use open-aquacrop, please cite both the software and the FAO publication
that defines the model framework:

```bibtex
@software{puma_open_aquacrop_2026,
  author    = {Puma, Michael J.},
  title     = {open-aquacrop: A dependency-free, clean-room implementation of the
               FAO-66 AquaCrop crop-water productivity model},
  year      = {2026},
  version   = {0.1.0},
  publisher = {GitHub},
  url       = {https://github.com/mjpuma/open-aquacrop},
  note      = {Food for Humanity Initiative, Columbia Climate School. Alpha release;
               not verified against official FAO AquaCrop outputs}
}

@book{steduto_fao66_2012,
  author    = {Steduto, Pasquale and Hsiao, Theodore C. and Fereres, Elias and Raes, Dirk},
  title     = {Crop Yield Response to Water},
  series    = {FAO Irrigation and Drainage Paper},
  number    = {66},
  publisher = {Food and Agriculture Organization of the United Nations},
  address   = {Rome},
  year      = {2012}
}
```

Full references for every equation are listed in
[`docs/FORMULATION.md`](docs/FORMULATION.md#references).

## Contributing

Contributions are welcome, especially benchmark cases against official AquaCrop
output. Please keep the core engine standard-library only, keep the Python and
JavaScript engines in step, and run

```bash
python3 -m unittest discover -s tests -v
```

before opening a pull request. See [`AGENTS.md`](AGENTS.md) for the physical
invariants every change must preserve.

## License

[MIT](LICENSE) © 2026 Michael J. Puma
