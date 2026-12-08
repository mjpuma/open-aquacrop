# open-aquacrop

<img src="assets/open-aquacrop-logo.webp" alt="open-aquacrop logo" width="192">

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue.svg)](#installation)
[![Status: Alpha](https://img.shields.io/badge/Status-Alpha-orange.svg)](#validation-status-and-roadmap)

**open-aquacrop** is an open-source crop model based on the equations published for FAO AquaCrop. It estimates how weather, soil moisture and irrigation affect crop growth and yield over a growing season.

The model tracks rainfall, runoff, soil water, evaporation and crop transpiration each day. It then estimates how water shortages, temperature extremes and salinity affect canopy growth, biomass and harvestable yield. Users can compare a normal growing season with a drought, heat wave or different irrigation strategy.

The software was developed within the **Food for Humanity Initiative at the Columbia Climate School** for research and teaching. One research application is to estimate crop yield losses under extreme weather and use those estimates as inputs to food trade and food-security models, including the [Food Shock Cascade Model](https://github.com/mjpuma/FoodShockCascadeModel).

## Getting started

- **[Run the model in your browser](https://mjpuma.github.io/open-aquacrop/).** Choose a crop, soil and weather scenario, then compare simulated growth and yield. No installation is needed.
- **[Run the Python model](#installation).** The engine uses Python 3.9 or later and requires no external Python packages.
- **[Read the model equations](docs/FORMULATION.md).** The mathematical formulation documents the equations, assumptions, references and differences from official AquaCrop.

The model includes illustrative presets for maize, wheat, rice and sorghum and three soil types. It can also accept daily weather data supplied by the user.

> [!IMPORTANT]
> **Research prototype.** This is an independent implementation of the published model described in FAO Irrigation and Drainage Paper No. 66 (Steduto et al., 2012) and related literature. It is not the official FAO AquaCrop software, is not derived from its source code, and is not endorsed by FAO. Several algorithms are simplified. Internal water-balance tests and Python/JavaScript comparisons are documented below, but numerical agreement with official AquaCrop has not yet been established. Presets are illustrative rather than calibrated; results should not be used for operational or policy decisions without independent validation.

## Model components

| Component | Implementation |
|---|---|
| Soil water | 10 equal compartments; USDA-SCS curve-number runoff with antecedent-moisture adjustment; exponential gravity drainage with $`\tau = 0.0866\,K_{sat}^{0.35}`$; deep percolation |
| Phenology | Thermal time (FAO-66 Method 3) with $`T_{base}`$ / $`T_{upper}`$; linear root deepening |
| Canopy | Exponential and logistic growth, stress-accelerated senescence (Steduto et al., 2009) |
| Stress | $`K_{s,exp}`$, $`K_{s,sto}`$, $`K_{s,sen}`$ (Hsiao et al., 2009 shape curves), cold transpiration stress, salinity ($`EC_e`$) osmotic stress, heat-induced pollination failure |
| ET partitioning | Micro-advection $`CC^*`$; transpiration with 40-30-20-10 root uptake; Stage 1 / Stage 2 soil evaporation with mulch ($`\alpha_m = 0.5`$) and wetted fraction |
| Growth and yield | $`ET_o`$- and CO₂-normalised water productivity $`WP^*`$ (CO₂ response after Vanuytrecht et al.); harvest index build-up; $`Y = B \cdot HI`$ |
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

## Connecting crop yield losses to food-system models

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

## Browser-based simulator

`index.html` is a single self-contained page (Tailwind CSS and Chart.js from CDNs)
running the same 10-layer physics in JavaScript. It offers regional crop presets,
soil, rainfall and temperature anomalies, a drought window with optional compound
heat, irrigation mode, mulch, CO₂ and initial soil water, and plots baseline versus
scenario canopy cover, root-zone water content, cumulative biomass and yield. The
current scenario can be copied or downloaded as an `fsc-shock-v1` JSON record.

Use the [online simulator](https://mjpuma.github.io/open-aquacrop/) or open `index.html` locally in a browser.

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
| Benchmark vs FAO AquaCrop v7.x `.OUT`: Tunis wheat | Planned |
| Benchmark vs FAO AquaCrop v7.x `.OUT`: Davis maize | Planned |
| Benchmark vs FAO AquaCrop v7.x `.OUT`: Hyderabad sorghum | Planned |
| Groundwater capillary rise, ponding/bunds, salt transport | Not implemented |

Until the benchmarks are complete, treat results as illustrative.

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
