"""
Benchmark cases run with the official open-source AquaCrop (KU Leuven / FAO).

Each case is defined once here and used twice:

* ``make_projects.py`` writes AquaCrop input files (crop, soil, climate, initial
  conditions, multi-run project) for it, which ``run_reference.sh`` runs with the
  official executable to produce daily reference output;
* ``benchmarks/fao_benchmark.py`` runs open-aquacrop on exactly the same inputs.

Crop parameters are the FAO default GDD crop parameters as transcribed in
AquaCrop-OSPy (``benchmarks/fao/reference/crops.json``). Soils are AquaCrop default
soil classes (plus the layered Tunis soil of the FAO Training Handbook). Every
season is re-initialised from the case's initial condition, so seasons are
independent. The simulation period of each run is the cropping period
(sowing to maturity, computed from GDD).
"""

from __future__ import annotations

import datetime as dt
from typing import Any, Dict, List, Optional, Tuple

#: Soils: horizons as (thickness m, theta_PWP, theta_FC, theta_SAT, Ksat mm/d); CN; REW mm.
SOILS: Dict[str, Dict[str, Any]] = {
    "SandyLoam": {"horizons": [(None, 0.10, 0.22, 0.41, 1200.0)], "cn": 46, "rew": 7},
    "Loam": {"horizons": [(None, 0.15, 0.31, 0.46, 500.0)], "cn": 61, "rew": 9},
    "TunisLocal": {"horizons": [(0.30, 0.24, 0.40, 0.50, 155.0), (None, 0.11, 0.33, 0.46, 500.0)],
                   "cn": 72, "rew": 11},
}


def profile_depth(z_root_max: float) -> float:
    """Soil profile depth used in both models: at least 1.2 m and at least Zmax."""
    return round(max(1.2, z_root_max), 2)


#: Initial conditions: ("layers", [(thickness m, theta), ...]) or ("rel", fraction of TAW).
CASES: List[Dict[str, Any]] = [
    {"id": "v7_tunis_wheat_sandyloam", "title": "Tunis winter wheat, sandy loam, wet top / dry subsoil start",
     "crop": "WheatGDD", "soil": "SandyLoam", "climate": "tunis_climate.txt", "sowing": (10, 15),
     "years": list(range(1979, 2002)), "ic": ("layers", [(0.3, 0.30), (0.6, 0.20), (None, 0.15)])},
    {"id": "v7_tunis_wheat_dry_start", "title": "Tunis winter wheat, sandy loam, start at 30 % of TAW",
     "crop": "WheatGDD", "soil": "SandyLoam", "climate": "tunis_climate.txt", "sowing": (10, 15),
     "years": list(range(1979, 2002)), "ic": ("rel", 0.30)},
    {"id": "v7_tunis_wheat_local_soil", "title": "Tunis winter wheat, layered local soil, wet top / dry subsoil start",
     "crop": "WheatGDD", "soil": "TunisLocal", "climate": "tunis_climate.txt", "sowing": (10, 15),
     "years": list(range(1979, 2002)), "ic": ("layers", [(0.3, 0.30), (0.6, 0.20), (None, 0.15)])},
    {"id": "v7_champion_maize", "title": "Champion (Nebraska) maize, loam, start at field capacity",
     "crop": "MaizeGDD", "soil": "Loam", "climate": "champion_climate.txt", "sowing": (5, 1),
     "years": list(range(1982, 2018)), "ic": ("rel", 1.0)},
    {"id": "v7_hyderabad_sorghum", "title": "Hyderabad kharif sorghum, loam, start at 50 % of TAW",
     "crop": "SorghumGDD", "soil": "Loam", "climate": "hyderabad_climate.txt", "sowing": (6, 15),
     "years": list(range(2000, 2010)), "ic": ("rel", 0.50)},
]


def read_climate(path: str) -> Dict[dt.date, Tuple[float, float, float, float]]:
    """Day Month Year Tmin Tmax Rain ETo text file -> {date: (tmin, tmax, rain, eto)}."""
    out = {}
    with open(path, encoding="latin-1") as f:
        next(f)
        for line in f:
            t = line.split()
            if len(t) < 7:
                continue
            out[dt.date(int(t[2]), int(t[1]), int(t[0]))] = (float(t[3]), float(t[4]), float(t[5]), float(t[6]))
    return out


def gdd_method3(tmin: float, tmax: float, tbase: float, tupp: float) -> float:
    """AquaCrop GDD method 3 (DegreesDay in the AquaCrop source): Tmax clamped to
    [Tbase, Tupper], Tmin capped at Tupper, mean floored at Tbase. Same as
    open_aquacrop.growing_degree_days."""
    tx = min(max(tmax, tbase), tupp)
    tn = min(tmin, tupp)
    return max(0.5 * (tx + tn), tbase) - tbase


def maturity_date(clim: Dict[dt.date, Tuple[float, float, float, float]], sowing: dt.date,
                  crop: Dict[str, Any]) -> Optional[dt.date]:
    """First day on which cumulative GDD from sowing (inclusive) reaches Maturity."""
    g = 0.0
    d = sowing
    while d in clim:
        g += gdd_method3(clim[d][0], clim[d][1], crop["Tbase"], crop["Tupp"])
        if g >= crop["Maturity"]:
            return d
        d += dt.timedelta(days=1)
    return None


def layer_profile(ic: Tuple[str, Any], soil_depth: float) -> List[Tuple[float, float]]:
    """Initial condition as explicit layers (thickness, theta) covering the profile."""
    kind, val = ic
    assert kind == "layers"
    out = []
    z = 0.0
    for thick, th in val:
        t = soil_depth - z if thick is None else min(thick, soil_depth - z)
        if t > 0:
            out.append((round(t, 4), th))
            z += t
    return out
