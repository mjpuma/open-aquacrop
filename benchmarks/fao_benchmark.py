#!/usr/bin/env python3
"""
Benchmark open-aquacrop against official FAO AquaCrop reference output.

Standard library only. Run from the repository root::

    python3 benchmarks/fao_benchmark.py            # print the summary tables
    python3 benchmarks/fao_benchmark.py --write    # also rewrite benchmarks/RESULTS.md
                                                   # and benchmarks/results/*.json

Reference data (vendored under ``benchmarks/fao/reference``; provenance and
licences in ``benchmarks/fao/reference/NOTICE.md``):

* **Seasonal**: AquaCrop 6.1 (Windows, FAO) ``*_windows.OUT`` season files for the
  FAO AquaCrop Training Handbook exercises 7.1, 7.2, 7.3 and 7.6 (winter wheat,
  Tunis, 1979-2002) and 9.1 (potato, Brussels, 1976-2005), as distributed with
  the AquaCrop-OSPy test data. Forcing: ``tunis_climate.txt`` and
  ``brussels_climate.txt`` (Tmin, Tmax, rain, ETo) from the same source.
* **Daily**: AquaCrop v7.3 (KU Leuven / FAO open-source Fortran) reference test
  case ``OttawaPRMday.OUT`` (seeded alfalfa, Ottawa 2014), first growth cycle up to
  the first cut.

The harness maps the FAO crop, soil, initial-condition and management inputs
onto :class:`open_aquacrop.OpenAquaCropEngine` *without calibration*: every
parameter is a one-to-one transcription of the FAO input. Inputs that the engine
cannot represent (layered soils, the separate yield-formation duration, ETo
adjustment of p, fertility response curves, ...) are listed per case in
``KNOWN_GAPS`` and in the report, rather than tuned away.

Metrics, for each variable with simulated values s_i and reference values o_i:
bias = mean(s - o), percent bias = 100 * sum(s - o) / sum(o),
RMSE = sqrt(mean((s - o)^2)), NSE = 1 - sum((s - o)^2) / sum((o - mean(o))^2),
and Pearson r.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import sys
from dataclasses import replace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REF = os.path.join(HERE, "fao", "reference")
sys.path.insert(0, ROOT)

from open_aquacrop import (  # noqa: E402
    CropParams,
    ManagementOptions,
    OpenAquaCropEngine,
    SoilParams,
)

N_COMP = 12  # minimum number of compartments (AquaCrop uses 12)


def n_comp(depth_m: float) -> int:
    """Uniform compartments of about 0.10 m, the thickness of AquaCrop's top compartments
    and of the top-soil layer used in the stress rule (Eq. 11b). Numerical resolution
    only: no parameter changes."""
    return max(N_COMP, int(round(depth_m / 0.10)))

# ---------------------------------------------------------------------------
# FAO crop parameters (transcribed from FAO AquaCrop default crop files; see
# fao/reference/crops.json for the full records and their source).
# ---------------------------------------------------------------------------


def load_fao_crops() -> Dict[str, Dict[str, Any]]:
    with open(os.path.join(REF, "crops.json"), encoding="utf-8") as f:
        return json.load(f)["crops"]


def fao_crop_to_params(d: Mapping[str, Any], name: str, region: str,
                       photosynthesis: str) -> CropParams:
    """One-to-one mapping of AquaCrop (GDD-mode) crop parameters onto CropParams.

    AquaCrop name          -> open-aquacrop field
    Tbase, Tupp            -> t_base, t_upper
    Emergence              -> gdd_emergence
    MaxRooting             -> gdd_max_root
    HIstart                -> gdd_flowering (start of yield formation)
    Flowering              -> gdd_flowering_duration
    Senescence, Maturity   -> gdd_senescence, gdd_maturity
    Zmin, Zmax             -> z_root_min, z_root_max
    PlantPop*SeedSize*1e-8 -> cc0
    CCx, CGC, CDC          -> ccx, cgc, cdc
    Kcb                    -> kc_tr_x
    WP, WPy/100, HI0       -> wp_star, wp_yield_factor, hi0
    fsink                  -> co2_sink_strength
    p_up1/p_lo1/fshape_w1  -> canopy-expansion stress
    p_up2/fshape_w2        -> stomatal stress
    p_up3/fshape_w3        -> senescence stress
    GDD_up                 -> gdd_cold_upper (cold transpiration stress)
    Tmax_up, Tmax_lo       -> t_heat_crit, t_heat_lethal (only if PolHeatStress)
    dHI_pre, a_HI, b_HI    -> hi_increase_pct, a_hi, b_hi (-9: no effect)
    dHI0                   -> dhi_max_pct
    """
    heat = bool(d.get("PolHeatStress", 0)) and d.get("Flowering", 0) > 0
    return CropParams(
        name=name, region=region, photosynthesis=photosynthesis,
        t_base=float(d["Tbase"]), t_upper=float(d["Tupp"]),
        gdd_emergence=float(d["Emergence"]), gdd_max_root=float(d["MaxRooting"]),
        gdd_flowering=float(d["HIstart"]),
        gdd_flowering_duration=float(d["Flowering"]) if d["Flowering"] > 0 else 1.0,
        gdd_senescence=float(d["Senescence"]), gdd_maturity=float(d["Maturity"]),
        z_root_min=float(d["Zmin"]), z_root_max=float(d["Zmax"]),
        cc0=float(d["PlantPop"]) * float(d["SeedSize"]) * 1e-8,
        ccx=float(d["CCx"]), cgc=float(d["CGC"]), cdc=float(d["CDC"]),
        kc_tr_x=float(d["Kcb"]), wp_star=float(d["WP"]), hi0=float(d["HI0"]),
        wp_yield_factor=float(d["WPy"]) / 100.0, co2_sink_strength=float(d["fsink"]),
        p_exp_upper=float(d["p_up1"]), p_exp_lower=float(d["p_lo1"]), f_shape_exp=float(d["fshape_w1"]),
        p_sto_upper=float(d["p_up2"]), f_shape_sto=float(d["fshape_w2"]),
        p_sen_upper=float(d["p_up3"]), f_shape_sen=float(d["fshape_w3"]),
        gdd_cold_upper=float(d["GDD_up"]) if d.get("TrColdStress", 1) else 0.0,
        t_heat_crit=float(d["Tmax_up"]) if heat else 99.0,
        t_heat_lethal=float(d["Tmax_lo"]) if heat else 100.0,
        ece_lower=99.0, ece_upper=100.0,  # no salinity in any benchmark case
        cc_evap_late_pct=float(d.get("CCEffectEvapLate", 50.0)),
        # AquaCrop links canopy expansion to flowering only for determinate grain crops
        sown=int(d.get("PlantMethod", 1)) == 1,
        root_shape=float(d.get("fshape_r", 1.5)),
        gdd_yield_formation=float(d["YldForm"]) if d.get("YldForm", 0) > 0 else None,
        tuber=int(d.get("CropType", 0)) == 2,
        sx_top_q=float(d.get("SxTopQ", 0.048)), sx_bot_q=float(d.get("SxBotQ", 0.012)),
        hi_increase_pct=max(0.0, float(d.get("dHI_pre", 0.0))),
        a_hi=float(d["a_HI"]) if round(float(d.get("a_HI", -9))) != -9 else None,
        b_hi=float(d["b_HI"]) if round(float(d.get("b_HI", -9))) != -9 else None,
        dhi_max_pct=float(d["dHI0"]) if d.get("dHI0", -9) >= 0 else 15.0,
        determinate=int(d.get("CropType", 0)) == 3 and int(d.get("Determinant", 0)) == 1,
    )


# ---------------------------------------------------------------------------
# FAO soils (AquaCrop default soil classes and the Training Handbook Tunis soil)
# ---------------------------------------------------------------------------

#: (thickness m, theta_PWP, theta_FC, theta_SAT, Ksat mm/d) per horizon, CN, REW.
FAO_SOILS: Dict[str, Dict[str, Any]] = {
    "SandyLoam": {"horizons": [(None, 0.10, 0.22, 0.41, 1200.0)], "cn": 46.0, "rew": 7.0},
    "Loam": {"horizons": [(None, 0.15, 0.31, 0.46, 500.0)], "cn": 61.0, "rew": 9.0},
    "TunisLocal": {"horizons": [(0.30, 0.24, 0.40, 0.50, 155.0), (None, 0.11, 0.33, 0.46, 500.0)],
                   "cn": 72.0, "rew": 11.0},
    "OttawaSandyLoam": {"horizons": [(None, 0.13, 0.29, 0.46, 1200.0)], "cn": 46.0, "rew": 7.0},
}


def fao_soil_to_params(key: str, z_max: float) -> Tuple[SoilParams, bool]:
    """Return a uniform SoilParams and whether it is an approximation of a layered soil.

    open-aquacrop has one set of hydraulic properties per profile. For a layered
    FAO soil the water contents are thickness-weighted over the profile and Ksat
    is the thickness-weighted harmonic mean (layers in series). This is flagged
    as an approximation in the report.
    """
    spec = FAO_SOILS[key]
    hz = spec["horizons"]
    if len(hz) == 1:
        _, pwp, fc, sat, ks = hz[0]
        return SoilParams(name=key, theta_sat=sat, theta_fc=fc, theta_pwp=pwp, ksat_mm_day=ks,
                          curve_number=spec["cn"], rew_mm=spec["rew"], z_max_m=z_max), False
    thick: List[float] = []
    z = 0.0
    for h in hz:
        t = h[0] if h[0] is not None else max(0.0, z_max - z)
        t = min(t, max(0.0, z_max - z))
        thick.append(t)
        z += t
    tot = sum(thick)
    wavg = lambda i: sum(t * h[i] for t, h in zip(thick, hz)) / tot  # noqa: E731
    ks = tot / sum(t / h[4] for t, h in zip(thick, hz) if t > 0)
    return SoilParams(name=key + " (uniform approx.)", theta_sat=wavg(3), theta_fc=wavg(2),
                      theta_pwp=wavg(1), ksat_mm_day=ks, curve_number=spec["cn"],
                      rew_mm=spec["rew"], z_max_m=z_max), True


def profile_depth(z_root_max: float) -> float:
    """AquaCrop: 12 compartments of 0.10 m, thickened when Zmax exceeds 1.2 m."""
    return max(1.2, z_root_max)


def depth_interpolated_theta(points: Sequence[Tuple[float, float]], soil: SoilParams,
                             n: int) -> List[float]:
    """Initial water content from (depth m, theta) points, interpolated linearly at
    compartment mid-points and held constant above the first / below the last point
    (AquaCrop 'Depth' initial-condition method)."""
    dz = soil.z_max_m / n
    pts = sorted(points)
    out = []
    for l in range(n):
        z = (l + 0.5) * dz
        if z <= pts[0][0]:
            th = pts[0][1]
        elif z >= pts[-1][0]:
            th = pts[-1][1]
        else:
            for (z0, t0), (z1, t1) in zip(pts, pts[1:]):
                if z0 <= z <= z1:
                    th = t0 + (t1 - t0) * (z - z0) / (z1 - z0)
                    break
        out.append(min(soil.theta_sat, max(0.5 * soil.theta_pwp, th)))
    return out


# ---------------------------------------------------------------------------
# Reference file readers
# ---------------------------------------------------------------------------

WIN_COLS = ("RunNr Day1 Month1 Year1 Rain ETo GD CO2 Irri Infilt Runoff Drain Upflow E E/Ex Tr TrW "
            "Tr/Trx SaltIn SaltOut SaltUp SaltProf Cycle SaltStr FertStr WeedStr TempStr ExpStr "
            "StoStr BioMass Brelative HI Yield WPet DayN MonthN YearN").split()


def read_windows_season_out(path: str) -> List[Dict[str, float]]:
    """Parse an AquaCrop (Windows) season ``.OUT`` file into one dict per run."""
    rows = []
    with open(path, encoding="latin-1") as f:
        for line in f:
            tok = line.split()
            if len(tok) != len(WIN_COLS) or not tok[0].isdigit():
                continue
            rows.append({k: float(v) for k, v in zip(WIN_COLS, tok)})
    return rows


def read_climate_txt(path: str) -> Dict[dt.date, Dict[str, float]]:
    """Day Month Year Tmin Tmax Prcp Et0, tab/space separated, one header line."""
    out = {}
    with open(path, encoding="latin-1") as f:
        next(f)
        for line in f:
            tok = line.split()
            if len(tok) < 7:
                continue
            d = dt.date(int(tok[2]), int(tok[1]), int(tok[0]))
            out[d] = {"tmin": float(tok[3]), "tmax": float(tok[4]),
                      "precip": float(tok[5]), "eto": float(tok[6])}
    return out


def weather_slice(clim: Mapping[dt.date, Mapping[str, float]], start: dt.date,
                  n_days: int) -> List[Dict[str, Any]]:
    days = []
    for i in range(n_days):
        d = start + dt.timedelta(days=i)
        if d not in clim:
            break
        w = dict(clim[d])
        w["day"] = i
        w["doy"] = d.timetuple().tm_yday
        days.append(w)
    return days


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------


def metrics(sim: Sequence[float], obs: Sequence[float]) -> Dict[str, Optional[float]]:
    pairs = [(s, o) for s, o in zip(sim, obs)
             if s is not None and o is not None and math.isfinite(s) and math.isfinite(o)]
    n = len(pairs)
    if n == 0:
        return {"n": 0, "mean_ref": None, "mean_sim": None, "bias": None, "pbias_pct": None,
                "rmse": None, "nse": None, "r": None}
    s = [p[0] for p in pairs]
    o = [p[1] for p in pairs]
    ms, mo = sum(s) / n, sum(o) / n
    sse = sum((a - b) ** 2 for a, b in pairs)
    sso = sum((b - mo) ** 2 for b in o)
    sss = sum((a - ms) ** 2 for a in s)
    cov = sum((a - ms) * (b - mo) for a, b in pairs)
    return {
        "n": n, "mean_ref": mo, "mean_sim": ms, "bias": ms - mo,
        "pbias_pct": 100.0 * (sum(s) - sum(o)) / sum(o) if sum(o) != 0 else None,
        "rmse": math.sqrt(sse / n),
        "nse": 1.0 - sse / sso if sso > 0 else None,
        "r": cov / math.sqrt(sss * sso) if sss > 0 and sso > 0 else None,
    }


# ---------------------------------------------------------------------------
# Seasonal cases (AquaCrop 6.1 Windows, FAO Training Handbook)
# ---------------------------------------------------------------------------

#: Structural differences that affect each case. Kept with the cases so the report
#: states them next to the numbers.
COMMON_GAPS = [
    "Pollination failure responds to heat only (linear); AquaCrop also counts water and "
    "cold stress (Tmin_up/Tmin_lo, p_pol) during flowering.",
    "Infiltration is limited at the surface by Ksat in a single cascade; AquaCrop infiltrates compartment by compartment.",
    "No aeration (waterlogging) stress.",
    "Layered soils are replaced by one thickness-weighted uniform soil (harmonic-mean Ksat).",
    "Soil fertility stress scales WP only; AquaCrop also reduces CGC and CCx and adds a "
    "canopy decline.",
]

SEASONAL_VARS = [
    # (key, label, units)
    ("Yield", "Dry yield", "t/ha"),
    ("BioMass", "Biomass", "t/ha"),
    ("HI", "Harvest index", "%"),
    ("Tr", "Transpiration", "mm"),
    ("E", "Soil evaporation", "mm"),
    ("Drain", "Deep percolation", "mm"),
    ("Runoff", "Runoff", "mm"),
    ("Irri", "Irrigation", "mm"),
    ("Cycle", "Season length", "days"),
]


def _wheat(fao: Mapping[str, Any], **overrides: Any) -> CropParams:
    d = dict(fao["WheatGDD"])
    d.update(overrides)
    return fao_crop_to_params(d, "wheat_fao", "Tunis (FAO Training Handbook ch. 7)", "C3")


def seasonal_cases(fao: Mapping[str, Any]) -> List[Dict[str, Any]]:
    tunis_ic = [(0.3, 0.30), (0.9, 0.15)]  # 'wet top, dry bottom' profile of Ex. 7.1
    local_wheat = dict(Emergence=289, MaxRooting=1322, Senescence=2835, Maturity=3390,
                       HIstart=2252, Flowering=264, YldForm=1073, PlantPop=3_500_000,
                       CCx=0.9, CDC=0.003888, CGC=0.002734)
    potato = dict(fao["PotatoLocalGDD"])
    return [
        {"id": "tunis_7_1_local_soil", "title": "Ex. 7.1 Tunis wheat, local (layered) soil",
         "ref": "tunis_test_1_windows.OUT", "climate": "tunis_climate.txt",
         "crop": _wheat(fao), "yld_form": fao["WheatGDD"]["YldForm"], "soil": "TunisLocal",
         "ic": ("depth", tunis_ic), "irrigation": None, "continuous": False,
         "gaps": ["Layered Tunis soil (0.3 m clay-loam over sandy loam) is replaced by a "
                  "thickness-weighted uniform soil; open-aquacrop has one soil layer."]},
        {"id": "tunis_7_1_sandy_loam", "title": "Ex. 7.1 Tunis wheat, sandy loam",
         "ref": "tunis_test_1_SandyLoam_windows.OUT", "climate": "tunis_climate.txt",
         "crop": _wheat(fao), "yld_form": fao["WheatGDD"]["YldForm"], "soil": "SandyLoam",
         "ic": ("depth", tunis_ic), "irrigation": None, "continuous": False, "gaps": []},
        {"id": "tunis_7_2_local_variety", "title": "Ex. 7.2 Tunis wheat, long-cycle local variety, sandy loam",
         "ref": "tunis_test_2_long_windows.OUT", "climate": "tunis_climate.txt",
         "crop": _wheat(fao, **local_wheat), "yld_form": 1073, "soil": "SandyLoam",
         "ic": ("depth", tunis_ic), "irrigation": None, "continuous": False, "gaps": []},
        {"id": "tunis_7_3_30pct_taw", "title": "Ex. 7.3 Tunis wheat, sandy loam, initial soil water 30 % TAW",
         "ref": "tunis_test_3_30taw_windows.OUT", "climate": "tunis_climate.txt",
         "crop": _wheat(fao), "yld_form": fao["WheatGDD"]["YldForm"], "soil": "SandyLoam",
         "ic": ("rel", 0.30), "irrigation": None, "continuous": False, "gaps": []},
        {"id": "tunis_7_6_net_irrigation", "title": "Ex. 7.6 Tunis wheat sown 1 Dec, net irrigation requirement, sandy loam",
         "ref": "tunis_test_6_windows.OUT", "climate": "tunis_climate.txt",
         "crop": _wheat(fao), "yld_form": fao["WheatGDD"]["YldForm"], "soil": "SandyLoam",
         "ic": ("rel", 0.0), "irrigation": ("net_requirement", 1.0 - 0.7826), "continuous": True,
         "sowing": (12, 1),
         "gaps": ["Simulation is continuous: fallow periods between harvest and sowing are "
                  "run as bare soil and soil water is carried over, as in the AquaCrop run.",
                  "Net irrigation: AquaCrop adds just enough water each day to hold the root "
                  "zone at the threshold (78.26 % TAW, the value AquaCrop-OSPy uses to mirror "
                  "this exercise); open-aquacrop refills the root zone to field capacity "
                  "whenever depletion exceeds the threshold."]},
        {"id": "brussels_9_1_potato", "title": "Ex. 9.1 Brussels potato, loam",
         "ref": "potato_windows.OUT", "climate": "brussels_climate.txt",
         "crop": fao_crop_to_params(potato, "potato_fao", "Brussels (FAO Training Handbook ch. 9)", "C3"),
         "yld_form": potato["YldForm"], "soil": "Loam", "ic": ("rel", 1.0), "irrigation": None,
         "continuous": False,
         "gaps": ["The reference potato run used a calendar-day crop file (every season is "
                  "exactly 125 days); the benchmark uses the GDD version of the same local "
                  "potato (AquaCrop-OSPy 'PotatoLocalGDD'), so season length is not "
                  "comparable and phenology timing differs year to year.",
                  "Root and tuber crops: HI build-up for tubers is not distinguished from grain."]},
    ]


def _engine(case: Mapping[str, Any], soil: SoilParams, co2: float,
            init: Optional[List[float]] = None, crop: Optional[CropParams] = None,
            irrigate: bool = True) -> OpenAquaCropEngine:
    irr = case.get("irrigation")
    mgmt = ManagementOptions(irrigation=irr[0], net_irrigation_threshold=irr[1]) if irr and irrigate \
        else ManagementOptions()
    kw: Dict[str, Any] = {}
    ic = case["ic"]
    if init is not None:
        kw["initial_theta"] = init
    elif ic[0] == "depth":
        kw["initial_theta"] = depth_interpolated_theta(ic[1], soil, n_comp(soil.z_max_m))
    else:
        kw["initial_rel_wc"] = ic[1]
    return OpenAquaCropEngine(crop or case["crop"], soil, management=mgmt, co2_ppm=co2,
                              n_compartments=n_comp(soil.z_max_m), **kw)


def _sum_daily(daily: Sequence[Mapping[str, Any]], last: int) -> Dict[str, float]:
    keys = ("precip", "irrigation", "runoff", "deep_percolation", "evaporation", "transpiration",
            "infiltration", "eto")
    return {k: sum(r[k] for r in daily[: last + 1]) for k in keys}


def run_seasonal_case(case: Mapping[str, Any]) -> Dict[str, Any]:
    ref_rows = read_windows_season_out(os.path.join(REF, case["ref"]))
    clim = read_climate_txt(os.path.join(REF, case["climate"]))
    crop: CropParams = case["crop"]
    soil, approx = fao_soil_to_params(case["soil"], profile_depth(crop.z_root_max))
    fallow_crop = replace(crop, name="fallow", gdd_emergence=1e12, gdd_max_root=2e12,
                          gdd_flowering=3e12, gdd_senescence=4e12, gdd_maturity=5e12)
    seasons = []
    max_err = 0.0
    carry: Optional[List[float]] = None
    for row in ref_rows:
        day1 = dt.date(int(row["Year1"]), int(row["Month1"]), int(row["Day1"]))
        dayn = dt.date(int(row["YearN"]), int(row["MonthN"]), int(row["DayN"]))
        co2 = row["CO2"]
        fallow_tot = {k: 0.0 for k in ("precip", "irrigation", "runoff", "deep_percolation",
                                       "evaporation", "transpiration", "infiltration", "eto")}
        if case["continuous"]:
            m, d = case["sowing"]
            sowing = dt.date(day1.year, m, d)
            if sowing < day1:
                sowing = dt.date(day1.year + 1, m, d)
            init = carry
            if init is None:
                init = [soil.theta_pwp + case["ic"][1] * (soil.theta_fc - soil.theta_pwp)] * n_comp(soil.z_max_m)
            n_fallow = (sowing - day1).days
            if n_fallow > 0:
                fres = _engine(case, soil, co2, init=init, crop=fallow_crop, irrigate=False).simulate(
                    weather_slice(clim, day1, n_fallow), record_theta=True)
                max_err = max(max_err, fres.summary["max_abs_balance_error_mm"])
                fallow_tot = _sum_daily(fres.daily, len(fres.daily) - 1)
                init = fres.daily[-1]["theta"]
            eng = _engine(case, soil, co2, init=init)
            start = sowing
        else:
            eng = _engine(case, soil, co2)
            start = day1
        res = eng.simulate(weather_slice(clim, start, 400), record_theta=True)
        max_err = max(max_err, res.summary["max_abs_balance_error_mm"])
        mat = res.summary["maturity_day"]
        last = mat if mat is not None else len(res.daily) - 1
        if case["continuous"]:
            carry = res.daily[last]["theta"]
        tot = _sum_daily(res.daily, last)
        tot = {k: tot[k] + fallow_tot[k] for k in tot}
        sim_end = start + dt.timedelta(days=last)
        sim = {
            "Yield": res.daily[last]["yield_t_ha"], "BioMass": res.daily[last]["biomass_t_ha"],
            "HI": 100.0 * res.daily[last]["hi"], "Tr": tot["transpiration"], "E": tot["evaporation"],
            "Drain": tot["deep_percolation"], "Runoff": tot["runoff"], "Irri": tot["irrigation"],
            "Infilt": tot["infiltration"], "Rain": tot["precip"], "ETo": tot["eto"],
            "Cycle": (sim_end - start).days + 1, "matured": mat is not None,
        }
        ref_cycle = (dayn - (start if case["continuous"] else day1)).days + 1
        ref = {k: row[k] for k in ("Yield", "BioMass", "HI", "Tr", "E", "Drain", "Runoff", "Irri",
                                   "Infilt", "Rain", "ETo")}
        ref["Cycle"] = ref_cycle
        seasons.append({"run": int(row["RunNr"]), "start": day1.isoformat(),
                        "sowing": start.isoformat(), "ref_end": dayn.isoformat(),
                        "sim_end": sim_end.isoformat(), "co2_ppm": co2, "ref": ref, "sim": sim})
    stats = {k: metrics([s["sim"][k] for s in seasons], [s["ref"][k] for s in seasons])
             for k, _, _ in SEASONAL_VARS}
    # Forcing sanity check: rain and ETo over the same window must agree.
    forcing = {k: metrics([s["sim"][k] for s in seasons], [s["ref"][k] for s in seasons])
               for k in ("Rain", "ETo")}
    gaps = list(case["gaps"])
    if approx:
        gaps.append(f"Uniform soil used: theta_PWP={soil.theta_pwp:.3f}, theta_FC={soil.theta_fc:.3f}, "
                    f"theta_SAT={soil.theta_sat:.3f}, Ksat={soil.ksat_mm_day:.0f} mm/d.")
    return {"id": case["id"], "title": case["title"], "reference": case["ref"],
            "reference_model": "FAO AquaCrop 6.1 (Windows)", "kind": "seasonal",
            "n_seasons": len(seasons), "soil": soil.name, "profile_depth_m": soil.z_max_m,
            "max_abs_balance_error_mm": max_err, "metrics": stats, "forcing_check": forcing,
            "case_gaps": gaps, "seasons": seasons}


# ---------------------------------------------------------------------------
# Daily case: AquaCrop v7.3 Ottawa test case (first growth cycle, to the first cut)
# ---------------------------------------------------------------------------

OTTAWA_DAY_IDX = {"Day": 0, "Month": 1, "Year": 2, "DAP": 3, "WC": 5, "Rain": 6, "Irri": 7,
                  "Infilt": 9, "RO": 10, "Drain": 11, "E": 15, "Tr": 18, "GD": 23, "Z": 24,
                  "CC": 30, "Biomass": 39}
#: Compartment boundaries (m) of the Ottawa run, from the WC01..WC12 mid-points.
OTTAWA_BOUNDS = [0.0, 0.10, 0.25, 0.40, 0.60, 0.80, 1.05, 1.30, 1.60, 1.90, 2.25, 2.60, 3.00]


def read_ottawa_day(path: str) -> List[Dict[str, Any]]:
    rows = []
    with open(path, encoding="latin-1") as f:
        run = 0
        for line in f:
            if line.strip().startswith("Run:"):
                run = int(line.split()[1])
                continue
            tok = line.split()
            if run != 1 or len(tok) < 90 or not tok[0].isdigit():
                continue
            r = {k: float(tok[i]) for k, i in OTTAWA_DAY_IDX.items()}
            r["WCcomp"] = [float(x) for x in tok[-30:-18]]
            r["Rain_f"], r["ETo"], r["Tmin"], r["Tavg"], r["Tmax"], r["CO2"] = (float(x) for x in tok[-6:])
            rows.append(r)
    return rows


def ottawa_crop_from_cro(path: str) -> Tuple[Dict[str, Any], CropParams]:
    """Read the GDD parameters of the AquaCrop v7.3 crop file AlfOttawaGDD.CRO."""
    vals: Dict[str, float] = {}
    with open(path, encoding="latin-1") as f:
        lines = f.readlines()
    for line in lines[2:]:
        if ":" not in line:
            continue
        v, desc = line.split(":", 1)
        try:
            vals[desc.strip()] = float(v.split()[0])
        except (ValueError, IndexError):
            continue

    def g(prefix: str) -> float:
        hits = [v for k, v in vals.items() if k.startswith(prefix)]
        if not hits:
            raise KeyError(prefix)
        return hits[0]

    d = {
        "Tbase": g("Base temperature"), "Tupp": g("Upper temperature"),
        "Emergence": g("GDDays: from sowing to emergence"),
        "MaxRooting": g("GDDays: from sowing to maximum rooting depth"),
        "Senescence": g("GDDays: from sowing to start senescence"),
        "Maturity": g("GDDays: from sowing to maturity"),
        "HIstart": g("GDDays: from sowing to flowering"),
        "Flowering": g("Length of the flowering stage (growing degree days)"),
        "YldForm": g("GDDays: building-up of Harvest Index"),
        "Zmin": g("Minimum effective rooting depth (m)"), "Zmax": g("Maximum effective rooting depth"),
        "PlantPop": g("Number of plants per hectare"),
        "SeedSize": g("Soil surface covered by an individual seedling"),
        "CCx": g("Maximum canopy cover (CCx)"), "CGC": g("CGC for GGDays"), "CDC": g("CDC for GGDays"),
        "Kcb": g("Crop coefficient when canopy is complete"),
        "WP": g("Water Productivity normalized for ETo and CO2 (WP*)"),
        "WPy": g("Water Productivity normalized for ETo and CO2 during yield formation"),
        "HI0": g("Reference Harvest Index") / 100.0, "fsink": g("Sink strength") / 100.0,
        "p_up1": g("Soil water depletion factor for canopy expansion (p-exp) - Upper"),
        "p_lo1": g("Soil water depletion factor for canopy expansion (p-exp) - Lower"),
        "fshape_w1": g("Shape factor for water stress coefficient for canopy expansion"),
        "p_up2": g("Soil water depletion fraction for stomatal control"),
        "fshape_w2": g("Shape factor for water stress coefficient for stomatal control"),
        "p_up3": g("Soil water depletion factor for canopy senescence"),
        "fshape_w3": g("Shape factor for water stress coefficient for canopy senescence"),
        "GDD_up": g("Minimum growing degrees required for full crop transpiration"),
        "Tmax_up": g("Maximum air temperature above which pollination starts to fail"),
        "Tmax_lo": 45.0, "PolHeatStress": 0, "TrColdStress": 1,
        "fshape_r": g("Shape factor describing root zone expansion") / 10.0,
        "SxTopQ": g("Maximum root water extraction (m3water/m3soil.day) in top quarter of root zone"),
        "SxBotQ": g("Maximum root water extraction (m3water/m3soil.day) in bottom quarter of root zone"),
        "CCEffectEvapLate": g("Effect of canopy cover in reducing soil evaporation in late season"),
    }
    crop = fao_crop_to_params(d, "alfalfa_ottawa", "Ottawa (AquaCrop v7.3 test case)", "C3")
    return d, crop


def run_ottawa_daily() -> Dict[str, Any]:
    base = os.path.join(REF, "ottawa_v7")
    ref = read_ottawa_day(os.path.join(base, "OttawaPRMday.OUT"))
    # First growth cycle: up to the day before the first cut (CC drops sharply).
    end = len(ref)
    for i in range(1, len(ref)):
        if ref[i]["CC"] < 0.7 * ref[i - 1]["CC"]:
            end = i
            break
    ref = ref[:end]
    _, crop = ottawa_crop_from_cro(os.path.join(base, "AlfOttawaGDD.CRO"))
    soil, _ = fao_soil_to_params("OttawaSandyLoam", 3.0)
    weather = [{"day": i, "doy": dt.date(int(r["Year"]), int(r["Month"]), int(r["Day"])).timetuple().tm_yday,
                "tmin": r["Tmin"], "tmax": r["Tmax"], "precip": r["Rain"], "eto": r["ETo"]}
               for i, r in enumerate(ref)]
    co2 = sum(r["CO2"] for r in ref) / len(ref)
    eng = OpenAquaCropEngine(crop, soil, ManagementOptions(fertility_stress=0.5), co2_ppm=co2,
                             initial_rel_wc=1.0, n_compartments=n_comp(soil.z_max_m))
    res = eng.simulate(weather, record_theta=True)
    sim = res.daily
    # Root-zone-independent comparison: water stored in the top 1.0 m and in the whole 3 m.
    def store_ref(r: Mapping[str, Any], zb: float) -> float:
        tot = 0.0
        for l, wc in enumerate(r["WCcomp"]):
            a, b = OTTAWA_BOUNDS[l], OTTAWA_BOUNDS[l + 1]
            tot += max(0.0, min(b, zb) - a) * wc * 10.0  # vol% * m * 10 = mm
        return tot

    def store_sim(d: Mapping[str, Any], zb: float) -> float:
        dz = soil.z_max_m / n_comp(soil.z_max_m)
        return sum(max(0.0, min((l + 1) * dz, zb) - l * dz) * th * 1000.0 for l, th in enumerate(d["theta"]))

    series = {
        "CC": ([100.0 * d["cc"] for d in sim], [r["CC"] for r in ref], "%"),
        "SoilWater_0_1m": ([store_sim(d, 1.0) for d in sim], [store_ref(r, 1.0) for r in ref], "mm"),
        "SoilWater_0_3m": ([d["storage_mm"] for d in sim], [r["WC"] for r in ref], "mm"),
        "Biomass": ([d["biomass_t_ha"] for d in sim], [r["Biomass"] for r in ref], "t/ha"),
        "E": ([d["evaporation"] for d in sim], [r["E"] for r in ref], "mm/d"),
        "Tr": ([d["transpiration"] for d in sim], [r["Tr"] for r in ref], "mm/d"),
        "RootDepth": ([d["root_depth"] for d in sim], [r["Z"] for r in ref], "m"),
        "GDD_day": ([d["gdd_day"] for d in sim], [r["GD"] for r in ref], "degC d"),
    }
    stats = {k: dict(metrics(s, o), units=u) for k, (s, o, u) in series.items()}
    cum = {
        "E_mm": (sum(d["evaporation"] for d in sim), sum(r["E"] for r in ref)),
        "Tr_mm": (sum(d["transpiration"] for d in sim), sum(r["Tr"] for r in ref)),
        "Drain_mm": (sum(d["deep_percolation"] for d in sim), sum(r["Drain"] for r in ref)),
        "Runoff_mm": (sum(d["runoff"] for d in sim), sum(r["RO"] for r in ref)),
    }
    days = [{"date": f"{int(r['Year'])}-{int(r['Month']):02d}-{int(r['Day']):02d}", "dap": int(r["DAP"]),
             **{k + "_ref": v[1][i] for k, v in series.items()},
             **{k + "_sim": v[0][i] for k, v in series.items()}} for i, r in enumerate(ref)]
    return {"id": "ottawa_v73_daily", "title": "AquaCrop v7.3 test case: seeded alfalfa, Ottawa 2014, "
            "daily, sowing to first cut", "reference": "ottawa_v7/OttawaPRMday.OUT",
            "reference_model": "FAO/KU Leuven AquaCrop v7.3 (open-source Fortran)", "kind": "daily",
            "n_days": len(ref), "max_abs_balance_error_mm": res.summary["max_abs_balance_error_mm"],
            "metrics": stats, "cumulative_sim_ref": cum,
            "case_gaps": [
                "Alfalfa is a perennial forage crop; this case uses only the seeding-year growth "
                "cycle before the first cut, which open-aquacrop can represent as an annual canopy.",
                "AquaCrop applies a calibrated soil-fertility response (50 % stress reduces CGC, "
                "CCx and WP and speeds canopy decline); open-aquacrop only scales WP* by "
                "(1 - fertility_stress), so canopy cover is expected to be overestimated.",
                "AquaCrop uses non-uniform compartments (0.10 m at the surface to 0.40 m at depth); "
                "soil water is compared as storage over 0-1 m and 0-3 m.",
                "Perennial features (assimilate transfer to roots, regrowth after cutting) are not "
                "implemented.",
            ], "days": days}


# ---------------------------------------------------------------------------
# Daily cases: official AquaCrop v7 runs of benchmarks/aquacrop_v7/cases.py
# ---------------------------------------------------------------------------

V7_DIR = os.path.join(REF, "aquacrop_v7")
sys.path.insert(0, os.path.join(HERE, "aquacrop_v7"))
import cases as V7  # noqa: E402

DAILY_VARS = [
    # (key, label, units, sim extractor, ref extractor)
    ("CC", "Canopy cover", "%"),
    ("Biomass", "Biomass", "t/ha"),
    ("SW_profile", "Soil water, whole profile", "mm"),
    ("SW_top30", "Soil water, 0-0.3 m", "mm"),
    ("E", "Soil evaporation", "mm/d"),
    ("Tr", "Transpiration", "mm/d"),
    ("Z", "Root depth", "m"),
]
V7_SEASONAL = [("Yield", "Dry yield", "t/ha"), ("BioMass", "Biomass", "t/ha"), ("HI", "Harvest index", "%"),
               ("Tr", "Transpiration", "mm"), ("E", "Soil evaporation", "mm"), ("Drain", "Deep percolation", "mm"),
               ("Runoff", "Runoff", "mm"), ("Cycle", "Season length", "days")]


def read_v7_day(path: str) -> Tuple[List[float], Dict[int, List[Dict[str, float]]]]:
    import csv
    import gzip
    with gzip.open(path, "rt") as f:
        first = f.readline()
        mids = [float(x) for x in first.split(":")[-1].split()]
        runs: Dict[int, List[Dict[str, float]]] = {}
        for r in csv.DictReader(f):
            rec = {k: float(v) for k, v in r.items() if v not in ("", None)}
            runs.setdefault(int(rec["Run"]), []).append(rec)
    return mids, runs


def _bounds_from_mids(mids: Sequence[float]) -> List[float]:
    b = [0.0]
    for m in mids:
        b.append(round(2.0 * m - b[-1], 4))
    return b


def _layer_overlap_theta(layers: Sequence[Tuple[float, float]], soil: SoilParams, n: int) -> List[float]:
    """Thickness-weighted water content of uniform engine compartments from layers."""
    dz = soil.z_max_m / n
    edges = []
    z = 0.0
    for t, th in layers:
        edges.append((z, z + t, th))
        z += t
    out = []
    for l in range(n):
        a, b = l * dz, (l + 1) * dz
        acc = sum(max(0.0, min(b, e1) - max(a, e0)) * th for e0, e1, th in edges)
        out.append(min(soil.theta_sat, max(0.5 * soil.theta_pwp, acc / dz)))
    return out


def run_v7_case(case: Mapping[str, Any], fao: Mapping[str, Any]) -> Dict[str, Any]:
    p = fao[case["crop"]]
    crop = fao_crop_to_params(p, case["crop"], case["title"], "C4" if "Maize" in case["crop"] or
                              "Sorghum" in case["crop"] else "C3")
    depth = V7.profile_depth(p["Zmax"])
    soil, approx = fao_soil_to_params(case["soil"], depth)
    mids, runs = read_v7_day(os.path.join(V7_DIR, case["id"] + "_day.csv.gz"))
    bounds = _bounds_from_mids(mids)
    clim = read_climate_txt(os.path.join(REF, case["climate"]))
    NC = n_comp(soil.z_max_m)
    dz = soil.z_max_m / NC

    def top_ref(r: Mapping[str, float], zb: float) -> float:
        return sum(max(0.0, min(bounds[i + 1], zb) - bounds[i]) * r[f"WC{i + 1:02d}"] * 10.0
                   for i in range(len(mids)))

    def top_sim(theta: Sequence[float], zb: float) -> float:
        return sum(max(0.0, min((l + 1) * dz, zb) - l * dz) * th * 1000.0 for l, th in enumerate(theta))

    pooled: Dict[str, Tuple[List[float], List[float]]] = {k: ([], []) for k, _, _ in DAILY_VARS}
    seasons = []
    max_err = 0.0
    for run, rows in sorted(runs.items()):
        sow = dt.date(int(rows[0]["Year"]), int(rows[0]["Month"]), int(rows[0]["Day"]))
        co2 = sum(r["CO2"] for r in rows) / len(rows)
        kw: Dict[str, Any] = {}
        if case["ic"][0] == "layers":
            kw["initial_theta"] = _layer_overlap_theta(V7.layer_profile(case["ic"], depth), soil, NC)
        else:
            kw["initial_rel_wc"] = case["ic"][1]
        eng = OpenAquaCropEngine(crop, soil, ManagementOptions(), co2_ppm=co2, n_compartments=NC, **kw)
        res = eng.simulate(weather_slice(clim, sow, len(rows)), record_theta=True)
        max_err = max(max_err, res.summary["max_abs_balance_error_mm"])
        sim = res.daily
        for d, r in zip(sim, rows):
            vals = {
                "CC": (100.0 * d["cc"], r["CC"]), "Biomass": (d["biomass_t_ha"], r["Biomass"]),
                "SW_profile": (d["storage_mm"], r["WC_profile"]),
                "SW_top30": (top_sim(d["theta"], 0.3), top_ref(r, 0.3)),
                "E": (d["evaporation"], r["E"]), "Tr": (d["transpiration"], r["Tr"]),
                "Z": (d["root_depth"], r["Z"]),
            }
            for k, (a, b) in vals.items():
                pooled[k][0].append(a)
                pooled[k][1].append(b)
        mat = res.summary["maturity_day"]
        last = sim[-1]
        ref_last = rows[-1]
        seasons.append({
            "run": run, "sowing": sow.isoformat(), "co2_ppm": co2,
            "ref": {"Yield": ref_last["Y(dry)"], "BioMass": ref_last["Biomass"],
                    "HI": max(0.0, ref_last["HI"]), "Tr": sum(r["Tr"] for r in rows),
                    "E": sum(r["E"] for r in rows), "Drain": sum(r["Drain"] for r in rows),
                    "Runoff": sum(r["RO"] for r in rows), "Cycle": len(rows)},
            "sim": {"Yield": last["yield_t_ha"], "BioMass": last["biomass_t_ha"], "HI": 100.0 * last["hi"],
                    "Tr": sum(d["transpiration"] for d in sim), "E": sum(d["evaporation"] for d in sim),
                    "Drain": sum(d["deep_percolation"] for d in sim), "Runoff": sum(d["runoff"] for d in sim),
                    "Cycle": (mat + 1) if mat is not None else None},
            "daily": [{"dap": int(r["DAP"]), "cc_ref": r["CC"], "cc_sim": 100.0 * d["cc"],
                       "biomass_ref": r["Biomass"], "biomass_sim": d["biomass_t_ha"],
                       "sw_ref": r["WC_profile"], "sw_sim": d["storage_mm"]} for d, r in zip(sim, rows)],
        })
    daily_stats = {k: dict(metrics(*pooled[k]), units=u, label=lab) for k, lab, u in DAILY_VARS}
    season_stats = {k: metrics([s["sim"][k] for s in seasons], [s["ref"][k] for s in seasons])
                    for k, _, _ in V7_SEASONAL}
    gaps = []
    if approx:
        gaps.append(f"Layered soil replaced by a uniform soil (theta_PWP={soil.theta_pwp:.3f}, "
                    f"theta_FC={soil.theta_fc:.3f}, theta_SAT={soil.theta_sat:.3f}, Ksat={soil.ksat_mm_day:.0f} mm/d); "
                    "AquaCrop simulates both horizons.")
    return {"id": case["id"], "title": case["title"], "kind": "v7_daily",
            "reference": f"aquacrop_v7/{case['id']}_day.csv.gz",
            "reference_model": "AquaCrop v7 open-source build (KU Leuven / FAO), run by benchmarks/aquacrop_v7",
            "n_seasons": len(seasons), "n_days": len(pooled["CC"][0]), "soil": soil.name,
            "profile_depth_m": soil.z_max_m, "max_abs_balance_error_mm": max_err,
            "daily_metrics": daily_stats, "metrics": season_stats, "case_gaps": gaps, "seasons": seasons}


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------


def _f(x: Optional[float], nd: int = 2) -> str:
    return "n/a" if x is None else f"{x:.{nd}f}"


def run_all() -> Dict[str, Any]:
    fao = load_fao_crops()
    cases = [run_seasonal_case(c) for c in seasonal_cases(fao)]
    cases.append(run_ottawa_daily())
    cases += [run_v7_case(c, fao) for c in V7.CASES]
    import open_aquacrop
    return {"schema": "oac-fao-benchmark-v1", "engine_version": open_aquacrop.__version__,
            "common_gaps": COMMON_GAPS, "cases": cases}


def render_markdown(out: Mapping[str, Any]) -> str:
    L: List[str] = []
    L.append("# Benchmark against FAO AquaCrop reference output\n")
    L.append("Generated by `python3 benchmarks/fao_benchmark.py --write` "
             f"(open-aquacrop {out['engine_version']}). Every crop, soil and management input is "
             "transcribed from the FAO input files; nothing is calibrated. See "
             "[`fao/reference/NOTICE.md`](fao/reference/NOTICE.md) for the sources.\n")
    L.append("Metrics: bias = mean(sim - ref); PBIAS = 100 sum(sim - ref)/sum(ref); "
             "RMSE; NSE = 1 - SSE/SS_ref (1 is perfect, below 0 is worse than the reference mean); "
             "r = Pearson correlation.\n")
    L.append("## Seasonal benchmarks (FAO AquaCrop 6.1, Training Handbook exercises)\n")
    L.append("| Case | Seasons | Yield ref / sim (t/ha) | Yield PBIAS | Yield RMSE | Yield NSE | Yield r | "
             "Biomass PBIAS | Tr PBIAS | E PBIAS | Drain PBIAS |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for c in out["cases"]:
        if c["kind"] != "seasonal":
            continue
        m = c["metrics"]
        y = m["Yield"]
        L.append(f"| {c['title']} | {c['n_seasons']} | {_f(y['mean_ref'])} / {_f(y['mean_sim'])} | "
                 f"{_f(y['pbias_pct'], 0)} % | {_f(y['rmse'])} | {_f(y['nse'])} | {_f(y['r'])} | "
                 f"{_f(m['BioMass']['pbias_pct'], 0)} % | {_f(m['Tr']['pbias_pct'], 0)} % | "
                 f"{_f(m['E']['pbias_pct'], 0)} % | {_f(m['Drain']['pbias_pct'], 0)} % |")
    L.append("")
    L.append("## Daily benchmarks (official AquaCrop v7 runs, `benchmarks/aquacrop_v7`)\n")
    L.append("Daily NSE (RMSE) pooled over all days of all seasons, and seasonal yield agreement.\n")
    L.append("| Case | Seasons | CC | Biomass | Soil water, profile | Soil water, 0-0.3 m | E (daily) | Tr (daily) | "
             "Yield ref / sim (t/ha) | Yield PBIAS | Yield r |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for c in out["cases"]:
        if c["kind"] != "v7_daily":
            continue
        dm = c["daily_metrics"]
        cell = lambda k: f"{_f(dm[k]['nse'])} ({_f(dm[k]['rmse'], 1)})"  # noqa: E731
        y = c["metrics"]["Yield"]
        L.append(f"| {c['title']} | {c['n_seasons']} | {cell('CC')} | {cell('Biomass')} | {cell('SW_profile')} | "
                 f"{cell('SW_top30')} | {cell('E')} | {cell('Tr')} | {_f(y['mean_ref'])} / {_f(y['mean_sim'])} | "
                 f"{_f(y['pbias_pct'], 0)} % | {_f(y['r'])} |")
    L.append("")
    for c in out["cases"]:
        L.append(f"### {c['title']}\n")
        L.append(f"Reference: `{c['reference']}` ({c['reference_model']}). "
                 f"Maximum daily mass-balance error in the open-aquacrop runs: "
                 f"{c['max_abs_balance_error_mm']:.1e} mm.\n")
        if c["kind"] == "v7_daily":
            L.append(f"{c['n_seasons']} seasons, {c['n_days']} days. Daily, pooled:\n")
            L.append("| Variable | Units | Mean ref | Mean sim | Bias | RMSE | NSE | r |")
            L.append("|---|---|---|---|---|---|---|---|")
            for k, m in c["daily_metrics"].items():
                L.append(f"| {m['label']} | {m['units']} | {_f(m['mean_ref'])} | {_f(m['mean_sim'])} | "
                         f"{_f(m['bias'])} | {_f(m['rmse'])} | {_f(m['nse'])} | {_f(m['r'])} |")
            L.append("\nSeasonal:\n")
            L.append("| Variable | Units | Mean ref | Mean sim | Bias | PBIAS | RMSE | NSE | r |")
            L.append("|---|---|---|---|---|---|---|---|---|")
            for k, lab, u in V7_SEASONAL:
                m = c["metrics"][k]
                L.append(f"| {lab} | {u} | {_f(m['mean_ref'])} | {_f(m['mean_sim'])} | {_f(m['bias'])} | "
                         f"{_f(m['pbias_pct'], 0)} % | {_f(m['rmse'])} | {_f(m['nse'])} | {_f(m['r'])} |")
        elif c["kind"] == "seasonal":
            fc = c["forcing_check"]
            L.append(f"Forcing check over the same windows: rain PBIAS {_f(fc['Rain']['pbias_pct'], 1)} %, "
                     f"ETo PBIAS {_f(fc['ETo']['pbias_pct'], 1)} %.\n")
            L.append("| Variable | Units | Mean ref | Mean sim | Bias | PBIAS | RMSE | NSE | r |")
            L.append("|---|---|---|---|---|---|---|---|---|")
            for k, lab, u in SEASONAL_VARS:
                m = c["metrics"][k]
                L.append(f"| {lab} | {u} | {_f(m['mean_ref'])} | {_f(m['mean_sim'])} | {_f(m['bias'])} | "
                         f"{_f(m['pbias_pct'], 0)} % | {_f(m['rmse'])} | {_f(m['nse'])} | {_f(m['r'])} |")
        else:
            L.append(f"{c['n_days']} days.\n")
            L.append("| Variable | Units | Mean ref | Mean sim | Bias | RMSE | NSE | r |")
            L.append("|---|---|---|---|---|---|---|---|")
            for k, m in c["metrics"].items():
                L.append(f"| {k} | {m['units']} | {_f(m['mean_ref'])} | {_f(m['mean_sim'])} | "
                         f"{_f(m['bias'])} | {_f(m['rmse'])} | {_f(m['nse'])} | {_f(m['r'])} |")
            L.append("")
            L.append("Cumulative over the window (sim / ref): " + ", ".join(
                f"{k} {_f(v[0], 1)} / {_f(v[1], 1)}" for k, v in c["cumulative_sim_ref"].items()) + ".")
        if c["case_gaps"]:
            L.append("\nCase-specific differences:\n")
            for g in c["case_gaps"]:
                L.append(f"- {g}")
        L.append("")
    L.append("## Structural differences common to all cases\n")
    for g in out["common_gaps"]:
        L.append(f"- {g}")
    L.append("")
    return "\n".join(L)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--write", action="store_true", help="write RESULTS.md and results/*.json")
    args = ap.parse_args(argv)
    out = run_all()
    md = render_markdown(out)
    if args.write:
        os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
        with open(os.path.join(HERE, "results", "fao_benchmark.json"), "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1, sort_keys=True)
        with open(os.path.join(HERE, "RESULTS.md"), "w", encoding="utf-8") as f:
            f.write(md)
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
