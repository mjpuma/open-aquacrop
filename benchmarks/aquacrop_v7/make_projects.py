#!/usr/bin/env python3
"""
Write AquaCrop v7 input files for the cases in ``cases.py``.

    python3 benchmarks/aquacrop_v7/make_projects.py OUTDIR

creates ``OUTDIR/{DATA,LIST,SIMUL,OUTP}``, ready to be run by the official AquaCrop
executable from ``OUTDIR`` (see ``run_reference.sh``). Standard library only.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import shutil
import sys
from typing import Any, Dict, List

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(os.path.dirname(HERE), "fao", "reference")
sys.path.insert(0, HERE)

import cases as C  # noqa: E402

VERSION = "7.4"


def day_nr(d: dt.date) -> int:
    """AquaCrop day number (1 = 1 January 1901)."""
    return (d - dt.date(1901, 1, 1)).days + 1


def _num(v: float) -> str:
    if float(v).is_integer() and abs(v) >= 1:
        return str(int(v))
    return f"{v:.6f}".rstrip("0").rstrip(".") if v != 0 else "0"


def write_cro(path: str, name: str, p: Dict[str, Any]) -> None:
    """Fill the v7 DEFAULT.CRO template (84 lines) with the FAO GDD crop parameters."""
    with open(os.path.join(HERE, "DEFAULT.CRO.template"), encoding="latin-1") as f:
        lines = f.read().splitlines()
    crop_type = {3: 2, 2: 3, 1: 1}[int(p["CropType"])]  # OSPy 3=grain,2=tuber -> AquaCrop 2,3
    v = {
        4: crop_type, 5: 1, 6: 0, 7: int(p.get("ETadj", 1)), 8: p["Tbase"], 9: p["Tupp"], 10: p["Maturity"],
        11: p["p_up1"], 12: p["p_lo1"], 13: p["fshape_w1"], 14: p["p_up2"], 15: p["fshape_w2"],
        16: p["p_up3"], 17: p["fshape_w3"], 19: p["p_up4"], 20: p["Aer"],
        27: p["Tmin_up"] if p.get("PolColdStress", 0) else -9,
        28: p["Tmax_up"] if p.get("PolHeatStress", 0) else -9,
        29: p["GDD_up"] if p.get("TrColdStress", 1) else -9,
        35: p["Kcb"], 37: p["Zmin"], 38: p["Zmax"], 39: round(10 * p["fshape_r"], 1),
        40: p["SxTopQ"], 41: p["SxBotQ"], 43: p["SeedSize"], 44: p["SeedSize"], 45: p["PlantPop"],
        46: p["CGC_CD"], 50: p["CCx"], 51: p["CDC_CD"], 52: p["EmergenceCD"], 53: p["MaxRootingCD"],
        54: p["SenescenceCD"], 55: p["MaturityCD"], 56: p["HIstartCD"], 57: p["FloweringCD"],
        58: int(p.get("Determinant", 1)), 59: p["exc"] if p["exc"] > 0 else 50, 60: p["YldFormCD"],
        61: p["WP"], 62: p["WPy"], 63: round(100 * p["fsink"]), 64: round(100 * p["HI0"]),
        65: p["dHI_pre"] if p["dHI_pre"] >= 0 else 0, 66: p["a_HI"], 67: p["b_HI"],
        68: p["dHI0"] if p["dHI0"] >= 0 else 15,
        69: p["Emergence"], 70: p["MaxRooting"], 71: p["Senescence"], 72: p["Maturity"],
        73: p["HIstart"], 74: p["Flowering"], 75: p["CGC"], 76: p["CDC"], 77: p["YldForm"],
        78: p.get("YldWC", 90),
    }
    lines[0] = f"{name} - FAO default GDD crop parameters (via AquaCrop-OSPy crop_params.py)"
    for i, val in v.items():
        old = lines[i - 1]
        desc = old.split(":", 1)[1]
        lines[i - 1] = f"  {_num(val):>8}  :{desc}"
    with open(path, "w", encoding="latin-1") as f:
        f.write("\n".join(lines) + "\n")


def write_sol(path: str, key: str, depth: float) -> None:
    s = C.SOILS[key]
    rows: List[str] = []
    z = 0.0
    for t, pwp, fc, sat, ks in s["horizons"]:
        th = depth - z if t is None else t
        z += th
        rows.append(f"    {th:.2f}    {sat * 100:.1f}  {fc * 100:.1f}  {pwp * 100:.1f}  {ks:.1f}        100"
                    f"         0     -0.390600  1.255639   {key}")
    txt = [f"{key} (AquaCrop default class / FAO Training Handbook)", f"        {VERSION}  : AquaCrop Version",
           f"       {s['cn']}                   : CN (Curve Number)",
           f"       {s['rew']}                   : Readily evaporable water from top layer (mm)",
           f"        {len(rows)}                   : number of soil horizons",
           "       -9                   : variable no longer applicable",
           "  Thickness  Sat   FC    WP     Ksat   Penetrability  Gravel  CRa       CRb           description",
           "  ---(m)-   ----(vol %)-----  (mm/day)      (%)        (%)    -----------------------------------------"]
    with open(path, "w", encoding="latin-1") as f:
        f.write("\n".join(txt + rows) + "\n")


def write_sw0(path: str, layers: List[Any]) -> None:
    txt = ["Initial soil water", f"    {VERSION}   : AquaCrop Version",
           "   -9.00  : initial canopy cover that can be reached without water stress will be used as default",
           "    0.000 : biomass (ton/ha) produced before the start of the simulation period",
           "   -9.00  : initial effective rooting depth that can be reached without water stress will be used as default",
           "    0.0   : water layer (mm) stored between soil bunds (if present)",
           "    0.00  : electrical conductivity (dS/m) of water layer stored between soil bunds (if present)",
           "    0     : soil water content specified for soil layers",
           f"    {len(layers)}     : number of soil layers considered", "",
           "     Thickness (m)      Water content (vol%)     ECe (dS/m)",
           "=============================================================="]
    for t, th in layers:
        txt.append(f"         {t:.2f}                {th * 100:.2f}                  0.00")
    with open(path, "w", encoding="latin-1") as f:
        f.write("\n".join(txt) + "\n")


def ic_layers(case: Dict[str, Any], depth: float) -> List[Any]:
    kind, val = case["ic"]
    if kind == "layers":
        return C.layer_profile(case["ic"], depth)
    out = []
    z = 0.0
    for t, pwp, fc, sat, ks in C.SOILS[case["soil"]]["horizons"]:
        th = depth - z if t is None else t
        z += th
        out.append((th, pwp + val * (fc - pwp)))
    return out


def write_climate(outdir: str, stem: str, clim: Dict[dt.date, Any]) -> None:
    days = sorted(clim)
    d0 = days[0]
    assert all((b - a).days == 1 for a, b in zip(days, days[1:])), "climate must be continuous"
    head = lambda what: [stem, "     1  : Daily records (1=daily, 2=10-daily and 3=monthly data)",  # noqa: E731
                         f"     {d0.day}  : First day of record (1, 11 or 21 for 10-day or 1 for months)",
                         f"     {d0.month}  : First month of record",
                         f"  {d0.year}  : First year of record (1901 if not linked to a specific year)", "", what,
                         "======================="]
    with open(os.path.join(outdir, stem + ".Tnx"), "w") as f:
        f.write("\n".join(head("  Tmin (C)   TMax (C)") + [f"{clim[d][0]:.2f}\t{clim[d][1]:.2f}" for d in days]) + "\n")
    with open(os.path.join(outdir, stem + ".ETo"), "w") as f:
        f.write("\n".join(head("  Average ETo (mm/day)") + [f"{clim[d][3]:.2f}" for d in days]) + "\n")
    with open(os.path.join(outdir, stem + ".PLU"), "w") as f:
        f.write("\n".join(head("  Total Rain (mm)") + [f"{clim[d][2]:.2f}" for d in days]) + "\n")
    with open(os.path.join(outdir, stem + ".CLI"), "w") as f:
        f.write("\n".join([stem, f" {VERSION}  : AquaCrop Version", stem + ".Tnx", stem + ".ETo",
                           stem + ".PLU", "MaunaLoa.CO2"]) + "\n")


def run_block(first: bool, title: str, sow: dt.date, mat: dt.date, stem: str, case_id: str) -> List[str]:
    b = []
    if first:
        b += [title, f"      {VERSION}  : AquaCrop Version"]
    b += ["      1         : Year number of cultivation (Seeding/planting year)",
          f"  {day_nr(sow)}         : First day of simulation period - {sow.isoformat()}",
          f"  {day_nr(mat)}         : Last day of simulation period - {mat.isoformat()}",
          f"  {day_nr(sow)}         : First day of cropping period - {sow.isoformat()}",
          f"  {day_nr(mat)}         : Last day of cropping period - {mat.isoformat()}",
          "-- 1. Climate (CLI) file", f"   {stem}.CLI", "   './DATA/'",
          "   1.1 Temperature (Tnx or TMP) file", f"   {stem}.Tnx", "   './DATA/'",
          "   1.2 Reference ET (ETo) file", f"   {stem}.ETo", "   './DATA/'",
          "   1.3 Rain (PLU) file", f"   {stem}.PLU", "   './DATA/'",
          "   1.4 Atmospheric CO2 concentration (CO2) file", "   MaunaLoa.CO2", "   './SIMUL/'",
          "-- 2. Calendar (CAL) file", "   (None)", "   (None)",
          "-- 3. Crop (CRO) file", f"   {case_id}.CRO", "   './DATA/'",
          "-- 4. Irrigation management (IRR) file", "   (None)", "   (None)",
          "-- 5. Field management (MAN) file", "   (None)", "   (None)",
          "-- 6. Soil profile (SOL) file", f"   {case_id}.SOL", "   './DATA/'",
          "-- 7. Groundwater table (GWT) file", "   (None)", "   (None)",
          "-- 8. Initial conditions (SW0) file", f"   {case_id}.SW0", "   './DATA/'",
          "-- 9. Off-season conditions (OFF) file", "   (None)", "   (None)",
          "-- 10. Field data (OBS) file", "   (None)", "   (None)"]
    return b


def make(outdir: str) -> Dict[str, Any]:
    crops = json.load(open(os.path.join(REF, "crops.json"), encoding="utf-8"))["crops"]
    for sub in ("DATA", "LIST", "SIMUL", "OUTP"):
        os.makedirs(os.path.join(outdir, sub), exist_ok=True)
    for f in os.listdir(os.path.join(HERE, "SIMUL")):
        shutil.copy(os.path.join(HERE, "SIMUL", f), os.path.join(outdir, "SIMUL", f))
    plan: Dict[str, Any] = {}
    done_clim = set()
    for case in C.CASES:
        crop = crops[case["crop"]]
        depth = C.profile_depth(crop["Zmax"])
        clim = C.read_climate(os.path.join(REF, case["climate"]))
        stem = case["climate"].split("_")[0].capitalize()
        if stem not in done_clim:
            write_climate(os.path.join(outdir, "DATA"), stem, clim)
            done_clim.add(stem)
        write_cro(os.path.join(outdir, "DATA", case["id"] + ".CRO"), case["crop"], crop)
        write_sol(os.path.join(outdir, "DATA", case["id"] + ".SOL"), case["soil"], depth)
        write_sw0(os.path.join(outdir, "DATA", case["id"] + ".SW0"), ic_layers(case, depth))
        lines: List[str] = []
        runs = []
        for k, y in enumerate(case["years"]):
            sow = dt.date(y, *case["sowing"])
            mat = C.maturity_date(clim, sow, crop)
            if mat is None:
                continue
            lines += run_block(k == 0, case["title"], sow, mat, stem, case["id"])
            runs.append((sow.isoformat(), mat.isoformat()))
        with open(os.path.join(outdir, "LIST", case["id"] + ".PRM"), "w") as f:
            f.write("\n".join(lines) + "\n")
        plan[case["id"]] = runs
    with open(os.path.join(outdir, "LIST", "ListProjects.txt"), "w") as f:
        f.write("\n".join(c["id"] + ".PRM" for c in C.CASES) + "\n")
    return plan


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    p = make(sys.argv[1])
    for k, v in p.items():
        print(k, len(v), "runs")
