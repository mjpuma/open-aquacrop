"""Check that the JavaScript engine in index.html reproduces the Python engine.

Skipped automatically when Node.js is not installed. Extracts the code between the
``BEGIN OAC ENGINE`` / ``END OAC ENGINE`` markers and runs it with ``node``.
"""

import dataclasses
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
sys.path.insert(0, ROOT)

from open_aquacrop import ManagementOptions, OpenAquaCropEngine, generate_synthetic_weather  # noqa: E402

NODE = shutil.which("node")

CASES = [
    {"crop": "maize", "soil": "silt_loam", "irrigation": "rainfed", "seed": 42, "rain": -0.3, "temp": 1.5,
     "window": [40, 80], "heat": 3.0, "mulch": 0.0, "co2": 420.0, "init": 0.7},
    {"crop": "wheat", "soil": "clay_loam", "irrigation": "deficit_50", "seed": 7, "rain": 0.2, "temp": 0.0,
     "window": None, "heat": 0.0, "mulch": 0.5, "co2": 550.0, "init": 1.0},
    {"crop": "rice", "soil": "sandy_loam", "irrigation": "net_requirement", "seed": 3, "rain": -0.8, "temp": 3.0,
     "window": [10, 60], "heat": 5.0, "mulch": 0.2, "co2": 300.0, "init": 0.3},
    {"crop": "sorghum", "soil": "silt_loam", "irrigation": "rainfed", "seed": 99, "rain": 0.0, "temp": 4.0,
     "window": [50, 70], "heat": 6.0, "mulch": 0.0, "co2": 700.0, "init": 0.5},
    {"crop": "maize", "soil": "sandy_loam", "irrigation": "rainfed", "seed": 11, "rain": -0.2, "temp": 0.5,
     "window": None, "heat": 0.0, "mulch": 0.0, "co2": 410.0, "init": 0.5,
     "theta": [0.38, 0.30, 0.24, 0.20, 0.16, 0.12, 0.10, 0.08, 0.06, 0.05]},
    {"crop": "wheat", "soil": "sandy_loam", "irrigation": "deficit_50", "seed": 5, "rain": -0.6, "temp": 1.0,
     "window": [30, 70], "heat": 2.0, "mulch": 0.0, "co2": 420.0, "init": 0.6, "fw": 0.4},
    {"crop": "maize", "soil": "sandy_loam", "irrigation": "rainfed", "seed": 21, "rain": 0.0, "temp": 0.0,
     "window": [0, 45], "heat": 0.0, "mulch": 0.0, "co2": 420.0, "init": 0.1},
    # tuber-type, indeterminate crop with a short yield-formation phase and a steep root curve
    {"crop": "wheat", "soil": "silt_loam", "irrigation": "rainfed", "seed": 13, "rain": -0.4, "temp": 0.5,
     "window": [40, 75], "heat": 0.0, "mulch": 0.0, "co2": 420.0, "init": 0.5,
     "crop_over": {"tuber": True, "determinate": False, "gdd_yield_formation": 600.0, "root_shape": 1.3,
                   "wp_yield_factor": 0.9, "sx_top_q": 0.03, "sx_bot_q": 0.006, "hi_increase_pct": 4.0,
                   "a_hi": 5.0, "b_hi": 3.0, "dhi_max_pct": 20.0}},
    # determinate grain crop with all HI water-stress effects on, under a mid-season drought
    {"crop": "maize", "soil": "sandy_loam", "irrigation": "rainfed", "seed": 8, "rain": -0.2, "temp": 1.0,
     "window": [75, 95], "heat": 1.0, "mulch": 0.0, "co2": 420.0, "init": 0.7,
     "crop_over": {"hi_increase_pct": 5.0, "a_hi": 7.0, "b_hi": 3.0, "dhi_max_pct": 15.0,
                   "gdd_yield_formation": 750.0}},
    {"crop": "maize", "soil": "sandy_loam", "irrigation": "rainfed", "seed": 4, "rain": -0.3, "temp": 1.0,
     "window": [70, 100], "heat": 1.0, "mulch": 0.0, "co2": 420.0, "init": 0.8,
     "crop_over": {"hi_increase_pct": 5.0, "a_hi": 7.0, "b_hi": 3.0, "dhi_max_pct": 15.0,
                   "gdd_yield_formation": 750.0}},
]

KEYS = ["precip", "eto", "irrigation", "runoff", "deep_percolation", "evaporation", "transpiration",
        "gdd", "cc", "root_depth", "hi_water_factor", "rz_rel_wc", "ks_sto", "k_pol", "biomass_t_ha", "yield_t_ha", "storage_mm"]

JS_DRIVER = r"""
const OAC = require(process.argv[2]);
const cases = JSON.parse(process.argv[3]);
const out = cases.map(c => {
  const w = OAC.generateSyntheticWeather({seed: c.seed, climate: c.crop, rain_anomaly: c.rain, temp_anomaly: c.temp,
    drought_window: c.window, drought_heat_anomaly: c.heat});
  const e = new OAC.Engine({crop: c.crop, soil: c.soil, co2_ppm: c.co2, initial_rel_wc: c.init,
    initial_theta: c.theta || null, management: {irrigation: c.irrigation, mulch_cover: c.mulch,
      wetted_fraction: c.fw == null ? 1.0 : c.fw}});
  if (c.crop_over) Object.assign(e.crop, c.crop_over);
  return e.simulate(w).daily;
});
process.stdout.write(JSON.stringify(out));
"""


def extract_engine_js():
    with open(os.path.join(ROOT, "index.html"), encoding="utf-8") as fh:
        html = fh.read()
    start = html.index("// BEGIN OAC ENGINE")
    end = html.index("// END OAC ENGINE")
    return html[start:end]


@unittest.skipIf(NODE is None, "Node.js not installed; JS parity test skipped")
class TestJsPythonParity(unittest.TestCase):
    def test_daily_trajectories_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            eng_path = os.path.join(tmp, "oac_engine.js")
            drv_path = os.path.join(tmp, "driver.js")
            with open(eng_path, "w", encoding="utf-8") as fh:
                fh.write(extract_engine_js())
            with open(drv_path, "w", encoding="utf-8") as fh:
                fh.write(JS_DRIVER)
            proc = subprocess.run([NODE, drv_path, eng_path, json.dumps(CASES)],
                                  capture_output=True, text=True, check=True)
        js_runs = json.loads(proc.stdout)
        for case, js_daily in zip(CASES, js_runs):
            w = generate_synthetic_weather(seed=case["seed"], climate=case["crop"], rain_anomaly=case["rain"],
                                           temp_anomaly=case["temp"],
                                           drought_window=tuple(case["window"]) if case["window"] else None,
                                           drought_heat_anomaly=case["heat"])
            eng = OpenAquaCropEngine(case["crop"], case["soil"],
                                     ManagementOptions(irrigation=case["irrigation"], mulch_cover=case["mulch"],
                                                       wetted_fraction=case.get("fw", 1.0)),
                                     co2_ppm=case["co2"], initial_rel_wc=case["init"],
                                     initial_theta=case.get("theta"))
            if case.get("crop_over"):
                eng.crop = dataclasses.replace(eng.crop, **case["crop_over"])
            py_daily = eng.simulate(w).daily
            self.assertEqual(len(js_daily), len(py_daily))
            for d_js, d_py in zip(js_daily, py_daily):
                for k in KEYS:
                    self.assertAlmostEqual(d_js[k], d_py[k], delta=1e-6 * max(1.0, abs(d_py[k])),
                                           msg=f"{case['crop']} day {d_py['day']} {k}")


if __name__ == "__main__":
    unittest.main()
