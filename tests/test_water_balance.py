"""Physical-invariant tests for open_aquacrop (stdlib unittest only).

Run with:  python3 -m unittest discover -s tests -v
"""

import itertools
import json
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))

from open_aquacrop import (  # noqa: E402
    CROP_PRESETS,
    FSC_SCHEMA,
    IRRIGATION_MODES,
    SOIL_PRESETS,
    ManagementOptions,
    OpenAquaCropEngine,
    WeatherDay,
    generate_synthetic_weather,
)

TOL_MM = 1e-6
THETA_EPS = 1e-12


def storm_weather(n_days=150):
    """Synthetic forcing with extreme storms to exercise runoff, saturation and drainage."""
    base = generate_synthetic_weather(n_days=n_days, seed=7, climate="maize")
    out = []
    for w in base:
        p = w.precip
        if w.day in (5, 6, 7, 40, 90):
            p = 180.0
        out.append(WeatherDay(w.day, w.doy, w.tmin, w.tmax, p, w.eto))
    return out


class TestMassBalanceClosure(unittest.TestCase):
    """(a) Daily soil-water mass balance closes to < 1e-6 mm for every preset combination."""

    def _check(self, engine, weather, label):
        res = engine.simulate(weather, record_theta=True)
        s = engine.soil
        lo = 0.5 * s.theta_pwp - THETA_EPS
        hi = s.theta_sat + THETA_EPS
        for rec in res.daily:
            self.assertLess(abs(rec["balance_error_mm"]), TOL_MM,
                            f"{label} day {rec['day']}: closure error {rec['balance_error_mm']:.3e} mm")
            for l, th in enumerate(rec["theta"]):
                self.assertTrue(lo <= th <= hi,
                                f"{label} day {rec['day']} compartment {l}: theta={th} outside bounds")
            for key in ("runoff", "deep_percolation", "evaporation", "transpiration", "irrigation"):
                self.assertGreaterEqual(rec[key], 0.0, f"{label}: negative {key}")
            self.assertTrue(0.0 <= rec["cc"] <= engine.crop.ccx + 1e-12)
        self.assertLess(res.summary["max_abs_balance_error_mm"], TOL_MM)
        return res

    def test_all_crop_soil_management_combinations(self):
        managements = [ManagementOptions(irrigation=mode) for mode in IRRIGATION_MODES]
        managements.append(ManagementOptions(irrigation="net_requirement", mulch_cover=0.8,
                                             wetted_fraction=0.3, fertility_stress=0.3, ece_dsm=5.0))
        for crop, soil in itertools.product(CROP_PRESETS, SOIL_PRESETS):
            weathers = {
                "normal": generate_synthetic_weather(climate=crop, seed=11),
                "drought": generate_synthetic_weather(climate=crop, seed=11, rain_anomaly=-0.6,
                                                      drought_window=(20, 90), drought_heat_anomaly=4.0),
                "storms": storm_weather(),
            }
            for (wname, weather), mgmt in itertools.product(weathers.items(), managements):
                for init in (1.0, 0.2):
                    label = f"{crop}/{soil}/{mgmt.irrigation}/{wname}/init={init}"
                    with self.subTest(label=label):
                        eng = OpenAquaCropEngine(crop, soil, mgmt, co2_ppm=550.0, initial_rel_wc=init)
                        self._check(eng, weather, label)

    def test_storms_generate_runoff_and_drainage(self):
        eng = OpenAquaCropEngine("maize", "clay_loam")
        res = self._check(eng, storm_weather(), "storm/clay_loam")
        tot = res.summary["totals_mm"]
        self.assertGreater(tot["runoff"], 0.0)
        self.assertGreater(tot["deep_percolation"], 0.0)


class TestIrrigationUnderDrought(unittest.TestCase):
    """(b) Irrigation strictly reduces drought yield loss relative to rainfed."""

    def test_irrigation_reduces_drought_loss(self):
        for crop in CROP_PRESETS:
            with self.subTest(crop=crop):
                normal = generate_synthetic_weather(climate=crop, seed=3)
                n = len(normal)
                drought = generate_synthetic_weather(climate=crop, seed=3, rain_anomaly=-1.0,
                                                     drought_window=(0, n - 1), drought_heat_anomaly=2.0)
                y = {}
                for mode in ("rainfed", "net_requirement"):
                    eng = OpenAquaCropEngine(crop, "sandy_loam", ManagementOptions(irrigation=mode),
                                             initial_rel_wc=0.5)
                    y[mode] = (eng.simulate(normal).summary["yield_t_ha"],
                               eng.simulate(drought).summary["yield_t_ha"])
                loss_rf = (y["rainfed"][0] - y["rainfed"][1]) / y["rainfed"][0]
                loss_ir = (y["net_requirement"][0] - y["net_requirement"][1]) / y["net_requirement"][0]
                self.assertGreater(loss_rf, 0.10, f"{crop}: severe drought should cut rainfed yield")
                self.assertLess(loss_ir, loss_rf)
                self.assertGreater(y["net_requirement"][1], y["rainfed"][1])

    def test_deficit_irrigation_is_intermediate(self):
        n = 150
        drought = generate_synthetic_weather(n_days=n, climate="maize", seed=5, rain_anomaly=-1.0)
        ys = {}
        for mode in IRRIGATION_MODES:
            eng = OpenAquaCropEngine("maize", "sandy_loam", ManagementOptions(irrigation=mode), initial_rel_wc=0.5)
            ys[mode] = eng.simulate(drought).summary["yield_t_ha"]
        self.assertLess(ys["rainfed"], ys["deficit_50"])
        self.assertLessEqual(ys["deficit_50"], ys["net_requirement"] + 1e-9)


class TestShockScenario(unittest.TestCase):
    """(c) simulate_shock_scenario() emits a valid fsc-shock-v1 record."""

    def test_fsc_shock_v1_schema(self):
        base = generate_synthetic_weather(climate="wheat", seed=21)
        scen = generate_synthetic_weather(climate="wheat", seed=21, rain_anomaly=-0.5,
                                          temp_anomaly=2.0, drought_window=(60, 140),
                                          drought_heat_anomaly=3.0)
        eng = OpenAquaCropEngine("wheat", "silt_loam", initial_rel_wc=0.6)
        out = eng.simulate_shock_scenario(scen, region_code="TUN", commodity="wheat", baseline_weather=base)
        roundtrip = json.loads(json.dumps(out))
        self.assertEqual(roundtrip, out)
        self.assertEqual(out["schema"], FSC_SCHEMA)
        self.assertEqual(out["schema"], "fsc-shock-v1")
        for key in ("model", "model_version", "validation_status", "region_code", "commodity",
                    "baseline_yield_t_ha", "scenario_yield_t_ha", "production_shock_fraction",
                    "diagnostics"):
            self.assertIn(key, out)
        self.assertEqual(out["region_code"], "TUN")
        self.assertEqual(out["commodity"], "wheat")
        yb, ys = out["baseline_yield_t_ha"], out["scenario_yield_t_ha"]
        self.assertGreater(yb, 0.0)
        self.assertGreaterEqual(ys, 0.0)
        self.assertTrue(math.isfinite(out["production_shock_fraction"]))
        self.assertAlmostEqual(out["production_shock_fraction"], (ys - yb) / yb, places=12)
        self.assertGreaterEqual(out["production_shock_fraction"], -1.0)
        self.assertLess(out["production_shock_fraction"], 0.0, "a hot-dry anomaly should reduce yield")
        self.assertLess(out["diagnostics"]["max_abs_balance_error_mm"], TOL_MM)

    def test_identical_weather_gives_zero_shock(self):
        w = generate_synthetic_weather(climate="maize", seed=9)
        out = OpenAquaCropEngine("maize").simulate_shock_scenario(w, "USA", baseline_weather=w)
        self.assertEqual(out["production_shock_fraction"], 0.0)

    def test_default_baseline(self):
        w = generate_synthetic_weather(climate="sorghum", seed=42, rain_anomaly=-0.4)
        out = OpenAquaCropEngine("sorghum", "clay_loam").simulate_shock_scenario(w, "NER")
        self.assertEqual(out["schema"], "fsc-shock-v1")
        self.assertIsNotNone(out["production_shock_fraction"])


class TestDeterminismAndProcesses(unittest.TestCase):
    def test_weather_is_reproducible(self):
        a = generate_synthetic_weather(seed=123)
        b = generate_synthetic_weather(seed=123)
        self.assertEqual(a, b)
        self.assertNotEqual(a, generate_synthetic_weather(seed=124))

    def test_co2_fertilisation_increases_yield(self):
        w = generate_synthetic_weather(climate="wheat", seed=2)
        y0 = OpenAquaCropEngine("wheat", co2_ppm=369.41).simulate(w).summary["yield_t_ha"]
        y1 = OpenAquaCropEngine("wheat", co2_ppm=550.0).simulate(w).summary["yield_t_ha"]
        self.assertGreater(y1, y0)

    def test_mulch_reduces_soil_evaporation(self):
        w = generate_synthetic_weather(climate="maize", seed=2)
        e0 = OpenAquaCropEngine("maize").simulate(w).summary["totals_mm"]["evaporation"]
        e1 = OpenAquaCropEngine("maize", management=ManagementOptions(mulch_cover=1.0)).simulate(w)
        self.assertLess(e1.summary["totals_mm"]["evaporation"], e0)

    def test_heat_at_flowering_reduces_pollination(self):
        w = generate_synthetic_weather(climate="maize", seed=2)
        hot = [WeatherDay(x.day, x.doy, x.tmin, x.tmax + 15.0, x.precip, x.eto) for x in w]
        eng = OpenAquaCropEngine("maize", management=ManagementOptions(irrigation="net_requirement"))
        self.assertLess(eng.simulate(hot).summary["pollination_factor"], 1.0)

    def test_invalid_management_rejected(self):
        with self.assertRaises(ValueError):
            ManagementOptions(irrigation="flood")
        with self.assertRaises(ValueError):
            ManagementOptions(mulch_cover=1.5)


if __name__ == "__main__":
    unittest.main()
