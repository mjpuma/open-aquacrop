"""Run the FAO AquaCrop benchmark harness (benchmarks/fao_benchmark.py).

These tests check that the harness reads the official reference files, that the
forcing and phenology line up with the reference runs, and that every benchmark run
keeps the physical invariants. They deliberately do NOT assert agreement of yield,
biomass or water fluxes with FAO AquaCrop: the validation status stays
alpha / unverified until those gaps are closed (see benchmarks/RESULTS.md).
"""

import os
import sys
import unittest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "benchmarks"))

import fao_benchmark as fb  # noqa: E402
from open_aquacrop import OpenAquaCropEngine  # noqa: E402


class TestFaoBenchmarkHarness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = fb.run_all()
        cls.cases = {c["id"]: c for c in cls.out["cases"]}

    def test_all_cases_ran(self):
        self.assertEqual(len(self.cases), 12)
        for c in self.cases.values():
            n = c.get("n_seasons", c.get("n_days"))
            self.assertGreaterEqual(n, 10, c["id"])

    def test_mass_balance_closes_in_every_benchmark_run(self):
        for c in self.cases.values():
            self.assertLess(c["max_abs_balance_error_mm"], 1e-6, c["id"])

    def test_forcing_matches_reference_windows(self):
        # Rain and ETo summed over each reference simulation window must equal the
        # AquaCrop totals (to the 1 mm rounding of the .OUT file).
        for c in self.cases.values():
            if c["kind"] != "seasonal" or c["id"] == "brussels_9_1_potato":
                continue  # potato reference is calendar-day based (different window)
            for k in ("Rain", "ETo"):
                self.assertLess(c["forcing_check"][k]["rmse"], 1.0, f"{c['id']} {k}")

    def test_gdd_phenology_matches_aquacrop(self):
        # Same GDD method 3 and crop GDD thresholds: maturity dates must coincide.
        for cid in ("tunis_7_1_sandy_loam", "tunis_7_2_local_variety", "tunis_7_6_net_irrigation"):
            m = self.cases[cid]["metrics"]["Cycle"]
            self.assertLessEqual(m["rmse"], 1.0, cid)
        for c in self.cases.values():
            if c["kind"] == "v7_daily":
                self.assertEqual(c["metrics"]["Cycle"]["rmse"], 0.0, c["id"])
        gd = self.cases["ottawa_v73_daily"]["metrics"]["GDD_day"]
        self.assertLess(gd["rmse"], 0.1)

    def test_metrics(self):
        m = fb.metrics([1.0, 2.0, 3.0], [1.0, 2.0, 4.0])
        self.assertAlmostEqual(m["bias"], -1.0 / 3.0)
        self.assertAlmostEqual(m["rmse"], (1.0 / 3.0) ** 0.5)
        self.assertAlmostEqual(m["nse"], 1.0 - 1.0 / (14.0 / 3.0))
        self.assertAlmostEqual(m["pbias_pct"], -100.0 / 7.0)


class TestInitialTheta(unittest.TestCase):
    def test_profile_is_used_and_validated(self):
        prof = [0.30] * 5 + [0.15] * 5
        eng = OpenAquaCropEngine("wheat", "silt_loam", initial_theta=prof)
        res = eng.simulate([{"tmin": 5, "tmax": 15, "precip": 0, "eto": 0}], record_theta=True)
        self.assertAlmostEqual(res.daily[0]["storage_mm"], sum(prof) * 200.0, delta=1e-6 + 0.0)
        with self.assertRaises(ValueError):
            OpenAquaCropEngine("wheat", "silt_loam", initial_theta=[0.3] * 9)
        with self.assertRaises(ValueError):
            OpenAquaCropEngine("wheat", "silt_loam", initial_theta=[0.9] * 10)


if __name__ == "__main__":
    unittest.main()
