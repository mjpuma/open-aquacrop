"""Tests of AquaCrop crop-development rules (stdlib unittest only)."""

import dataclasses
import os
import sys
import unittest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir)))

from open_aquacrop import (  # noqa: E402
    CROP_PRESETS,
    ManagementOptions,
    OpenAquaCropEngine,
    generate_synthetic_weather,
)


def first_canopy_day(daily):
    return next(i for i, r in enumerate(daily) if r["cc"] > 0.0)


class TestGermination(unittest.TestCase):
    def setUp(self):
        # 26 dry days, then rain on day 26
        self.weather = generate_synthetic_weather(seed=21, climate="maize", rain_anomaly=0.0,
                                                  drought_window=(0, 25))

    def run_crop(self, crop, init):
        eng = OpenAquaCropEngine(crop, "sandy_loam", ManagementOptions(irrigation="rainfed"),
                                 initial_rel_wc=init)
        return eng.simulate(self.weather).daily

    def test_dry_seedbed_delays_emergence_until_rain(self):
        wet = first_canopy_day(self.run_crop("maize", 1.0))
        dry = first_canopy_day(self.run_crop("maize", 0.1))
        self.assertLess(wet, 26)
        self.assertGreater(dry, 26)

    def test_transplanted_crop_does_not_wait(self):
        crop = dataclasses.replace(CROP_PRESETS["maize"], sown=False)
        wet = first_canopy_day(self.run_crop("maize", 1.0))
        dry = first_canopy_day(self.run_crop(crop, 0.1))
        self.assertEqual(wet, dry)


class TestCanopyExpansionLimit(unittest.TestCase):
    def test_determinate_canopy_does_not_expand_after_mid_flowering(self):
        w = generate_synthetic_weather(seed=7, climate="maize", rain_anomaly=-0.6, drought_window=(20, 70))
        eng = OpenAquaCropEngine("maize", "sandy_loam", ManagementOptions(irrigation="rainfed"),
                                 initial_rel_wc=0.6)
        daily = eng.simulate(w).daily
        c = eng.crop
        g_final = min(c.gdd_senescence, c.gdd_flowering + round(c.gdd_flowering_duration / 2.0))
        after = [r["cc"] for r in daily if r["gdd"] > g_final]
        for a, b in zip(after, after[1:]):
            self.assertLessEqual(b, a + 1e-12)


if __name__ == "__main__":
    unittest.main()
