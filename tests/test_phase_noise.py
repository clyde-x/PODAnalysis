"""Regressions for unique, explicitly labelled GF phase-noise combinations."""

from math import sin, sqrt
import unittest

import numpy as np

from bernese_precheck.timebase import TICKS
from bernese_precheck.vendor.gnssParameter import CLIGHT, getBandFreq
from bernese_precheck.vendor.noise import culHighOrderDiff, phaseNoise


class PhaseNoiseTests(unittest.TestCase):
    def calculate(self, codes, seconds=range(12)):
        wavelength = {code: CLIGHT / (getBandFreq("G", code) * 1e6)
                      for code in codes if code.startswith("L")}
        data = {
            second * TICKS: {"G01": {
                code: (20_000_000 / wavelength[code] + sin(second) * 0.001
                       if code.startswith("L") else 20_000_000)
                for code in codes
            }}
            for second in seconds
        }
        result = phaseNoise({"OBS TYPES": {"G": codes}, "prn": ["G01"]}, data,
                            {"G01": list(data)}, dict.fromkeys(data, 1), set())
        return result["G"]["G01"], data, wavelength

    def test_pair_matches_formula_and_is_independent_of_header_order(self):
        codes = ["C1C", "L1C", "C2X", "L2X"]
        result, data, wavelength = self.calculate(codes)
        self.assertEqual(set(result), {"L1C-L2X"})
        gf = [wavelength["L1C"] * epoch["G01"]["L1C"]
              - wavelength["L2X"] * epoch["G01"]["L2X"] for epoch in data.values()]
        expected = [culHighOrderDiff(gf[index - 3:index + 1]) / sqrt(40)
                    for index in range(3, len(gf))]
        np.testing.assert_array_equal(result["L1C-L2X"]["phaseNoise"], expected)
        reverse, _, _ = self.calculate(["C2X", "L2X", "C1C", "L1C"])
        self.assertEqual(reverse, result)

    def test_distinct_signal_pairs_are_preserved(self):
        result, _, _ = self.calculate(["C1C", "L1C", "C1W", "L1W", "C2X", "L2X"])
        self.assertEqual(set(result), {"L1C-L2X", "L1W-L2X"})

    def test_missing_epochs_reset_difference_window(self):
        result, _, _ = self.calculate(["C1C", "L1C", "C2X", "L2X"], [0, 1, 2, 3, 7, 8, 9, 10])
        self.assertEqual(result["L1C-L2X"]["epoch"], [3 * TICKS, 10 * TICKS])


if __name__ == "__main__":
    unittest.main()
