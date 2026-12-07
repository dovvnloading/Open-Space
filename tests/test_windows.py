"""Regression tests for the spectral prediction coverage contract."""

import json
import unittest

from open_space import spectra, windows


class PredictionWindowTests(unittest.TestCase):
    def test_empty_grid_has_no_nearest_pixel(self):
        result = windows.window(*windows.screen([], 0), 5000.0, "emission", 150)
        self.assertEqual(result, {
            "predicted_observed_angstrom": 5000.0,
            "nearest_pixel": None,
            "outcome": "unsearchable",
        })
        self.assertEqual(json.loads(json.dumps(result, allow_nan=False)), result)

    def test_nonempty_unsearchable_grid_retains_nearest_pixel(self):
        rows = [{"wavelength": 4999.0 + i, "flux": 1.0, "ivar": 1.0,
                 "mask": 1} for i in range(3)]
        result = windows.window(*windows.screen(rows, 0), 5000.0, "emission", 150)
        self.assertEqual(result["outcome"], "unsearchable")
        self.assertEqual(result["nearest_pixel"], 1)

    def test_covered_flat_spectrum_is_a_miss(self):
        rows = [{"wavelength": 4980.0 + i, "flux": 1.0, "ivar": 1.0,
                 "mask": 0} for i in range(41)]
        result = windows.window(*windows.screen(rows, 0), 5000.0, "emission", 150)
        self.assertEqual(result["outcome"], "miss")
        self.assertEqual(result["nearest_pixel"], 20)

    def test_injected_line_still_hits_and_outside_grid_is_unsearchable(self):
        data = windows.screen(spectra.synthetic_rows(), 0)
        hit = windows.window(*data, 4862.683, "emission", 150)
        self.assertEqual(hit["outcome"], "hit")
        self.assertEqual(hit["catalog_classification"], "catalog_match")
        outside = windows.window(*data, 4700.0, "emission", 150)
        self.assertEqual(outside["outcome"], "unsearchable")
        self.assertEqual(outside["nearest_pixel"], 0)


if __name__ == "__main__":
    unittest.main()
