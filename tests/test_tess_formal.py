"""Boundary tests for the trusted exact JSON-to-Lean TESS adapter."""
from dataclasses import replace
from decimal import Decimal
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "formal"))
import tess_generate as g


class TessFormalAdapterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.campaign = g.load_campaign()
        cls.rows = [r for batch in cls.campaign.batches for r in batch]

    def test_decimal_tokens_are_exact_at_threshold(self):
        self.assertEqual(g.exact_score(Decimal("7")), (7, 1))
        self.assertEqual(g.exact_score(Decimal("6.999999999999999999")),
                         (6999999999999999999, 1000000000000000000))
        self.assertEqual(g.exact_score(Decimal("-0.125")), (-1, 8))
        self.assertEqual(g.exact_score(Decimal("1.2e-5")), (3, 250000))

    def test_float_boolean_and_nonfinite_are_not_exact_inputs(self):
        for value in (7.0, True, "7", Decimal("NaN"), Decimal("Infinity")):
            with self.subTest(value=value), self.assertRaises(ValueError):
                g.exact_score(value)

    def test_missing_score_and_measurement_are_not_numeric_zero(self):
        self.assertIsNone(g.exact_score(None))
        self.assertIsNone(g.measurement(None))
        self.assertEqual(g.measurement_literal(None), "none")
        self.assertNotEqual(g.measurement_literal(g.Measurement(None, 0, 0)),
                            g.measurement_literal(g.Measurement((0, 1), 0, 0)))

    def test_json_rejects_duplicate_keys_and_nonfinite(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "input.json"
            for text in ('{"x": 1, "x": 2}', '{"x": NaN}', '{"x": Infinity}'):
                path.write_text(text)
                with self.subTest(text=text), self.assertRaises(ValueError):
                    g.read_json(path)

    def test_original_rows_are_preserved_before_kernel_uniqueness(self):
        self.assertEqual([len(batch) for batch in self.campaign.batches], [33, 129, 257])
        self.assertEqual(sum(row.control for row in self.rows), 3)
        self.assertEqual(sum(len(row.sources) for row in self.rows), 610)
        self.assertEqual(len(self.campaign.input_receipts), 9)

    def test_missing_validation_retains_absence_and_one_source(self):
        missing = [row for row in self.rows if not row.validation_acquired]
        self.assertEqual(len(missing), 228)
        self.assertTrue(all(row.validation is None and len(row.sources) == 1 for row in missing))
        self.assertTrue(all(row.recorded_gate is False for row in missing))

    def test_acquired_insufficient_validation_is_representable(self):
        row = next(row for row in self.rows if row.gate_used and row.raw == "unvetoed")
        changed = replace(row, validation=None, raw="insufficientCoverage")
        self.assertTrue(changed.validation_acquired)
        self.assertEqual(len(changed.sources), 2)
        self.assertIn(".insufficientCoverage", g.row_literal(changed))
        # Covered-event count absent from a gate-only record is kept missing.
        gate_only = g.Measurement((8, 1), 3, None)
        self.assertEqual(g.measurement_literal(gate_only), "(some ⟨(some ⟨(8), 1⟩), 3, none⟩)")

    def test_count_targets_are_independently_frozen(self):
        changed = dict(self.campaign.claims["totals"])
        changed["exploration"] += 1
        self.assertIn("417", g.counts_literal(changed))
        self.assertNotEqual(g.counts_literal(changed),
                            g.counts_literal(self.campaign.claims["totals"]))
        for value in (-1, True, 416.0):
            with self.subTest(value=value), self.assertRaises(ValueError):
                g.natural(value)


if __name__ == "__main__":
    unittest.main()
