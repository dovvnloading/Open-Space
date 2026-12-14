"""Tiny synthetic metadata and mocked requests; no catalog or network access."""
import importlib.util
import io
from pathlib import Path
import struct
import sys
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("cosmos_schema_probe_test", ROOT / "probe_cosmos_schema.py")
probe = importlib.util.module_from_spec(SPEC)
with patch.object(sys, "path", [str(ROOT), *sys.path]):
    SPEC.loader.exec_module(probe)


class SchemaProbeTests(unittest.TestCase):
    def test_fixed_product_is_selected_after_runner_validation(self):
        plan = {"products": [{"filename": "other.parquet", "size": 400},
                             {"filename": probe.PRODUCT, "size": 1000}]}
        with patch.object(probe.runner, "frozen_plan", return_value=plan) as validate, \
             patch.object(probe.runner, "sha", return_value="frozen-plan-hash"), \
             patch.object(probe, "fetch_footer", return_value=(b"footer", b"trailer")) as fetch, \
             patch.object(probe, "metadata_summary", return_value={"parquet_rows": 0}):
            result = probe.probe(ROOT, timeout=12)
        validate.assert_called_once_with(ROOT)
        self.assertEqual(fetch.call_args.args, (probe.ranges.API + "?product_name=" + probe.PRODUCT, 1000, 12))
        self.assertEqual(result["product"], probe.PRODUCT)
        self.assertEqual(result["plan_sha256"], "frozen-plan-hash")
        self.assertEqual(result["frozen_plan_products"], 910)
        self.assertFalse(result["full_product_checksum_verified"])

    def test_invalid_plan_or_absent_target_prevents_requests(self):
        for return_value, side_effect in [({"products": []}, None), (None, ValueError("plan checksum mismatch"))]:
            with self.subTest(plan=return_value), \
                 patch.object(probe.runner, "frozen_plan", return_value=return_value, side_effect=side_effect), \
                 patch.object(probe, "fetch_footer") as fetch:
                with self.assertRaises(ValueError):
                    probe.probe(ROOT)
                fetch.assert_not_called()

    def test_combined_budget_rejects_oversize_before_footer_request(self):
        trailer = struct.pack("<I", probe.MAX_METADATA - 7) + b"PAR1"
        with patch.object(probe.ranges, "exact_range", return_value=trailer) as retrieve:
            with self.assertRaisesRegex(ValueError, "512 KiB"):
                probe.fetch_footer("https://example.invalid", probe.MAX_METADATA + 100)
        self.assertEqual(retrieve.call_count, 1)

    def test_only_two_exact_metadata_ranges(self):
        footer = b"synthetic footer"
        trailer = struct.pack("<I", len(footer)) + b"PAR1"
        with patch.object(probe.ranges, "exact_range", side_effect=[trailer, footer]) as retrieve:
            self.assertEqual(probe.fetch_footer("https://example.invalid", 1000), (footer, trailer))
        self.assertEqual([call.args[1:4] for call in retrieve.call_args_list],
                         [(992, 999, 1000), (992 - len(footer), 991, 1000)])

    def test_row_count_and_missing_apertures_remain_explicit(self):
        class Schema(list):
            names = ["ra", "dec"]
            metadata = {b"roman.meta.telescope": b"ROMAN"}

        schema = Schema([SimpleNamespace(name="ra", metadata={b"unit": b"None"}),
                         SimpleNamespace(name="dec", metadata=None)])
        arrow, parquet = ModuleType("pyarrow"), ModuleType("pyarrow.parquet")
        arrow.parquet = parquet
        for count in (0, 3):
            inspected = []

            def parse(stream):
                self.assertIsInstance(stream, io.BytesIO)
                inspected.append(stream.getvalue())
                return SimpleNamespace(schema_arrow=schema,
                                       metadata=SimpleNamespace(num_rows=count, num_row_groups=1))

            parquet.ParquetFile = parse
            with self.subTest(rows=count), patch.dict(sys.modules, {"pyarrow": arrow, "pyarrow.parquet": parquet}):
                result = probe.metadata_summary(b"footer", b"trailer")
            self.assertEqual(inspected, [b"PAR1footertrailer"])
            self.assertEqual(result["parquet_rows"], count)
            self.assertEqual(result["empty_catalog"], count == 0)
            self.assertEqual(result["column_names"], ["ra", "dec"])
            self.assertEqual(result["field_units"], {"ra": "None", "dec": None})
            self.assertEqual(result["missing_aperture_columns"], list(probe.APERTURE_COLUMNS))


if __name__ == "__main__":
    unittest.main()
