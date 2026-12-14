"""Synthetic boundary checks; no archive traffic or observational inputs."""
import csv
import importlib.util
import io
from pathlib import Path
import tempfile
import unittest

SPEC = importlib.util.spec_from_file_location("roman_lmc_runner", Path(__file__).with_name("run_lmc.py"))
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


class BoundedLmcExecutionTests(unittest.TestCase):
    def test_budget_counts_all_streams_and_never_reads_past_limit(self):
        streams = [io.BytesIO(b"abcdef"), io.BytesIO(b"uvwxyz")]
        budget = runner.ByteBudget(lambda: streams.pop(0), maximum=8)
        first, second = budget.open(), budget.open()
        self.assertEqual(first.read(6), b"abcdef")
        self.assertEqual(second.read(6), b"uv")
        with self.assertRaisesRegex(ValueError, "budget exhausted"):
            second.read(1)
        self.assertEqual(budget.transferred, 8)

    def test_failed_partial_read_consumes_its_reservation(self):
        class Interrupted(io.BytesIO):
            def read(self, size=-1):
                super().read(3)
                raise OSError("synthetic interrupted response")

        streams = [Interrupted(b"abcdef"), io.BytesIO(b"uvwxyz")]
        budget = runner.ByteBudget(lambda: streams.pop(0), maximum=8)
        first, second = budget.open(), budget.open()
        with self.assertRaises(OSError):
            first.read(6)
        self.assertEqual(second.read(6), b"uv")
        self.assertEqual(budget.reserved_bytes, 8)
        self.assertEqual(budget.transferred, 2)
        with self.assertRaisesRegex(ValueError, "budget exhausted"):
            second.read(1)

    def test_compact_candidates_stops_at_limit_and_keeps_header_when_empty(self):
        with tempfile.TemporaryDirectory() as directory:
            source, target = Path(directory) / "all.csv", Path(directory) / "short.csv"
            source.write_text("candidate_id,ra_deg,dec_deg\n" + "".join(f"s{i},1,2\n" for i in range(30)))
            self.assertEqual(runner.compact_candidates(source, target), 25)
            with target.open() as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 25)
            source.write_text("candidate_id,ra_deg,dec_deg\n")
            self.assertEqual(runner.compact_candidates(source, target), 0)
            self.assertEqual(target.read_text().strip(), "candidate_id,ra_deg,dec_deg")


if __name__ == "__main__":
    unittest.main()
