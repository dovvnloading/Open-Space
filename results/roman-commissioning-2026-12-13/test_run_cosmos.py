"""Tiny synthetic runner tests; no archive calls or observational files."""
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("roman_cosmos_runner", ROOT / "run_cosmos.py")
runner = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(runner)


class Response(io.BytesIO):
    status = 200
    headers = {}


class CosmosRunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_plan_change_is_rejected_before_any_request(self):
        plan = self.root / "cosmos_catalog_plan.json"
        plan.write_text(json.dumps({"count": 0, "expected_bytes": 0, "products": []}))
        (self.root / "acquisition_summary.json").write_text(json.dumps({
            "plan_sha256": hashlib.sha256(plan.read_bytes()).hexdigest()
        }))
        with patch.object(runner, "urlopen", side_effect=AssertionError("Network forbidden")):
            with self.assertRaisesRegex(ValueError, "frozen 910-product"):
                runner.frozen_plan(self.root)

    def test_retry_response_reservations_respect_total_budget(self):
        budget = runner.TransferBudget(limit=9)
        with patch.object(runner, "urlopen", return_value=Response(b"12345")) as request, \
                patch.object(runner.time, "sleep"):
            with self.assertRaisesRegex(RuntimeError, "budget exhausted"):
                budget.fetch("https://example.invalid/product", expected_size=4)
        self.assertEqual(request.call_count, 1)
        self.assertEqual(budget.reserved_bytes, 5)
        self.assertEqual(budget.read_bytes, 5)

    def test_successful_transport_releases_unused_reservation(self):
        budget = runner.TransferBudget(limit=5)
        with patch.object(runner, "urlopen", return_value=Response(b"1234")):
            body, receipt = budget.fetch("https://example.invalid/product", expected_size=4)
        self.assertEqual(body, b"1234")
        self.assertTrue(receipt["complete"])
        self.assertEqual(budget.reserved_bytes, 4)

    def test_twelve_workers_keep_the_shared_budget_and_reject_a_thirteenth(self):
        acquire = types.SimpleNamespace(ROOT=self.root, download_one=lambda *args: None)
        with self.assertRaisesRegex(ValueError, "between 1 and 12"):
            runner.download(acquire, {"products": []}, self.root / "unused", workers=13)
        self.assertFalse((self.root / "unused").exists())
        budget = runner.TransferBudget(limit=60)

        def retrieve(_):
            try:
                return budget.fetch("https://example.invalid/product", expected_size=4)[1]["complete"]
            except RuntimeError as exc:
                self.assertIn("budget exhausted", str(exc))
                return False

        with patch.object(runner, "urlopen", side_effect=lambda *args, **kwargs: Response(b"1234")):
            with ThreadPoolExecutor(max_workers=runner.MAX_WORKERS) as pool:
                outcomes = list(pool.map(retrieve, range(24)))
        self.assertEqual(runner.MAX_WORKERS, 12)
        self.assertTrue(any(outcomes))
        self.assertFalse(all(outcomes))
        self.assertEqual(budget.read_bytes, 4 * sum(outcomes))
        self.assertLessEqual(budget.read_bytes, budget.reserved_bytes)
        self.assertLessEqual(budget.reserved_bytes, 60)

    def test_failed_acquisition_stops_after_one_worker_batch(self):
        requested = []

        def retrieve(product, cache):
            requested.append(product["filename"])
            return {"filename": product["filename"], "complete": False}

        acquire = types.SimpleNamespace(ROOT=self.root, download_one=retrieve)
        plan = {"products": [{"filename": str(i)} for i in range(8)]}
        with self.assertRaisesRegex(RuntimeError, "no photometry screened"):
            runner.download(acquire, plan, self.root / "cache", workers=2)
        self.assertEqual(len(requested), 2)
        saved = json.loads((self.root / "cosmos_download_manifest.json").read_text())
        self.assertEqual(saved["attempted"], 2)
        self.assertEqual(saved["complete"], 0)

    def test_packet_preserves_full_counts_but_limits_published_candidates(self):
        evidence, target = self.root / "evidence", self.root / "packet"
        evidence.mkdir()
        (evidence / "summary.json").write_text(json.dumps({
            "candidate_records": 40, "unique_candidates": None,
            "scientific_status": "partial synthetic test; not an observation"
        }))
        with (evidence / "candidates.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["candidate_id", "ra_deg", "dec_deg", "ranking_z"])
            writer.writeheader()
            for index in range(40):
                writer.writerow(dict(candidate_id=f"synthetic-{index:03d}", ra_deg=0, dec_deg=0, ranking_z=index))
        status = runner.publish(evidence, target, {"synthetic": True}, [{
            "filename": "synthetic.parquet", "bytes": 4, "sha256": "0" * 64
        }])
        summary = json.loads((target / "summary.json").read_text())
        self.assertEqual(status["candidate_records"], 40)
        self.assertIsNone(summary["unique_candidates"])
        self.assertTrue(summary["published_candidates_truncated"])
        with (target / "candidates.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 25)
        self.assertEqual(rows[0]["candidate_id"], "synthetic-039")
        self.assertLessEqual(sum(p.stat().st_size for p in target.iterdir()), runner.PACKET_LIMIT)


if __name__ == "__main__":
    unittest.main()
