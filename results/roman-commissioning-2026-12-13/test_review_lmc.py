"""Small synthetic counterpart-history and input-budget regression tests."""
import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


SPEC = importlib.util.spec_from_file_location("roman_lmc_review_test", Path(__file__).with_name("review_lmc.py"))
review = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(review)


def table(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class ReviewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.lmc = self.root / "lmc"
        self.lmc.mkdir()
        row = {name: "synthetic" for name in review.REQUIRED}
        row.update(candidate_id="synthetic-1", ra_deg="80.5", dec_deg="-69.5", zero_jump_status="repeated_primary_pair",
                   block_a="0", block_b="1", discovery_delta_mag="0.3", validation_delta_mag="0.29", novelty_status="unverified")
        table(self.lmc / "candidates.csv", [row])
        (self.lmc / "summary.json").write_text(json.dumps({"candidate_records": 1, "candidate_sources": None}))

    def attempt(self, name, status, ra="80.5"):
        path = self.root / name
        path.mkdir()
        row = {"candidate_id": "synthetic-1", "ra_deg": ra, "dec_deg": "-69.5", "vsx_status": status,
               "vsx_matches": "1" if status == "matches" else "0",
               "vsx_nearest_arcsec": "1.83" if status == "matches" else "", "evidence_file": "sources/synthetic.json"}
        table(path / "catalog_triage.csv", [row])
        (path / "summary.json").write_text(json.dumps({"selected_candidates": 1, "completed_source_records": 1}))
        return path

    def test_success_survives_a_later_failure_with_auditable_sources(self):
        old, new = self.attempt("first", "matches"), self.attempt("retry", "error")
        fields, rows, summary = review.compose(self.lmc, [old, new])
        self.assertEqual(rows[0]["vsx_status"], "matches")
        self.assertEqual(rows[0]["vsx_latest_attempt_status"], "error")
        self.assertEqual(rows[0]["catalog_disposition"], "possible_known_variable_counterparts")
        self.assertEqual(rows[0]["novelty_status"], "not_established")
        self.assertEqual(rows[0]["discovery_delta_mag"], "0.3")
        self.assertEqual(json.loads(rows[0]["query_sources"])["vsx"]["source_id"], "vetting_1")
        self.assertEqual(len(json.loads(rows[0]["query_attempts"])), 2)
        self.assertEqual(summary["successful_queries_preserved_after_later_failure"], 1)
        self.assertIsNone(summary["source_campaign_candidate_count"])
        a, b = self.root / "a", self.root / "b"
        review.write_review(a, fields, rows, summary)
        review.write_review(b, *review.compose(self.lmc, [old, new]))
        for name in ("LMC_REVIEW.csv", "review_summary.json"):
            self.assertEqual((a / name).read_bytes(), (b / name).read_bytes())

    def test_latest_success_replaces_earlier_failed_query(self):
        failed, success = self.attempt("first", "error"), self.attempt("retry", "empty_success")
        _, rows, summary = review.compose(self.lmc, [failed, success])
        self.assertEqual(rows[0]["vsx_status"], "empty_success")
        self.assertEqual(rows[0]["catalog_disposition"], "no_match_in_completed_queries")
        self.assertEqual(summary["complete_catalog_sources"], 1)

    def test_coordinate_mismatch_cannot_attach_other_source_evidence(self):
        changed = self.attempt("changed", "matches", ra="80.51")
        with self.assertRaisesRegex(ValueError, "identity or coordinates changed"):
            review.compose(self.lmc, [changed])

    def test_oversized_csv_is_rejected_before_opening(self):
        path = self.root / "large.csv"
        path.write_bytes(b"x" * (review.CSV_CAP + 1))
        with patch.object(Path, "open", side_effect=AssertionError("must not open")):
            with self.assertRaisesRegex(ValueError, "bounded ordinary"):
                review.read_csv(path)


if __name__ == "__main__":
    unittest.main()
