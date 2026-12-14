"""Offline regression tests; tiny synthetic CSVs, no astronomical input data.

Run: python -m unittest discover -s results/roman-commissioning-2026-12-13 -p test_vet_catalogs.py
Catalog services and the shared atomic writer are stubbed to isolate this script.
"""

import contextlib
import csv
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import Mock, patch


SCRIPT = Path(__file__).with_name("vet_catalogs.py")


def load_script():
    catalogs = types.ModuleType("open_space.variable_catalog")
    catalogs.__file__ = __file__
    catalogs.CONE_TABLES = {"example": ("synthetic/table", "id,ra,dec")}
    catalogs.MAX_ROWS = 10
    catalogs.VIZIER = "https://example.invalid/catalog"
    catalogs.search = Mock(side_effect=AssertionError("Unexpected catalog query"))
    tess = types.ModuleType("open_space.tess_archive")

    def atomic_bytes(path, raw):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)

    tess.atomic_bytes = atomic_bytes
    package = types.ModuleType("open_space")
    package.variable_catalog = catalogs
    spec = importlib.util.spec_from_file_location("roman_test_vet_catalogs", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, {
        "open_space": package,
        "open_space.variable_catalog": catalogs,
        "open_space.tess_archive": tess,
    }), patch.object(sys, "path", sys.path.copy()):
        spec.loader.exec_module(module)
    return module


class CandidateVettingTests(unittest.TestCase):
    def setUp(self):
        self.module = load_script()
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.input = self.root / "candidates.csv"
        self.output = self.root / "vetting"
        self.output.mkdir()
        self.args = types.SimpleNamespace(input=self.input, start=0, limit=None, workers=1)
        self.recorder = self.module.TransportRecorder(self.output, timeout=1)

    def run_candidates(self):
        with patch.object(self.module, "git_revision", return_value="synthetic"), \
                patch.object(self.module, "urlopen", side_effect=AssertionError("Network forbidden")), \
                contextlib.redirect_stdout(io.StringIO()):
            return self.module.candidate_run(self.args, self.output, self.recorder)

    def test_header_only_screen_output_is_recorded_without_queries(self):
        self.input.write_text("candidate_id,ra_deg,dec_deg,filters_passing,n_filters_passing\n")
        self.assertEqual(self.run_candidates(), 0)
        self.module.vc.search.assert_not_called()
        summary = json.loads((self.output / "summary.json").read_text())
        self.assertEqual(summary["selected_candidates"], 0)
        self.assertEqual(summary["completed_source_records"], 0)
        self.assertEqual(summary["catalog_triage_counts"], {})
        self.assertTrue(summary["complete_selection"])
        with (self.output / "catalog_triage.csv").open() as handle:
            reader = csv.DictReader(handle)
            self.assertIn("candidate_id", reader.fieldnames)
            self.assertEqual(list(reader), [])

    def test_empty_slice_of_nonempty_input_still_fails(self):
        self.input.write_text("candidate_id,ra_deg,dec_deg\nsynthetic,150.2,2.3\n")
        self.args.start = 1
        with self.assertRaisesRegex(ValueError, "check start and limit"):
            self.run_candidates()
        self.module.vc.search.assert_not_called()
        self.assertFalse((self.output / "summary.json").exists())

    def test_cosmos_columns_allow_absent_optional_period(self):
        self.input.write_text(
            "candidate_id,ra_deg,dec_deg,filters_passing,n_filters_passing\n"
            "synthetic,150.2,2.3,F062,1\n"
        )
        _, rows = self.module.read_candidates(self.input)
        self.assertEqual(rows[0]["candidate_id"], "synthetic")
        self.assertEqual(rows[0]["ra_deg"], 150.2)
        self.assertIsNone(rows[0]["period_days"])

    def test_malformed_rows_raise_a_reportable_validation_error(self):
        for row in ("synthetic,150.2", "synthetic,150.2,2.3,unexpected"):
            with self.subTest(row=row):
                self.input.write_text("candidate_id,ra_deg,dec_deg\n" + row + "\n")
                with self.assertRaisesRegex(ValueError, "Malformed candidate CSV at row 2"):
                    self.module.read_candidates(self.input)

    def test_failed_query_remains_incomplete_on_resume(self):
        self.input.write_text("candidate_id,ra_deg,dec_deg\nsynthetic,150.2,2.3\n")
        self.module.vc.search.side_effect = None
        self.module.vc.search.return_value = {
            "status": "incomplete",
            "example": {"status": "error", "error": "Synthetic outage", "matches": []},
        }
        self.assertEqual(self.run_candidates(), 2)
        self.assertEqual(self.run_candidates(), 2)
        self.module.vc.search.assert_called_once()
        summary = json.loads((self.output / "summary.json").read_text())
        self.assertEqual(summary["catalog_triage_counts"], {"incomplete_queries": 1})
        evidence = json.loads(next((self.output / "sources").glob("*.json")).read_text())
        self.assertEqual(evidence["novelty_status"], "not_established")
        self.assertEqual(evidence["catalogs"]["example"]["query_outcome"], "error")

    def test_changed_input_cannot_reuse_a_completed_output(self):
        self.input.write_text("candidate_id,ra_deg,dec_deg\n")
        self.assertEqual(self.run_candidates(), 0)
        before = (self.output / "summary.json").read_bytes()
        self.input.write_text("candidate_id,ra_deg,dec_deg\nsynthetic,150.2,2.3\n")
        with self.assertRaisesRegex(ValueError, "Changed inputs/code/selection"):
            self.run_candidates()
        self.module.vc.search.assert_not_called()
        self.assertEqual((self.output / "summary.json").read_bytes(), before)

    def test_incomplete_preserved_field_snapshot_is_not_overwritten(self):
        paths = {"rows_file": "example.csv", "receipt_file": "receipts/example.json",
                 "response_file": "receipts/example.response"}
        for missing in paths:
            with self.subTest(missing=missing):
                for key, filename in paths.items():
                    path = self.output / filename
                    path.parent.mkdir(parents=True, exist_ok=True)
                    if key == missing:
                        path.unlink(missing_ok=True)
                    else:
                        path.write_text("synthetic fixture\n")
                report = {"catalogs": {"example": {
                    "status": "ok", "rows": 1, "rows_file": paths["rows_file"],
                    "transport": {k: paths[k] for k in ("receipt_file", "response_file")},
                }}}
                report_path = self.output / "field_reference.json"
                report_path.write_text(json.dumps(report))
                before = report_path.read_bytes()
                with patch.object(self.recorder, "retrieve", side_effect=AssertionError("No queries")) as retrieve:
                    with self.assertRaisesRegex(ValueError, f"evidence incomplete.*{missing}"):
                        self.module.field_run(self.output, self.recorder)
                    retrieve.assert_not_called()
                self.assertEqual(report_path.read_bytes(), before)

    def test_field_replay_error_preserves_success_and_unvisited_entries(self):
        entries = {}
        for key in ("example", "gaia_sources"):
            paths = {"rows_file": f"{key}.csv", "receipt_file": f"receipts/{key}.json",
                     "response_file": f"receipts/{key}.response"}
            for filename in paths.values():
                path = self.output / filename
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("synthetic fixture\n")
            entries[key] = {"status": "ok", "rows": 1, "rows_file": paths["rows_file"],
                            "transport": {k: paths[k] for k in ("receipt_file", "response_file")}}
        report_path = self.output / "field_reference.json"
        report_path.write_text(json.dumps({"catalogs": entries}))
        snapshots = []
        save_json = self.module.save_json

        def capture_save(path, value):
            snapshots.append(json.loads(json.dumps(value)))
            save_json(path, value)

        with patch.object(self.recorder, "retrieve", side_effect=ValueError("Synthetic checksum mismatch")), \
                patch.object(self.recorder, "receipt", return_value={"transport_status": "ok"}), \
                patch.object(self.module, "save_json", side_effect=capture_save), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(self.module.field_run(self.output, self.recorder), 2)
        self.assertEqual(snapshots[0]["catalogs"], entries)
        self.assertEqual(snapshots[0]["last_attempt_status"], "in_progress")
        saved = json.loads(report_path.read_text())
        self.assertEqual(saved["catalogs"], entries)
        self.assertEqual(saved["last_attempt_status"], "incomplete")
        self.assertEqual([x["catalog"] for x in saved["retry_failures"]], ["example", "gaia_sources"])
        self.assertTrue(all(x["error"] == "Synthetic checksum mismatch" for x in saved["retry_failures"]))


if __name__ == "__main__":
    unittest.main()
