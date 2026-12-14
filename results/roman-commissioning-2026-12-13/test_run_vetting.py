"""Synthetic bounded-vetting tests; no real counterparts or network queries."""
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import Mock, patch
from urllib.error import HTTPError, URLError


ROOT = Path(__file__).resolve().parent


def module(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / filename)
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    return loaded


runner = module("roman_vetting_runner", "run_vetting.py")
fixtures = module("roman_vetting_test_helpers", "test_vet_catalogs.py")


class VettingRunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_oversized_input_fails_before_candidate_parsing(self):
        path = self.root / "candidates.csv"
        path.write_bytes(b"x" * (runner.INPUT_LIMIT + 1))
        vet = types.SimpleNamespace(read_candidates=Mock(side_effect=AssertionError("must not parse")))
        with self.assertRaisesRegex(ValueError, "byte cap"):
            runner.validate_input(path, vet)
        vet.read_candidates.assert_not_called()

    def test_more_than_25_candidates_fails_before_queries(self):
        path = self.root / "candidates.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["candidate_id", "ra_deg", "dec_deg"])
            writer.writerows((f"synthetic-{i}", 10, 20) for i in range(26))
        vet = fixtures.load_script()
        with self.assertRaisesRegex(ValueError, "at most 25"):
            runner.validate_input(path, vet)
        vet.vc.search.assert_not_called()

    def test_retry_filter_preserves_values_and_selects_only_pinned_ids(self):
        source = self.root / "original.csv"
        source.write_text("candidate_id,ra_deg,dec_deg\nsynthetic-a,10.1,20.1\nsynthetic-b,10.2,20.2\nsynthetic-c,10.3,20.3\n")
        plan = {"candidate_file_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "candidate_rows": 3, "query_rows": 2, "retry_ids": ["synthetic-c", "synthetic-a"]}
        destination = self.root / "retry.csv"
        report = runner.filter_retry_input(source, plan, destination)
        with destination.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([row["candidate_id"] for row in rows], plan["retry_ids"])
        self.assertEqual(rows[0]["ra_deg"], "10.3")
        self.assertEqual(report["source_candidate_rows"], 3)
        self.assertEqual(report["query_rows"], 2)
        for invalid in (["synthetic-a", "missing"], ["synthetic-a", "synthetic-a"]):
            with self.assertRaisesRegex(ValueError, "distinct measured"):
                runner.filter_retry_input(source, {**plan, "retry_ids": invalid}, destination)

    def test_worker_limit_is_enforced_before_helper_loading(self):
        with patch.object(runner, "load_vet", side_effect=AssertionError("Helper must not load")) as load:
            self.assertEqual(runner.run(self.root / "unused.csv", self.root / "run", self.root / "packet", workers=4), 1)
        load.assert_not_called()
        status = json.loads((self.root / "packet" / "status.json").read_text())
        self.assertIn("worker limit", status["error"])

    def test_http_error_body_obeys_query_and_global_byte_caps(self):
        error = HTTPError("https://example.invalid", 503, "unavailable", {}, io.BytesIO(b"abcdefgh"))
        budget = runner.QueryBudget(Mock(side_effect=error), maximum=8, query_limit=4)
        with self.assertRaises(HTTPError) as caught:
            budget.open("https://example.invalid")
        self.assertEqual(caught.exception.read(100), b"abcd")
        self.assertEqual(budget.read_bytes, 4)
        self.assertEqual(budget.reserved, 4)
        caught.exception.close()

    def test_failed_queries_cannot_exceed_reserved_total_budget(self):
        opener = Mock(side_effect=URLError("synthetic failure"))
        budget = runner.QueryBudget(opener, maximum=8, query_limit=4)
        for _ in range(2):
            with self.assertRaises(URLError):
                budget.open("https://example.invalid")
        with self.assertRaisesRegex(ValueError, "budget exhausted"):
            budget.open("https://example.invalid")
        self.assertEqual(opener.call_count, 2)
        self.assertEqual(budget.reserved, 8)

    def test_proposals_are_capped_and_never_accepted_as_associations(self):
        sources = self.root / "sources"
        sources.mkdir()
        for source in range(3):
            catalogs = {key: {"status": "ok", "matches": []} for key in runner.CATALOGS}
            catalogs["vsx"]["matches"] = [
                {"source_id": f"synthetic-{index}", "separation_arcsec": source * 1000 + index,
                 "ra_deg": 10, "dec_deg": 20, "class": "synthetic"}
                for index in range(120)
            ]
            (sources / f"{source}.json").write_text(json.dumps({
                "candidate": {"candidate_id": f"candidate-{source}"}, "catalogs": catalogs
            }))
        rows, total, invalid = runner.proposal_rows(self.root)
        self.assertEqual(total, 360)
        self.assertEqual(invalid, 0)
        self.assertEqual(len(rows), 200)
        self.assertEqual(sum(row["candidate_id"] == "candidate-0" for row in rows), 100)
        self.assertTrue(all(row["association_status"] == "not_automatically_accepted" for row in rows))
        self.assertEqual(rows[0]["separation_arcsec"], 0)

    def test_header_only_input_executes_existing_noop_without_network(self):
        input_path = self.root / "candidates.csv"
        input_path.write_text("candidate_id,ra_deg,dec_deg\n")
        vet = fixtures.load_script()
        vet.CORE = tuple(sorted(runner.CATALOGS))
        vet.vc.CONE_TABLES = {key: ("synthetic/" + key, "id,ra,dec") for key in vet.CORE}
        vet.vc.retrieve = Mock(side_effect=AssertionError("Network forbidden"))
        vet.vc._tic_catalog = Mock(side_effect=AssertionError("Bulk catalogs forbidden"))
        opener = Mock(side_effect=AssertionError("Network forbidden"))
        vet.urlopen = opener
        output = self.root / "packet"
        with patch.object(runner, "load_vet", return_value=vet), \
                patch.object(vet, "git_revision", return_value="synthetic"):
            self.assertEqual(runner.run(input_path, self.root / "run", output), 0)
        opener.assert_not_called()
        vet.vc.search.assert_not_called()
        status = json.loads((output / "status.json").read_text())
        self.assertEqual(status["scientific_status"], "no_candidate_rows_no_queries")
        self.assertEqual(status["novelty_status"], "not_established")
        self.assertEqual(status["associations_accepted"], 0)
        self.assertEqual(status["response_bytes_read"], 0)
        self.assertLessEqual(sum(path.stat().st_size for path in output.iterdir()), runner.PACKET_LIMIT)

    def test_measured_row_uses_only_capped_cone_transport_and_keeps_proposals(self):
        input_path = self.root / "candidates.csv"
        input_path.write_text("candidate_id,ra_deg,dec_deg\nsynthetic-candidate,10,20\n")
        vet = fixtures.load_script()
        vet.CORE = tuple(sorted(runner.CATALOGS))
        vet.vc.CONE_TABLES = {key: ("synthetic/" + key, "id,ra,dec") for key in vet.CORE}
        vet.vc.retrieve = Mock(side_effect=AssertionError("Unbounded transport forbidden"))
        vet.vc._tic_catalog = Mock(side_effect=AssertionError("Bulk catalogs forbidden"))

        class Response(io.BytesIO):
            status = 200
            headers = {"Content-Type": "text/tab-separated-values"}

        body = b"synthetic transport fixture"
        opener = Mock(side_effect=lambda *args, **kwargs: Response(body))
        vet.urlopen = opener

        def search(ra, dec, cache, radius_arcsec, **kwargs):
            self.assertNotIn("tic_id", kwargs)
            result = {"status": "ok"}
            for key, (table, columns) in vet.vc.CONE_TABLES.items():
                url = vet.query_url(table, columns, ra, dec, radius_arcsec, vet.vc.MAX_ROWS)
                raw, _ = vet.vc.retrieve(url, Path(cache) / "variable-catalog", "text/tab-separated-values")
                self.assertEqual(raw, body)
                result[key] = {"status": "ok", "matches": ([{
                    "source_id": "synthetic-counterpart", "name": "fabricated",
                    "ra_deg": ra, "dec_deg": dec, "separation_arcsec": 0.1,
                }] if key == "vsx" else [])}
            return result

        vet.vc.search = search
        output, run = self.root / "packet", self.root / "run"
        with patch.object(runner, "load_vet", return_value=vet), \
                patch.object(vet, "git_revision", return_value="synthetic"):
            self.assertEqual(runner.run(input_path, run, output, workers=1), 0)
        self.assertEqual(opener.call_count, 3)
        provenance = json.loads((output / "provenance.json").read_text())
        self.assertEqual(provenance["workers"], 1)
        self.assertEqual(json.loads((run / "evidence" / "configuration.json").read_text())["workers"], 1)
        self.assertEqual(provenance["response_bytes_read"], 3 * len(body))
        self.assertEqual(provenance["requests_started"], 3)
        with (output / "counterpart_proposals.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["association_status"], "not_automatically_accepted")
        receipts = list((run / "evidence" / "receipts").rglob("*.transport.json"))
        self.assertEqual(len(receipts), 3)
        self.assertTrue(all(json.loads(path.read_text())["response_read_limit_bytes"] == runner.QUERY_LIMIT
                            for path in receipts))

    def test_endpoint_is_pinned_in_provenance_and_candidate_configuration(self):
        input_path = self.root / "candidates.csv"
        input_path.write_text("candidate_id,ra_deg,dec_deg\n")
        vet = fixtures.load_script()
        vet.CORE = tuple(sorted(runner.CATALOGS))
        vet.vc.CONE_TABLES = {key: ("synthetic/" + key, "id,ra,dec") for key in vet.CORE}
        vet.vc.retrieve = Mock(side_effect=AssertionError("Network forbidden"))
        vet.vc._tic_catalog = Mock(side_effect=AssertionError("Bulk catalogs forbidden"))
        vet.urlopen = Mock(side_effect=AssertionError("Network forbidden"))
        original_endpoint = vet.vc.VIZIER
        output, run = self.root / "packet", self.root / "run"
        with patch.object(runner, "load_vet", return_value=vet), \
                patch.object(vet, "git_revision", return_value="synthetic"):
            self.assertEqual(runner.run(input_path, run, output, runner.VIZIER_CDS), 0)
        provenance = json.loads((output / "provenance.json").read_text())
        configuration = json.loads((run / "evidence" / "configuration.json").read_text())
        self.assertEqual(provenance["vizier_url"], runner.VIZIER_CDS)
        self.assertEqual(configuration["vizier_url"], runner.VIZIER_CDS)
        self.assertEqual(vet.vc.VIZIER, original_endpoint)
        vet.vc.VIZIER = runner.VIZIER_CFA
        args = types.SimpleNamespace(input=run / "evidence" / "input_candidates.csv", start=0, limit=None, workers=3)
        with self.assertRaisesRegex(ValueError, "Changed inputs/code/selection"):
            vet.candidate_run(args, run / "evidence", vet.TransportRecorder(run / "evidence", 20))
        vet.vc.search.assert_not_called()


if __name__ == "__main__":
    unittest.main()
