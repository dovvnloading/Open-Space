"""Offline recovery/provenance regression tests using tiny synthetic byte strings.

Run: python -m unittest discover -s results/roman-commissioning-2026-12-13 -p test_acquire.py
No archive requests or observational catalogs are opened by these tests.
"""
from __future__ import annotations

import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock
import urllib.parse


HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COSMOS = load("roman_acquire_test_subject", HERE / "acquire.py")
LMC = load("roman_lmc_acquire_test_subject", HERE / "lmc" / "acquire_lmc.py")
ORIGINAL = b"PAR1old!PAR1"
CHANGED = b"PAR1new!PAR1"
NAME = "synthetic_cat.parquet"


class Response(io.BytesIO):
    status = 200
    headers = {}


class AcquisitionRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "repo" / "results" / "campaign"
        self.cache = Path(self.temp.name) / "external-cache"
        self.cache.mkdir()
        self.product = {"filename": NAME, "size": len(ORIGINAL), "dataset": "synthetic"}
        self.row = {"fileSetName": "synthetic", "product": self.product}
        for module in (COSMOS, LMC):
            patch = mock.patch.object(module, "ROOT", self.root)
            patch.start()
            self.addCleanup(patch.stop)

    def seed(self, module, cached=None):
        sha = hashlib.sha256(ORIGINAL).hexdigest()
        query = urllib.parse.urlencode({"product_name": NAME})
        receipt = {"dataset": "synthetic", "expected_bytes": len(ORIGINAL),
                   "bytes": len(ORIGINAL), "status": 200}
        if module is COSMOS:
            path = self.root / "receipts" / "catalogs" / (NAME + ".json")
            receipt.update(filename=NAME, complete=True, sha256=sha,
                           url=COSMOS.API + "retrieve_product?" + query)
        else:
            path = self.root / "receipts" / (NAME + ".json")
            receipt.update(product_name=NAME, outcome="retrieved", raw_sha256=sha,
                           url=LMC.API + "?" + query)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(receipt))
        if cached is not None:
            (self.cache / NAME).write_bytes(cached)
        return path, path.read_bytes()

    def transport(self, module, body):
        if module is COSMOS:
            receipt = {"complete": True, "bytes": len(body),
                       "sha256": hashlib.sha256(body).hexdigest(), "status": 200}
            return mock.patch.object(module, "fetch_bytes", return_value=(body, receipt))
        return mock.patch.object(module.urllib.request, "urlopen", return_value=Response(body))

    def fetch(self, module):
        return (module.download_one(self.product, self.cache) if module is COSMOS
                else module.fetch(self.row, self.cache))

    def test_changed_archive_cannot_replace_a_missing_pinned_cache(self):
        for module in (COSMOS, LMC):
            with self.subTest(module=module.__name__):
                receipt_path, original_receipt = self.seed(module)
                with self.transport(module, CHANGED):
                    receipt = self.fetch(module)
                self.assertFalse(receipt.get("complete", receipt.get("outcome") == "retrieved"))
                self.assertFalse((self.cache / NAME).exists())
                self.assertEqual(receipt_path.read_bytes(), original_receipt)
                self.assertTrue(receipt_path.with_suffix(".retry.json").exists())
                self.assertEqual(receipt["pinned_sha256"], hashlib.sha256(ORIGINAL).hexdigest())

    def test_identical_bytes_restore_cache_then_skip_network(self):
        for module in (COSMOS, LMC):
            with self.subTest(module=module.__name__):
                (self.cache / NAME).unlink(missing_ok=True)
                receipt_path, original_receipt = self.seed(module)
                with self.transport(module, ORIGINAL) as request:
                    receipt = self.fetch(module)
                    self.assertEqual(request.call_count, 1)
                self.assertTrue(receipt.get("complete", receipt.get("outcome") == "retrieved"))
                self.assertEqual((self.cache / NAME).read_bytes(), ORIGINAL)
                self.assertEqual(receipt_path.read_bytes(), original_receipt)
                with self.transport(module, CHANGED) as request:
                    self.fetch(module)
                    request.assert_not_called()

    def test_lmc_summary_excludes_bytes_from_failed_hash_restoration(self):
        self.seed(LMC)
        (self.root / "selection.json").write_text(json.dumps({"rows": [self.row]}))
        with self.transport(LMC, CHANGED), mock.patch("sys.argv", [
            "acquire_lmc.py", "--cache", str(self.cache), "--workers", "1"
        ]), mock.patch("sys.stdout", new=io.StringIO()):
            with self.assertRaises(SystemExit) as failure:
                LMC.main()
        self.assertEqual(failure.exception.code, 1)
        summary = json.loads((self.root / "acquisition_summary.json").read_text())
        self.assertEqual(summary, {"selected": 1, "retrieved": 0, "failed": 1, "bytes": 0})

    def test_corrupt_cache_is_not_silently_replaced(self):
        for module in (COSMOS, LMC):
            with self.subTest(module=module.__name__):
                receipt_path, original_receipt = self.seed(module, cached=CHANGED)
                with self.transport(module, ORIGINAL) as request:
                    with self.assertRaisesRegex(RuntimeError, "pinned checksum"):
                        self.fetch(module)
                    request.assert_not_called()
                self.assertEqual((self.cache / NAME).read_bytes(), CHANGED)
                self.assertEqual(receipt_path.read_bytes(), original_receipt)

    def test_changed_selection_cannot_reuse_a_receipt(self):
        for module in (COSMOS, LMC):
            with self.subTest(module=module.__name__):
                self.product["size"] = len(ORIGINAL)
                self.seed(module)
                self.product["size"] += 1
                with self.transport(module, ORIGINAL) as request:
                    with self.assertRaisesRegex(RuntimeError, "Frozen product receipt mismatch"):
                        self.fetch(module)
                    request.assert_not_called()

    def test_unsafe_filenames_fail_before_io(self):
        self.product["filename"] = "../escape.parquet"
        for module in (COSMOS, LMC):
            with self.subTest(module=module.__name__), self.transport(module, ORIGINAL) as request:
                with self.assertRaisesRegex(ValueError, "Unsafe product filename"):
                    self.fetch(module)
                request.assert_not_called()

    def test_failed_query_can_retry_without_losing_failed_bytes(self):
        payload = {"program": "synthetic"}
        failed_body = b"temporary archive failure"
        failed_receipt = {"url": COSMOS.API + "search", "payload": payload,
                          "complete": False, "sha256": COSMOS.digest(failed_body)}
        receipt_dir = self.root / "receipts"
        receipt_dir.mkdir(parents=True)
        (receipt_dir / "sample.response.json").write_bytes(failed_body)
        (receipt_dir / "sample.receipt.json").write_text(json.dumps(failed_receipt))
        body = b'{"results": []}'
        receipt = dict(failed_receipt, complete=True, sha256=COSMOS.digest(body))
        with mock.patch.object(COSMOS, "fetch_bytes", return_value=(body, receipt)) as request:
            self.assertEqual(COSMOS.query("sample", "search", payload), {"results": []})
            request.assert_called_once()
        saved = receipt_dir / ("sample.failed-" + COSMOS.digest(failed_body))
        self.assertEqual(Path(str(saved) + ".response.json").read_bytes(), failed_body)
        self.assertEqual(json.loads(Path(str(saved) + ".receipt.json").read_text()), failed_receipt)

    def test_failed_query_does_not_authorize_changed_inputs(self):
        payload = {"program": "synthetic"}
        body = b"temporary archive failure"
        receipt_dir = self.root / "receipts"
        receipt_dir.mkdir(parents=True)
        (receipt_dir / "sample.response.json").write_bytes(body)
        (receipt_dir / "sample.receipt.json").write_text(json.dumps({
            "url": COSMOS.API + "search", "payload": payload,
            "complete": False, "sha256": COSMOS.digest(body)}))
        with mock.patch.object(COSMOS, "fetch_bytes") as request:
            with self.assertRaisesRegex(RuntimeError, "Frozen query receipt mismatch"):
                COSMOS.query("sample", "search", {"program": "changed"})
            request.assert_not_called()


if __name__ == "__main__":
    unittest.main()
