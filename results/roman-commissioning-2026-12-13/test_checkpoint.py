"""Synthetic checks for the bounded, offline recovery entry point."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("roman_checkpoint", ROOT / "verify_checkpoint.py")
checkpoint = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(checkpoint)


class CheckpointTests(unittest.TestCase):
    def test_oversized_metadata_is_rejected_before_open(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "large.json"
            path.write_bytes(b"x" * (checkpoint.MAX_BYTES + 1))
            with patch.object(Path, "open", side_effect=AssertionError("must not open")):
                with self.assertRaisesRegex(ValueError, "bounded metadata"):
                    checkpoint.read_small(path)

    def test_manifest_cannot_redirect_reader_to_a_dataset(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "checkpoint.json").write_text(json.dumps({
                "metadata_sha256": {"huge.parquet": "0" * 64}
            }))
            with self.assertRaisesRegex(ValueError, "six allowed"):
                checkpoint.verify(root)


if __name__ == "__main__":
    unittest.main()
