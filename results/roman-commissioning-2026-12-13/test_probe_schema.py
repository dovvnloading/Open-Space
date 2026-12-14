"""Mocked byte-range checks: no real HTTP requests and no source rows."""
import importlib.util
import io
from pathlib import Path
import struct
import unittest
from unittest.mock import patch


SPEC = importlib.util.spec_from_file_location("roman_schema_probe_test", Path(__file__).parent / "lmc" / "probe_schema.py")
probe = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(probe)


class Response(io.BytesIO):
    def __init__(self, body, status=206, content_range=None, content_length=None):
        super().__init__(body)
        self.status = status
        self.headers = {}
        if content_range is not None:
            self.headers["Content-Range"] = content_range
        if content_length is not None:
            self.headers["Content-Length"] = str(content_length)
        self.read_calls = []

    def read(self, size=-1):
        self.read_calls.append(size)
        if self.status == 200:
            raise AssertionError("HTTP 200 body must never be read")
        return super().read(size)


class SchemaProbeTests(unittest.TestCase):
    def test_full_body_response_is_rejected_without_reading(self):
        response = Response(b"large response must remain unopened", status=200)
        with patch.object(probe, "urlopen", return_value=response):
            with self.assertRaisesRegex(ValueError, "body was not read"):
                probe.exact_range("https://example.invalid", 92, 99, 100)
        self.assertEqual(response.read_calls, [])

    def test_content_range_identity_checked_before_reading(self):
        response = Response(b"12345678", content_range="bytes 0-7/100", content_length=8)
        with patch.object(probe, "urlopen", return_value=response):
            with self.assertRaisesRegex(ValueError, "Content-Range"):
                probe.exact_range("https://example.invalid", 92, 99, 100)
        self.assertEqual(response.read_calls, [])

    def test_only_trailer_and_bounded_footer_are_requested(self):
        footer = b"synthetic metadata"
        trailer = struct.pack("<I", len(footer)) + b"PAR1"
        total = 1000
        responses = [Response(trailer, content_range="bytes 992-999/1000", content_length=8),
                     Response(footer, content_range=f"bytes {992-len(footer)}-991/1000", content_length=len(footer))]
        requests = []

        def retrieve(request, timeout):
            requests.append(request.get_header("Range"))
            return responses[len(requests) - 1]

        with patch.object(probe, "urlopen", side_effect=retrieve):
            self.assertEqual(probe.fetch_footer("https://example.invalid", total), (footer, trailer))
        self.assertEqual(requests, ["bytes=992-999", f"bytes={992-len(footer)}-991"])
        self.assertEqual(responses[0].read_calls, [9])
        self.assertEqual(responses[1].read_calls, [len(footer) + 1])

    def test_oversized_footer_stops_after_eight_bytes(self):
        total = probe.MAX_FOOTER + 100
        trailer = struct.pack("<I", probe.MAX_FOOTER + 1) + b"PAR1"
        response = Response(trailer, content_range=f"bytes {total-8}-{total-1}/{total}", content_length=8)
        with patch.object(probe, "urlopen", return_value=response) as retrieve:
            with self.assertRaisesRegex(ValueError, "512 KiB"):
                probe.fetch_footer("https://example.invalid", total)
        self.assertEqual(retrieve.call_count, 1)
        self.assertEqual(response.read_calls, [9])

    def test_oversized_body_cannot_escape_bounded_read(self):
        response = Response(b"123456789ignored", content_range="bytes 92-99/100")
        with patch.object(probe, "urlopen", return_value=response):
            with self.assertRaisesRegex(ValueError, "exact requested length"):
                probe.exact_range("https://example.invalid", 92, 99, 100)
        self.assertEqual(response.read_calls, [9])


if __name__ == "__main__":
    unittest.main()
