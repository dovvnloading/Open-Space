"""Small synthetic regressions; these tests contain no observational evidence."""
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("cosmos_screen", HERE / "cosmos_screen.py")
SCREEN = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SCREEN)


class ProjectionSchemaTests(unittest.TestCase):
    def catalog(self, root, rows, missing, unit=b"nJy"):
        """Mock only the Parquet reader; exercise projection and its saved manifest."""
        metadata = {"roman.meta.telescope": "ROMAN", "roman.meta.program.category": "COM",
                    "roman.meta.model_type": "MosaicSourceCatalogModel",
                    "roman.meta.coadd_info.time_first": "2026-10-24",
                    "roman.meta.coadd_info.time_last": "2026-10-24",
                    "roman.meta.instrument.optical_element": "F158",
                    "roman.meta.observation.exposure_grouping": "synthetic-visit",
                    "roman.meta.wcsinfo.image_shape.1": "4000",
                    "roman.meta.wcsinfo.image_shape.0": "4000",
                    "roman.meta.wcsinfo.skycell_name": "synthetic-cell",
                    "roman.meta.resample.members.0": "synthetic-parent"}
        fields = [name for name in SCREEN.FIELDS if name not in missing]
        schema = SimpleNamespace(names=fields, metadata={k.encode(): v.encode() for k, v in metadata.items()},
                                 field=lambda name: SimpleNamespace(metadata={b"unit": unit}
                                       if name in SCREEN.APERTURE_FIELDS else {}))
        frame = pd.DataFrame({name: np.zeros(rows, dtype=float) for name in fields})
        table = SimpleNamespace(num_rows=rows, to_pandas=lambda: frame.copy())
        arrow, parquet = ModuleType("pyarrow"), ModuleType("pyarrow.parquet")
        parquet.read_schema = lambda path: schema
        parquet.read_metadata = lambda path: SimpleNamespace(num_rows=rows)
        parquet.read_table = lambda path, columns: table
        arrow.parquet = parquet
        cache = root / "cache"
        cache.mkdir()
        path = cache / "synthetic.parquet"
        path.write_bytes(b"synthetic catalog for mocked Parquet reader")
        SCREEN.write_json(root / "cosmos_config.json", {"filters": ["F158"], "duplicate_radius_arcsec": 0.1})
        SCREEN.write_json(root / "cosmos_catalog_plan.json", {"products": [{"filename": path.name}]})
        SCREEN.write_json(root / "receipts" / "catalogs" / (path.name + ".json"),
                          {"complete": True, "sha256": SCREEN.digest(path)})
        return cache, path, {"pyarrow": arrow, "pyarrow.parquet": parquet}

    def test_empty_catalog_missing_apertures_preserves_product_and_visit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache, path, modules = self.catalog(root, 0, SCREEN.APERTURE_FIELDS)
            staged_dtypes = []
            original = SCREEN.write_csv_gz

            def save(destination, frame):
                if destination.parent.name == ".product-projections":
                    staged_dtypes.extend(str(frame[field].dtype) for field in SCREEN.APERTURE_FIELDS)
                original(destination, frame)

            with patch.object(SCREEN, "ROOT", root), patch.object(SCREEN, "write_csv_gz", save), patch.dict(sys.modules, modules), contextlib.redirect_stdout(io.StringIO()):
                SCREEN.project(cache, root / "out")
            manifest = json.loads((root / "cosmos_projection_manifest.json").read_text())
            self.assertEqual(manifest["input_product_count"], 1)
            product = manifest["products"][0]
            self.assertEqual(product["disposition"], "empty_catalog")
            self.assertEqual(product["rows"], 0)
            self.assertEqual(product["archive_sha256"], SCREEN.digest(path))
            self.assertEqual(set(product["missing_columns"]), set(SCREEN.APERTURE_FIELDS))
            self.assertEqual(staged_dtypes, ["float64"] * 4)
            visit = manifest["visits"][0]
            self.assertEqual(visit["visit"], "synthetic-visit")
            self.assertEqual(visit["parent_exposures"], ["synthetic-parent"])
            self.assertEqual(visit["raw_rows"], 0)
            self.assertTrue(pd.read_csv(root / visit["file"]).empty)

    def test_nonempty_catalog_missing_apertures_still_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache, _, modules = self.catalog(root, 1, SCREEN.APERTURE_FIELDS)
            with patch.object(SCREEN, "ROOT", root), patch.dict(sys.modules, modules), self.assertRaisesRegex(ValueError, "Missing required source columns"):
                SCREEN.project(cache, root / "out")
            self.assertFalse((root / "cosmos_projection_manifest.json").exists())

    def test_empty_catalog_present_aperture_still_requires_njy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cache, _, modules = self.catalog(root, 0, SCREEN.APERTURE_FIELDS[1:], unit=b"Jy")
            with patch.object(SCREEN, "ROOT", root), patch.dict(sys.modules, modules), self.assertRaisesRegex(ValueError, "Unexpected flux unit"):
                SCREEN.project(cache, root / "out")


class EmptyCoverageTests(unittest.TestCase):
    def test_empty_target_is_missing_coverage(self):
        base = pd.DataFrame({"ra": [150.0, 150.1], "dec": [2.0, 2.1]})
        indices, distances, matched = SCREEN.associate([base, base.iloc[:0]], 0.25)
        np.testing.assert_array_equal(indices[:, 1], [-1, -1])
        self.assertTrue(np.isinf(distances[:, 1]).all())
        self.assertFalse(matched.any())

    def test_empty_reference_preserves_array_shapes(self):
        empty = pd.DataFrame({"ra": [], "dec": []})
        indices, distances, matched = SCREEN.associate([empty, empty], 0.25)
        self.assertEqual(indices.shape, (0, 2))
        self.assertEqual(distances.shape, (0, 2))
        self.assertEqual(matched.shape, (0,))

    def run_screen(self, root, rejected_filters, uncalibrated_filters=(), missing_quality_filters=()):
        config = json.loads((HERE / "cosmos_config.json").read_text())
        SCREEN.write_json(root / "cosmos_config.json", config)
        visits = []
        for filt in config["filters"]:
            for j in range(4):
                date = "2026-10-24" if j < 2 else "2026-11-12"
                frame = pd.DataFrame({"ra": 150 + np.arange(24) * .001, "dec": 2.0,
                                      "label": np.arange(24), "skycell": "synthetic-cell",
                                      "product": f"synthetic-{filt}-{j}", "is_extended": False,
                                      "warning_flags": 0, "image_flags": 0, "image_flags2": 0,
                                      "nn_distance": 2.0, "edge_pixels": 100,
                                      "n_input_exposures": 2, "fwhm": .2,
                                      "aper04_flux": 1000.0, "aper04_flux_err": 10.0,
                                      "aper08_flux": 1000.0, "aper08_flux_err": 10.0,
                                      "time_first": date, "time_last": date})
                if filt in rejected_filters:
                    frame.loc[:11, "warning_flags"] = 1
                    frame.loc[12:22, "aper04_flux_err"] = 200.0
                    if j == 3:
                        frame = frame.iloc[:23]  # One source lacks four-visit coverage.
                if filt in uncalibrated_filters:
                    # SNR 20 is eligible but below the frozen SNR 30 calibrator cut.
                    frame.loc[:, "aper04_flux_err"] = 50.0
                if filt in missing_quality_filters:
                    frame.loc[:, "image_flags2"] = -1
                    frame["quality_metadata_complete"] = False
                path = root / f"synthetic-{filt}-{j}.csv.gz"
                SCREEN.write_csv_gz(path, frame)
                visits.append({"filter": filt, "visit": f"synthetic-{filt}-{j}",
                               "time_first": date, "file": path.name, "sha256": SCREEN.digest(path)})
        SCREEN.write_json(root / "cosmos_projection_manifest.json",
                          {"visits": visits, "config_sha256": SCREEN.digest(root / "cosmos_config.json")})
        with patch.object(SCREEN, "ROOT", root), contextlib.redirect_stdout(io.StringIO()):
            SCREEN.screen(root / "out")
        return json.loads((root / "out" / "summary.json").read_text())

    def test_no_eligible_sources_preserves_exclusions_and_unknown_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = self.run_screen(root, {"F062", "F158"})
            self.assertIsNone(summary["unique_candidates"])
            self.assertIsNone(summary["two_filter_candidates"])
            self.assertEqual(summary["candidate_records"], 0)
            self.assertEqual(summary["screened_filters"], [])
            for track in summary["tracks"]:
                self.assertEqual(track["reference_detections"], 24)
                self.assertEqual(track["matched_four_visits"], 23)
                self.assertEqual(track["eligible"], 0)
                self.assertIsNone(track["screen_pass"])
                self.assertIsNone(track["same_epoch_large_change_pairs"])
                self.assertEqual(track["screen_status"], "not_assessed_no_eligible_sources")
                self.assertEqual(track["eligibility_outcomes"], {"catalog_quality_flag": 12,
                                 "insufficient_snr": 11, "incomplete_or_ambiguous_association": 1})
            ledger = pd.read_csv(root / "out" / "source_ledger.csv.gz")
            self.assertEqual(len(ledger), 48)
            self.assertFalse(ledger.eligible.any())
            for name in ("eligible_measurements.csv.gz", "calibration.csv", "candidates.csv"):
                self.assertTrue(pd.read_csv(root / "out" / name).empty)

    def test_completed_screen_without_triggers_reports_numeric_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary = self.run_screen(Path(tmp), set())
            self.assertEqual(summary["unique_candidates"], 0)
            self.assertEqual(summary["two_filter_candidates"], 0)
            self.assertEqual(summary["unassessed_filters"], [])
            for track in summary["tracks"]:
                self.assertEqual(track["eligible"], 24)
                self.assertEqual(track["screen_pass"], 0)
                self.assertEqual(track["screen_status"], "screened")

    def test_partial_screen_keeps_full_scope_count_unknown(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary = self.run_screen(Path(tmp), {"F158"})
            self.assertEqual(summary["screened_filters"], ["F062"])
            self.assertEqual(summary["unassessed_filters"], ["F158"])
            self.assertIsNone(summary["unique_candidates"])
            self.assertEqual(summary["candidate_records"], 0)
            self.assertTrue(summary["scientific_status"].startswith("partial "))

    def test_missing_calibrators_preserves_eligible_sources_and_unknown_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = self.run_screen(root, set(), {"F158"})
            self.assertEqual(summary["screened_filters"], ["F062"])
            self.assertEqual(summary["unassessed_filters"], ["F158"])
            self.assertIsNone(summary["unique_candidates"])
            track = next(row for row in summary["tracks"] if row["filter"] == "F158")
            self.assertEqual(track["eligible"], 24)
            self.assertEqual(track["calibrators"], 0)
            self.assertIsNone(track["screen_pass"])
            self.assertIsNone(track["same_epoch_large_change_pairs"])
            self.assertEqual(track["screen_status"], "not_assessed_insufficient_calibrators")
            ledger = pd.read_csv(root / "out" / "source_ledger.csv.gz")
            unassessed = ledger[ledger["filter"] == "F158"]
            self.assertEqual(len(unassessed), 24)
            self.assertTrue(unassessed.eligible.all())
            self.assertEqual(set(unassessed.status), {"insufficient_global_calibrators"})
            measurements = pd.read_csv(root / "out" / "eligible_measurements.csv.gz")
            self.assertEqual(set(measurements["filter"]), {"F062"})

    def test_late_calibration_failure_does_not_publish_partial_measurements(self):
        original = SCREEN.calibrate

        def fail_second_aperture(*args):
            if call_count[0] % 2:
                call_count[0] += 1
                raise ValueError("Insufficient global calibration population")
            call_count[0] += 1
            return original(*args)

        call_count = [0]
        with tempfile.TemporaryDirectory() as tmp, patch.object(SCREEN, "calibrate", fail_second_aperture):
            root = Path(tmp)
            summary = self.run_screen(root, set())
            self.assertIsNone(summary["unique_candidates"])
            self.assertEqual(summary["screened_filters"], [])
            self.assertTrue(pd.read_csv(root / "out" / "eligible_measurements.csv.gz").empty)
            self.assertTrue(pd.read_csv(root / "out" / "calibration.csv").empty)

    def test_unknown_quality_metadata_is_not_a_clean_zero_flag(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = self.run_screen(root, set(), missing_quality_filters={"F158"})
            track = next(row for row in summary["tracks"] if row["filter"] == "F158")
            self.assertEqual(track["eligible"], 0)
            self.assertIsNone(track["screen_pass"])
            self.assertIsNone(summary["unique_candidates"])
            self.assertEqual(track["eligibility_outcomes"], {"missing_quality_metadata": 24})
            ledger = pd.read_csv(root / "out" / "source_ledger.csv.gz")
            self.assertEqual(set(ledger[ledger["filter"] == "F158"].status), {"missing_quality_metadata"})


if __name__ == "__main__":
    unittest.main()
