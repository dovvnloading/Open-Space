"""Tiny fabricated LMC catalogs: software checks, never observational evidence."""
from __future__ import annotations

from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("roman_lmc_screen_test_subject", ROOT / "lmc" / "screen.py")
screen = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(screen)
CONFIG = json.loads((ROOT / "lmc" / "screen_config.json").read_text())


def catalogs(n=64, psf_change=None, aperture_change=None):
    """All data are fabricated; positions are isolated and in one detector cell."""
    i = np.arange(n)
    base = pd.DataFrame({
        "label": i + 1000,
        "ra": 80.5 + (i % 8) * 1.5 / (3600 * np.cos(np.deg2rad(-69.5))),
        "dec": -69.5 + (i // 8) * 1.5 / 3600,
        "x_centroid": 1200 + (i % 8) * 8.0,
        "y_centroid": 1200 + (i // 8) * 8.0,
        "fwhm": np.full(n, 0.2), "nn_distance": np.full(n, 1.5),
        "warning_flags": np.zeros(n, int), "image_flags": np.zeros(n, int),
        "image_flags2": np.zeros(n, int), "psf_flags": np.zeros(n, int),
    })
    rng, frames = np.random.default_rng(148), []
    psf_change = np.zeros(20) if psf_change is None else np.asarray(psf_change)
    aperture_change = psf_change if aperture_change is None else np.asarray(aperture_change)
    for e in range(20):
        frame = base.copy()
        if e:
            frame["ra"] += 0.25 / (3600 * np.cos(np.deg2rad(-69.5)))
            frame["dec"] += 0.08 / 3600
        common = 0.03 * np.cos(e) + rng.normal(0, 0.001, n)
        for estimator, change, scale in (("psf_flux", psf_change, 10000),
                                          ("aper04_flux", aperture_change, 8000)):
            mag = common.copy()
            if n:
                mag[0] += change[e]
            frame[estimator] = scale * 10 ** (-0.4 * mag)
            frame[estimator + "_err"] = frame[estimator] / 1000
        frames.append(frame)
    return frames


def input_files(root):
    """Synthetic twelve-byte files and their receipts, in an isolated runstate."""
    cache, state = root / "cache", root / "state"
    cache.mkdir()
    (state / "receipts").mkdir(parents=True)
    body = b"PAR1old!PAR1"
    rows = []
    for i in range(20):
        name = f"synthetic_{i:02d}.parquet"
        dataset = f"synthetic_{i:02d}"
        row = {"product": {"filename": name, "size": len(body)},
               "fileSetName": dataset, "block_id": f"block_{i // 5}",
               "block_index": [0, 54, 108, 162, 215][i % 5],
               "exposure_start_time": f"2026-11-17T00:{i:02d}:00",
               "exposure_end_time": f"2026-11-17T00:{i:02d}:01",
               "program": "01018", "detector": "WFI01", "optical_element": "F146",
               "ra": 80.5, "dec": -69.5}
        receipt = {"product_name": name, "dataset": dataset, "expected_bytes": len(body),
                   "bytes": len(body), "outcome": "retrieved", "status": 200,
                   "raw_sha256": hashlib.sha256(body).hexdigest()}
        (cache / name).write_bytes(body)
        (state / "receipts" / (name + ".json")).write_text(json.dumps(receipt))
        rows.append(row)
    selection = state / "selection.json"
    selection.write_text(json.dumps({"rows": rows}))
    return selection, cache


class LmcScreenTests(unittest.TestCase):
    def run_screen(self, frames):
        return screen.screen_frames(iter(frames), deepcopy(CONFIG))

    def test_repeated_signal_survives_registration_and_common_mode(self):
        result = self.run_screen(catalogs(psf_change=[0] * 10 + [0.3] * 10))
        self.assertEqual(result["summary"]["screened_sources"], 64)
        self.assertEqual(result["summary"]["candidate_sources"], 1)
        candidate = result["candidates"].iloc[0]
        self.assertEqual(candidate.reference_row, 0)
        self.assertEqual(candidate.reference_label, 1000)
        self.assertAlmostEqual(candidate.validation_delta_mag, 0.3, delta=0.01)
        self.assertEqual(candidate.novelty_status, "unverified")
        self.assertEqual(len(result["candidate_measurements"]), 40)
        self.assertTrue(result["registration"].iloc[1:].status.eq("registered").all())
        self.assertAlmostEqual(result["registration"].iloc[1].offset_x_arcsec, 0.25, delta=0.0001)
        self.assertEqual(len(result["summary"]["controls"]["replicate_candidate_counts"]), 16)

    def test_constant_field_has_measured_zero_not_unknown(self):
        result = self.run_screen(catalogs())
        self.assertEqual(result["summary"]["candidate_sources"], 0)
        self.assertEqual(result["summary"]["scientific_status"], "screened")
        self.assertEqual(result["summary"]["controls"]["replicate_candidate_counts"], [0] * 16)

    def test_discovery_only_excursion_fails_heldout(self):
        change = np.zeros(20)
        change[[10, 12, 14, 15, 17, 19]] = 0.3
        result = self.run_screen(catalogs(psf_change=change))
        row = result["ledger"].iloc[0]
        self.assertTrue(row.discovery_pass)
        self.assertFalse(row.validation_pass)
        self.assertEqual(row.status, "heldout_not_repeated")
        self.assertEqual(result["summary"]["candidate_sources"], 0)

    def test_validation_values_cannot_reselect_discovery_pair(self):
        change = np.repeat([0, 0.3, 0.1, 0], 5).astype(float)
        a = self.run_screen(catalogs(psf_change=change))
        change[[16, 18]] = -0.8
        b = self.run_screen(catalogs(psf_change=change))
        left, right = a["ledger"].iloc[0], b["ledger"].iloc[0]
        self.assertEqual(left.pair_index, right.pair_index)
        self.assertAlmostEqual(left.discovery_delta_mag, right.discovery_delta_mag, places=10)
        self.assertAlmostEqual(left.discovery_score, right.discovery_score, places=10)

    def test_aperture_must_support_the_same_contrast(self):
        result = self.run_screen(catalogs(psf_change=[0] * 10 + [0.3] * 10,
                                          aperture_change=np.zeros(20)))
        row = result["ledger"].iloc[0]
        self.assertTrue(row.discovery_pass and row.validation_pass)
        self.assertFalse(row.aperture_pass)
        self.assertEqual(row.status, "aperture_not_supported")

    def test_validation_coverage_is_separate_from_total_coverage(self):
        frames = catalogs(psf_change=[0] * 10 + [0.3] * 10)
        frames[1].loc[0, "image_flags2"] = 1
        result = self.run_screen(frames)
        row = result["ledger"].iloc[0]
        self.assertEqual(row.photometrically_valid_exposures, 19)
        self.assertEqual(row.block_0_usable, 4)
        self.assertEqual(row.block_0_validation_usable, 1)
        self.assertFalse(row.eligible)
        self.assertTrue(pd.isna(row.screen_pass))
        self.assertEqual(row.status, "insufficient_validation_coverage")

    def test_jump_sensitive_source_is_inconclusive_in_clean_subset(self):
        frames = catalogs(psf_change=[0] * 10 + [0.3] * 10)
        for frame in frames:
            frame.loc[0, "image_flags"] = 4
        result = self.run_screen(frames)
        row = result["ledger"].iloc[0]
        self.assertTrue(row.screen_pass)
        self.assertFalse(row.zero_jump_eligible)
        self.assertTrue(pd.isna(row.zero_jump_primary_pair_pass))
        self.assertEqual(row.zero_jump_status, "inconclusive_coverage_or_calibration")
        self.assertEqual(result["summary"]["zero_jump"]["primary_candidates_unassessed"], 1)

    def test_insufficient_ensemble_is_unassessed_not_a_null_result(self):
        result = self.run_screen(catalogs(n=29))
        self.assertEqual(result["summary"]["photometrically_eligible_sources"], 29)
        self.assertEqual(result["summary"]["screened_sources"], 0)
        self.assertIsNone(result["summary"]["candidate_sources"])
        self.assertEqual(result["summary"]["scientific_status"], "not_assessed_insufficient_calibration")
        self.assertTrue(result["ledger"].status.eq("insufficient_local_calibration").all())

    def test_zero_jump_sign_reversal_is_not_called_repetition(self):
        frames = catalogs(n=96)
        for e, frame in enumerate(frames):
            frame.loc[32:, "image_flags"] = 4
            if e >= 10:
                for estimator in screen.ESTIMATORS:
                    for column in (estimator, estimator + "_err"):
                        frame.loc[1:31, column] *= 10 ** (0.4 * 0.4)
                        frame.loc[32:, column] *= 10 ** (-0.4 * 0.4)
        result = self.run_screen(frames)
        row = result["ledger"].iloc[0]
        self.assertTrue(row.screen_pass)
        self.assertTrue(row.zero_jump_screen_pass)
        self.assertLess(row.discovery_delta_mag * row.zero_jump_discovery_delta_mag, 0)
        self.assertFalse(row.zero_jump_primary_pair_pass)
        self.assertEqual(row.zero_jump_status, "opposite_sign_primary_pair")
        self.assertEqual(result["summary"]["zero_jump"]["primary_candidates_opposite_sign"], 1)

    def test_partial_zero_jump_calibration_keeps_count_unknown(self):
        frames = catalogs(n=96)
        for frame in frames:
            frame.loc[64:, "x_centroid"] += 600
            frame.loc[93:, "image_flags"] = 4
        result = self.run_screen(frames)
        zero = result["summary"]["zero_jump"]
        self.assertEqual(result["summary"]["screened_sources"], 96)
        self.assertEqual(zero["photometrically_eligible_sources"], 93)
        self.assertEqual(zero["screened_sources"], 64)
        self.assertEqual(zero["unassessed_calibration_sources"], 29)
        self.assertIsNone(zero["candidate_sources"])

    def test_empty_reference_retains_unknown_count_and_output_schemas(self):
        result = self.run_screen(catalogs(n=0))
        self.assertIsNone(result["summary"]["candidate_sources"])
        self.assertIn("candidate_id", result["candidates"].columns)
        self.assertIn("n_calibrators", result["calibration"].columns)
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "run"
            screen.write_results(output, result, {"synthetic": True})
            pd.read_csv(output / "source_ledger.csv.gz")
            pd.read_csv(output / "candidate_measurements.csv.gz")
            self.assertIn("summary.json", json.loads((output / "run_manifest.json").read_text())["outputs_sha256"])

    def test_empty_target_is_missing_exposure_coverage(self):
        frames = catalogs()
        frames[5] = frames[5].iloc[:0]
        result = self.run_screen(frames)
        self.assertEqual(result["summary"]["registration"]["failed_exposures"], [5])
        self.assertEqual(result["summary"]["screened_sources"], 64)
        self.assertTrue(result["ledger"].calibrated_exposures.eq(19).all())

    def test_floor_and_calibration_uncertainty_are_not_divided_down(self):
        values = np.zeros((2, 1, 20))
        _, errors = screen.block_statistics(values, values, np.full_like(values, 0.01), [0, 2, 4], 0.015)
        np.testing.assert_allclose(errors, np.sqrt(0.015**2 + 0.01**2))

    def test_controls_preserve_estimator_covariance(self):
        values = np.arange(20, dtype=float)[None, None, :]
        values = np.concatenate([values, 2 * values], axis=0)
        observed = []

        def record(mags, *args):
            observed.append(mags.copy())
            return {"screen_pass": np.array([False])}

        with patch.object(screen, "select_pairs", side_effect=record):
            screen.null_controls(values, np.ones_like(values), np.ones_like(values), np.array([True]), CONFIG)
        self.assertEqual(len(observed), 16)
        for item in observed:
            np.testing.assert_allclose(item[1], 2 * item[0])

    def test_incomplete_input_set_fails_before_reporting_results(self):
        with self.assertRaisesRegex(ValueError, "Twenty exposure"):
            self.run_screen(catalogs()[:-1])

    def test_isolated_receipts_are_verified_before_parquet_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            selection, cache = input_files(Path(tmp))
            records = screen.input_manifest(selection, cache, 240)
            self.assertEqual(len(records), 20)
            self.assertEqual(records[4]["block_index"], 4)
            self.assertEqual(records[4]["archive_block_index"], 215)
            self.assertEqual((records[0]["field_ra_deg"], records[0]["field_dec_deg"]), (80.5, -69.5))
            self.assertEqual(records[0]["sha256"], hashlib.sha256(b"PAR1old!PAR1").hexdigest())
            (cache / "synthetic_00.parquet").write_bytes(b"PAR1new!PAR1")
            with self.assertRaisesRegex(ValueError, "checksum failure"):
                screen.input_manifest(selection, cache, 240)
            with self.assertRaisesRegex(ValueError, "byte budget"):
                screen.input_manifest(selection, cache, 239)

    def test_duplicate_parent_cannot_claim_independent_exposures(self):
        with tempfile.TemporaryDirectory() as tmp:
            selection, cache = input_files(Path(tmp))
            saved = json.loads(selection.read_text())
            saved["rows"][1]["fileSetName"] = saved["rows"][0]["fileSetName"]
            selection.write_text(json.dumps(saved))
            with self.assertRaisesRegex(ValueError, "Repeated product or parent"):
                screen.input_manifest(selection, cache, 240)

    def test_arrow_serialized_missing_coordinate_unit_and_radian_rejection(self):
        units = {name: b"nJy" for estimator in screen.ESTIMATORS
                 for name in (estimator, estimator + "_err")}
        units.update({"ra": b"None", "dec": b"None", "x_centroid": b"pix", "y_centroid": b"pix",
                      "fwhm": b"arcsec", "nn_distance": b"arcsec"})
        schema = types.SimpleNamespace(metadata={
            b"roman.meta.telescope": b"ROMAN", b"roman.meta.program.category": b"COM",
            b"roman.meta.model_type": b"ImageSourceCatalogModel", b"roman.meta.instrument.detector": b"WFI01",
            b"roman.meta.instrument.optical_element": b"F146"},
            field=lambda name: types.SimpleNamespace(metadata={b"unit": units[name]}))
        parquet = types.ModuleType("pyarrow.parquet")
        parquet.read_schema = lambda path: schema
        read_table = unittest.mock.Mock(return_value=types.SimpleNamespace(
            to_pandas=lambda: pd.DataFrame({"synthetic": [True], "ra": [80.5], "dec": [-69.5]})))
        parquet.read_table = read_table
        arrow = types.ModuleType("pyarrow")
        arrow.parquet = parquet
        with patch.dict(sys.modules, {"pyarrow": arrow, "pyarrow.parquet": parquet}):
            records = [{"product": "synthetic.parquet", "field_ra_deg": 80.5, "field_dec_deg": -69.5}]
            frames = list(screen.read_catalogs(records, Path("unopened-cache")))
            self.assertEqual(len(frames), 1)
            self.assertTrue(frames[0].synthetic.iloc[0])
            self.assertEqual(read_table.call_args.kwargs["columns"], screen.FIELDS)
            read_table.reset_mock()
            units["ra"] = b"rad"
            with self.assertRaisesRegex(ValueError, "sky-coordinate unit: ra"):
                list(screen.read_catalogs(records, Path("unopened-cache")))
            read_table.assert_not_called()

    def test_field_center_check_rejects_radian_values_without_transforming_rows(self):
        frame = pd.DataFrame({"ra": [80.48, 80.5, 80.52], "dec": [-69.52, -69.5, -69.48]})
        original = frame.copy()
        record = {"product": "synthetic.parquet", "field_ra_deg": 80.5, "field_dec_deg": -69.5}
        screen.check_coordinate_convention(frame, record)
        self.assertAlmostEqual(record["field_center_offset_deg"], 0.0)
        pd.testing.assert_frame_equal(frame, original)
        radians = np.deg2rad(frame)
        original_radians = radians.copy()
        with self.assertRaisesRegex(ValueError, "from frozen field center"):
            screen.check_coordinate_convention(radians, dict(record))
        pd.testing.assert_frame_equal(radians, original_radians)


if __name__ == "__main__":
    unittest.main()
