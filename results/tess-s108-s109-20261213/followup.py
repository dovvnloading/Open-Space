#!/usr/bin/env python3
"""Descriptive, post-screen shape and alias checks for a frozen two-sector page.

Run from a checkout with Astropy and NumPy installed. The default inputs are
runs/tess-s108-s109-20261213/{plan,evidence}.json and the shared FITS cache at
runs/tess-r152-20261213/fits. Override --plan, --evidence, and --fits as needed.
No scientific dispositions are assigned: model preference alone is not a veto.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import astropy
from astropy.io import fits
from astropy.timeseries import LombScargle
import numpy as np

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY))
from open_space.tess import assess, flatten  # noqa: E402
from open_space.tess_archive import cached_product  # noqa: E402

THRESHOLD_DISPOSITIONS = {"two_sector_periodic_dip", "periodic_dip_with_veto"}
MIN_FREQUENCY = 1 / 8
MAX_FREQUENCY = 20.0
SAMPLES_PER_PEAK = 25


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def curves_for(row, cache, column, fetch_missing):
    curves, receipts = [], []
    for source in row["sources"]:
        path = cache / source["filename"]
        if not path.exists():
            if not fetch_missing:
                raise FileNotFoundError(f"{path}; fetch pinned inputs or use --fetch-missing")
            cached_product(source, cache)
        digest = file_hash(path)
        if digest != source["sha256"]:
            raise ValueError(f"FITS digest mismatch: {path}")
        with fits.open(path, memmap=False) as hdus:
            header, meta, data = hdus[0].header, hdus[1].header, hdus[1].data
            if (int(header["TICID"]) != row["tic_id"]
                    or int(header["SECTOR"]) != source["sector"]
                    or meta["TIMESYS"] != "TDB" or meta["TIMEUNIT"] != "d"
                    or meta["BJDREFI"] + meta["BJDREFF"] != 2457000):
                raise ValueError(f"Target, sector, or time convention mismatch: {path}")
            error_column = column + "_ERR"
            keep = ((data["QUALITY"] == 0) & np.isfinite(data["TIME"])
                    & np.isfinite(data[column]) & np.isfinite(data[error_column])
                    & (data[error_column] > 0))
            arrays = tuple(np.array(data[key][keep], dtype=float)
                           for key in ("TIME", column, error_column))
            if not np.all(np.diff(arrays[0]) > 0):
                raise ValueError(f"Nonincreasing times: {path}")
            curve = flatten(arrays)
        if len(curve[0]) < 20:
            raise ValueError(f"Insufficient usable photometry for {column}: {path}")
        curves.append(curve)
        receipts.append({"sector": source["sector"], "filename": source["filename"],
                         "uri": source["uri"], "sha256": digest,
                         "bytes": path.stat().st_size,
                         "native_valid_samples": int(keep.sum()),
                         "binned_samples": len(curve[0]),
                         "first_btjd": float(curve[0][0]),
                         "last_btjd": float(curve[0][-1])})
    return curves, receipts


def matrix(time, frequency, ephemeris, harmonics):
    relative = time - ephemeris["epoch_btjd"]
    if harmonics == 0:
        period = ephemeris["period_days"]
        phase = (relative + period / 2) % period - period / 2
        return np.column_stack((np.ones(time.size),
                                abs(phase) < ephemeris["duration_days"] / 2))
    angle = 2 * np.pi * frequency * relative
    return np.column_stack([np.ones(time.size)] +
                           [function(k * angle) for k in range(1, harmonics + 1)
                            for function in (np.sin, np.cos)])


def predict(curves, frequency, ephemeris, harmonics):
    td, yd, ed = curves[0]
    tv, yv, ev = curves[1]
    discovery = matrix(td, frequency, ephemeris, harmonics)
    validation = matrix(tv, frequency, ephemeris, harmonics)
    coefficients = np.linalg.lstsq(discovery / ed[:, None], yd / ed, rcond=None)[0]
    weights = ev ** -2
    flat = float(np.sum(weights * (yv - np.average(yv, weights=weights)) ** 2))
    residual = yv - validation @ coefficients
    offset = float(np.average(residual, weights=weights))
    loss = float(np.sum(weights * (residual - offset) ** 2))
    amplitudes = [float(np.hypot(coefficients[j], coefficients[j + 1]) * 1e6)
                  for j in range(1, len(coefficients) - 1, 2)] if harmonics else []
    return {"model": "box" if harmonics == 0 else f"fourier_{harmonics}",
            "frequency_per_day": float(frequency), "period_days": float(1 / frequency),
            "discovery_fitted_coefficients": coefficients.tolist(),
            "discovery_harmonic_semiamplitudes_ppm": amplitudes,
            "validation_fitted_dc_offset": offset,
            "validation_flat_weighted_loss": flat,
            "validation_predictive_weighted_loss": loss,
            "validation_improvement_over_flat": flat - loss,
            "validation_fraction_weighted_variance_explained": 1 - loss / flat}


def descriptive_amplitudes(curves, frequency, ephemeris):
    coefficients = []
    for time, flux, error in curves:
        design = matrix(time, frequency, ephemeris, 1)
        coefficients.append(np.linalg.lstsq(design / error[:, None], flux / error,
                                            rcond=None)[0])
    discovery, validation = coefficients
    ratio = complex(validation[1], validation[2]) / complex(discovery[1], discovery[2])
    return {"use": "descriptive only; not used in frozen predictive scores",
            "discovery_semiamplitude_ppm": float(np.hypot(*discovery[1:]) * 1e6),
            "validation_semiamplitude_ppm": float(np.hypot(*validation[1:]) * 1e6),
            "validation_minus_discovery_phase_cycles": float(np.angle(ratio) / (2 * np.pi))}


def analyze(row, cache, fetch_missing):
    ephemeris = row["ephemeris"]
    corrected, receipts = curves_for(row, cache, "PDCSAP_FLUX", fetch_missing)
    time, flux, error = corrected[0]
    periodogram = LombScargle(time, flux, error)
    frequency, power = periodogram.autopower(minimum_frequency=MIN_FREQUENCY,
                                            maximum_frequency=MAX_FREQUENCY,
                                            samples_per_peak=SAMPLES_PER_PEAK)
    best = int(np.argmax(power))
    chosen = float(frequency[best])
    grid = {"construction": "astropy.timeseries.LombScargle.autopower",
            "minimum_frequency_requested_per_day": MIN_FREQUENCY,
            "maximum_frequency_requested_per_day": MAX_FREQUENCY,
            "samples_per_peak": SAMPLES_PER_PEAK, "normalization": "standard",
            "nterms": 1, "fit_mean": True, "center_data": True, "method": "auto",
            "count": len(frequency), "first_per_day": float(frequency[0]),
            "last_per_day": float(frequency[-1]),
            "step_per_day": float(frequency[1] - frequency[0]),
            "frequency_sha256_little_endian_float64": hashlib.sha256(
                np.asarray(frequency, dtype="<f8").tobytes()).hexdigest(),
            "selected_index": best, "selected_frequency_per_day": chosen,
            "selected_period_days": float(1 / chosen),
            "selected_discovery_standard_power": float(power[best]),
            "selected_to_bls_frequency_ratio": chosen * ephemeris["period_days"]}
    photometry = []
    for column in ("PDCSAP_FLUX", "SAP_FLUX"):
        curves, sources = (corrected, receipts) if column == "PDCSAP_FLUX" else curves_for(
            row, cache, column, fetch_missing)
        half_phase = {**ephemeris, "epoch_btjd": ephemeris["epoch_btjd"]
                      + ephemeris["period_days"] / 2}
        depths = []
        for curve, source in zip(curves, sources, strict=True):
            primary = assess(curve, ephemeris)
            secondary = assess(curve, half_phase)
            depths.append({"sector": source["sector"],
                           "primary": {k: v for k, v in primary.items() if k != "events"},
                           "half_phase": {k: v for k, v in secondary.items() if k != "events"}})
        photometry.append({"flux_column": column, "sources": sources,
                           "fixed_ephemeris_local_depths": depths,
                           "models_at_original_bls_period": [
                               predict(curves, 1 / ephemeris["period_days"], ephemeris, n)
                               for n in (0, 1, 4, 6, 8)],
                           "discovery_selected_sinusoid_frozen_prediction": predict(
                               curves, chosen, ephemeris, 1),
                           "diagnostic_amplitude_and_phase": descriptive_amplitudes(
                               curves, chosen, ephemeris)})
    return {"tic_id": row["tic_id"], "status": "measured",
            "discovery_sector": row["sources"][0]["sector"],
            "validation_sector": row["sources"][1]["sector"],
            "original_disposition": row["disposition"], "original_flags": row["flags"],
            "original_bls_ephemeris": ephemeris,
            "original_inverted_flux_control": row.get("inverted_flux_control"),
            "original_secondary_by_sector": row.get("secondary_by_sector"),
            "discovery_only_lomb_scargle": grid, "photometry": photometry,
            "review_status": "pending independent scientific review",
            "reviewed_scientific_disposition": None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    run = REPOSITORY / "runs/tess-s108-s109-20261213"
    parser.add_argument("--plan", type=Path, default=run / "plan.json")
    parser.add_argument("--evidence", type=Path, default=run / "evidence.json")
    parser.add_argument("--fits", type=Path,
                        default=REPOSITORY / "runs/tess-r152-20261213/fits")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_suffix(".json"))
    parser.add_argument("--fetch-missing", action="store_true")
    args = parser.parse_args()
    plan, evidence = (json.loads(p.read_text()) for p in (args.plan, args.evidence))
    if evidence["plan_sha256"] != file_hash(args.plan):
        raise ValueError("Evidence does not match the supplied frozen plan")
    planned = {int(t["tic_id"]): t for t in plan["targets"]}
    rows = [r for r in evidence["targets"] if r["role"] == "exploration"
            and r["disposition"] in THRESHOLD_DISPOSITIONS]
    for row in rows:
        target = planned[row["tic_id"]]
        if target["role"] != "exploration" or len(target["products"]) != 2 or len(row["sources"]) != 2:
            raise ValueError("Expected two planned exploratory observations")
        for product, source in zip(target["products"], row["sources"], strict=True):
            for key in ("sector", "filename", "uri", "sha256"):
                if source[key] != product[key]:
                    raise ValueError(f"Planned and measured product differ: TIC {row['tic_id']} {key}")
        if row["sources"][0]["sector"] >= row["sources"][1]["sector"]:
            raise ValueError("Discovery sector must precede validation sector")
    cases = []
    for row in rows:
        try:
            case = analyze(row, args.fits, args.fetch_missing)
        except Exception as exc:
            case = {"tic_id": row["tic_id"], "status": "measurement_failed",
                    "error_type": type(exc).__name__, "error": str(exc),
                    "reviewed_scientific_disposition": None}
        cases.append(case)
        print(json.dumps({"tic_id": row["tic_id"], "status": case["status"]}), flush=True)
    packet = {"experiment": "two_sector_exploratory_shape_alias_followup_v1",
              "status": "exploratory post-screen quantitative diagnostics; scientific review pending",
              "selection": {"role": "exploration", "original_dispositions": sorted(THRESHOLD_DISPOSITIONS),
                            "tic_ids": [r["tic_id"] for r in rows],
                            "exploratory_targets_in_parent_page": sum(
                                r["role"] == "exploration" for r in evidence["targets"])},
              "inputs": {"plan_sha256": file_hash(args.plan),
                         "evidence_sha256": file_hash(args.evidence),
                         "followup_script_sha256": file_hash(__file__),
                         "detrending_source_sha256": file_hash(REPOSITORY / "open_space/tess.py"),
                         "repository_head": subprocess.check_output(
                             ["git", "rev-parse", "HEAD"], cwd=REPOSITORY, text=True).strip()},
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "astropy": astropy.__version__},
              "method": ["Use original QUALITY=0 selection and open_space.tess.flatten; preprocessing and error estimates are shared with the original screen.",
                         "Select one sinusoid frequency using only discovery-sector PDCSAP over 0.05-8 days; do not scan the validation sector.",
                         "Fit each model's periodic coefficients only in the discovery sector separately in PDCSAP and SAP. Allow only a constant offset when predicting validation data.",
                         "The validation-sector amplitude/phase refit is descriptive only and excluded from the predictive score.",
                         "The model suite and broad periodogram are exploratory post-screen follow-up, not a new pre-registered population search."],
              "limitations": ["No automatic planet rejection or acceptance is assigned from Fourier preference; flexible Fourier models can approximate transits.",
                              "SAP and PDCSAP share exposures and are not independent observations.",
                              "Predictive weighted losses are not calibrated false-alarm probabilities.",
                              "These measurements do not identify a physical variability type, localize a source, establish novelty, or exclude other planets."],
              "cases": cases}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(packet, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "case_count": len(cases),
                      "measurement_failures": sum(c["status"] != "measured" for c in cases)}, indent=2))


if __name__ == "__main__":
    main()
