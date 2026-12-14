#!/usr/bin/env python3
"""Exploratory post-screen shape/alias checks for the three rank-152-page triggers.

Run from a checkout with NumPy and Astropy installed:
  python results/tess-r152-20261213/followup.py

By default this reads runs/tess-r152-20261213/evidence.json and its fits/ cache.
Use --evidence and --fits for relocated inputs; --fetch-missing retrieves the
recorded, SHA-256-pinned SPOC files if absent. No search is performed in Sector 2.
This is a diagnostic of already selected signals, not a new blind planet search.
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
from open_space.tess import flatten  # noqa: E402
from open_space.tess_archive import cached_product  # noqa: E402

CASE_IDS = {25118964, 349902873, 149215262}
SELECTED_DISPOSITIONS = {"two_sector_periodic_dip", "periodic_dip_with_veto"}
MIN_FREQUENCY = 1 / 8
MAX_FREQUENCY = 20.0
SAMPLES_PER_PEAK = 25


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_curves(row, cache: Path, flux_column: str, fetch_missing: bool):
    curves, receipts = [], []
    error_column = flux_column + "_ERR"
    for source in row["sources"]:
        path = cache / source["filename"]
        if not path.exists():
            if not fetch_missing:
                raise FileNotFoundError(f"{path}; fetch pinned inputs or use --fetch-missing")
            cached_product(source, cache)
        actual_hash = sha256(path)
        if actual_hash != source["sha256"]:
            raise ValueError(f"Input SHA-256 mismatch: {path}")
        with fits.open(path, memmap=False) as hdus:
            head, extension = hdus[0].header, hdus[1]
            header, data = extension.header, extension.data
            if (int(head["TICID"]) != row["tic_id"]
                    or int(head["SECTOR"]) != source["sector"]
                    or header["TIMESYS"] != "TDB"
                    or header["TIMEUNIT"] != "d"
                    or header["BJDREFI"] + header["BJDREFF"] != 2457000):
                raise ValueError(f"Target, sector, or time convention mismatch: {path}")
            good = ((data["QUALITY"] == 0) & np.isfinite(data["TIME"])
                    & np.isfinite(data[flux_column]) & np.isfinite(data[error_column])
                    & (data[error_column] > 0))
            arrays = tuple(np.array(data[name][good], dtype=float)
                           for name in ("TIME", flux_column, error_column))
            if not np.all(np.diff(arrays[0]) > 0):
                raise ValueError(f"Nonincreasing timestamps: {path}")
            curve = flatten(arrays)
        curves.append(curve)
        receipts.append({"sector": source["sector"], "filename": source["filename"],
                         "uri": source["uri"], "sha256": actual_hash,
                         "bytes": path.stat().st_size,
                         "valid_native_samples": int(good.sum()),
                         "binned_samples": len(curve[0]),
                         "first_btjd": float(curve[0][0]),
                         "last_btjd": float(curve[0][-1])})
    if [s["sector"] for s in row["sources"]] != [1, 2]:
        raise ValueError("These exploratory checks require discovery S1 and held-out S2")
    return curves, receipts


def design(time, frequency, epoch, harmonics, box_period, box_duration):
    if harmonics == 0:
        phase = (time - epoch + box_period / 2) % box_period - box_period / 2
        return np.column_stack((np.ones(time.size), abs(phase) < box_duration / 2))
    angle = 2 * np.pi * frequency * (time - epoch)
    return np.column_stack([np.ones(time.size)] +
                           [function(k * angle) for k in range(1, harmonics + 1)
                            for function in (np.sin, np.cos)])


def predict(curves, frequency, ephemeris, harmonics):
    """Fit all periodic coefficients in S1; permit only a DC offset in S2."""
    t1, y1, e1 = curves[0]
    t2, y2, e2 = curves[1]
    kwargs = {"frequency": frequency, "epoch": ephemeris["epoch_btjd"],
              "harmonics": harmonics, "box_period": ephemeris["period_days"],
              "box_duration": ephemeris["duration_days"]}
    a, b = design(t1, **kwargs), design(t2, **kwargs)
    coefficients = np.linalg.lstsq(a / e1[:, None], y1 / e1, rcond=None)[0]
    weights = e2 ** -2
    flat_loss = float(np.sum(weights * (y2 - np.average(y2, weights=weights)) ** 2))
    residual = y2 - b @ coefficients
    offset = float(np.average(residual, weights=weights))
    prediction_loss = float(np.sum(weights * (residual - offset) ** 2))
    amplitudes = [float(np.hypot(coefficients[j], coefficients[j + 1]) * 1e6)
                  for j in range(1, len(coefficients) - 1, 2)] if harmonics else []
    return {"model": "box" if harmonics == 0 else f"fourier_{harmonics}",
            "frequency_per_day": float(frequency), "period_days": float(1 / frequency),
            "s1_fitted_coefficients": coefficients.tolist(),
            "s1_harmonic_semiamplitudes_ppm": amplitudes,
            "s2_fitted_dc_offset": offset,
            "s2_flat_weighted_loss": flat_loss,
            "s2_predictive_weighted_loss": prediction_loss,
            "s2_improvement_over_flat": flat_loss - prediction_loss,
            "s2_fraction_weighted_variance_explained": 1 - prediction_loss / flat_loss}


def diagnostic_amplitude_fit(curves, frequency, ephemeris):
    """S2 refit is descriptive only; it is not used in the predictive score."""
    coefficients = []
    for time, flux, error in curves:
        a = design(time, frequency, ephemeris["epoch_btjd"], 1,
                   ephemeris["period_days"], ephemeris["duration_days"])
        coefficients.append(np.linalg.lstsq(a / error[:, None], flux / error, rcond=None)[0])
    first, second = coefficients
    ratio = complex(second[1], second[2]) / complex(first[1], first[2])
    return {"use": "descriptive only; excluded from frozen prediction scores",
            "s1_semiamplitude_ppm": float(np.hypot(*first[1:]) * 1e6),
            "s2_semiamplitude_ppm": float(np.hypot(*second[1:]) * 1e6),
            "s2_minus_s1_phase_cycles": float(np.angle(ratio) / (2 * np.pi))}


def interpretation(tic):
    labels = {
        25118964: ("broad_periodic_variability", "Low-order smooth modulation predicts the held-out sector substantially better than the selected transit box."),
        149215262: ("short_period_oscillation_alias", "The discovery-sector dominant oscillation is about one sixth of the BLS period and predicts the held-out sector in both photometric products."),
        349902873: ("secondary_veto_and_shorter_period_variability", "The recorded secondary-dip veto and a stronger oscillation near half the BLS period prevent clean planet escalation."),
    }
    label, reason = labels[tic]
    return {"review_disposition": label, "reason": reason,
            "clean_planet_candidate_retained": False,
            "limits": ["No source localization or intrinsic physical classification is established.",
                       "Other smaller or longer-period planets are not excluded.",
                       "Predictive losses use the adopted photometric uncertainties and are not calibrated false-alarm probabilities."]}


def analyze(row, cache, fetch_missing):
    ephemeris = row["ephemeris"]
    corrected, receipts = load_curves(row, cache, "PDCSAP_FLUX", fetch_missing)
    time, flux, error = corrected[0]
    periodogram = LombScargle(time, flux, error)
    frequency, power = periodogram.autopower(minimum_frequency=MIN_FREQUENCY,
                                            maximum_frequency=MAX_FREQUENCY,
                                            samples_per_peak=SAMPLES_PER_PEAK)
    best = int(np.argmax(power))
    selected_frequency = float(frequency[best])
    grid = {"construction": "astropy.timeseries.LombScargle.autopower",
            "minimum_frequency_requested_per_day": MIN_FREQUENCY,
            "maximum_frequency_requested_per_day": MAX_FREQUENCY,
            "samples_per_peak": SAMPLES_PER_PEAK,
            "normalization": "standard", "nterms": 1, "fit_mean": True,
            "center_data": True, "method": "auto",
            "count": len(frequency), "first_per_day": float(frequency[0]),
            "last_per_day": float(frequency[-1]),
            "step_per_day": float(frequency[1] - frequency[0]),
            "frequency_sha256_little_endian_float64": hashlib.sha256(
                np.asarray(frequency, dtype="<f8").tobytes()).hexdigest(),
            "selected_index": best, "selected_frequency_per_day": selected_frequency,
            "selected_period_days": float(1 / selected_frequency),
            "selected_s1_standard_power": float(power[best]),
            "selected_to_bls_frequency_ratio": selected_frequency * ephemeris["period_days"]}
    photometry = []
    for column in ("PDCSAP_FLUX", "SAP_FLUX"):
        curves, sources = (corrected, receipts) if column == "PDCSAP_FLUX" else load_curves(
            row, cache, column, fetch_missing)
        photometry.append({"flux_column": column, "sources": sources,
                           "models_at_original_bls_period": [
                               predict(curves, 1 / ephemeris["period_days"], ephemeris, k)
                               for k in (0, 1, 4, 6, 8)],
                           "s1_selected_short_period_frozen_prediction": predict(
                               curves, selected_frequency, ephemeris, 1),
                           "diagnostic_amplitude_and_phase": diagnostic_amplitude_fit(
                               curves, selected_frequency, ephemeris)})
    return {"tic_id": row["tic_id"], "original_disposition": row["disposition"],
            "original_flags": row["flags"], "original_bls_ephemeris": ephemeris,
            "original_inverted_flux_control": row["inverted_flux_control"],
            "original_secondary_by_sector": row["secondary_by_sector"],
            "s1_only_lomb_scargle": grid, "photometry": photometry,
            **interpretation(row["tic_id"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    run = REPOSITORY / "runs/tess-r152-20261213"
    parser.add_argument("--evidence", type=Path, default=run / "evidence.json")
    parser.add_argument("--fits", type=Path, default=run / "fits")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_suffix(".json"))
    parser.add_argument("--fetch-missing", action="store_true")
    args = parser.parse_args()
    evidence = json.loads(args.evidence.read_text())
    rows = [row for row in evidence["targets"]
            if row["role"] == "exploration" and row["disposition"] in SELECTED_DISPOSITIONS]
    if {row["tic_id"] for row in rows} != CASE_IDS or len(rows) != len(CASE_IDS):
        raise ValueError("Input differs from the three frozen rank-152-page exploratory triggers")
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPOSITORY,
                                       text=True).strip()
    packet = {"experiment": "rank152_exploratory_shape_alias_followup_v1",
              "status": "exploratory post-screen follow-up",
              "selection": {"role": "exploration", "original_dispositions": sorted(SELECTED_DISPOSITIONS),
                            "tic_ids": [row["tic_id"] for row in rows],
                            "exploratory_targets_in_parent_page": 32},
              "inputs": {"evidence_sha256": sha256(args.evidence),
                         "parent_plan_sha256": evidence["plan_sha256"],
                         "followup_script_sha256": sha256(Path(__file__)),
                         "detrending_source_sha256": sha256(REPOSITORY / "open_space/tess.py"),
                         "repository_head": revision},
              "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                          "astropy": astropy.__version__},
              "method": ["Use the original QUALITY=0 selection and open_space.tess.flatten detrending; photometric errors and preprocessing are shared with the initial screen.",
                         "Search only Sector 1 PDCSAP with a one-term Lomb-Scargle model over 0.05-8 days, then freeze its selected frequency.",
                         "Fit each periodic model's coefficients only in Sector 1, separately for PDCSAP and SAP, then predict Sector 2 with only a fitted DC offset.",
                         "Compare the original BLS box and 1/4/6/8-harmonic models at its fixed ephemeris; the additional short-period sinusoid is exploratory post-screen follow-up.",
                         "A separate Sector 2 amplitude/phase refit is descriptive only and is not used in predictive scores.",
                         "SAP and PDCSAP use the same exposures and are not independent observations. Flexible Fourier models can represent real transits, so Fourier preference alone is not a planet veto."],
              "cases": [analyze(row, args.fits, args.fetch_missing) for row in rows]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(packet, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "case_count": len(rows),
                      "clean_planet_candidates_retained": 0}, indent=2))


if __name__ == "__main__":
    main()
