#!/usr/bin/env python3
"""Frozen LMC catalog screen; no network calls and no period/discovery claims.

Implementation choices, recorded before evaluating observations:
* Exposure order is four chronological blocks of five. The reference is input 0.
* Registration is a tangent-plane translation from at least three reciprocal,
  bright/isolated pairs, followed by reciprocal matching at the frozen radius.
* Each 512-pixel reference cell uses its own ensemble; fewer than the configured
  30 stars is unassessed coverage, with no global calibration fallback. Stable
  ensemble selection and per-star baselines use discovery exposures only.
* Two median-ensemble iterations reject discovery MAD above the frozen limit.
  Validation photons may estimate an exposure offset from that fixed ensemble;
  they never select the ensemble or the source's block pair.
* A block estimate is a median. Its uncertainty combines the larger of formal
  median error and empirical scatter error, the largest offset uncertainty in
  the block, and the 0.015-mag floor ONCE per block. A pair includes both blocks.
* All four blocks require the separate discovery and validation coverage cuts.
  The largest absolute discovery PSF contrast chooses one pair; validation and
  aperture checks evaluate exactly that pair without reselection.
* Null replicates share random signs between PSF and aperture residuals, rerun
  discovery pair selection, and are conditional on the fitted calibration.
  Zero-jump sensitivity reruns calibration and separately reports its coverage.

The score is an exploratory ranking statistic. Calibration covariance, crowding,
commissioning artifacts and incompletely known quality flags remain limitations.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import gzip
import hashlib
import json
from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parent
ESTIMATORS = ("psf_flux", "aper04_flux")
FIELDS = ["label", "ra", "dec", "x_centroid", "y_centroid", "fwhm",
          "nn_distance", "warning_flags", "image_flags", "image_flags2",
          "psf_flags", "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err"]
PAIRS = np.asarray([(a, b) for a in range(4) for b in range(a + 1, 4)])
MAG_FACTOR = 2.5 / np.log(10)
MEDIAN_FACTOR = np.sqrt(np.pi / 2)


def median(values, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(values, axis=axis)


def sha256(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def validate_config(config):
    if config["schema"] != "open-space/roman-lmc-screen/1":
        raise ValueError("Unsupported LMC configuration schema")
    if config["reference_exposure_index"] != 0:
        raise ValueError("Only the frozen reference exposure 0 is supported")
    if config["photometry"]["estimators"] != list(ESTIMATORS):
        raise ValueError("Unsupported photometric estimators")
    if not config["matching"]["mutual_nearest_required"]:
        raise ValueError("Reciprocal association is required")
    selection = config["selection"]
    discovery, validation = (selection[k] for k in
                             ("discovery_indices_per_block", "validation_indices_per_block"))
    if sorted(discovery + validation) != list(range(5)) or set(discovery) & set(validation):
        raise ValueError("Discovery/validation must partition the five exposures")
    if config["controls"]["kind"] != "within-block-demeaned residual sign flips":
        raise ValueError("Unsupported control definition")


def quality(frame, config):
    p = config["photometry"]
    good = np.ones(len(frame), dtype=bool)
    for column in p["zero_flags"]:
        good &= frame[column].to_numpy() == 0
    good &= np.isin(frame.image_flags, p.get("allowed_image_flags", [0]))
    for estimator in ESTIMATORS:
        flux, error = frame[estimator].to_numpy(), frame[estimator + "_err"].to_numpy()
        good &= (np.isfinite(flux) & np.isfinite(error) & (flux > 0) & (error > 0))
        good &= flux >= p["minimum_snr"] * error
    for axis in ("x_centroid", "y_centroid"):
        good &= ((frame[axis].to_numpy() >= p["edge_margin_pixels"]) &
                 (frame[axis].to_numpy() < p.get("interior_upper_bound_pixels", 4000)))
    good &= frame.nn_distance.to_numpy() >= p["minimum_neighbor_arcsec"]
    good &= ((frame.fwhm.to_numpy() >= p["minimum_fwhm_arcsec"]) &
             (frame.fwhm.to_numpy() <= p["maximum_fwhm_arcsec"]))
    return good


def bright(frame, config):
    c = config["calibration"]
    result = quality(frame, config) & (frame.nn_distance.to_numpy() >= c["minimum_neighbor_arcsec"])
    for estimator in ESTIMATORS:
        result &= frame[estimator].to_numpy() >= c["minimum_snr"] * frame[estimator + "_err"].to_numpy()
    return result


def coordinates(frame, center):
    ra, dec = frame.ra.to_numpy(), frame.dec.to_numpy()
    valid = np.isfinite(ra) & np.isfinite(dec) & (ra >= 0) & (ra < 360) & (dec >= -90) & (dec <= 90)
    dra = (ra - center[0] + 180) % 360 - 180
    points = np.column_stack((dra * np.cos(np.deg2rad(center[1])) * 3600,
                              (dec - center[1]) * 3600))
    return points, valid


def reciprocal(reference, target, radius):
    indices = np.full(len(reference), -1, dtype=np.int64)
    distances = np.full(len(reference), np.nan)
    if len(reference) and len(target):
        distance, nearest = cKDTree(target).query(reference, distance_upper_bound=radius)
        reverse = cKDTree(reference).query(target)[1]
        ok = np.isfinite(distance)
        rows = np.flatnonzero(ok)
        ok[rows] &= reverse[nearest[rows]] == rows
        indices[ok], distances[ok] = nearest[ok], distance[ok]
    return indices, distances


def register(reference, frame, center, config):
    rxy, rv = coordinates(reference, center)
    txy, tv = coordinates(frame, center)
    ri, ti = np.flatnonzero(rv & bright(reference, config)), np.flatnonzero(tv & bright(frame, config))
    initial, _ = reciprocal(rxy[ri], txy[ti], config["matching"]["registration_radius_arcsec"])
    paired = initial >= 0
    offsets = txy[ti[initial[paired]]] - rxy[ri[paired]]
    report = {"registration_stars": int(len(offsets)), "status": "insufficient_registration_matches",
              "offset_x_arcsec": None, "offset_y_arcsec": None, "residual_mad_arcsec": None}
    indices, separation = np.full(len(reference), -1, dtype=np.int64), np.full(len(reference), np.nan)
    if len(offsets) < 3:
        return indices, separation, report
    shift = median(offsets, axis=0)
    scatter = 1.4826 * median(np.abs(offsets - shift), axis=0)
    keep = np.all(np.abs(offsets - shift) <= np.maximum(3 * scatter, 0.03), axis=1)
    if keep.sum() < 3:
        return indices, separation, report
    shift = median(offsets[keep], axis=0)
    ri, ti = np.flatnonzero(rv), np.flatnonzero(tv)
    matched, dist = reciprocal(rxy[ri], txy[ti] - shift,
                               config["matching"]["registered_match_radius_arcsec"])
    ok = matched >= 0
    indices[ri[ok]], separation[ri[ok]] = ti[matched[ok]], dist[ok]
    report.update(status="registered", registration_stars=int(keep.sum()),
                  offset_x_arcsec=float(shift[0]), offset_y_arcsec=float(shift[1]),
                  residual_mad_arcsec=float(1.4826 * median(np.linalg.norm(offsets[keep] - shift, axis=1))))
    return indices, separation, report


def coverage(valid, config):
    p, s = config["photometry"], config["selection"]
    cube = valid.reshape(len(valid), 4, 5)
    total, block = valid.sum(axis=1), cube.sum(axis=2)
    discovery = cube[:, :, s["discovery_indices_per_block"]].sum(axis=2)
    validation = cube[:, :, s["validation_indices_per_block"]].sum(axis=2)
    eligible = ((total >= p["minimum_exposures"]) & (block >= p["minimum_per_block"]).all(axis=1) &
                (discovery >= s["minimum_discovery_per_block"]).all(axis=1) &
                (validation >= s["minimum_validation_per_block"]).all(axis=1))
    return eligible, total, block, discovery, validation


def calibrate(mags, errors, valid, calibrators, cells, config):
    """Fit independent local medians; ensemble selection never sees validation magnitudes."""
    n = valid.shape[0]
    output, offset_errors = np.full_like(mags, np.nan), np.full_like(mags, np.nan)
    c, s = config["calibration"], config["selection"]
    disc = np.asarray([b * 5 + i for b in range(4) for i in s["discovery_indices_per_block"]])
    cal_cube = (valid & calibrators).reshape(n, 4, 5)
    stable = (cal_cube[:, :, s["discovery_indices_per_block"]].sum(axis=2) >=
              s["minimum_discovery_per_block"]).all(axis=1)
    baseline = median(np.where((valid & calibrators)[:, disc][None, :, :],
                                mags[:, :, disc], np.nan), axis=2) if n else np.empty((2, 0))
    records = []
    for iteration in range(c["iterations"]):
        output[:] = np.nan
        offset_errors[:] = np.nan
        current = []
        for cell in np.unique(cells[cells >= 0]):
            members = np.flatnonzero(cells == cell)
            for e in range(20):
                usable = members[stable[members] & valid[members, e] & calibrators[members, e]]
                for a, name in enumerate(ESTIMATORS):
                    residual = mags[a, usable, e] - baseline[a, usable]
                    good = np.isfinite(residual)
                    selected, residual = usable[good], residual[good]
                    row = {"cell": int(cell), "exposure_index": e, "estimator": name,
                           "n_calibrators": len(residual), "global_fallback": False,
                           "offset_mag": None, "offset_error_mag": None, "scatter_mag": None,
                           "status": "insufficient_local_calibrators"}
                    if len(residual) >= c["minimum_cell_stars"]:
                        offset = float(median(residual))
                        scatter = float(1.4826 * median(np.abs(residual - offset)))
                        scale = max(scatter, float(median(errors[a, selected, e])))
                        uncertainty = MEDIAN_FACTOR * scale / np.sqrt(len(residual))
                        ok = members[valid[members, e]]
                        output[a, ok, e] = mags[a, ok, e] - offset
                        offset_errors[a, ok, e] = uncertainty
                        row.update(offset_mag=offset, offset_error_mag=float(uncertainty),
                                   scatter_mag=scatter, status="calibrated")
                    current.append(row)
        records = current
        if iteration + 1 < c["iterations"]:
            discovery = output[:, :, disc]
            center = median(discovery, axis=2)
            scatter = 1.4826 * median(np.abs(discovery - center[:, :, None]), axis=2)
            stable &= np.all(np.isfinite(scatter) & (scatter <= c["variable_rejection_mad_mag"]), axis=0)
            # Re-estimate baselines only with corrected discovery photometry.
            baseline = center
    calibrated = valid & np.isfinite(output).all(axis=0)
    return output, offset_errors, calibrated, records


def block_statistics(mags, formal, offset_errors, indices, floor):
    n = mags.shape[1]
    values, uncertainty = np.full((2, n, 4), np.nan), np.full((2, n, 4), np.nan)
    for block in range(4):
        cols = [block * 5 + i for i in indices]
        sample, ferr, cerr = mags[:, :, cols], formal[:, :, cols], offset_errors[:, :, cols]
        ok = np.isfinite(sample)
        count = ok.sum(axis=2)
        center = median(sample, axis=2)
        scatter = 1.4826 * median(np.abs(sample - center[:, :, None]), axis=2)
        denominator = np.maximum(count, 1)
        formal_se = MEDIAN_FACTOR * np.sqrt(np.where(ok, ferr**2, 0).sum(axis=2)) / denominator
        scatter_se = MEDIAN_FACTOR * scatter / np.sqrt(denominator)
        cal_se = np.max(np.where(ok, cerr, 0), axis=2)
        error = np.sqrt(np.maximum(formal_se, scatter_se)**2 + cal_se**2 + floor**2)
        values[:, :, block] = center
        uncertainty[:, :, block] = np.where(count > 0, error, np.nan)
    return values, uncertainty


def select_pairs(mags, formal, offsets, eligible, config, forced_pair=None):
    s, n = config["selection"], mags.shape[1]
    d, de = block_statistics(mags, formal, offsets, s["discovery_indices_per_block"], s["block_error_floor_mag"])
    v, ve = block_statistics(mags, formal, offsets, s["validation_indices_per_block"], s["block_error_floor_mag"])
    delta = d[0][:, PAIRS[:, 1]] - d[0][:, PAIRS[:, 0]]
    pair = np.argmax(np.where(np.isfinite(delta), np.abs(delta), -np.inf), axis=1) if n else np.empty(0, dtype=int)
    if forced_pair is not None:
        pair = np.asarray(forced_pair, dtype=int)
    left, right = PAIRS[pair, 0], PAIRS[pair, 1]
    rows = np.arange(n)

    def contrast(values, error, aperture):
        change = values[aperture, rows, right] - values[aperture, rows, left]
        sigma = np.hypot(error[aperture, rows, right], error[aperture, rows, left])
        return change, sigma, np.abs(change) / sigma

    change, error, score = contrast(d, de, 0)
    check, check_error, check_score = contrast(v, ve, 0)
    aper_disc, _, aper_disc_score = contrast(d, de, 1)
    aper_val, _, aper_val_score = contrast(v, ve, 1)
    discovery_pass = (eligible & (np.abs(change) >= s["minimum_discovery_difference_mag"]) &
                      (score >= s["minimum_discovery_score"]))
    validation_pass = ((change * check > 0) & (np.abs(check) >= s["minimum_validation_difference_mag"]) &
                       (check_score >= s["minimum_validation_score"]))
    tolerance_d = np.maximum(s["psf_aperture_difference_tolerance_mag"],
                             s["psf_aperture_difference_fraction"] * np.abs(change))
    tolerance_v = np.maximum(s["psf_aperture_difference_tolerance_mag"],
                             s["psf_aperture_difference_fraction"] * np.abs(check))
    aperture_pass = ((change * aper_disc > 0) & (check * aper_val > 0) &
                     (np.abs(aper_disc) >= s["minimum_aperture_difference_mag"]) &
                     (np.abs(aper_val) >= s["minimum_aperture_difference_mag"]) &
                     (aper_disc_score >= s["minimum_aperture_score"]) &
                     (aper_val_score >= s["minimum_aperture_score"]) &
                     (np.abs(change - aper_disc) <= tolerance_d) &
                     (np.abs(check - aper_val) <= tolerance_v))
    return {"pair_index": pair, "block_a": left, "block_b": right,
            "discovery_delta_mag": change, "discovery_error_mag": error, "discovery_score": score,
            "validation_delta_mag": check, "validation_error_mag": check_error, "validation_score": check_score,
            "aperture_discovery_delta_mag": aper_disc, "aperture_validation_delta_mag": aper_val,
            "discovery_pass": discovery_pass, "validation_pass": validation_pass,
            "aperture_pass": aperture_pass, "screen_pass": discovery_pass & validation_pass & aperture_pass}


def analyze(mags, errors, valid, calibrators, cells, config):
    calibrated, offsets, clean, records = calibrate(mags, errors, valid, calibrators, cells, config)
    counts = coverage(clean, config)
    selected = select_pairs(calibrated, errors, offsets, counts[0], config)
    return calibrated, offsets, counts, selected, records


def null_controls(calibrated, errors, offsets, eligible, config):
    ids = np.flatnonzero(eligible)
    if not len(ids):
        return {"eligible_sources": 0, "replicate_candidate_counts": [], "status": "not_assessed"}
    sample, err, off = calibrated[:, ids, :], errors[:, ids, :], offsets[:, ids, :]
    residual = sample.copy()
    for b in range(4):
        cols = slice(b * 5, (b + 1) * 5)
        residual[:, :, cols] -= median(sample[:, :, cols], axis=2)[:, :, None]
    rng, counts = np.random.default_rng(config["controls"]["seed"]), []
    for _ in range(config["controls"]["replicates"]):
        signs = rng.choice([-1.0, 1.0], size=(len(ids), 20))
        result = select_pairs(residual * signs[None, :, :], err, off, np.ones(len(ids), bool), config)
        counts.append(int(result["screen_pass"].sum()))
    return {"eligible_sources": len(ids), "replicate_candidate_counts": counts, "status": "completed",
            "seed": config["controls"]["seed"], "calibration_refitted": False,
            "interpretation": config["controls"]["interpretation"]}


def screen_frames(frames, config, exposure_metadata=None):
    """Consume exactly twenty frames, retaining aligned arrays rather than catalogs."""
    validate_config(config)
    iterator = iter(frames)
    try:
        reference = next(iterator).reset_index(drop=True)
    except StopIteration as exc:
        raise ValueError("Twenty exposure catalogs are required") from exc
    for field in FIELDS:
        if field not in reference:
            raise ValueError(f"Missing source column: {field}")
    n = len(reference)
    mags, errors = np.full((2, n, 20), np.nan), np.full((2, n, 20), np.nan)
    valid, jump, calibrators = (np.zeros((n, 20), bool) for _ in range(3))
    aligned_rows = np.full((n, 20), -1, dtype=np.int64)
    separation = np.full((n, 20), np.nan)
    meta = exposure_metadata or [{"product": f"provided_exposure_{i:02d}", "block_id": str(i // 5)} for i in range(20)]
    if len(meta) != 20:
        raise ValueError("Twenty exposure metadata records are required")
    finite = (np.isfinite(reference.ra) & np.isfinite(reference.dec) &
              (reference.ra >= 0) & (reference.ra < 360) & (reference.dec >= -90) & (reference.dec <= 90)).to_numpy()
    center = (float(median(reference.ra[finite])), float(median(reference.dec[finite]))) if finite.any() else (0.0, 0.0)
    registration = []
    for e in range(20):
        if e == 0:
            frame = reference
            indices = np.where(finite, np.arange(n), -1)
            dist = np.where(finite, 0.0, np.nan)
            report = {"status": "reference", "registration_stars": int(finite.sum()),
                      "offset_x_arcsec": 0.0, "offset_y_arcsec": 0.0, "residual_mad_arcsec": 0.0}
        else:
            try:
                frame = next(iterator).reset_index(drop=True)
            except StopIteration as exc:
                raise ValueError("Twenty exposure catalogs are required") from exc
            if any(field not in frame for field in FIELDS):
                raise ValueError(f"Missing required columns in exposure {e}")
            indices, dist, report = register(reference, frame, center, config)
        rows = np.flatnonzero(indices >= 0)
        matched = frame.iloc[indices[rows]]
        aligned_rows[:, e], separation[:, e] = indices, dist
        valid[rows, e], calibrators[rows, e] = quality(matched, config), bright(matched, config)
        jump[rows, e] = matched.image_flags.to_numpy() == 4
        for a, estimator in enumerate(ESTIMATORS):
            flux, error = matched[estimator].to_numpy(), matched[estimator + "_err"].to_numpy()
            good = valid[rows, e]
            mags[a, rows[good], e] = 31.4 - 2.5 * np.log10(flux[good])
            errors[a, rows[good], e] = MAG_FACTOR * error[good] / flux[good]
        registration.append({**meta[e], **report, "exposure_index": e,
                             "catalog_rows": len(frame), "matched_sources": len(rows),
                             "usable_photometry": int(valid[:, e].sum())})
    try:
        next(iterator)
    except StopIteration:
        pass
    else:
        raise ValueError("More than twenty exposure catalogs supplied")
    x, y = reference.x_centroid.to_numpy(), reference.y_centroid.to_numpy()
    cells = np.full(n, -1, dtype=np.int64)
    position = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0) & (x < 4000) & (y < 4000)
    width = config["calibration"]["cell_width_pixels"]
    cells[position] = (x[position] // width).astype(int) + 100 * (y[position] // width).astype(int)
    raw_counts = coverage(valid, config)
    cal, offsets, counts, selected, calibration = analyze(mags, errors, valid, calibrators, cells, config)
    zero_valid = valid & ~jump
    zero_raw_counts = coverage(zero_valid, config)
    zcal, zoffsets, zcounts, zselected, zrecords = analyze(mags, errors, zero_valid, calibrators, cells, config)
    zero_fixed = select_pairs(zcal, errors, zoffsets, zcounts[0], config, selected["pair_index"])
    zero_same_sign = zero_fixed["discovery_delta_mag"] * selected["discovery_delta_mag"] > 0
    zero_repeated = zero_fixed["screen_pass"] & zero_same_sign
    eligible, total, block, discovery, validation = counts
    status = np.full(n, "insufficient_photometric_coverage", dtype=object)
    basic = ((raw_counts[1] >= config["photometry"]["minimum_exposures"]) &
             (raw_counts[2] >= config["photometry"]["minimum_per_block"]).all(axis=1))
    status[basic & ~(raw_counts[3] >= config["selection"]["minimum_discovery_per_block"]).all(axis=1)] = "insufficient_discovery_coverage"
    status[basic & ~(raw_counts[4] >= config["selection"]["minimum_validation_per_block"]).all(axis=1)] = "insufficient_validation_coverage"
    status[raw_counts[0] & ~eligible] = "insufficient_local_calibration"
    status[eligible] = "screened_no_large_discovery_contrast"
    status[selected["discovery_pass"]] = "heldout_not_repeated"
    status[selected["discovery_pass"] & selected["validation_pass"]] = "aperture_not_supported"
    status[selected["screen_pass"]] = "provisional_compact_source_variability_lead"
    ledger = pd.DataFrame({"reference_row": np.arange(n), "reference_label": reference.label,
                           "reference_product": meta[0]["product"], "ra_deg": reference.ra,
                           "dec_deg": reference.dec, "cell": cells,
                           "matched_exposures": (aligned_rows >= 0).sum(axis=1),
                           "photometrically_valid_exposures": raw_counts[1], "calibrated_exposures": total,
                           "jump_flagged_exposures": (jump & valid).sum(axis=1),
                           "eligible": eligible, "status": status,
                           "zero_jump_valid_exposures": zero_valid.sum(axis=1),
                           "zero_jump_eligible": zcounts[0], **selected})
    ledger["screen_pass"] = pd.array(np.where(eligible, selected["screen_pass"], None), dtype="boolean")
    ledger["zero_jump_screen_pass"] = pd.array(np.where(zcounts[0], zselected["screen_pass"], None), dtype="boolean")
    ledger["zero_jump_primary_pair_pass"] = pd.array(np.where(zcounts[0], zero_repeated, None), dtype="boolean")
    ledger["zero_jump_discovery_delta_mag"] = zero_fixed["discovery_delta_mag"]
    ledger["zero_jump_validation_delta_mag"] = zero_fixed["validation_delta_mag"]
    ledger["zero_jump_status"] = np.where(zcounts[0], np.where(zero_repeated, "repeated_primary_pair",
        np.where(zero_fixed["screen_pass"] & ~zero_same_sign, "opposite_sign_primary_pair", "not_recovered_primary_pair")),
        "inconclusive_coverage_or_calibration")
    for b in range(4):
        for name, value in (("usable", raw_counts[2]), ("discovery_usable", raw_counts[3]),
                            ("validation_usable", raw_counts[4]), ("calibrated", block),
                            ("discovery_calibrated", discovery), ("validation_calibrated", validation)):
            ledger[f"block_{b}_{name}"] = value[:, b]
    ids = np.flatnonzero(selected["screen_pass"])
    candidates = ledger.iloc[ids].copy()
    candidates.insert(0, "candidate_id", [f"ROMAN-LMC-{i:07d}" for i in ids])
    candidates["novelty_status"], candidates["pixel_validation"] = "unverified", "pending"
    candidates["claim_limit"] = config["claim_limit"]
    candidates = candidates.sort_values(["validation_score", "discovery_score", "candidate_id"],
                                         ascending=[False, False, True])
    measurement_columns = ["candidate_id", "reference_row", "exposure_index", "block_id", "product", "catalog_row",
                           "estimator", "raw_mag", "formal_error_mag", "calibrated_mag", "calibration_error_mag",
                           "match_separation_arcsec", "usable", "jump_flag"]
    measurements = []
    for i in ids:
        for e in range(20):
            for a, estimator in enumerate(ESTIMATORS):
                measurements.append([f"ROMAN-LMC-{i:07d}", i, e, meta[e]["block_id"], meta[e]["product"], aligned_rows[i, e],
                                     estimator, mags[a, i, e], errors[a, i, e], cal[a, i, e], offsets[a, i, e],
                                     separation[i, e], bool(valid[i, e]), bool(jump[i, e])])
    calibration_frame = pd.DataFrame([{**row, "analysis": "primary"} for row in calibration] +
                                     [{**row, "analysis": "zero_jump"} for row in zrecords],
                                     columns=["analysis", "cell", "exposure_index", "estimator", "n_calibrators",
                                              "global_fallback", "offset_mag", "offset_error_mag", "scatter_mag", "status"])
    missing_calibration = int((raw_counts[0] & ~eligible).sum())
    zero_missing_calibration = int((zero_raw_counts[0] & ~zcounts[0]).sum())
    assessed = bool(eligible.any())
    scientific_status = ("screened" if not missing_calibration else "partial_screen_insufficient_calibration") if assessed else (
        "not_assessed_insufficient_calibration" if raw_counts[0].any() else "not_assessed_no_eligible_sources")
    summary = {"schema": "open-space/roman-lmc-result/1", "scientific_status": scientific_status,
               "reference_sources": n, "photometrically_eligible_sources": int(raw_counts[0].sum()),
               "screened_sources": int(eligible.sum()), "unassessed_calibration_sources": missing_calibration,
               "candidate_records": len(ids), "candidate_sources": len(ids) if assessed and not missing_calibration else None,
               "outcome_counts": ledger.status.value_counts().to_dict(),
               "zero_jump": {"photometrically_eligible_sources": int(zero_raw_counts[0].sum()),
                             "screened_sources": int(zcounts[0].sum()),
                             "unassessed_calibration_sources": zero_missing_calibration,
                             "candidate_records": int(zselected["screen_pass"].sum()),
                             "candidate_sources": int(zselected["screen_pass"].sum()) if zcounts[0].any() and not zero_missing_calibration else None,
                             "primary_candidates_repeated": int(zero_repeated[ids].sum()),
                             "primary_candidates_opposite_sign": int((zero_fixed["screen_pass"] & ~zero_same_sign)[ids].sum()),
                             "primary_candidates_unassessed": int((~zcounts[0][ids]).sum())},
               "controls": null_controls(cal, errors, offsets, eligible, config),
               "claim_limit": config["claim_limit"], "novelty_status": "unverified",
               "reference_selection_limit": "Only sources present in exposure 0; missing-reference transients are outside the screen.",
               "uncertainty_limit": "Ranking errors include empirical block floors, but not full cross-exposure calibration covariance.",
               "registration": {"failed_exposures": [i for i, row in enumerate(registration) if row["status"] not in ("registered", "reference")]}}
    return {"summary": summary, "ledger": ledger, "candidates": candidates,
            "registration": pd.DataFrame(registration), "calibration": calibration_frame,
            "candidate_measurements": pd.DataFrame(measurements, columns=measurement_columns)}


def input_manifest(selection_path, cache, budget):
    rows = json.loads(selection_path.read_text())["rows"]
    if len(rows) != 20 or sum(row["product"]["size"] for row in rows) > budget:
        raise ValueError("Expected twenty products within the frozen byte budget")
    names = [row["product"]["filename"] for row in rows]
    if len(set(names)) != 20 or len({row["fileSetName"] for row in rows}) != 20:
        raise ValueError("Repeated product or parent exposure in selection")
    blocks = list(dict.fromkeys(row["block_id"] for row in rows))
    if len(blocks) != 4 or [row["block_id"] for row in rows] != [b for b in blocks for _ in range(5)]:
        raise ValueError("Expected four ordered blocks of five exposures")
    starts = [datetime.fromisoformat(row["exposure_start_time"].replace("Z", "+00:00")) for row in rows]
    if any(a >= b for a, b in zip(starts, starts[1:])):
        raise ValueError("Exposures must be strictly time ordered")
    records = []
    for i, row in enumerate(rows):
        name, size = row["product"]["filename"], row["product"]["size"]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or ".." in name:
            raise ValueError("Unsafe product name")
        if row["detector"] != "WFI01" or row["optical_element"] != "F146" or str(row["program"]).lstrip("0") != "1018":
            raise ValueError("Selection leaves the frozen WFI01/F146/PID1018 field")
        receipt_path = selection_path.parent / "receipts" / (name + ".json")
        receipt = json.loads(receipt_path.read_text())
        expected = {"product_name": name, "dataset": row["fileSetName"], "expected_bytes": size,
                    "bytes": size, "outcome": "retrieved", "status": 200}
        if any(receipt.get(key) != value for key, value in expected.items()):
            raise ValueError(f"Receipt identity failure: {name}")
        path = cache / name
        if path.stat().st_size != size or sha256(path) != receipt["raw_sha256"]:
            raise ValueError(f"Original product checksum failure: {name}")
        records.append({"product": name, "dataset": row["fileSetName"], "block_id": row["block_id"],
                        "block_index": i % 5, "archive_block_index": row["block_index"],
                        "time_start": row["exposure_start_time"], "time_end": row["exposure_end_time"],
                        "field_ra_deg": float(row["ra"]), "field_dec_deg": float(row["dec"]),
                        "bytes": size, "sha256": receipt["raw_sha256"], "receipt_sha256": sha256(receipt_path)})
    return records


def check_coordinate_convention(frame, record):
    """Check the declared degree convention against frozen field metadata; change no rows."""
    finite = np.isfinite(frame.ra.to_numpy()) & np.isfinite(frame.dec.to_numpy())
    record["field_center_offset_deg"] = None
    if not finite.any():
        record["coordinate_convention_check"] = "unassessed_no_finite_coordinates"
        return
    ra = float(np.median(frame.ra.to_numpy()[finite]))
    dec = float(np.median(frame.dec.to_numpy()[finite]))
    field_ra, field_dec = record["field_ra_deg"], record["field_dec_deg"]
    if not (0 <= ra < 360 and -90 <= dec <= 90 and
            np.isfinite(field_ra) and np.isfinite(field_dec) and 0 <= field_ra < 360 and -90 <= field_dec <= 90):
        raise ValueError(f"Invalid degree-coordinate median or frozen field center: {record['product']}")
    dra = np.deg2rad((ra - field_ra + 180) % 360 - 180)
    ddec = np.deg2rad(dec - field_dec)
    haversine = np.sin(ddec / 2)**2 + np.cos(np.deg2rad(dec)) * np.cos(np.deg2rad(field_dec)) * np.sin(dra / 2)**2
    offset = float(np.rad2deg(2 * np.arcsin(np.sqrt(np.clip(haversine, 0, 1)))))
    record["field_center_offset_deg"] = offset
    if offset > 1.0:
        raise ValueError(f"Coordinate median is {offset:.6f} deg from frozen field center: {record['product']}")
    record["coordinate_convention_check"] = "passed_1deg_field_center_sanity_check"


def read_catalogs(records, cache):
    import pyarrow.parquet as pq
    for record in records:
        path = cache / record["product"]
        schema = pq.read_schema(path)
        meta = {k.decode(): v.decode() for k, v in (schema.metadata or {}).items()}
        expected = {"roman.meta.telescope": "ROMAN", "roman.meta.program.category": "COM",
                    "roman.meta.model_type": "ImageSourceCatalogModel", "roman.meta.instrument.detector": "WFI01",
                    "roman.meta.instrument.optical_element": "F146"}
        if any(meta.get(key) != value for key, value in expected.items()):
            raise ValueError(f"Unexpected catalog identity: {record['product']}")
        for name in ESTIMATORS:
            for column in (name, name + "_err"):
                if (schema.field(column).metadata or {}).get(b"unit") != b"nJy":
                    raise ValueError(f"Unexpected flux unit: {column}")
        for column, unit in (("x_centroid", b"pix"), ("y_centroid", b"pix"),
                             ("fwhm", b"arcsec"), ("nn_distance", b"arcsec")):
            if (schema.field(column).metadata or {}).get(b"unit") != unit:
                raise ValueError(f"Unexpected geometric unit: {column}")
        for column in ("ra", "dec"):
            # The bounded LMC schema probe found missing units serialized as
            # literal "None". Keep the explicitly recorded degree convention.
            if (schema.field(column).metadata or {}).get(b"unit") not in (None, b"None", b"deg"):
                raise ValueError(f"Unexpected sky-coordinate unit: {column}")
        frame = pq.read_table(path, columns=FIELDS).to_pandas()
        check_coordinate_convention(frame, record)
        yield frame


def write_results(output, result, manifest):
    if output.exists() and any(output.iterdir()):
        raise ValueError("Output is not empty; choose a new run directory")
    output.mkdir(parents=True, exist_ok=True)
    for key, filename in (("ledger", "source_ledger.csv.gz"), ("candidate_measurements", "candidate_measurements.csv.gz")):
        with (output / filename).open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
                result[key].to_csv(compressed, index=False, float_format="%.12g")
    for key in ("candidates", "registration", "calibration"):
        result[key].to_csv(output / (key + ".csv"), index=False, float_format="%.12g")
    (output / "summary.json").write_text(json.dumps(result["summary"], indent=2, sort_keys=True, allow_nan=False) + "\n")
    manifest["outputs_sha256"] = {path.name: sha256(path) for path in sorted(output.iterdir())}
    (output / "run_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, default=ROOT / "selection.json")
    parser.add_argument("--config", type=Path, default=ROOT / "screen_config.json")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--budget-bytes", type=int, default=1_000_000_000)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    validate_config(config)
    if args.budget_bytes < 1 or args.budget_bytes > 1_000_000_000:
        raise ValueError("Budget must be positive and cannot exceed the frozen 1GB ceiling")
    if args.output.exists() and any(args.output.iterdir()):
        raise ValueError("Output is not empty; choose a new run directory")
    records = input_manifest(args.selection, args.cache, args.budget_bytes)
    result = screen_frames(read_catalogs(records, args.cache), config, records)
    manifest = {"schema": "open-space/roman-lmc-run/1", "selection_sha256": sha256(args.selection),
                "config_sha256": sha256(args.config), "code_sha256": sha256(Path(__file__)),
                "products": records, "read_columns": FIELDS, "budget_bytes": args.budget_bytes,
                "input_checksums_verified": True, "observational": True,
                "coordinate_convention": "RA/Dec in degrees, treated as ICRS; no proper-motion propagation",
                "versions": {"numpy": np.__version__, "pandas": pd.__version__}}
    write_results(args.output, result, manifest)
    print(json.dumps({key: result["summary"][key] for key in
                      ("scientific_status", "reference_sources", "screened_sources", "candidate_records", "candidate_sources")}))


if __name__ == "__main__":
    main()
