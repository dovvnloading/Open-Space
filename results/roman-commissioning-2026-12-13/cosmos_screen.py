#!/usr/bin/env python3
"""Reproducible exploratory Roman COSMOS compact-source variability screen.

`project` reads pinned original Parquet catalogs and deposits only the columns
used by the screen. `screen` runs offline on those projected measurements.
The exact cuts are read from cosmos_config.json, committed before rankings.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1] / "runs" / ROOT.name / "catalogs"
ARCSEC = np.pi / (180.0 * 3600.0)
FIELDS = ["label", "ra", "dec", "x_centroid", "y_centroid", "fwhm",
          "nn_distance", "is_extended", "warning_flags", "image_flags",
          "image_flags2", "psf_flags", "psf_gof", "psf_flux", "psf_flux_err",
          "aper04_flux", "aper04_flux_err", "aper08_flux", "aper08_flux_err"]
QUALITY_FLAGS = ("warning_flags", "image_flags", "image_flags2")
OPTIONAL_PSF_FIELDS = ("psf_flags", "psf_gof", "psf_flux", "psf_flux_err")
APERTURE_FIELDS = ("aper04_flux", "aper04_flux_err", "aper08_flux", "aper08_flux_err")
MEASUREMENT_COLUMNS = ["reference_row", "filter", "visit_index", "visit", "product", "label",
                       "aperture", "flux_njy", "flux_err_njy", "raw_mag", "calibrated_mag",
                       "total_mag_err", "ra_deg", "dec_deg", "match_sep_arcsec", "skycell",
                       "nn_distance_arcsec", "fwhm_arcsec", "time_first", "time_last"]
CALIBRATION_COLUMNS = ["visit_index", "skycell", "offset_mag", "empirical_pair_scatter_mag",
                       "error_floor_mag", "offset_error_mag", "n_calibrators", "global_fallback",
                       "filter", "aperture"]


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_csv_gz(path, frame):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Stable gzip header, full float precision; this is a projection, not a fit.
    with path.open("wb") as f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as g:
            with io.TextIOWrapper(g, encoding="utf-8", newline="") as text:
                frame.to_csv(text, index=False, float_format="%.17g")


def xyz(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)))


def robust(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    if not len(values):
        raise ValueError("No finite calibration measurements")
    for _ in range(4):
        center = float(np.median(values))
        scale = float(1.4826 * np.median(np.abs(values - center)))
        keep = np.abs(values - center) <= max(3.0 * scale, 0.03)
        if keep.all() or keep.sum() < 10:
            break
        values = values[keep]
    return center, max(scale, 0.0), len(values)


def deduplicate(frame, radius):
    """Keep one skycell copy per detection; copies share photons."""
    frame = frame.sort_values(["edge_pixels", "product", "label"], ascending=[False, True, True])
    frame = frame.reset_index(drop=True)
    coords = xyz(frame.ra.to_numpy(), frame.dec.to_numpy())
    pairs = cKDTree(coords).query_pairs(radius * ARCSEC, output_type="ndarray")
    parent = np.arange(len(frame))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        a, b = find(a), find(b)
        if a != b:
            parent[max(a, b)] = min(a, b)
    roots = np.array([find(i) for i in range(len(frame))], dtype=int)
    kept = np.flatnonzero(roots == np.arange(len(frame)))
    result = frame.iloc[kept].copy()
    result["duplicate_copies"] = np.bincount(roots, minlength=len(frame))[kept]
    return result.sort_values(["ra", "dec", "product", "label"]).reset_index(drop=True)


def project(cache, output):
    import pyarrow.parquet as pq

    config = json.loads((ROOT / "cosmos_config.json").read_text())
    plan = json.loads((ROOT / "cosmos_catalog_plan.json").read_text())
    # Stage one narrow product at a time, then reduce one visit at a time.
    # The complete selection must not remain resident as 910 DataFrames.
    output = output.resolve()
    staging = output / ".product-projections"
    staging.mkdir(parents=True, exist_ok=True)
    groups, products = {}, []
    for number, product in enumerate(plan["products"], 1):
        name = product["filename"]
        path = cache / name
        receipt = json.loads((ROOT / "receipts" / "catalogs" / (name + ".json")).read_text())
        if not receipt.get("complete") or digest(path) != receipt["sha256"]:
            raise ValueError(f"Original product checksum failure: {name}")
        try:
            schema = pq.read_schema(path)
            source_rows = pq.read_metadata(path).num_rows
            missing = [field for field in FIELDS if field not in schema.names]
            meta = {k.decode(): v.decode() for k, v in (schema.metadata or {}).items()}
        except Exception as exc:
            raise ValueError(f"Invalid catalog schema: {name} ({type(exc).__name__})") from exc
        required_missing = [field for field in missing
                            if field not in QUALITY_FLAGS + OPTIONAL_PSF_FIELDS
                            and not (source_rows == 0 and field in APERTURE_FIELDS)]
        if required_missing:
            raise ValueError(f"Missing required source columns: {name}: {', '.join(required_missing)}")
        required_meta = ("roman.meta.coadd_info.time_first", "roman.meta.coadd_info.time_last",
                         "roman.meta.instrument.optical_element", "roman.meta.observation.exposure_grouping",
                         "roman.meta.wcsinfo.image_shape.1", "roman.meta.wcsinfo.image_shape.0",
                         "roman.meta.wcsinfo.skycell_name")
        absent_meta = [key for key in required_meta if key not in meta]
        if absent_meta:
            raise ValueError(f"Missing required catalog metadata: {name}: {', '.join(absent_meta)}")
        if meta.get("roman.meta.telescope") != "ROMAN" or meta.get("roman.meta.program.category") != "COM":
            raise ValueError(f"Unexpected mission or program category: {name}")
        if meta.get("roman.meta.model_type") != "MosaicSourceCatalogModel":
            raise ValueError(f"Not an imaging mosaic source catalog: {name}")
        first = meta["roman.meta.coadd_info.time_first"]
        if first[:10] not in ("2026-10-24", "2026-11-12"):
            raise ValueError(f"Unfrozen discovery epoch: {name}: {first}")
        filt = meta["roman.meta.instrument.optical_element"]
        visit = meta["roman.meta.observation.exposure_grouping"]
        parents = sorted(v for k, v in meta.items() if k.startswith("roman.meta.resample.members."))
        if len(parents) != len(set(parents)):
            raise ValueError(f"Repeated parent exposure in {name}")
        if filt not in config["filters"]:
            raise ValueError(f"Unfrozen filter: {name}: {filt}")
        for field in APERTURE_FIELDS:
            if field in missing:  # Only a footer-confirmed empty catalog can omit measurements.
                continue
            if (schema.field(field).metadata or {}).get(b"unit") != b"nJy":
                raise ValueError(f"Unexpected flux unit: {name}: {field}")
        try:
            nx = int(meta["roman.meta.wcsinfo.image_shape.1"])
            ny = int(meta["roman.meta.wcsinfo.image_shape.0"])
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid image shape metadata: {name}") from exc
        try:
            table = pq.read_table(path, columns=[field for field in FIELDS if field not in missing])
        except Exception as exc:
            raise ValueError(f"Cannot read selected source columns: {name} ({type(exc).__name__})") from exc
        if table.num_rows != source_rows:
            raise ValueError(f"Catalog row count changed during projection: {name}")
        frame = table.to_pandas()
        # Unknown quality must never be confused with an observed zero bitmask.
        # PSF columns are unused diagnostics in this aperture-based screen.
        for field in missing:
            if field in APERTURE_FIELDS:
                frame[field] = pd.Series(index=frame.index, dtype="float64")
            else:
                frame[field] = -1 if field in QUALITY_FLAGS else np.nan
        known_quality = np.ones(len(frame), dtype=bool)
        for field in QUALITY_FLAGS:
            values = pd.to_numeric(frame[field], errors="coerce")
            known = np.isfinite(values) & (values >= 0)
            frame[field] = values.where(known, -1)
            known_quality &= known.to_numpy(dtype=bool)
        frame["quality_metadata_complete"] = known_quality
        finite = np.isfinite(frame.ra) & np.isfinite(frame.dec)
        frame = frame.loc[finite].copy()
        frame["edge_pixels"] = np.minimum.reduce([frame.x_centroid, frame.y_centroid,
                                                  nx - 1 - frame.x_centroid, ny - 1 - frame.y_centroid])
        frame["product"] = name
        frame["skycell"] = meta["roman.meta.wcsinfo.skycell_name"]
        frame["n_input_exposures"] = len(parents)
        frame["visit"] = visit
        frame["filter"] = filt
        frame["time_first"] = first
        frame["time_last"] = meta["roman.meta.coadd_info.time_last"]
        staged = staging / (name + ".csv.gz")
        write_csv_gz(staged, frame)
        groups.setdefault((filt, visit), []).append(staged)
        products.append({"product": name, "archive_sha256": receipt["sha256"],
                         "rows": table.num_rows, "finite_positions": int(finite.sum()),
                         "disposition": "empty_catalog" if source_rows == 0 else "projected",
                         "missing_columns": missing,
                         "missing_quality_columns": [field for field in missing if field in QUALITY_FLAGS],
                         "unknown_quality_rows": int((~known_quality).sum()),
                         "finite_position_unknown_quality_rows": int((~frame.quality_metadata_complete).sum()),
                         "filter": filt, "visit": visit, "time_first": first,
                         "time_last": meta["roman.meta.coadd_info.time_last"],
                         "pipeline": meta.get("roman.meta.calibration_software_version"),
                         "parents": parents, "skycell": meta["roman.meta.wcsinfo.skycell_name"]})
        if number % 50 == 0:
            print(f"Projecting {number}/{len(plan['products'])}", flush=True)
    visits = []
    parent_sets = {}
    for (filt, visit), paths in sorted(groups.items()):
        frame = pd.concat((pd.read_csv(path) for path in paths), ignore_index=True)
        raw_count = len(frame)
        frame = deduplicate(frame, config["duplicate_radius_arcsec"])
        path = output / f"{filt}_{visit}.csv.gz"
        write_csv_gz(path, frame)
        visit_products = [row for row in products if row["visit"] == visit and row["filter"] == filt]
        pset = set(p for row in visit_products for p in row["parents"])
        for other_visit, other_set in parent_sets.items():
            if pset & other_set:
                raise ValueError(f"Visits share parent exposures: {visit}, {other_visit}")
        parent_sets[(filt, visit)] = pset
        try:
            projection_path = str(path.relative_to(ROOT.resolve()))
        except ValueError:
            projection_path = str(path)
        visits.append({"file": projection_path, "sha256": digest(path), "filter": filt,
                       "visit": visit, "raw_rows": raw_count, "deduplicated_rows": len(frame),
                       "time_first": min(row["time_first"] for row in visit_products),
                       "time_last": max(row["time_last"] for row in visit_products),
                       "parent_exposures": sorted(pset)})
        print(f"Projected {filt} {visit}: {raw_count} rows -> {len(frame)} distinct detections", flush=True)
        for staged in paths:
            staged.unlink()
    staging.rmdir()
    write_json(ROOT / "cosmos_projection_manifest.json", {"products": products, "visits": visits,
               "config_sha256": digest(ROOT / "cosmos_config.json"),
               "screen_code_sha256": digest(Path(__file__)), "input_product_count": len(products),
               "schema_policy": "Absent/null quality flags are unknown (-1), never zero; unknown-quality rows are ineligible. Missing unused PSF diagnostics are NaN. Footer-confirmed empty catalogs may omit aperture measurement columns; nonempty catalogs must contain them."})


def associate(frames, radius):
    """Reference-selected mutual nearest neighbors; preserve missing coverage."""
    base = frames[0]
    bxyz = xyz(base.ra, base.dec)
    bt = cKDTree(bxyz)
    indices = [np.arange(len(base))]
    distances = [np.zeros(len(base))]
    for frame in frames[1:]:
        if not len(frame):
            indices.append(np.full(len(base), -1, dtype=int))
            distances.append(np.full(len(base), np.inf))
            continue
        fxyz = xyz(frame.ra, frame.dec)
        ft = cKDTree(fxyz)
        dist, idx = ft.query(bxyz, k=2)
        _, reverse = bt.query(fxyz, k=1)
        j = idx[:, 0]
        good = (dist[:, 0] <= radius * ARCSEC) & (dist[:, 1] > radius * ARCSEC)
        good &= reverse[j] == np.arange(len(base))
        indices.append(np.where(good, j, -1))
        distances.append(dist[:, 0] / ARCSEC)
    indices = np.array(indices).T
    matched = np.all(indices >= 0, axis=1)
    return indices, np.array(distances).T, matched


def calibrate(mags, formal, cal, cells, config):
    """Robust ensemble offsets; independent empirical floors per aperture."""
    corrected, errors = mags.copy(), formal.copy()
    rows = []
    unique = sorted(set(cells))
    for j in range(4):
        delta = mags[:, j] - mags[:, 0]
        if j == 0:
            global_center, global_scale, global_n = 0.0, 0.0, int(cal.sum())
        else:
            global_center, global_scale, global_n = robust(delta[cal])
        if global_n < config["minimum_local_calibrators"]:
            raise ValueError("Insufficient global calibration population")
        for cell in unique:
            local = (cells == cell) & cal
            fallback = int(local.sum()) < config["minimum_local_calibrators"]
            if j == 0:
                center, scale, n = 0.0, 0.0, int(local.sum())
            elif fallback:
                center, scale, n = global_center, global_scale, global_n
            else:
                center, scale, n = robust(delta[local])
                if n < config["minimum_local_calibrators"]:
                    center, scale, n = global_center, global_scale, global_n
                    fallback = True
            floor = max(config["minimum_error_floor_mag"], scale / np.sqrt(2))
            offset_error = 1.2533 * scale / np.sqrt(max(n, 1))
            select = cells == cell
            corrected[select, j] -= center
            errors[select, j] = np.sqrt(formal[select, j] ** 2 + floor ** 2 + offset_error ** 2)
            rows.append({"visit_index": j, "skycell": str(cell), "offset_mag": center,
                         "empirical_pair_scatter_mag": scale, "error_floor_mag": floor,
                         "offset_error_mag": offset_error, "n_calibrators": n,
                         "global_fallback": fallback})
    return corrected, errors, rows


def metrics(m, e):
    w = 1.0 / e ** 2
    early = np.sum(m[:, :2] * w[:, :2], axis=1) / np.sum(w[:, :2], axis=1)
    late = np.sum(m[:, 2:] * w[:, 2:], axis=1) / np.sum(w[:, 2:], axis=1)
    uncertainty = np.sqrt(1 / np.sum(w[:, :2], axis=1) + 1 / np.sum(w[:, 2:], axis=1))
    delta = late - early
    pairs = m[:, 2:] - m[:, :2]
    pair_errors = np.sqrt(e[:, 2:] ** 2 + e[:, :2] ** 2)
    within = np.column_stack((m[:, 1] - m[:, 0], m[:, 3] - m[:, 2]))
    within_err = np.column_stack((np.hypot(e[:, 0], e[:, 1]), np.hypot(e[:, 2], e[:, 3])))
    return {"early_mag": early, "late_mag": late, "delta_mag": delta, "delta_err": uncertainty,
            "z": np.abs(delta) / uncertainty, "min_pair_z": np.min(np.abs(pairs) / pair_errors, axis=1),
            "pair_sign_agree": np.all(pairs * delta[:, None] > 0, axis=1),
            "max_within_z": np.max(np.abs(within) / within_err, axis=1),
            "within_delta": within, "within_z": np.abs(within) / within_err}


def screen(out):
    config = json.loads((ROOT / "cosmos_config.json").read_text())
    manifest = json.loads((ROOT / "cosmos_projection_manifest.json").read_text())
    if digest(ROOT / "cosmos_config.json") != manifest["config_sha256"]:
        raise ValueError("Configuration changed after projection")
    ledgers, measurements, calibration, summaries = [], [], [], []
    for filt in config["filters"]:
        vv = sorted([v for v in manifest["visits"] if v["filter"] == filt], key=lambda v: (v["time_first"], v["visit"]))
        if len(vv) != 4:
            raise ValueError(f"Expected four visits for {filt}, found {len(vv)}")
        if [v["time_first"][:10] for v in vv] != ["2026-10-24"] * 2 + ["2026-11-12"] * 2:
            raise ValueError("Unexpected chronological epoch/visit partition")
        frames = []
        for v in vv:
            if digest(ROOT / v["file"]) != v["sha256"]:
                raise ValueError(f"Projection checksum failure: {v['file']}")
            frames.append(pd.read_csv(ROOT / v["file"]))
        indices, sep, matched = associate(frames, config["association_radius_arcsec"])
        base = frames[0]
        ledger = pd.DataFrame({"reference_row": np.arange(len(base)), "filter": filt,
                               "ra_deg": base.ra, "dec_deg": base.dec, "skycell": base.skycell,
                               "matched_four_visits": matched, "eligible": False,
                               "screen_pass": False, "status": "incomplete_or_ambiguous_association"})
        idx = np.flatnonzero(matched)
        aligned = [f.iloc[indices[matched, j]].reset_index(drop=True) for j, f in enumerate(frames)]
        clean = np.ones(len(idx), dtype=bool)
        reasons = np.full(len(idx), "", dtype=object)

        def require(mask, why):
            nonlocal clean, reasons
            reasons[(~mask) & clean] = why
            clean &= mask

        for f in aligned:
            known_quality = np.ones(len(f), dtype=bool)
            for field in QUALITY_FLAGS:
                values = pd.to_numeric(f[field], errors="coerce").to_numpy()
                known_quality &= np.isfinite(values) & (values >= 0)
            if "quality_metadata_complete" in f:
                known_quality &= f.quality_metadata_complete.fillna(False).eq(True).to_numpy(dtype=bool)
            require(known_quality, "missing_quality_metadata")
        for j, f in enumerate(aligned):
            flux, err = f.aper04_flux.to_numpy(), f.aper04_flux_err.to_numpy()
            require(np.isfinite(flux) & np.isfinite(err) & (flux > 0) & (err > 0), "nonpositive_or_nonfinite_flux")
            require((flux / np.maximum(err, 1e-30)) >= config["minimum_snr_each_visit"], "insufficient_snr")
            require((f.warning_flags.to_numpy() == 0) & (f.image_flags.to_numpy() == 0) & (f.image_flags2.to_numpy() == 0), "catalog_quality_flag")
            require(~f.is_extended.to_numpy(dtype=bool), "extended_morphology")
            require(f.nn_distance.to_numpy() >= config["minimum_neighbor_arcsec"], "crowded")
            require(f.edge_pixels.to_numpy() >= config["minimum_edge_pixels"], "skycell_edge")
            require(f.n_input_exposures.to_numpy() >= config["minimum_input_exposures"], "insufficient_parent_exposures")
            require((f.fwhm.to_numpy() >= config["fwhm_min_arcsec"]) & (f.fwhm.to_numpy() <= config["fwhm_max_arcsec"]), "implausible_fwhm")
            f8, e8 = f.aper08_flux.to_numpy(), f.aper08_flux_err.to_numpy()
            require(np.isfinite(f8) & np.isfinite(e8) & (f8 > 0) & (e8 > 0), "invalid_check_aperture")
        ledger.loc[idx, "status"] = reasons
        keep = idx[clean]
        aa = [f.loc[clean].reset_index(drop=True) for f in aligned]
        if not len(keep):
            # Preserve the denominator and rejection reasons without relaxing cuts.
            # No eligible photometry is not a measured zero-candidate result.
            summaries.append({"filter": filt, "reference_detections": len(base),
                              "matched_four_visits": int(matched.sum()), "eligible": 0,
                              "calibrators": 0, "screen_pass": None,
                              "screen_status": "not_assessed_no_eligible_sources",
                              "same_epoch_control_pairs": 0, "same_epoch_large_change_pairs": None,
                              "eligibility_outcomes": ledger.status.value_counts().to_dict()})
            ledgers.append(ledger)
            print(f"{filt}: {len(base)} reference sources; no eligible sources; screening not assessed", flush=True)
            continue
        cells = base.iloc[keep].skycell.to_numpy()
        cal = np.ones(len(keep), dtype=bool)
        for f in aa:
            cal &= (f.aper04_flux / f.aper04_flux_err).to_numpy() >= config["calibrator_minimum_snr"]
            cal &= f.nn_distance.to_numpy() >= config["calibrator_minimum_neighbor_arcsec"]
        met = {}
        # Commit a filter's measurements only after both aperture calibrations
        # succeed. An inadequate comparison population is missing evidence.
        track_calibration, track_measurements = [], []
        try:
            for aperture in ("aper04", "aper08"):
                flux = np.column_stack([f[aperture + "_flux"] for f in aa])
                error = np.column_stack([f[aperture + "_flux_err"] for f in aa])
                mags = 31.4 - 2.5 * np.log10(flux)
                formal = (2.5 / np.log(10)) * error / flux
                corrected, total_error, cal_rows = calibrate(mags, formal, cal, cells, config)
                track_calibration.extend(dict(row, filter=filt, aperture=aperture) for row in cal_rows)
                met[aperture] = metrics(corrected, total_error)
                for j, f in enumerate(aa):
                    rows = pd.DataFrame({"reference_row": keep, "filter": filt, "visit_index": j,
                                         "visit": vv[j]["visit"], "product": f["product"], "label": f.label,
                                         "aperture": aperture, "flux_njy": flux[:, j], "flux_err_njy": error[:, j],
                                         "raw_mag": mags[:, j], "calibrated_mag": corrected[:, j],
                                         "total_mag_err": total_error[:, j], "ra_deg": f.ra, "dec_deg": f.dec,
                                         "match_sep_arcsec": sep[keep, j], "skycell": f.skycell,
                                         "nn_distance_arcsec": f.nn_distance, "fwhm_arcsec": f.fwhm,
                                         "time_first": f.time_first, "time_last": f.time_last})
                    track_measurements.append(rows)
        except ValueError as exc:
            if str(exc) not in ("No finite calibration measurements", "Insufficient global calibration population"):
                raise
            ledger.loc[keep, "eligible"] = True
            ledger.loc[keep, "status"] = "insufficient_global_calibrators"
            summaries.append({"filter": filt, "reference_detections": len(base),
                              "matched_four_visits": int(matched.sum()), "eligible": len(keep),
                              "calibrators": int(cal.sum()), "screen_pass": None,
                              "screen_status": "not_assessed_insufficient_calibrators",
                              "same_epoch_control_pairs": 0, "same_epoch_large_change_pairs": None,
                              "eligibility_outcomes": ledger.status.value_counts().to_dict()})
            ledgers.append(ledger)
            print(f"{filt}: {len(keep)} eligible sources; insufficient calibrators; screening not assessed", flush=True)
            continue
        calibration.extend(track_calibration)
        measurements.extend(track_measurements)
        p, q = met["aper04"], met["aper08"]
        passed = ((np.abs(p["delta_mag"]) >= config["minimum_change_mag"]) &
                  (p["z"] >= config["minimum_combined_z"]) &
                  (p["min_pair_z"] >= config["minimum_split_pair_z"]) & p["pair_sign_agree"] &
                  (p["max_within_z"] <= config["maximum_within_epoch_z"]) &
                  (p["delta_mag"] * q["delta_mag"] > 0) &
                  (np.abs(q["delta_mag"]) >= config["minimum_check_aperture_change_mag"]) &
                  (q["z"] >= config["minimum_check_aperture_z"]) &
                  (np.abs(p["delta_mag"] - q["delta_mag"]) <= config["maximum_aperture_difference_mag"]))
        ledger.loc[keep, "eligible"] = True
        ledger.loc[keep, "screen_pass"] = passed
        ledger.loc[keep, "status"] = np.where(passed, "provisional_variability_lead", "below_frozen_screen")
        for key in ("early_mag", "late_mag", "delta_mag", "delta_err", "z", "min_pair_z", "max_within_z"):
            ledger.loc[keep, key] = p[key]
        ledger.loc[keep, "check_delta_mag"] = q["delta_mag"]
        ledger.loc[keep, "check_z"] = q["z"]
        ctrl = (np.abs(p["within_delta"]) >= config["minimum_change_mag"]) & (p["within_z"] >= config["minimum_combined_z"])
        summaries.append({"filter": filt, "reference_detections": len(base), "matched_four_visits": int(matched.sum()),
                          "eligible": len(keep), "calibrators": int(cal.sum()), "screen_pass": int(passed.sum()),
                          "screen_status": "screened",
                          "same_epoch_control_pairs": 2 * len(keep), "same_epoch_large_change_pairs": int(ctrl.sum()),
                          "eligibility_outcomes": ledger.status.value_counts().to_dict()})
        ledgers.append(ledger)
        print(f"{filt}: {len(base)} reference sources; {len(keep)} eligible; {passed.sum()} passes", flush=True)
    ledger = pd.concat(ledgers, ignore_index=True)
    selected = ledger[ledger.screen_pass].copy().sort_values(["ra_deg", "dec_deg", "filter"]).reset_index(drop=True)
    # Cross-filter source association never turns two detections into two objects.
    objects = []
    assigned = np.zeros(len(selected), dtype=bool)
    tree = cKDTree(xyz(selected.ra_deg, selected.dec_deg)) if len(selected) else None
    for i in range(len(selected)):
        if assigned[i]:
            continue
        nearby = tree.query_ball_point(xyz([selected.iloc[i].ra_deg], [selected.iloc[i].dec_deg])[0], config["association_radius_arcsec"] * ARCSEC)
        members = sorted(j for j in nearby if not assigned[j])
        assigned[members] = True
        group = selected.iloc[members]
        strongest = group.loc[group.z.idxmax()]
        candidate_id = f"RMC-COS-{len(objects) + 1:05d}"
        selected.loc[members, "candidate_id"] = candidate_id
        obj = {"candidate_id": candidate_id, "ra_deg": strongest.ra_deg, "dec_deg": strongest.dec_deg,
               "filters_passing": ";".join(sorted(group["filter"].unique())), "n_filters_passing": group["filter"].nunique(),
               "strongest_filter": strongest["filter"], "delta_mag": strongest.delta_mag,
               "delta_err": strongest.delta_err, "ranking_z": strongest.z,
               "early_mag": strongest.early_mag, "late_mag": strongest.late_mag,
               "aperture_agreement_mag": abs(strongest.delta_mag - strongest.check_delta_mag),
               "novelty_status": "unverified", "pixel_validation": "pending",
               "disposition": "provisional_compact_source_variability_lead",
               "competing_explanation": "commissioning calibration, PSF/pointing changes, blend or known variable",
               "next_test": "December detector-exposure photometry plus image-level and catalog/literature vetting"}
        objects.append(obj)
    out.mkdir(parents=True, exist_ok=True)
    write_csv_gz(out / "source_ledger.csv.gz", ledger)
    write_csv_gz(out / "eligible_measurements.csv.gz", pd.concat(measurements, ignore_index=True)
                 if measurements else pd.DataFrame(columns=MEASUREMENT_COLUMNS))
    selected.to_csv(out / "candidate_filter_evidence.csv", index=False, float_format="%.12g")
    candidates = pd.DataFrame(objects)
    if not len(candidates):
        candidates = pd.DataFrame(columns=["candidate_id", "ra_deg", "dec_deg", "filters_passing", "n_filters_passing"])
    candidates.to_csv(out / "candidates.csv", index=False, float_format="%.12g")
    pd.DataFrame(calibration, columns=CALIBRATION_COLUMNS).to_csv(out / "calibration.csv", index=False, float_format="%.12g")
    screened_filters = [row["filter"] for row in summaries if row["screen_status"] == "screened"]
    unassessed_filters = [row["filter"] for row in summaries if row["screen_status"] != "screened"]
    scientific_status = "exploratory screening; novelty and pixels unverified; no confirmed discovery"
    if not screened_filters:
        scientific_status = "not assessed under frozen coverage or calibration requirements; candidate count not established"
    elif unassessed_filters:
        scientific_status = "partial " + scientific_status
    write_json(out / "summary.json", {"config_sha256": digest(ROOT / "cosmos_config.json"),
               "tracks": summaries, "unique_candidates": None if unassessed_filters else len(objects),
               "two_filter_candidates": None if unassessed_filters else sum(x["n_filters_passing"] == 2 for x in objects),
               "candidate_records": len(objects), "screened_filters": screened_filters,
               "unassessed_filters": unassessed_filters, "scientific_status": scientific_status,
               "reference_selection_limit": "Only sources detected in the first visit and unambiguously matched in all four same-filter visits; one-epoch transients are outside this screen.",
               "control_limit": "Same-epoch pairs diagnose instability but are not a calibrated false-discovery rate for the cross-epoch selection.",
               "projection_manifest_sha256": digest(ROOT / "cosmos_projection_manifest.json")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["project", "screen"])
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.stage == "project":
        project(args.cache, args.output or ROOT / "inputs")
    else:
        screen(args.output or ROOT / "cosmos")


if __name__ == "__main__":
    main()
