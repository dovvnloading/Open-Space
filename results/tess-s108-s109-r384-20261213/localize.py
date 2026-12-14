"""Descriptive frozen-ephemeris difference images for TIC 231406987.

This follow-up does not assign an astrophysical source or calibrated
localization probability. See PIXEL_PROTOCOL.md and the output limitations.
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from open_space.tess_archive import atomic_bytes, download


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plain(value):
    if isinstance(value, dict):
        return {k: plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    return value


def local_events(time, values, errors, ephemeris):
    """Return baseline-minus-in-event values, using a linear adjacent baseline."""
    period, epoch, duration = (ephemeris[k] for k in
                              ("period_days", "epoch_btjd", "duration_days"))
    shape = values.shape[1:]
    values, errors = values.reshape(len(time), -1), errors.reshape(len(time), -1)
    records, losses, baselines = [], [], []
    first = int(np.floor((time.min() - epoch) / period))
    last = int(np.ceil((time.max() - epoch) / period))
    for cycle in range(first, last + 1):
        center = epoch + cycle * period
        dt = time - center
        inside = abs(dt) < duration / 2
        left = (dt > -3 * duration) & (dt < -duration)
        right = (dt > duration) & (dt < 3 * duration)
        outside = left | right
        if inside.sum() < 3 or left.sum() < 3 or right.sum() < 3 or outside.sum() < 10:
            continue
        xo, yo, eo = dt[outside, None], values[outside], errors[outside]
        good = np.isfinite(yo) & np.isfinite(eo) & (eo > 0)
        wo = np.where(good, eo ** -2, 0)
        yo = np.where(good, yo, 0)
        sw, sx, sxx = wo.sum(0), (wo * xo).sum(0), (wo * xo * xo).sum(0)
        sy, sxy = (wo * yo).sum(0), (wo * xo * yo).sum(0)
        determinant = sw * sxx - sx * sx
        with np.errstate(divide="ignore", invalid="ignore"):
            intercept = (sy * sxx - sx * sxy) / determinant
            slope = (sw * sxy - sx * sy) / determinant
        xi, yi, ei = dt[inside, None], values[inside], errors[inside]
        valid = np.isfinite(yi) & np.isfinite(ei) & (ei > 0)
        wi = np.where(valid, ei ** -2, 0)
        yi = np.where(valid, yi, 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            base = intercept + slope * (wi * xi).sum(0) / wi.sum(0)
            loss = base - (wi * yi).sum(0) / wi.sum(0)
        usable = (good.sum(0) >= 10) & (valid.sum(0) >= 3) & (determinant > 0)
        losses.append(np.where(usable, loss, np.nan).reshape(shape))
        baselines.append(np.where(usable, base, np.nan).reshape(shape))
        records.append({"cycle": cycle, "center_btjd": center,
                        "in_cadences": int(inside.sum()), "left_cadences": int(left.sum()),
                        "right_cadences": int(right.sum())})
    if not losses:
        raise ValueError("No events with two-sided local baseline coverage")
    return np.array(losses), np.array(baselines), records


def summarize_events(values):
    mean = np.nanmean(values, axis=0)
    count = np.isfinite(values).sum(axis=0)
    scatter_error = np.nanstd(values, axis=0, ddof=1) / np.sqrt(count)
    return {"mean": mean, "event_scatter_standard_error": scatter_error,
            "finite_events": count}


def centroid_moments(events, expected, seed):
    mean = np.nanmean(events, axis=0)
    py, px = np.unravel_index(np.nanargmax(mean), mean.shape)
    yy, xx = np.indices(mean.shape)
    patch = (abs(xx - px) <= 1) & (abs(yy - py) <= 1)

    def moment(im):
        total = np.nansum(im[patch])
        if not np.isfinite(total) or total <= 0:
            return [np.nan, np.nan]
        return [np.nansum(im[patch] * xx[patch]) / total,
                np.nansum(im[patch] * yy[patch]) / total]

    center = np.asarray(moment(mean))
    rng = np.random.default_rng(seed)
    boot = np.array([moment(np.nanmean(events[rng.integers(len(events), size=len(events))], axis=0))
                     for _ in range(1000)])
    valid = np.isfinite(boot).all(axis=1)
    return {"peak_pixel_xy_zero_based": [px, py],
            "moment_patch": "3 by 3 pixels centered on the observed mean lost-light maximum, clipped at stamp edge",
            "lost_light_signed_moment_xy": center,
            "conditional_bootstrap_xy_standard_deviation": np.std(boot[valid], axis=0, ddof=1),
            "conditional_bootstrap_valid_samples": int(valid.sum()),
            "bootstrap_resamples": 1000, "bootstrap_seed": seed,
            "offset_from_nominal_target_xy_pixels": center - expected,
            "offset_distance_pixels": np.linalg.norm(center - expected),
            "patch_sum_lost_flux_electrons_per_second": np.nansum(mean[patch]),
            "limits": "Fixed-patch event bootstrap is conditional on the observed peak; no PRF, WCS-systematic or crowding model. It is not a calibrated source-association probability."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--acquisition", type=Path, required=True)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--tpf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fetch-missing", action="store_true")
    args = parser.parse_args()
    evidence = json.loads(args.evidence.read_text())
    row = next(r for r in evidence["targets"] if r["tic_id"] == 231406987)
    receipt = json.loads(args.acquisition.read_text())
    products = {p["sector"]: p for p in receipt["products"]}
    eph = {k: row["ephemeris"][k] for k in ["period_days", "epoch_btjd", "duration_days"]}
    half = {**eph, "epoch_btjd": eph["epoch_btjd"] + eph["period_days"] / 2}
    figure, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    cases = []
    for index, source in enumerate(row["sources"]):
        product = products[source["sector"]]
        path = args.tpf / product["filename"]
        if not path.exists() and args.fetch_missing:
            atomic_bytes(path, download(product["url"], receipt["byte_cap_per_product"]))
        if digest(path) != product["sha256"]:
            raise ValueError(f"TPF digest mismatch: {path}")
        with fits.open(path, memmap=False) as hdus:
            if (hdus[0].header["TICID"] != row["tic_id"] or
                    hdus[0].header["SECTOR"] != source["sector"]):
                raise ValueError("TPF identity mismatch")
            data = hdus[1].data
            keep = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            time = np.array(data["TIME"][keep], dtype=float)
            flux = np.array(data["FLUX"][keep], dtype=float)
            error = np.array(data["FLUX_ERR"][keep], dtype=float)
            aperture = (hdus[2].data & 2) != 0
            wcs = WCS(hdus[2].header)
            expected = wcs.all_world2pix([[row["ra_deg"], row["dec_deg"]]], 0)[0]
            stellar = {k: hdus[0].header.get(k) for k in ["TESSMAG", "TEFF", "LOGG", "RADIUS"]}
        baseline = np.nanmedian(flux, axis=0)
        case = {"sector": source["sector"], "source": product,
                "light_curve_source": source, "stellar_header": stellar,
                "quality_zero_cadences": len(time), "stamp_shape_yx": list(flux.shape[1:]),
                "nominal_target_xy_zero_based": expected,
                "nominal_target_world_deg": [row["ra_deg"], row["dec_deg"]],
                "median_flux_image": baseline, "photometric_aperture_mask": aperture.astype(int),
                "events": []}
        im = axes[index, 0].imshow(baseline, origin="lower", cmap="viridis")
        figure.colorbar(im, ax=axes[index, 0], label="electrons / s")
        axes[index, 0].set_title(f"S{source['sector']} median flux")
        lc_path = args.fits / source["filename"]
        if digest(lc_path) != source["sha256"]:
            raise ValueError("Light-curve digest mismatch")
        with fits.open(lc_path, memmap=False) as hdus:
            data = hdus[1].data
            keep = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            centroid_time = np.array(data["TIME"][keep], dtype=float)
            corrected_centroids = np.column_stack([
                np.array(data[f"MOM_CENTR{j}"][keep] - data[f"POS_CORR{j}"][keep], dtype=float)
                for j in (1, 2)])
            centroid_errors = np.column_stack([
                np.array(data[f"MOM_CENTR{j}_ERR"][keep], dtype=float) for j in (1, 2)])
        for column, (label, ephemeris) in enumerate([( "primary", eph), ("half_phase", half)], 1):
            losses, local_baseline, events = local_events(time, flux, error, ephemeris)
            stats = summarize_events(losses)
            moments = centroid_moments(losses, expected, 231406987 + source["sector"] + column)
            shifts, _, centroid_events = local_events(centroid_time, corrected_centroids,
                                                       centroid_errors, ephemeris)
            centroid_summary = summarize_events(-shifts)
            measurement = {"kind": label, "ephemeris": ephemeris,
                           "coverage": events, "event_count": len(events),
                           "mean_lost_flux_image": stats["mean"],
                           "event_scatter_standard_error_image": stats["event_scatter_standard_error"],
                           "lost_light_position": moments,
                           "centroid_column_definition": "MOM_CENTR minus POS_CORR; in-event minus fitted adjacent baseline, detector pixels",
                           "centroid_shift": centroid_summary,
                           "centroid_coverage": centroid_events,
                           "per_event_centroid_shift_xy": -shifts,
                           "per_event_aperture_lost_flux": np.nansum(losses[:, aperture], axis=1),
                           "per_event_aperture_baseline_flux": np.nansum(local_baseline[:, aperture], axis=1)}
            case["events"].append(measurement)
            im = axes[index, column].imshow(stats["mean"], origin="lower", cmap="coolwarm")
            figure.colorbar(im, ax=axes[index, column], label="lost electrons / s")
            axes[index, column].set_title(f"S{source['sector']} {label}: {len(events)} events")
            center = moments["lost_light_signed_moment_xy"]
            axes[index, column].plot(center[0], center[1], "x", color="black", markersize=10,
                                      markeredgewidth=2, label="lost-light moment")
        for axis in axes[index]:
            axis.contour(aperture.astype(float), levels=[.5], colors=["lime"], linewidths=.8)
            axis.plot(expected[0], expected[1], "+", color="yellow", markersize=12,
                      markeredgewidth=2, label="nominal TIC position")
            axis.set(xlabel="Stamp column (zero based)", ylabel="Stamp row (zero based)")
        cases.append(case)
    figure.suptitle("TIC 231406987: frozen-ephemeris local difference images\n"
                   "Yellow + = nominal target; black × = conditional 3×3 lost-light moment; green = SPOC aperture")
    plot_path = args.output.with_name("tic-231406987-localization.png")
    figure.savefig(plot_path, dpi=170)
    plt.close(figure)
    packet = {"experiment": "descriptive_two_sector_localization_tic231406987_v1",
              "status": "measured; source association requires review",
              "inputs": {"evidence_sha256": digest(args.evidence),
                         "acquisition_sha256": digest(args.acquisition),
                         "script_sha256": digest(Path(__file__)),
                         "protocol_sha256": digest(Path(__file__).with_name("PIXEL_PROTOCOL.md"))},
              "method": ["Use QUALITY=0 and finite times; no new ephemeris optimization.",
                         "Per event, fit a weighted linear baseline to cadences 1 to 3 trial durations on either side.",
                         "In-event window is half a trial duration on each side; require >=3 in-event, >=3 per baseline side and >=10 total baseline cadences.",
                         "Mean difference images average per-event fitted-baseline-minus-flux measurements; errors show event-scatter standard error.",
                         "Lost-light moments use a fixed 3x3 patch at the observed peak and 1000 event bootstrap resamples, conditional on that patch.",
                         "SPOC centroid diagnostics subtract POS_CORR before the same local-baseline measurement; shifts are in-event minus baseline."],
              "limitations": ["Exploratory diagnostic; no fitted TESS PRF or calibrated localization probability.",
                              "Conditional event bootstrap omits WCS, crowding, aperture and common pointing systematics.",
                              "A detected centroid shift alone does not classify a source or companion.",
                              "Photometric depths and catalog stellar parameters do not uniquely determine companion mass or identify a blend."],
              "plot": {"filename": plot_path.name, "sha256": digest(plot_path)}, "sectors": cases}
    args.output.write_text(json.dumps(plain(packet), indent=2, allow_nan=False) + "\n")
    for case in cases:
        for event in case["events"]:
            print(json.dumps(plain({"sector": case["sector"], "kind": event["kind"],
                                     "event_count": event["event_count"],
                                     "target_xy": case["nominal_target_xy_zero_based"],
                                     "lost_light_position": event["lost_light_position"],
                                     "centroid_shift": event["centroid_shift"]})))


if __name__ == "__main__":
    main()
