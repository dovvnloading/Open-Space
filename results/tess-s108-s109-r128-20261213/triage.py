"""Exploratory full-phase and alias diagnostics for four post-screen signals.

Periods and epochs are taken from the discovery-sector fits. No period, epoch,
or duration is optimized on the validation sector. These are descriptive
follow-ups; the original screening flags and thresholds remain unchanged.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from open_space.tess import assess

HELPER = ROOT / "results/tess-s108-s109-20261213/followup.py"
spec = importlib.util.spec_from_file_location("generic_followup", HELPER)
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)
OUT = Path(__file__).parent
RUN = ROOT / "runs/tess-s108-s109-r128-20261213"
CACHE = ROOT / "runs/tess-r152-20261213/fits"
TARGETS = (63884928, 93277807, 124184293, 98796344)


def compact(summary):
    events = summary.pop("events")
    if events:
        depths = np.array([e["depth"] for e in events])
        errors = np.array([e["depth_err"] for e in events])
        weights = errors ** -2
        mean = np.average(depths, weights=weights)
        summary["per_event"] = {"count": len(events),
                                "median_depth": float(np.median(depths)),
                                "minimum_depth": float(depths.min()),
                                "maximum_depth": float(depths.max()),
                                "constant_depth_chi2": float(np.sum(weights * (depths - mean) ** 2)),
                                "constant_depth_degrees_of_freedom": len(events) - 1,
                                "events": events}
    return summary


def measure(curves, sources, ephemeris):
    half = {**ephemeris, "epoch_btjd": ephemeris["epoch_btjd"] + ephemeris["period_days"] / 2}
    return [{"sector": source["sector"], "primary": compact(assess(curve, ephemeris)),
             "half_phase": compact(assess(curve, half))}
            for curve, source in zip(curves, sources, strict=True)]


def profile(axis, curves, ephemeris, title):
    bins = np.linspace(-.5, .5, 61)
    centers = .5 * (bins[1:] + bins[:-1])
    for curve, color, label in zip(curves, ("#2457a5", "#d46c25"), ("S108", "S109")):
        time, flux, error = curve
        phase = ((time - ephemeris["epoch_btjd"]) / ephemeris["period_days"] + .5) % 1 - .5
        centered = flux - np.average(flux, weights=error ** -2)
        values = np.full(centers.size, np.nan)
        for i in range(len(centers)):
            subset = centered[(phase >= bins[i]) & (phase < bins[i + 1])]
            if len(subset) >= 3:
                values[i] = np.median(subset) * 1e3
        axis.plot(centers, values, "o-", color=color, label=label, markersize=2.4, linewidth=1)
    axis.axhline(0, color="0.7", linewidth=.5)
    axis.set(xlim=(-.5, .5), xlabel="Phase (cycles)", ylabel="Relative flux (ppt)", title=title)
    axis.grid(alpha=.2)


def main():
    evidence_path = RUN / "evidence.json"
    followup_path = OUT / "followup.json"
    evidence = json.loads(evidence_path.read_text())
    rows = {r["tic_id"]: r for r in evidence["targets"]}
    followup = {r["tic_id"]: r for r in json.loads(followup_path.read_text())["cases"]}
    results = []
    figure, axes = plt.subplots(4, 3, figsize=(15, 13), constrained_layout=True)
    for index, tic in enumerate(TARGETS):
        row, diagnostic = rows[tic], followup[tic]
        ephemeris = row["ephemeris"]
        period = ephemeris["period_days"]
        frequency = diagnostic["discovery_only_lomb_scargle"]["selected_frequency_per_day"]
        selected_period = 1 / frequency
        corrected, _ = helper.curves_for(row, CACHE, "PDCSAP_FLUX", False)
        td, yd, ed = corrected[0]
        design = helper.matrix(td, frequency, ephemeris, 1)
        coefficients = np.linalg.lstsq(design / ed[:, None], yd / ed, rcond=None)[0]
        minimum_angle = (np.arctan2(coefficients[1], coefficients[2]) + np.pi) % (2 * np.pi)
        minimum_epoch = ephemeris["epoch_btjd"] + minimum_angle / (2 * np.pi * frequency)
        hypotheses = []
        for label, trial_period, epoch in [
                ("original_bls", period, ephemeris["epoch_btjd"]),
                ("half_bls_period", period / 2, ephemeris["epoch_btjd"]),
                ("double_bls_period", period * 2, ephemeris["epoch_btjd"]),
                ("discovery_sinusoid_minimum", selected_period, minimum_epoch)]:
            trial = {"period_days": trial_period, "epoch_btjd": epoch,
                     "duration_days": min(ephemeris["duration_days"], .2 * trial_period)}
            photometry = []
            for column in ("PDCSAP_FLUX", "SAP_FLUX"):
                curves, sources = helper.curves_for(row, CACHE, column, False)
                photometry.append({"flux_column": column,
                                   "measurements": measure(curves, sources, trial)})
            hypotheses.append({"hypothesis": label, "ephemeris": trial, "photometry": photometry})
        results.append({"tic_id": tic, "original_flags": row["flags"],
                        "sources": row["sources"], "hypotheses": hypotheses})
        for axis, hypothesis in zip(axes[index], (hypotheses[0], hypotheses[3], hypotheses[2])):
            name = {"original_bls": "BLS", "discovery_sinusoid_minimum": "Discovery sine", "double_bls_period": "Double BLS"}[hypothesis["hypothesis"]]
            profile(axis, corrected, hypothesis["ephemeris"],
                    f"TIC {tic} | {name} P={hypothesis['ephemeris']['period_days']:.6f} d")
        axes[index, 0].legend(fontsize=8)
    figure.suptitle("Full-phase review: discovery-defined periods and epochs\n60 phase bins; median detrended PDCSAP flux, centered separately per sector", fontsize=13)
    figure.savefig(OUT / "triage-plots.png", dpi=160)
    plt.close(figure)
    packet = {"experiment": "four_signal_full_phase_and_alias_review_v1",
              "status": "exploratory descriptive follow-up; not an automatic planet classifier",
              "inputs": {"evidence_sha256": hashlib.sha256(evidence_path.read_bytes()).hexdigest(),
                         "followup_sha256": hashlib.sha256(followup_path.read_bytes()).hexdigest(),
                         "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                         "helper_script_sha256": hashlib.sha256(HELPER.read_bytes()).hexdigest()},
              "method": ["Original BLS period/epoch are discovery-only. Half/double periods retain that epoch.",
                         "The additional sinusoid period is selected in discovery only; its minimum epoch is derived from discovery sine/cosine coefficients.",
                         "For local-depth diagnostics, box duration is the smaller of original BLS duration and 20% of the trial period, so a broad original template does not occupy a whole short cycle.",
                         "Primary, half-phase, odd/even and per-event depths are evaluated separately in SAP and PDCSAP without tuning validation ephemerides.",
                         "Full-phase plots show 60 median bins of the existing detrending, separately centered; they do not constitute independent telescope observations."],
              "cases": results}
    (OUT / "triage.json").write_text(json.dumps(packet, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"cases": len(results), "figure": str(OUT / "triage-plots.png"),
                      "measurements": str(OUT / "triage.json")}, indent=2))


if __name__ == "__main__":
    main()
