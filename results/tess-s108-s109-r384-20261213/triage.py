"""Reproduce descriptive alias checks for explicitly selected page triggers.

Reuse the preceding page's measurement and plotting functions. No detector,
threshold, validation period or validation epoch is changed by this script.
"""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE_PATH = ROOT / "results/tess-s108-s109-r128-20261213/triage.py"
spec = importlib.util.spec_from_file_location("previous_page_triage", BASE_PATH)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--followup", type=Path, required=True)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--tics", type=int, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if len(args.tics) != len(set(args.tics)):
        raise ValueError("Duplicate target identifiers")
    evidence = json.loads(args.evidence.read_text())
    followup = json.loads(args.followup.read_text())
    if followup["inputs"]["evidence_sha256"] != digest(args.evidence):
        raise ValueError("Follow-up and evidence identity differ")
    rows = {row["tic_id"]: row for row in evidence["targets"]}
    diagnostics = {row["tic_id"]: row for row in followup["cases"]}
    results, plots = [], []
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for start in range(0, len(args.tics), 4):
        group = args.tics[start:start + 4]
        figure, axes = base.plt.subplots(len(group), 3, figsize=(15, 3.4 * len(group)),
                                        constrained_layout=True, squeeze=False)
        for index, tic in enumerate(group):
            row, diagnostic = rows[tic], diagnostics[tic]
            if diagnostic["status"] != "measured" or row["role"] != "exploration":
                raise ValueError(f"No measured exploration follow-up for TIC {tic}")
            ephemeris = row["ephemeris"]
            period = ephemeris["period_days"]
            frequency = diagnostic["discovery_only_lomb_scargle"]["selected_frequency_per_day"]
            corrected, _ = base.helper.curves_for(row, args.fits, "PDCSAP_FLUX", False)
            td, yd, ed = corrected[0]
            design = base.helper.matrix(td, frequency, ephemeris, 1)
            coeff = np.linalg.lstsq(design / ed[:, None], yd / ed, rcond=None)[0]
            angle = (np.arctan2(coeff[1], coeff[2]) + np.pi) % (2 * np.pi)
            minimum_epoch = ephemeris["epoch_btjd"] + angle / (2 * np.pi * frequency)
            hypotheses = []
            for label, trial_period, epoch in [
                ("original_bls", period, ephemeris["epoch_btjd"]),
                ("half_bls_period", period / 2, ephemeris["epoch_btjd"]),
                ("double_bls_period", period * 2, ephemeris["epoch_btjd"]),
                ("discovery_sinusoid_minimum", 1 / frequency, minimum_epoch),
            ]:
                trial = {"period_days": trial_period, "epoch_btjd": epoch,
                         "duration_days": min(ephemeris["duration_days"], .2 * trial_period)}
                photometry = []
                for column in ("PDCSAP_FLUX", "SAP_FLUX"):
                    curves, sources = base.helper.curves_for(row, args.fits, column, False)
                    photometry.append({"flux_column": column,
                                       "measurements": base.measure(curves, sources, trial)})
                hypotheses.append({"hypothesis": label, "ephemeris": trial,
                                   "photometry": photometry})
            results.append({"tic_id": tic, "original_flags": row["flags"],
                            "sources": row["sources"], "hypotheses": hypotheses})
            for axis, trial in zip(axes[index], (hypotheses[0], hypotheses[3], hypotheses[2])):
                names = {"original_bls": "BLS", "discovery_sinusoid_minimum": "Discovery sine",
                         "double_bls_period": "Double BLS"}
                title = f"TIC {tic} | {names[trial['hypothesis']]} P={trial['ephemeris']['period_days']:.6f} d"
                base.profile(axis, corrected, trial["ephemeris"], title)
            axes[index, 0].legend(fontsize=8)
        figure.suptitle("Full-phase review: discovery-defined periods and epochs\n"
                       "60 phase bins; detrended PDCSAP, centered separately by sector", fontsize=13)
        image_path = args.output.parent / f"triage-{start // 4 + 1}.png"
        figure.savefig(image_path, dpi=160)
        base.plt.close(figure)
        plots.append({"filename": image_path.name, "sha256": digest(image_path), "tic_ids": group})
    packet = {
        "experiment": "explicit_target_full_phase_alias_review_v1",
        "status": "descriptive post-screen diagnostics; no automatic scientific disposition",
        "selection": {"tic_ids": args.tics, "basis": "explicit selection after original fixed-sector screening"},
        "inputs": {"evidence_sha256": digest(args.evidence), "followup_sha256": digest(args.followup),
                   "script_sha256": digest(Path(__file__)), "previous_triage_sha256": digest(BASE_PATH),
                   "generic_followup_sha256": digest(base.HELPER)},
        "method": [
            "Original BLS period and epoch are discovery-only; half/double periods preserve that epoch.",
            "The alternate sinusoid frequency and minimum epoch come from discovery alone.",
            "Local-depth windows use min(original duration, 20% of trial period).",
            "Primary, half-phase, odd/even and per-event values are descriptive SAP/PDCSAP checks.",
            "No ephemeris is optimized in validation. Both reductions share exposures.",
            "Fourier preference or inverted-flux recovery alone is not a planet veto.",
        ],
        "plots": plots,
        "cases": results,
    }
    args.output.write_text(json.dumps(packet, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "cases": len(results), "plots": plots}, indent=2))


if __name__ == "__main__":
    main()
