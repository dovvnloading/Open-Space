#!/usr/bin/env python3
"""Reproduce the control/trigger figure from the deposited TESS run.

From the repository root:
    python results/tess-r152-20261213/plot.py

The script is offline: all eight FITS products must already be in the run's
``fits`` directory. Product bytes and the plan/evidence relationship are checked.
It uses the same ``flatten(load_product(...))`` transformation as the search.
No period, epoch, duration, detrending parameter, or sector phase is refitted.

Phase-bin points are inverse-variance means. Their error bars are the larger of
the propagated formal standard error and the weighted empirical standard error.
They describe each bin; they are not confidence intervals accounting for time
correlation and are not an exoplanet false-positive probability.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from open_space.tess import flatten, load_product


TICS = (100100827, 25118964, 149215262, 349902873)
COLORS = ("#2563A6", "#D45B32")
MARKERS = ("o", "s")


def phase_bins(phase, flux, error, edges):
    """Inverse-variance mean and a scatter-aware standard error in each bin."""
    x, y, dy = [], [], []
    indices = np.searchsorted(edges, phase, side="right") - 1
    for i in range(len(edges) - 1):
        take = indices == i
        if np.count_nonzero(take) < 3:
            continue
        f, e = flux[take], error[take]
        weights = 1.0 / e**2
        total = weights.sum()
        mean = np.sum(weights * f) / total
        effective_n = total**2 / np.sum(weights**2)
        variance_denominator = total - np.sum(weights**2) / total
        variance = np.sum(weights * (f - mean)**2) / variance_denominator
        standard_error = max(1.0 / np.sqrt(total), np.sqrt(variance / effective_n))
        x.append(np.sum(weights * phase[take]) / total)
        y.append(mean)
        dy.append(standard_error)
    return np.asarray(x), np.asarray(y), np.asarray(dy)


def read_inputs(run):
    plan_path = run / "plan.json"
    plan_bytes = plan_path.read_bytes()
    plan = json.loads(plan_bytes)
    evidence = json.loads((run / "evidence.json").read_text())
    if hashlib.sha256(plan_bytes).hexdigest() != evidence["plan_sha256"]:
        raise ValueError("The plan does not match the evidence's recorded SHA-256")
    targets = {item["tic_id"]: item for item in plan["targets"]}
    measured = {item["tic_id"]: item for item in evidence["targets"]}
    rows = []
    for tic in TICS:
        target, result = targets[tic], measured[tic]
        curves = []
        for product in target["products"]:
            path = run / "fits" / product["filename"]
            if not path.is_file():
                raise FileNotFoundError(f"Offline plot needs the cached file: {path}")
            if hashlib.sha256(path.read_bytes()).hexdigest() != product["sha256"]:
                raise ValueError(f"Product SHA-256 mismatch: {path}")
            curve, _ = load_product(product, run / "fits", tic)
            time, flux, error = flatten(curve)
            curves.append((product["sector"], time, flux, error))
        rows.append((tic, result, curves))
    return rows


def build_figure(rows, output):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.titlesize": 15,
        "axes.labelsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#A9B6C3",
        "axes.labelcolor": "#273A4B",
        "xtick.color": "#465A6B",
        "ytick.color": "#465A6B",
        "text.color": "#142E42",
        "savefig.facecolor": "#F5F7FA",
    })
    fig, axes = plt.subplots(2, 2, figsize=(14.8, 11.3))
    fig.patch.set_facecolor("#F5F7FA")
    fig.subplots_adjust(left=0.085, right=0.975, top=0.80, bottom=0.18,
                        wspace=0.23, hspace=0.58)
    fig.text(0.085, 0.961, "OPEN-SPACE  /  OBSERVATIONAL CHECK", fontsize=10,
             weight="bold", color="#536C80")
    fig.text(0.085, 0.918, "A known planet and three periodic triggers", fontsize=25,
             weight="bold")
    fig.text(0.085, 0.878,
             "TESS ranks 152–183 · 32 exploration targets · phase fixed before the repeat sector",
             fontsize=12, color="#536C80")

    titles = {
        100100827: "WASP-18 b  |  known planet control",
        25118964: "TIC 25118964  |  periodic signal",
        149215262: "TIC 149215262  |  periodic signal",
        349902873: "TIC 349902873  |  secondary signal veto",
    }
    panel_notes = {
        100100827: "Blind fit recovers the known transit in the repeat sector.",
        25118964: "Broad variability; inverted flux also passes the screen.",
        149215262: "Multiple peaks per cycle; inverted flux also passes.",
        349902873: "A secondary event in Sector 2 triggers the pipeline veto.",
    }
    for panel, (ax, (tic, result, curves)) in enumerate(zip(axes.flat, rows)):
        control = tic == 100100827
        period = result["ephemeris"]["period_days"]
        epoch = result["ephemeris"]["epoch_btjd"]
        duration = result["ephemeris"]["duration_days"]
        ax.set_facecolor("white")
        ax.set_title(titles[tic], loc="left", weight="bold", pad=39)
        ax.text(0, 1.07,
                f"{chr(65+panel)}   Search period  {period:.6f} days",
                transform=ax.transAxes, fontsize=10.5, color="#536C80")
        xmin, xmax = (-0.18, 0.18) if control else (0.0, 1.0)
        center = 0.0 if control else 0.5
        ax.axvspan(center - duration/(2*period), center + duration/(2*period),
                   facecolor="#E9EDF1", alpha=0.7, zorder=0)
        ax.axhline(0, color="#8090A1", lw=0.75, alpha=0.7, zorder=1)
        edges = np.linspace(xmin, xmax, 73 if control else 81)
        all_visible_flux = []
        for k, (sector, time, flux, error) in enumerate(curves):
            phase = ((time - epoch) / period + 0.5) % 1.0
            if control:
                phase = phase - 0.5
            flux, error = flux * 100, error * 100
            ax.scatter(phase, flux, s=5, color=COLORS[k], alpha=0.14,
                       edgecolors="none", rasterized=True, zorder=2)
            bx, by, be = phase_bins(phase, flux, error, edges)
            role = "search" if k == 0 else "repeat"
            ax.errorbar(bx, by, yerr=be, color=COLORS[k], marker=MARKERS[k],
                        markersize=3.7, markeredgecolor="white", markeredgewidth=0.4,
                        lw=1.1, elinewidth=0.85, capsize=0, zorder=4+k,
                        label=f"Sector {sector} · {role}")
            all_visible_flux.append(flux[(phase >= xmin) & (phase <= xmax)])
        plotted = np.concatenate(all_visible_flux)
        # Preserve the full y range except for the strong variable, where a few
        # large positive cadences otherwise hide its repeatable phase structure.
        if tic == 25118964:
            ymin, ymax = -3.15, 3.65
        else:
            ymin, ymax = float(plotted.min()), float(plotted.max())
            padding = (ymax - ymin) * 0.10
            ymin -= padding
            ymax += padding
        clipped = np.count_nonzero((plotted < ymin) | (plotted > ymax))
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(ymin, ymax)
        ax.grid(axis="y", color="#DEE5EB", linewidth=0.65, zorder=0)
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.set_ylabel("Detrended relative flux (%)")
        ax.set_xlabel("Phase offset from fixed midpoint (zoom)" if control
                      else "Folded phase at tested period (fixed midpoint = 0.5)")
        ax.legend(loc="upper right", fontsize=9, frameon=True, facecolor="white",
                  edgecolor="#DEE5EB", framealpha=0.95, handlelength=2.1)
        if clipped:
            ax.text(0.02, 0.035, f"{clipped} of {len(plotted):,} points above the plotted range",
                    transform=ax.transAxes, fontsize=8.2, color="#6A7885",
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9,
                          "pad": 2})
        ax.text(0, -0.265, panel_notes[tic], transform=ax.transAxes,
                fontsize=10.4, color="#354D61")

    fig.text(0.085, 0.071,
             "Measured data: SPOC PDCSAP, QUALITY = 0, 10-minute bins, pipeline median detrending. "
             "Faint points are measurements; symbols show phase-bin means.",
             fontsize=9.1, color="#536C80")
    fig.text(0.085, 0.051,
             "Bin errors include formal uncertainty and observed scatter; time correlations are not modeled. "
             "Gray bands mark the fixed BLS duration. Axes differ between panels.",
             fontsize=9.1, color="#536C80")
    fig.text(0.085, 0.031,
             "Control: Sectors 2 → 3. Exploration: Sectors 1 → 2. "
             "No period or epoch refit to the repeat sector. These three triggers do not establish new planets.",
             fontsize=9.1, color="#536C80")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, metadata={
        "Title": "Open-Space TESS ranks 152–183: known control and periodic triggers",
        "Description": "Real, quality-selected SPOC observations; fixed discovery-sector ephemerides; "
                       "exact open_space.tess preprocessing; exploratory triggers are not validated planets.",
        "Software": "Matplotlib; reproduce with results/tess-r152-20261213/plot.py",
    })
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path,
                        default=ROOT / "runs/tess-r152-20261213")
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).with_name("control-and-triggers.png"))
    args = parser.parse_args()
    build_figure(read_inputs(args.run), args.output)
    print(args.output.resolve())


if __name__ == "__main__":
    main()
