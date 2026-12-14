#!/usr/bin/env python3
"""Offline science figure from six cached TESS products and frozen search results.

Run from any directory with the project's scientific Python environment.
All six cached FITS hashes and each evidence/plan link are verified. The exact
search preprocessing (QUALITY=0 PDCSAP, 10-minute bins, median detrending) is
imported from open_space.tess. Nothing is refitted to the repeat sector.
Bin errors are max(formal standard error, weighted scatter standard error);
they do not model correlated noise or represent planet probabilities.
"""
from pathlib import Path
import sys
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from open_space.tess import load_product, flatten

CACHE = ROOT / 'runs/tess-r152-20261213/fits'
PANELS = [
    ('tess-r152-20261213', 100100827, 'WASP-18 b', 'Known planet · positive control',
     'The known transit repeats in the next sector.\nSource: established WASP-18 system.'),
    ('tess-s108-s109-20261213', 415090780, 'CTOI 415090780.01', 'Previously reported planetary candidate',
     'Salinas et al. (2025); ExoFOP PC since March 2025.\nPublished period: 1.747 d; exact long-baseline match untested.'),
    ('tess-s108-s109-r128-20261213', 113178928, 'PS Pup  /  TIC 113178928', 'Previously studied ellipsoidal variable',
     'HD 60168: Morris (1985); SIMBAD type El*.\nStellar variability remains a competing explanation.'),
]
COLORS = ('#2563A6', '#D45B32')
MARKERS = ('o', 's')


def phase_bins(x, y, err, edges):
    idx = np.searchsorted(edges, x, side='right')-1
    output = []
    for i in range(len(edges)-1):
        selected = idx == i
        if np.count_nonzero(selected) < 3:
            continue
        xx, yy, ee = x[selected], y[selected], err[selected]
        w = 1/ee**2
        sw, sw2 = w.sum(), (w*w).sum()
        mean = (w*yy).sum()/sw
        variance = (w*(yy-mean)**2).sum()/(sw-sw2/sw)
        error = max(1/np.sqrt(sw), np.sqrt(variance/(sw*sw/sw2)))
        output.append(((w*xx).sum()/sw, mean, error))
    return np.asarray(output).T


def inputs():
    for run_name, tic, title, category, note in PANELS:
        run = ROOT / 'runs' / run_name
        plan_bytes = (run/'plan.json').read_bytes()
        evidence = json.loads((run/'evidence.json').read_text())
        if hashlib.sha256(plan_bytes).hexdigest() != evidence['plan_sha256']:
            raise ValueError(f'Plan/evidence mismatch: {run}')
        result = next(t for t in evidence['targets'] if t['tic_id'] == tic)
        curves = []
        for product in result['sources']:
            path = CACHE/product['filename']
            # Check before calling the loader: this script never fetches data.
            if not path.is_file():
                raise FileNotFoundError(f'Offline figure needs cached {path}')
            if hashlib.sha256(path.read_bytes()).hexdigest() != product['sha256']:
                raise ValueError(f'FITS SHA-256 mismatch: {path}')
            curve, _ = load_product(product, CACHE, tic)
            curves.append((product['sector'], *flatten(curve)))
        yield tic, title, category, note, result, curves


def main():
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10.5,
        'axes.spines.top':False, 'axes.spines.right':False,
        'axes.edgecolor':'#A9B6C3', 'axes.labelcolor':'#273A4B',
        'text.color':'#142E42', 'xtick.color':'#465A6B', 'ytick.color':'#465A6B'})
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 9.0))
    fig.patch.set_facecolor('#F5F7FA')
    fig.subplots_adjust(left=.055, right=.982, bottom=.265, top=.645, wspace=.25)
    fig.text(.055, .957, 'OPEN-SPACE  /  TESS SEARCH RESULTS', fontsize=10.5,
             weight='bold', color='#536C80')
    fig.text(.055, .902, 'A 416-star search: signals that passed,', fontsize=25,
             weight='bold')
    fig.text(.055, .855, 'and what follow-up found', fontsize=25, weight='bold')
    fig.text(.055, .798, 'No previously unreported planet candidate established',
             fontsize=15, weight='bold', color='#985034')
    fig.text(.055, .761,
             '416 exploration stars + known-planet control  ·  606 unique FITS files  ·  '
             '8.57 million quality-zero cadences, including the control',
             fontsize=10.8, color='#536C80')

    for panel, (ax, row) in enumerate(zip(axes, inputs())):
        tic, title, category, note, result, curves = row
        p = result['ephemeris']['period_days']
        epoch = result['ephemeris']['epoch_btjd']
        duration = result['ephemeris']['duration_days']
        zoom = panel < 2
        xmin, xmax = (-4, 4) if zoom else (0, 1)
        center = 0 if zoom else .5
        halfwidth = duration*12 if zoom else duration/(2*p)
        ax.set_facecolor('white')
        ax.set_title(f'{chr(65+panel)}   {title}', loc='left', fontsize=14,
                     weight='bold', pad=47)
        ax.text(0, 1.115, category, transform=ax.transAxes, fontsize=10.1,
                color='#536C80')
        ax.text(0, 1.045, f'Frozen search period: {p:.6f} days',
                transform=ax.transAxes, fontsize=10, color='#536C80')
        ax.axvspan(center-halfwidth, center+halfwidth, color='#E9EDF1', alpha=.9, zorder=0)
        ax.axhline(0, color='#8090A1', lw=.7, alpha=.7)
        visible = []
        bin_y = []
        for k, (sector, time, flux, error) in enumerate(curves):
            phase = ((time-epoch)/p + .5) % 1
            x = (phase-.5)*p*24 if zoom else phase
            y, e = flux*100, error*100
            ax.scatter(x, y, s=5, color=COLORS[k], alpha=.12, edgecolors='none',
                       rasterized=True, zorder=2)
            bx, by, be = phase_bins(x, y, e, np.linspace(xmin, xmax, 65 if zoom else 81))
            ax.errorbar(bx, by, yerr=be, color=COLORS[k], marker=MARKERS[k],
                        ms=3.8, markeredgecolor='white', markeredgewidth=.4,
                        lw=1.05, elinewidth=.8, capsize=0, zorder=4+k,
                        label=f'Sector {sector} · {"search" if k == 0 else "repeat"}')
            visible.append(y[(x >= xmin)&(x <= xmax)])
            bin_y.extend(by-be); bin_y.extend(by+be)
        points = np.concatenate(visible)
        lo, hi = np.quantile(points, [.002, .998])
        lo, hi = min(lo, min(bin_y)), max(hi, max(bin_y))
        pad = (hi-lo)*.12
        lo, hi = lo-pad, hi+pad
        clipped = np.count_nonzero((points < lo)|(points > hi))
        ax.set(xlim=(xmin,xmax), ylim=(lo,hi), ylabel='Detrended relative flux (%)',
               xlabel='Hours from fixed midpoint · transit zoom' if zoom
                      else 'Full folded phase · fixed midpoint = 0.5')
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis='y', color='#DEE5EB', lw=.65)
        ax.legend(loc='upper right', fontsize=8.6, framealpha=.94,
                  edgecolor='#DEE5EB', handlelength=1.8)
        if clipped:
            ax.text(.025, .035, f'{clipped} / {len(points):,} displayed-window points outside y range',
                    transform=ax.transAxes, fontsize=7.5, color='#6A7885',
                    bbox={'facecolor':'white','edgecolor':'none','alpha':.9,'pad':2})
        d1, d2 = result['discovery']['depth']*100, result['validation']['depth']*100
        ax.text(0, -.235, f'Measured box depths: {d1:.3f}% / {d2:.3f}%',
                transform=ax.transAxes, fontsize=10.5, weight='bold')
        ax.text(0, -.285, note, transform=ax.transAxes, fontsize=9.1,
                color='#354D61', linespacing=1.3, va='top')
        print(f'{tic}: period={p:.12f} days; depths={d1:.6f}%/{d2:.6f}%; '
              f'plotted={len(points)}, outside-y={clipped}')

    fig.text(.055, .105,
             'Measured data: SPOC PDCSAP, QUALITY = 0, 10-minute bins, original pipeline median detrending. '
             'Faint points are measurements; symbols are phase-bin means.',
             fontsize=9.5, color='#536C80')
    fig.text(.055, .079,
             'Bin errors include formal uncertainty and observed scatter; time correlations are not modeled. '
             'They are not discovery probabilities. Gray bands show the tested BLS duration.',
             fontsize=9.5, color='#536C80')
    fig.text(.055, .053,
             'Periods and epochs are fixed from each search sector; the repeat sector is not refitted. '
             'Panel axes differ. Catalog outcomes are follow-up checks, not planet confirmations.',
             fontsize=9.5, color='#536C80')
    output = Path(__file__).with_name('search-highlights.png')
    fig.savefig(output, dpi=180, facecolor=fig.get_facecolor(), metadata={
        'Title':'A 416-star search: signals that passed, and what follow-up found',
        'Description':'Real TESS light curves at frozen search ephemerides. '
                      'Known WASP-18 b control, published CTOI 415090780.01, and known ellipsoidal variable PS Pup. '
                      'No previously unreported planet candidate established.',
        'Software':'Matplotlib; reproduce with results/exoplanet-search-20261213/plot.py'})
    plt.close(fig)
    print(output.resolve())


if __name__ == '__main__':
    main()
