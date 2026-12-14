# TESS continuation: 32 new apertures, no clean new planet candidate

The fixed search of ranks **152–183** in the published Sector 1/2 target sequence retained **no clean new exoplanet candidate** after exploratory follow-up. Of 32 exploration targets, 29 stayed below the two-sector threshold, two passed the initial periodic-dip rules, and one reached the signal requirement with a secondary-event veto. The three triggers show broad or shorter-period variability that also predicts the later sector. Their physical sources remain unclassified. The separate positive control recovered the known planet **WASP-18 b**, and all **nine synthetic injections on one stellar background** were recovered. This is a bounded screening result, not evidence that these stars lack planets. [Frozen protocol](PROTOCOL.md) · [Complete measurement packet](evidence.json) · [Follow-up measurements](followup.json)

![Measured TESS phase curves for WASP-18 b and the three exploratory triggers, with the discovery ephemerides held fixed in the later sector.](control-and-triggers.png)

The figure uses measured, quality-selected SPOC PDCSAP flux, the search's ten-minute binning and median detrending, and unchanged discovery periods and epochs. The known control uses Sectors 2 and 3; exploration uses Sectors 1 and 2. Faint points show measurements and symbols show phase-bin means. Bin error bars include formal uncertainty and observed scatter, but do not model time correlation. Axes differ between panels. Ten large positive points in the TIC 25118964 panel lie above its displayed range and remain in the analysis.

## Selection, observations and search

The question was whether the next fixed page in the existing sequence contained a previously unreported transit-like signal that predicted dimming in another observing sector. The Sector 1/2 inventories contain **7,074 shared TIC identifiers**. The selection excludes the named control, orders TICs by SHA-256 of `open-space-tess-v1:TIC`, and takes zero-based ranks 152 through 183. The recorded selection and pinned product plan retain every target. This standalone run did not advance the full discovery coordinator's cursor. [Selection](selection.json) · [Pinned plan and inventory receipts](plan.json)

| Observational set | Targets | FITS products | Downloaded bytes | Native cadences retained by the quality/finite-value cuts | Detrended ten-minute samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exploration, Sectors 1/2 | 32 | 64 | 129,392,640 | 1,154,407 | 233,585 |
| WASP-18 b control, Sectors 2/3 | 1 | 2 | 4,003,200 | 31,154 | 6,310 |
| Total | 33 | 66 | 133,395,840 | 1,185,561 | 239,895 |

All 32 exploration targets were measured; there are no acquisition failures or insufficient-coverage dispositions in this page. Counts in this table follow the `sources` and `binned_samples` fields in [evidence.json](evidence.json). The 66 products contain 1,313,445 native cadences before the listed cuts. The observing unit is a TIC aperture in one sector, not a spatially isolated star. Times are **BJD in the TDB time system minus 2,457,000**; positive reported depth means dimming relative to the local baseline.

The unchanged `spoc-two-sector-bls-v1` pipeline came from revision [`9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`](https://github.com/dovvnloading/Open-Space/commit/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d). It retains `QUALITY = 0`, finite times and fluxes, and finite positive uncertainties; combines at least three good cadences per ten-minute bin; splits at gaps longer than 0.35 days; and estimates segment-local median trends. Box Least Squares searches **0.75–8 days** with **1, 2 and 4 hour** boxes in the discovery sector. Only its strongest period, epoch and duration are used to test the validation sector. [Search implementation](../../open_space/tess.py) · [Original threshold definitions](../../docs/TESS_PROTOCOL.md)

Initial selection requires discovery depth/error at least 7, validation depth/error at least 5, and at least three supported individual events in each sector. The stored flags preserve secondary events, odd/even differences, deep events and inconsistent sector depths. The quoted depth/error ratios use the pipeline's uncertainty model; they are ranking statistics, not calibrated Gaussian discovery significances or false-alarm probabilities.

## The three exploration triggers

Depth uncertainties below are the pipeline's reported local-depth uncertainties. “Supported / covered” counts refer to the unchanged discovery ephemeris in each sector. The raw dispositions are preserved even where later checks change their interpretation.

| TIC | BLS period (days) | Trial duration (hours) | Sector 1 depth (ppm) | Sector 2 depth (ppm) | Supported / covered events, S1; S2 | Initial disposition |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| 25118964 | 1.01854005 | 4 | 22,813 ± 298 | 20,935 ± 422 | 24/24; 25/25 | Periodic dip; no initial veto |
| 149215262 | 0.99864516 | 2 | 746 ± 69 | 654 ± 68 | 18/26; 15/26 | Periodic dip; no initial veto |
| 349902873 | 0.98625579 | 4 | 743 ± 74 | 566 ± 95 | 22/26; 19/24 | Periodic dip with validation-sector secondary veto |

**TIC 25118964:** The positive and sign-inverted light curves both pass the original screen. The phase curve changes smoothly across most of the cycle. At the BLS period, a single sinusoid fitted in Sector 1 explains **86.93%** of the weighted Sector 2 variance, versus **37.45%** for the transit box; a four-harmonic model explains **91.61%**. The SAP comparison gives the same pattern. This is strong, recurring broad variability in the aperture, without an established intrinsic mechanism or source localization.

**TIC 149215262:** Inverted flux also passes. A discovery-sector sinusoid search over 0.05–8 days selects **0.16651384 days**, about one sixth of the BLS period. Freezing that frequency and its Sector 1 coefficients predicts **23.95%** of the weighted Sector 2 PDCSAP variance and **22.11%** in SAP; the original boxes explain only **2.84%** and **2.02%**, respectively. The multiple waves per BLS cycle and the shorter repeating oscillation prevent escalation of the selected box as a clean planet signal.

**TIC 349902873:** The Sector 2 half-phase event has depth **713 ± 106 ppm**, depth/error **6.76**, and is deeper than the selected 566 ppm primary. It triggers the existing secondary-event veto. The discovery-only sinusoid search selects **0.49349437 days**, approximately half the BLS period. Its frozen prediction explains **9.12%** of the weighted Sector 2 PDCSAP variance and **8.50%** in SAP, versus **0.68%** and **0.47%** for the original boxes. This adds a shorter-period alternative; it does not identify an eclipsing binary or any other physical class.

The initial box/one-harmonic/four-harmonic comparisons are in [morphology.json](morphology.json). The additional frequency search and 6/8-harmonic checks in [followup.json](followup.json) were **chosen after inspecting the screen**. Their frequencies and periodic coefficients are fitted in Sector 1, while only a scalar zero point is fitted for the Sector 2 predictive scores. A separate Sector 2 amplitude/phase fit is descriptive and does not enter those scores. These checks reuse the validation sector and therefore supply diagnostic follow-up rather than a new independent confirmation. SAP and PDCSAP share exposures. Flexible Fourier models can also represent real transits, so Fourier preference alone is not a universal planet veto.

## Positive and synthetic controls

For **WASP-18 b / TIC 100100827**, the blind search recovers **0.94156265 days**, differing by **0.01173%** from the predefined 0.9414522-day reference. Sector 2 has depth **9,693 ± 30 ppm** and 27 supported events out of 27 covered; Sector 3 has **9,429 ± 53 ppm** and 19/19 supported events. There are no primary-screen vetoes. The discovery-trained box explains **89.03%** of the weighted later-sector variance, compared with 18.89% for one sinusoid and 66.03% for four harmonics. The run recovers an already known planet; this is not a new discovery. [Control measurements](evidence.json) · [Shape comparison](morphology.json)

The nine injections place synthetic two-hour boxes into the original flux of **TIC 167795079**, before detrending, at periods **1.7, 3.1 and 5.3 days** and depths **0.1%, 0.5% and 1%**. All nine recover the period/phase and pass the two-sector criterion. They share one background and the specified phases, so **9/9 is not a population completeness estimate**. They are explicitly labeled `injected_control` and are excluded from the 32-target observational denominator. [All injection outcomes](evidence.json)

## Catalog checks and remaining uncertainty

Exact-TIC NASA Exoplanet Archive queries to `pscomppars` and `toi` return the known control as WASP-18 b / TOI-185.01 and no entries for the 32 exploration targets. The receipts record the query text, response hashes and retrieval times on **2026-12-14 at 01:41 UTC** (the evening of December 13 in America/New_York). The TESS-EBs v1.0 catalog check finds no exact-ID or within-90-arcsecond entry for the three triggers among its 4,584 rows; the positional check does not propagate epochs. [Planet/TOI snapshot](planet-catalog.json) · [Eclipsing-binary snapshot](eb-catalog.json)

These are successful, limited catalog lookups, not an exhaustive literature or priority search. A missing entry does not make a signal new. Pixel-level source localization, nearby-star adjudication, independent later sectors, ground-based confirmation, alternate detrending, and a comprehensive alias/literature review were not completed for these three rejected triggers. The most useful next physical test, if one of the variable apertures is pursued, is to locate its changing flux in difference images and predict the measured periodic shape in a genuinely additional epoch. None of those pending checks is counted as completed here.

The result is restricted to these 32 selected two-minute targets, this sector pair, and this detector's period/duration range and thresholds. It does not exclude shallower planets, additional signals obscured by variability, single or long-period transits, other orbital inclinations, or signals lost during detrending. It provides no planet-occurrence estimate or survey-wide false-positive rate.

## Reproduction and provenance

The source products are NASA TESS **SPOC two-minute light curves**, distributed by the **Mikulski Archive for Space Telescopes (MAST)**. Credit belongs to NASA, the TESS mission, SPOC and STScI/MAST. The archive preserves the same named products through its public cloud mirror and MAST product service. [TESS data products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [TESS-EBs catalog](https://archive.stsci.edu/hlsp/tess-ebs) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)

[plan.json](plan.json) gives all 66 product identifiers, MAST URIs, byte counts and SHA-256 hashes, together with the sector-inventory URLs and hashes. [evidence.json](evidence.json) retains target/sector metadata, time conventions, coverage, all dispositions, individual events and controls. The plan's SHA-256 is `29db99befdf60473c7db2d9a3c439f08130ca38e64519f4f9e732a5d4bcb427f`; the evidence's SHA-256 is `18450849e9a1024b8535a011f1c7b848bc9f674828baf6ff8cae7f1d2760152e`. Raw FITS batches and run caches are not committed. The follow-up packet records Python **3.12.16**, NumPy **2.3.5** and Astropy **8.0.3**, along with the pipeline and script hashes. Matplotlib is also required for the figure.

Run these commands from the repository root in a checkout containing this result and its scripts. Use the deposited plan to preserve the original selection. The search downloads missing FITS products and verifies their hashes before use; replay files go under a separate run directory.

```sh
python -m pip install -e '.[archive]' matplotlib
mkdir -p runs/tess-r152-replay
cp results/tess-r152-20261213/plan.json runs/tess-r152-replay/plan.json

OPENBLAS_NUM_THREADS=1 python -m open_space.tess run \
  --plan runs/tess-r152-replay/plan.json \
  --cache runs/tess-r152-replay/fits \
  --output runs/tess-r152-replay/evidence.json \
  --workers 4 --injection-controls

python -m open_space.tess_morphology \
  --pair runs/tess-r152-replay/plan.json runs/tess-r152-replay/evidence.json \
  --cache runs/tess-r152-replay/fits \
  --output runs/tess-r152-replay/morphology.json

python -m open_space.tess_eb_catalog runs/tess-r152-replay/evidence.json \
  --cache runs/tess-r152-replay/catalog-cache \
  --output runs/tess-r152-replay/eb-catalog.json

python results/tess-r152-20261213/followup.py \
  --evidence runs/tess-r152-replay/evidence.json \
  --fits runs/tess-r152-replay/fits \
  --output runs/tess-r152-replay/followup.json

python results/tess-r152-20261213/plot.py \
  --run runs/tess-r152-replay \
  --output runs/tess-r152-replay/control-and-triggers.png
```

The plotting script is offline after the required FITS products are cached. The follow-up script also accepts `--fetch-missing` when only its six pinned products are needed. Its defaults point to the original `runs/tess-r152-20261213` directory; the explicit arguments above avoid depending on that local cache. Replaying under a newer checkout changes recorded `repository_head` metadata, and library changes can cause numerical differences; compare them explicitly with the deposited measurements rather than silently replacing the original packet.

To query today's NASA catalog state separately, run the following and compare it with the deposited snapshot. A new live response is not a reproduction of the original catalog epoch.

```sh
python -m open_space.planet_catalog runs/tess-r152-replay/plan.json \
  --cache runs/tess-r152-replay/live-catalog-cache \
  > runs/tess-r152-replay/planet-catalog-current.json
```
