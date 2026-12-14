# A 128-target search in TESS Sectors 108 and 109

**No clean, previously unreported planet candidate was retained in this fixed sample.** Of 128 exploration targets, 117 stayed below the original two-sector threshold, ten passed without a numerical veto, and one reached the signal requirement with a deep-event veto. Six of the ten passes match existing NASA planet or TOI entries, three show broad periodic variability, and the remaining transit-like signal is on **TIC 415090780**, already reported as a community planet candidate. The new light curves are consistent with recovering that candidate, although a precise connection to its older ephemeris was not established. [Protocol](PROTOCOL.md) · [All 129 rows, including the separate control](screening.csv) · [Full measurement packet](evidence.json)

This search also recovers the known planets **TOI-2768 b** and **WASP-49 b** within the exploration sample, plus the separately selected **WASP-18 b** control. These recoveries demonstrate useful transit sensitivity. They are not new discoveries, and they do not establish completeness for the other targets.

## Sample and observational accounting

This separate campaign followed the [32-target Sector 1/2 continuation](../tess-r152-20261213/README.md). Before inspecting its new flux data, it selected ranks **0–127** of the **5,578 TICs** shared by the Sector 108/109 two-minute SPOC inventories. Ordering is ascending SHA-256 of `open-space-tess-v1:TIC`, excluding control TIC 100100827. Sector 108 supplies the discovery period, epoch and duration; Sector 109 is measured at that unchanged ephemeris. The known control uses the same Sector 2/3 products as the earlier continuation, so repeating it here adds no independent observations. [Selection](selection.json) · [Pinned product plan](plan.json)

| Set | Targets | FITS products | Bytes | Native cadences retained by quality/finite-value cuts | Detrended ten-minute samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exploration, Sectors 108/109 | 128 | 256 | 506,511,360 | 3,592,056 | 725,125 |
| WASP-18 b control, Sectors 2/3 | 1 | 2 | 4,003,200 | 31,154 | 6,310 |
| Total | 129 | 258 | 510,514,560 | 3,623,210 | 731,435 |

All 128 exploration targets were measured; this page has no acquisition-failure or insufficient-coverage dispositions. The products contain 5,024,133 native cadences before the listed cuts. Each source record preserves target, sector, camera, CCD, time range, coverage and SHA-256. The observing unit is a **TIC aperture in one sector**, which can contain flux from multiple stars. Times are **BJD in the TDB time system minus 2,457,000**; positive depth means dimming relative to the estimated local baseline.

The unmodified `spoc-two-sector-bls-v1` pipeline uses source revision [`9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`](https://github.com/dovvnloading/Open-Space/commit/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d). It retains `QUALITY = 0` and finite values with positive uncertainties, bins to ten minutes, and applies segment-local median detrending. Box Least Squares searches **0.75–8 days** with **1, 2 and 4 hour** boxes. The numerical selection requires depth/error at least 7 in discovery, at least 5 in validation, and at least three individually supported events in both sectors, with the original secondary, odd/even, depth and sector-consistency vetoes. [Threshold protocol](../../docs/TESS_PROTOCOL.md) · [Implementation](../../open_space/tess.py)

## What the threshold crossings were

| Reviewed outcome among exploration targets | Count | Basis |
| --- | ---: | --- |
| Below the two-sector threshold | 117 | The frozen detector did not select a qualifying signal. |
| Existing confirmed planets | 2 | Exact-TIC and period matches to TOI-2768 b and WASP-49 b. |
| Existing NASA TOI candidates | 4 | Exact-TIC and period matches to TOI-6423.01, 4231.01, 3405.01 and 4795.01. |
| Broad periodic variability | 3 | Sign-inverted passes and substantially better smooth periodic predictions. |
| Known eclipsing-binary signal with a depth veto | 1 | TIC 33419790: approximately 16% depth and an exact TESS-EB catalog match. |
| Previously reported community candidate, likely recovered | 1 | TIC 415090780.01 in Salinas et al. (2025) and ExoFOP. |

The raw pipeline labels remain unchanged in [evidence.json](evidence.json). The separate `reviewed_disposition` column in [screening.csv](screening.csv) records the interpretation above. The diagnostic script deliberately leaves its own scientific-review field unassigned; the measurements in [followup.json](followup.json) do not automatically identify planets or physical variability classes.

### Six existing NASA entries

The following six sources passed the original screen without a veto. Periods and depths were measured independently of the catalog period lookup. Depth uncertainties are the pipeline's reported local-depth uncertainties, not a complete correlated-noise error model. The catalog entries and exact queries are preserved in [planet-catalog.json](planet-catalog.json).

| TIC | Existing entry and snapshot status | BLS period (days) | Catalog period (days) | Sector 108 depth (ppm) | Sector 109 depth (ppm) |
| --- | --- | ---: | ---: | ---: | ---: |
| 141458054 | TOI-6423.01, PC | 1.36522291 | 1.364829 | 8,640 ± 772 | 7,253 ± 607 |
| 443556801 | TOI-2768 b, confirmed / TOI CP | 1.50769576 | 1.50801 | 1,587 ± 174 | 1,224 ± 182 |
| 127895118 | TOI-4231.01, PC | 3.29665137 | 3.2970252 | 10,027 ± 543 | 9,487 ± 347 |
| 152326573 | TOI-3405.01, PC | 6.14985071 | 6.1458884 | 19,111 ± 989 | 14,945 ± 1,187 |
| 107090327 | TOI-4795.01, PC | 2.74346414 | 2.7431176 | 7,771 ± 631 | 8,014 ± 454 |
| 306362738 | WASP-49 b, confirmed / TOI KP | 2.78203976 | 2.78174 | 10,097 ± 113 | 10,050 ± 89 |

PC denotes the returned planet-candidate disposition; CP and KP are the returned confirmed/known-planet TOI labels. Recovery of a PC signal does not promote it to a confirmed planet.

**A catalog-label trap:** TESS-EBs v1.0 also contains TIC 306362738, at **5.56347777 days**, approximately twice WASP-49 b's known orbital period. This catalog membership is not evidence that the recovered WASP-49 signal is a stellar binary. The matching NASA confirmed-planet entry and the actual light curve must remain part of the assessment. [Exact EB matches](eb-catalog.json)

### Three broad variables and one deep eclipse

The three sources below have no exact entry in the queried NASA confirmed-planet or TOI tables. Each also passes the sign-inverted search. Their predictive comparisons favor broad modulation rather than an isolated transit interpretation for the selected box.

| TIC | BLS period (days) | Sector 108 / 109 depth (ppm) | Weighted Sector 109 variance explained by box | By one sinusoid at the same BLS period |
| --- | ---: | --- | ---: | ---: |
| 46531745 | 0.82379437 | 20,791 ± 589 / 19,055 ± 857 | 25.93% | 60.24% |
| 33743341 | 2.53728549 | 2,862 ± 164 / 2,591 ± 349 | 10.63% | 49.10% |
| 24450869 | 0.96716417 | 29,573 ± 3,049 / 22,082 ± 2,440 | 17.90% | 63.11% |

These scores use PDCSAP; SAP gives the same qualitative preference, with sinusoidal fractions **59.62%, 54.55% and 64.15%**, respectively. Each periodic model is trained only in Sector 108, with only a scalar offset allowed when predicting Sector 109. The independent discovery-only sinusoid searches select **0.82473818**, **2.52831835** and **0.96912337 days**. The measurements establish recurring aperture variability; they do not identify its intrinsic mechanism or locate its source. [All SAP/PDCSAP diagnostics](followup.json)

**TIC 33419790** has BLS period **1.00807199 days**, depths **16.17 ± 0.26%** and **16.51 ± 0.11%**, and the pipeline's `discovery_deep` and `validation_deep` flags. The exact TESS-EB entry has period **2.0162718949 days**, approximately twice the fitted box period. Its 19/19 and 22/22 supported/covered events describe a strong recurring eclipse signal, not a new planet candidate. [Raw measurement](evidence.json) · [Catalog association](eb-catalog.json)

The broad frequency search, SAP comparison and expanded Fourier suite are exploratory follow-up of the selected triggers. They reuse the validation sector, and both flux products share the same photons. Flexible Fourier models can represent real transits; their preference alone is not a universal planet veto. Predictive weighted losses and depth/error ratios are not calibrated false-alarm probabilities.

## TIC 415090780: a real recurring dip, but a prior candidate

This was the strongest remaining transit-like signal after the initial NASA and EB lookups. The discovery fit gives **1.752334301 days**, a two-hour trial duration and epoch **BTJD 4295.47986019**. At that fixed ephemeris, both flux products show positive depths in both sectors:

| Flux product | Sector 108 depth (ppm) | Supported / covered events | Sector 109 depth (ppm) | Supported / covered events |
| --- | ---: | ---: | ---: | ---: |
| PDCSAP | 5,310 ± 270 | 9/9 | 4,992 ± 161 | 13/13 |
| SAP | 4,219 ± 190 | 11/11 | 3,963 ± 124 | 13/13 |

PDCSAP depth/error is **19.64** and **30.94**. There are no original numerical vetoes, and the inverted-flux search does not pass. The Sector 108 box predicts **29.31%** of the weighted Sector 109 PDCSAP variance, versus **1.96%** for one sinusoid at the same period. SAP gives **28.26%** and **1.68%**. These are useful measurements of a recurring transit-like feature; they do not by themselves establish a planet or assign the varying light to the target star. [Detailed follow-up](followup.json)

The exact-TIC NASA `pscomppars` and `toi` queries returned no entry, but **Salinas et al. (2025), Table 3** already lists TIC 415090780 with **1.747 days**, **5,127 ppm**, and **1.80 hours**. ExoFOP lists **TIC 415090780.01** as a community TOI with disposition **PC**, created March 21, 2025, and cites that paper. The current period differs from the printed value by **0.30534%**. The similar period and depth support a likely recovery, while precise continuity of the ephemeris across the older and newer observations remains untested. [Salinas et al., DOI 10.1093/mnras/staf347](https://doi.org/10.1093/mnras/staf347) · [Table 3, PDF page 13](https://arxiv.org/pdf/2502.07542) · [ExoFOP target record](https://exofop.ipac.caltech.edu/tess/target.php?id=415090780)

[novelty-check.json](novelty-check.json) preserves the exact prior-publication row, ExoFOP fields, response hashes, aliases, search record and limitations. The limited EB checks found no affirmative EB identification; a separate VSX request failed with HTTP 404 and remains unresolved. Neither absence of an EB entry nor failure of a catalog request excludes a blended binary. No new pixel localization, resolved photometry or physical validation was performed for this target. **An empty NASA TOI lookup was insufficient to establish novelty.**

## Controls and limits

The separate **WASP-18 b** control again gives **0.94156265 days**, within **0.01173%** of its predefined 0.9414522-day reference, with **9,693 ± 30 ppm** and **9,429 ± 53 ppm** depths and **27/27**, **19/19** supported/covered events in Sectors 2 and 3. The same input bytes were used in the earlier page. [Control record](evidence.json)

All **nine synthetic injections** into the original flux of **TIC 81736368** were recovered. The trials use two-hour boxes, periods **1.7, 3.1 and 5.3 days**, and depths **0.1%, 0.5% and 1%**, before rerunning detrending and detection. One background and the specified phases do not measure population completeness. Simulated trials are labeled `injected_control` and excluded from the observational denominator.

This result applies to the 128 selected apertures and the stated period/duration range. Four other sampled stars have catalog periods outside that range and did not pass: TIC 320411045, 178249461, 37117064 and 4672985. Their presence is a concrete reason not to equate a below-threshold outcome with absence of planets. Shallower signals, additional planets hidden by stronger variability, longer or single transits, other inclinations, blend localization and alternative detrending remain outside the conclusion. No occurrence rate, survey completeness or general absence claim is made.

## Provenance and replay

Data credit belongs to **NASA, the TESS mission, the Science Processing Operations Center (SPOC), and STScI's Mikulski Archive for Space Telescopes (MAST)**. Source products are public SPOC two-minute light curves. [TESS data products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [TESS-EBs](https://archive.stsci.edu/hlsp/tess-ebs) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)

[plan.json](plan.json) pins the 258 source files by MAST URI, byte count and SHA-256, plus the four sector-inventory URLs and digests. Raw FITS batches and caches are not committed. The plan SHA-256 is `54b55bc582ddaf2840574f462ffcbdb249007e85c3d0ee84319d1e41bea65dda`; the evidence SHA-256 is `9a47e81ea1c0a8fa3b04352769f9fc50ad44737398713eeaded6c4ee71e3fc12`. The NASA queries were retrieved on **December 14, 2026, at 01:44 UTC**, the evening of December 13 in America/New_York. Their exact text and response hashes remain in the catalog packet. Later live catalog responses may change.

[environment.json](environment.json) records Python **3.12.16**, NumPy **2.3.5**, Astropy **8.0.3**, SciPy **1.17.0** and Matplotlib **3.10.8**, plus source-code hashes. Run the following from a repository-root checkout containing this result and its follow-up script. The pinned plan preserves the selection; missing products are fetched and checked against their original hashes.

```sh
python -m pip install -e '.[archive]'
mkdir -p runs/tess-s108-s109-replay
cp results/tess-s108-s109-20261213/plan.json runs/tess-s108-s109-replay/plan.json

OPENBLAS_NUM_THREADS=1 python -m open_space.tess run \
  --plan runs/tess-s108-s109-replay/plan.json \
  --cache runs/tess-s108-s109-replay/fits \
  --output runs/tess-s108-s109-replay/evidence.json \
  --workers 4 --injection-controls

python -m open_space.tess_morphology \
  --pair runs/tess-s108-s109-replay/plan.json runs/tess-s108-s109-replay/evidence.json \
  --cache runs/tess-s108-s109-replay/fits \
  --output runs/tess-s108-s109-replay/morphology.json

python -m open_space.tess_eb_catalog runs/tess-s108-s109-replay/evidence.json \
  --cache runs/tess-s108-s109-replay/catalog-cache \
  --output runs/tess-s108-s109-replay/eb-catalog.json

python results/tess-s108-s109-20261213/followup.py \
  --plan runs/tess-s108-s109-replay/plan.json \
  --evidence runs/tess-s108-s109-replay/evidence.json \
  --fits runs/tess-s108-s109-replay/fits \
  --output runs/tess-s108-s109-replay/followup.json
```

Use `--fetch-missing` on the follow-up command if only its 22 trigger products are needed. Its default FITS path references the original shared cache, so the explicit `--fits` argument is necessary for a relocated replay. A changed Git HEAD changes provenance metadata; numerical-library differences should be compared explicitly rather than used to overwrite the deposited evidence. To query current NASA catalog state separately:

```sh
python -m open_space.planet_catalog runs/tess-s108-s109-replay/plan.json \
  --cache runs/tess-s108-s109-replay/live-catalog-cache \
  > runs/tess-s108-s109-replay/planet-catalog-current.json
```

The compact [screening.csv](screening.csv) has one row for each exploration target plus the separate control. It joins the original period, epoch, duration, depths, coverage, flags and inversion from `evidence.json`; exact NASA and EB matches from their snapshots; descriptive predictive scores from `followup.json`; and the explicitly reviewed outcomes above. Blank follow-up fields mean that the target was not selected for those checks. A false value in `retained_new_planet_candidate` describes this search's outcome, not a claim that the star has no planet.
