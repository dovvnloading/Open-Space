# TESS ranks 128–383: a discovery-first search of 256 targets

**No clean, previously unreported planet candidate was retained from this page.** The fixed sample contains 256 exploration targets, of which **28 received complete two-sector measurements** and **228 were measured only in the discovery sector**. Nineteen of the 28 full pairs reached the original signal requirement: ten without numerical vetoes and nine with vetoes. The ten unvetoed signals resolve into five existing NASA planet/TOI period matches, three previously reported variable signals or targets, and two aliases of smoother short-period variability. The nine vetoed triggers retain their individual limitations; a numerical veto is not a confirmed astrophysical false-positive classification. [Protocol](PROTOCOL.md) · [All target outcomes](screening.csv) · [Full evidence](evidence.json) · [Four-target triage review](triage-review.json)

This is a bounded result for the stated detector and acquisition procedure. **The 228 unacquired validation products are not measured Sector 109 nondetections.**

## Sample, acquisition gate and coverage

The selection freezes zero-based ranks **128–383** of the Sector 108/109 overlap, using the same 5,578-member inventory intersection and ascending SHA-256 ordering of `open-space-tess-v1:TIC` as the [preceding 128-target page](../tess-s108-s109-20261213/README.md). The separate WASP-18 b control is excluded from these ranks. Sector 108 supplies the discovery period, epoch and duration; eligible targets are then measured in Sector 109 at that fixed ephemeris. The next unexamined rank in this sector-pair sequence is **384**. [Original selection](selection.json) · [Products and acquisition states](plan.json)

The numerical detector is unchanged from source revision [`9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`](https://github.com/dovvnloading/Open-Space/commit/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d): quality-zero finite measurements, ten-minute bins, local median detrending, a 0.75–8 day Box Least Squares search, and 1/2/4-hour boxes. A new orchestration script acquires the later-sector file only when the discovery measurement satisfies the original **necessary** conditions: sufficient coverage, depth/error at least 7, and at least three individually supported events. Every such target gets the unmodified full-pair analysis, including the original vetoes and inverted-flux control. No catalog or shape filter is used to skip an otherwise eligible validation measurement. [Runner](screen.py) · [Detector rules](../../docs/TESS_PROTOCOL.md)

The gate was checked against the preceding complete 128-target page. Fifteen exploration targets in that page satisfy the necessary discovery conditions, including **all 11** of its full-pair threshold crossings. None would have been skipped. This is a logical audit of the recorded measurements, not an independent completeness experiment or threshold retuning. [Audit](gate-audit.json)

| Acquired set | Exploration targets | Products | Bytes | Retained native cadences | Detrended ten-minute samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| Discovery sector only | 228 | 228 | 456,364,800 | 3,001,599 | 598,110 |
| Complete exploration pairs | 28 | 56 | 110,799,360 | 789,670 | 159,475 |
| Separate cached WASP-18 b control | 0 (one control) | 2 | 4,003,200 | 31,154 | 6,310 |
| Total for this run | 256, plus one control | 286 | 571,167,360 | 3,822,423 | 763,895 |

The acquired products contain 5,621,889 native cadences before the quality/finite-value cuts. All 257 planned targets have a recorded outcome, with **zero acquisition or measurement failures** in the completed run. The 228 omitted products are explicitly marked `not_acquired`; no measured SHA-256 is claimed for them. The observing unit is a TIC aperture in a sector, which may include blended sources. Times are **BJD in the TDB system minus 2,457,000**, and positive depth denotes a local flux deficit.

| Exploration-stage outcome | Count | What was actually measured |
| --- | ---: | --- |
| Below discovery threshold | 227 | Sector 108 only; Sector 109 intentionally unacquired. |
| Insufficient discovery coverage | 1 | TIC 746306201 has 70 detrended bins; no discovery ephemeris or validation measurement is claimed. |
| Fails the full fixed-ephemeris criterion | 9 | Both sectors, after passing the discovery gate. |
| Two-sector periodic dip without a numerical veto | 10 | Both sectors; catalog and physical review follows below. |
| Two-sector periodic dip with a numerical veto | 9 | Both sectors; flags and unresolved interpretation are retained. |

The nine full-pair failures are TICs 109829137, 188969240, 24608852, 169416642, 316835177, 4629065, 33063882, 92234254 and 178879311. Their measurements remain in the same denominator and [screening table](screening.csv).

## Five unvetoed recoveries of existing NASA entries

The exact-TIC and period matches below explain five initial passes. PC is the returned planet-candidate status; TOI-630.01 retains the distinct APC disposition returned in the snapshot. Neither is a confirmation claim. The two confirmed planets and three existing TOI candidates are recoveries, not new candidates. Depth errors are the pipeline's local-depth errors and do not constitute a full correlated-noise model. [NASA snapshot and query receipts](planet-catalog.json)

| TIC | Existing entry | BLS period (days) | Catalog period (days) | Sector 108 depth (ppm) | Sector 109 depth (ppm) |
| --- | --- | ---: | ---: | ---: | ---: |
| 78055054 | HATS-43 b, confirmed | 4.39007019 | 4.3888497 | 24,394 ± 376 | 22,928 ± 509 |
| 61344769 | TOI-4754.01, PC | 3.63018060 | 3.6307276 | 16,138 ± 515 | 15,068 ± 561 |
| 147034452 | TOI-2758.01, PC | 4.53264223 | 4.5302876 | 30,870 ± 1,055 | 26,441 ± 875 |
| 44792534 | TOI-954 b, confirmed | 3.68037023 | 3.6849729 | 2,167 ± 157 | 2,134 ± 113 |
| 123898871 | TOI-630.01, APC | 4.91275232 | 4.9091704 | 11,396 ± 645 | 10,244 ± 350 |

TESS-EBs v1.0 also contains HATS-43's TIC at approximately 4.3887454 days. Catalog membership alone does not overturn the confirmed-planet identification. As in the earlier WASP-49 case, the actual signal and competing catalog information must be retained. [EB snapshot](eb-catalog.json)

## The other five unvetoed signals

These cases required more than a NASA planet-table lookup. The diagnostics below use the fixed original ephemeris unless a separately labeled discovery-only sinusoid is specified. Both SAP and PDCSAP share exposures; agreement between them is a processing check, not a second telescope observation.

### TIC 113178928 is the known variable PS Puppis

The initial fit gives **1.32018433 days**, with PDCSAP depths **49,021 ± 1,385 ppm** and **42,204 ± 2,096 ppm**. SAP gives **48,056 ± 1,167 ppm** and **41,999 ± 1,962 ppm**. All 15 and 18 covered events support dimming in their respective sectors. This strong repeatable aperture signal passes the initial numerical rules.

Alias expansion identifies **PS Pup = HD 60168 = HIP 36608 = TIC 113178928**. SIMBAD lists an ellipsoidal-variable classification, and Morris (1985), Table 1, includes HD 60168 among the previously established ellipsoidal variables. Mellon et al. (2019) also discuss this star and its period ambiguities. The current period does not exactly equal the historical 1.34220-day value quoted in the later paper. The prior variability is a material competing explanation; neither exact period association nor a new physical classification is established here. [Crossmatch and literature receipts](novelty-check.json) · [Morris (1985)](https://articles.adsabs.harvard.edu/pdf/1985ApJ...295..143M) · [Mellon et al. (2019)](https://doi.org/10.3847/1538-4365/ab3662)

An empty TOI/CTOI result did not establish novelty. The known-variable identification also does not exclude every possible additional planetary component; it prevents treating this box trigger alone as a new planet.

### TIC 63884928 has a previously reported approximately 20-hour signal

The BLS period is **0.840377615 days**, or **72,608.626 seconds**. PDCSAP depths are **3,405 ± 63 ppm** and **4,587 ± 79 ppm**; SAP gives **2,961 ± 59 ppm** and **3,754 ± 62 ppm**. All 23 covered events in each sector support the fixed-phase dip, but its depth changes between sectors and inverted flux also passes.

Wenchao Su's thesis, defended November 4, 2025, identifies **TIC 63884928 = TYC 6527-2885-1** in section 3.4.2 and Table 3.4 and reports **72,589 ± 10 seconds**, approximately 20.16 hours, from Sectors 33/34. The current coarse-grid period is close to that previously reported signal. The thesis's sdB interpretation and later A0 spectroscopy in Worters et al. (2026) differ; this run determines neither the intrinsic stellar classification nor a companion type or mass. The disposition is **previously reported periodic signal with unresolved physical nature**. The localized V-shaped minimum is eclipse-like, and its depth alone does not exclude a giant planet around the nominal A-type target. Reinterpreting this known signal would require source-localized photometry, a satisfactory account of the sector-dependent depth, and transit/binary model comparison. No new planet candidate is retained here. [Su thesis, section 3.4.2, printed pages 76–78](https://utheme.utoulouse.fr/files/original/4a6b71a3c1292e19dd45a5f380c723b38ba3cec3.pdf) · [Worters et al. (2026)](https://doi.org/10.1093/mnras/stag1945) · [Triage receipts](triage-review.json)

### LTT 1445's stellar modulation and two shorter-period aliases

| TIC | BLS period (days) | Sector 108 / 109 PDCSAP depth (ppm) | Discovery-only sinusoid period (days) | Sector 109 weighted variance explained: box / selected sinusoid |
| --- | ---: | --- | ---: | ---: |
| 98796344 | 1.40129445 | 1,426 ± 44 / 1,326 ± 103 | 1.39453600 | 15.36% / 46.09% |
| 93277807 | 1.00627181 | 6,495 ± 526 / 7,065 ± 1,029 | 0.33525206 | 6.90% / 37.72% |
| 124184293 | 0.78683888 | 173 ± 7 / 134 ± 7 | 0.26248008 | 4.63% / 57.66% |

All three pass the inverted-flux screen. The same shorter/smoother predictions recur in SAP, with selected-sinusoid variance fractions **41.65%, 37.94% and 55.76%**, respectively. For the latter two targets, the BLS period contains approximately three cycles of the shorter oscillation, with broad dimming and brightening throughout phase and no isolated-transit baseline. These are aliases of recurring smooth variability, with intrinsic mechanism and source position still unclassified. TIC 93277807's `CROWDSAP` values of approximately 0.52 and 0.50 also leave substantial blended light. This does not exclude weaker planetary transits beneath either modulation. [Quantitative follow-up](followup.json) · [Alias and event measurements](triage.json) · [Review and limits](triage-review.json)

TIC 98796344 is the **LTT 1445** aperture. Its cataloged planet periods, approximately 5.36 and 3.12 days, do not match this 1.40-day peak. Winters et al. (2022) already discuss approximately 1.4-day stellar rotation in the system and attribute it to the BC pair, likely star C, using resolved photometry and spectroscopy. Our broad modulation is consistent with that existing explanation; this run does not newly localize it or discover an additional planet. [Winters et al. (2022), DOI 10.3847/1538-3881/ac50a9](https://doi.org/10.3847/1538-3881/ac50a9)

![Full-phase PDCSAP profiles for the four independently reviewed signals, at the original BLS period, discovery-selected period and doubled BLS period](triage-plots.png)

The phase profiles use 60 median bins per cycle and independent sector centering. Half/double-period and discovery-selected-period checks in the [triage measurements](triage.json) are exploratory diagnostics; the original detector flags are unchanged. The [review receipt](triage-review.json) records the measured aliases, event behavior, literature URLs, retrieval dates and source-byte hashes.

## Nine vetoed triggers, with individual limits

The original machine flags below remain visible. They define screening failures and do not uniformly establish a physical source or a false-positive classification.

| TIC | BLS period (days) | Existing flag or association | Interpretation retained |
| --- | ---: | --- | --- |
| 117880865 | 0.98394147 | Secondary-event flags in both sectors | Strong shorter modulation near 0.49187 days; intrinsic type and source position unresolved. |
| 81055189 | 0.90799670 | Discovery odd/even statistic 4.16; known TOI-4234.01 PC at 0.908232 days | Validation odd/even is only 1.09. This flag does **not** establish that the known candidate is a false positive. |
| 705758092 | 0.80761823 | Deep and secondary flags in both sectors | Severe dilution/correction sensitivity; the normalized PDCSAP depth is not a physical occulted fraction. |
| 121548959 | 0.87298517 | Secondary-event flags in both sectors | A roughly 0.43663-day wave also predicts validation; source and physical type remain unclassified. |
| 33742428 | 4.98559837 | Deep-event flags; exact TESS-EB match at 4.97821210 days | Approximately 15.98% and 14.98% depths, consistent with an already cataloged eclipse signal; no new localization. |
| 93050630 | 0.76386853 | Secondary-event flags in both sectors | Shorter periodic alternative near 0.38191 days; no physical classification established here. |
| 140096203 | 1.10801660 | Secondary and deep-event flags in both sectors | Approximately 10.16% and 9.55% PDCSAP depths; blending and intrinsic source type unadjudicated. |
| 46430860 | 0.90240916 | Secondary-event flags in both sectors | Shorter periodic alternative near 0.45132 days; source position and type remain open. |
| 37004041 | 0.85070584 | Deep-event flags in both sectors | Approximately 11.81% and 11.38% PDCSAP depths; shorter variability and dilution require physical review. |

For TIC 705758092, PDCSAP's discovery local depth is **109.7%**, while the header's `CROWDSAP` is only **0.0251**; the validation `CROWDSAP` is **0.0492**. SAP depths are **2.98%** and **2.55%**. A corrected, locally normalized curve in this regime cannot support a literal blocked-light fraction or planet radius. The packet preserves these values and the flags rather than hiding the case. [Full diagnostics for all 19 triggers](followup.json) · [Original events and flags](evidence.json)

## Controls, software event and limits

The cached WASP-18 b control receives the full two-sector analysis and reproduces the earlier **0.94156265-day** detection with **27/27** and **19/19** supported/covered events. These are the same photons used in the preceding reports. **No new injections were run for this third page.** The [Sector 1/2 page](../tess-r152-20261213/README.md) and [first Sector 108/109 page](../tess-s108-s109-20261213/README.md) each provide nine successful injections on their respective single backgrounds. Those separate control results are not a completeness estimate for these 256 stars.

The initial orchestration attempt stopped while serializing a NumPy boolean in coverage metadata, before publishing a target checkpoint or final result. Casting that existing predicate to a native Python `bool` fixed serialization. The rerun used the unchanged selected sample and already checksum-verified cached products; no detector calculation or gate threshold changed. [Execution note](execution-notes.json)

All shape comparisons and broad sinusoid scans are exploratory follow-up of selected triggers. Periodic coefficients are trained in discovery, with only a scalar offset fitted in validation; a separate validation amplitude/phase refit is descriptive and excluded from predictive scores. Fourier preference alone cannot reject a transit, and these weighted scores are not calibrated false-alarm probabilities. SAP and PDCSAP share observations.

The result does not exclude planets below the adopted thresholds, signals hidden by stronger variability, other orbital inclinations, longer or single transits, or signals altered by detrending. Pixel-level source localization, extensive alternative reductions and new independent follow-up observations were not obtained for these triggers. Catalog matches and literature checks have the specific scopes in their receipts. No occurrence rate, calibrated survey completeness or all-target two-sector null is claimed.

## Provenance and reproduction

Credit belongs to **NASA, the TESS mission, SPOC, and STScI/MAST** for the public two-minute light curves; to the TESS-EBs and NASA Exoplanet Archive teams for catalog services; and to the cited authors for prior identifications. [TESS products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [TESS-EBs](https://archive.stsci.edu/hlsp/tess-ebs) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)

The selection SHA-256 is `75cf3f39fa2a164dbf92f967b3f1e42144149848c59b993fadb387f05ca4c2e9`; the completed plan SHA-256 is `8f29ada3d0ae1de0107e3b83e2e7fbe34cb15d4977a65259db3e22100e081fef`; and the evidence SHA-256 is `a81c081a176c9e938b743373ddd9ad6e5fa5ea8073b9babf33d52b072de4ba83`. Product URIs and measured hashes exist for all **286 acquired files**. The **228 unacquired** product identifiers remain in the plan with explicit acquisition states, without claimed measured hashes. Raw FITS batches and caches are not committed. NASA query receipts record **December 14, 2026, 01:52 UTC**, the evening of December 13 in America/New_York. [Environment and source hashes](environment.json)

The recorded environment is Python **3.12.16**, NumPy **2.3.5**, Astropy **8.0.3**, SciPy **1.17.0** and Matplotlib **3.10.8**. Run from the repository root. The commands use the completed plan as input so every reacquired measurement is checked against its recorded SHA-256. Because this input differs from the original unpinned selection, the new run's input-plan provenance hashes differ; the scientific selection and measurements are the replay target.

```sh
python -m pip install -e '.[archive]'
mkdir -p runs/tess-s108-s109-r128-replay

python results/tess-s108-s109-r128-20261213/screen.py \
  --validate-gate results/tess-s108-s109-20261213/evidence.json \
  > runs/tess-s108-s109-r128-replay/gate-audit.json

OPENBLAS_NUM_THREADS=1 python results/tess-s108-s109-r128-20261213/screen.py \
  --plan results/tess-s108-s109-r128-20261213/plan.json \
  --cache runs/tess-s108-s109-r128-replay/fits \
  --workers 4 \
  --output runs/tess-s108-s109-r128-replay/evidence.json \
  --pinned-plan runs/tess-s108-s109-r128-replay/plan.json

python -m open_space.tess_morphology \
  --pair runs/tess-s108-s109-r128-replay/plan.json runs/tess-s108-s109-r128-replay/evidence.json \
  --cache runs/tess-s108-s109-r128-replay/fits \
  --output runs/tess-s108-s109-r128-replay/morphology.json

python -m open_space.tess_eb_catalog runs/tess-s108-s109-r128-replay/evidence.json \
  --cache runs/tess-s108-s109-r128-replay/catalog-cache \
  --output runs/tess-s108-s109-r128-replay/eb-catalog.json

python results/tess-s108-s109-20261213/followup.py \
  --plan runs/tess-s108-s109-r128-replay/plan.json \
  --evidence runs/tess-s108-s109-r128-replay/evidence.json \
  --fits runs/tess-s108-s109-r128-replay/fits \
  --output runs/tess-s108-s109-r128-replay/followup.json
```

The follow-up script is the existing script in the preceding page's directory, supplied with the explicit new plan, evidence and cache. Add `--fetch-missing` if only its 38 selected-trigger products are needed. To query current NASA tables, run `python -m open_space.planet_catalog` on the replay plan with a fresh cache and save its output separately; a new catalog response is not a reproduction of the deposited epoch.

[screening.csv](screening.csv) joins all 256 exploration rows and the separate control. Raw pipeline and screening dispositions are separate from reviewed interpretations. `full_two_sector_measurement`, `validation_acquired`, `validation_status` and the blank validation columns preserve the acquisition boundary. Blank inversion/follow-up fields mean those checks were not performed for that row. A false `retained_new_planet_candidate` value describes this bounded selection outcome, not absence of planets.
