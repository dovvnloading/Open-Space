# TESS ranks 384–639: 256 more targets and a localized eclipse follow-up

**No clean, previously unreported planet candidate was retained from this page.** The search measured 256 additional exploration targets: **30 in both Sectors 108/109 and 226 in Sector 108 only**. Twenty-one full pairs crossed the original signal requirement. Thirteen had no original numerical veto: four recover existing NASA planet/TOI periods, one matches a known TESS-EB entry, seven are broad continuous modulation, and one—**TIC 231406987**—has a narrow primary and a repeatable secondary eclipse. Target-pixel differences put both deficits near that TIC's nominal position. An eclipsing stellar/binary interpretation is favored, but the companion and any unresolved blend remain unconfirmed. This source merits targeted astrophysical follow-up; it is not a clean new-planet claim. [All outcomes](screening.csv) · [Scientific review](review.json) · [Original measurements](evidence.json)

The **226 unacquired Sector 109 products are not measured validation nondetections**. No population-wide null, occurrence rate, or calibrated search completeness is inferred.

## Frozen selection and measured coverage

Before inspecting new flux, the [protocol](PROTOCOL.md) froze zero-based ranks **384–639** of the same Sector 108/109 overlap, the seed `open-space-tess-v1`, and the exact cached inventory bytes used for the preceding pages. The intersection contains 5,578 TICs. The exact-TIC audit found **no overlap with the preceding 416 exploration targets**, so this page adds 256 distinct targets. The next unexamined rank is **640**. The separate WASP-18 b control, TIC 100100827 in Sectors 2/3, reuses earlier products and is excluded from these ranks. [Freeze time, hashes and duplicate audit](freeze.json) · [Selection](selection.json)

The detector and archive implementation remain pinned to source revision [`9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`](https://github.com/dovvnloading/Open-Space/commit/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d). The prior discovery-first wrapper is reused unchanged: quality-zero finite measurements, ten-minute bins, local median detrending, a 0.75–8-day BLS search with 1/2/4-hour boxes, and the original event-depth calculations. Validation is acquired only when the necessary discovery requirements are met: sufficient coverage, local depth/error at least 7, and at least three individually supported events. Every eligible target receives the unchanged full-pair analysis, including vetoes and inverted-flux control. No catalog or shape filter skips an eligible validation measurement. [Detector protocol](../../docs/TESS_PROTOCOL.md) · [Reused runner](../tess-s108-s109-r128-20261213/screen.py)

The recorded gate audit retains all 19 threshold crossings in the preceding 256-target page; its 28 discovery-eligible exploration targets all receive full-pair analysis. This audit checks the necessary-condition logic on recorded results. It is not a new completeness experiment. [Audit](gate-audit.json)

| Exploration outcome | Targets | Measured observations |
| --- | ---: | --- |
| Below discovery threshold | 225 | Sector 108 only |
| Insufficient discovery coverage | 1 | TIC 781470384 has 307 detrended bins; no ephemeris or validation measurement is claimed |
| Fails the full fixed-ephemeris criterion | 9 | Both sectors |
| Two-sector periodic dip without an original numerical veto | 13 | Both sectors; reviewed below |
| Two-sector periodic dip with an original numerical veto | 8 | Both sectors; individual limits retained below |

The nine full-pair failures are TICs 13020091, 139449464, 178828722, 117733581, 48621044, 279493915, 141328425, 4613848 and 93372641. All 257 planned rows, including the control, have a recorded outcome. The completed search has **zero acquisition or measurement failures**; all 21 exploration triggers also have successful generic SAP/PDCSAP follow-up.

| Acquired set | Targets | Light-curve products | Bytes | Retained native cadences | Detrended ten-minute samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| Discovery-only exploration | 226 | 226 | 452,361,600 | 2,960,005 | 586,857 |
| Full-pair exploration | 30 | 60 | 118,713,600 | 845,247 | 171,046 |
| Reused control | 1 | 2 | 4,003,200 | 31,154 | 6,310 |
| This page including control | 257 | 288 | 575,078,400 | 3,836,406 | 764,213 |

The light-curve products contain 5,660,371 native cadences before filtering. The two targeted pixel products described below add **95,408,640 bytes** and share existing exposures; they do not add independent observing epochs. The [completed plan](plan.json) pins every acquired light-curve product by SHA-256 and explicitly marks the 226 unacquired products without measured hashes. Times are **BJD in the TDB system minus 2,457,000**. Positive local depth denotes dimming, and the observing unit is a potentially blended TIC aperture.

## Existing planet, candidate and EB recoveries

Four unvetoed signals match the NASA snapshot's periods. Three have returned PC dispositions and remain catalog candidates; HATS-51 b is an existing confirmed planet. [NASA exact-TIC query receipts](planet-catalog.json)

| TIC | Existing entry | BLS period (days) | Catalog period (days) | Sector 108 / 109 local PDCSAP depth (ppm) |
| --- | --- | ---: | ---: | --- |
| 319312479 | TOI-952.01, PC | 1.78987812 | 1.79011 | 949 ± 103 / 792 ± 70 |
| 157088184 | TOI-4223.01, PC | 7.26829975 | 7.2654708 | 10,386 ± 326 / 9,434 ± 352 |
| 53458803 | HATS-51 b; also TOI-1913.01, KP | 3.34932863 | 3.3488702 | 11,416 ± 198 / 11,627 ± 225 |
| 30016082 | TOI-2693.01, PC | 1.32261406 | 1.3225635 | 8,961 ± 424 / 9,952 ± 412 |

TIC **119327278** is another unvetoed recovery: its **1.08462872-day** BLS period matches the exact-TIC TESS-EB entry at **1.08459439 days**. Its PDCSAP depths are **4,841 ± 74** and **4,900 ± 23 ppm**, with a smooth full-cycle waveform and inverted-flux recovery. The catalog match establishes a prior report; this run does not independently determine companion mass or system geometry. [EB snapshot](eb-catalog.json) · [Follow-up](followup.json)

## TIC 231406987: a narrow primary, a secondary and pixel-level evidence

The original discovery fit gives **1.84251390045 days**, epoch **BTJD 4295.14879081328**, and a **2-hour trial box**. The primary repeats at the frozen ephemeris in all **8/8** and **14/14** covered events in the original binned analysis. The inverted-flux control fails. These properties initially make it a serious eclipse-like trigger, even though exact-TIC NASA and TESS-EB lookups do not explain it. The subsequent checks identify a strong competing stellar/binary interpretation. [Original evidence](evidence.json) · [Full-phase and alias measurements](triage.json)

| Flux product and event | Sector 108 depth (ppm) | Sector 109 depth (ppm) |
| --- | ---: | ---: |
| PDCSAP primary | 25,039 ± 308 | 21,680 ± 651 |
| PDCSAP half-phase secondary | 3,170 ± 567 | 2,979 ± 362 |
| SAP primary | 12,215 ± 158 | 12,637 ± 403 |
| SAP half-phase secondary | 1,545 ± 275 | 1,731 ± 204 |

The original secondary measurements have local depth/error **5.60 and 8.24**. The original flags are nevertheless empty because the secondary/primary ratio is below the frozen veto cutoff. This is a limitation of that screening rule, not a reason to erase the measured secondary. Folding at half the original period alternates primary and secondary, producing odd/even statistics of approximately **34 and 25** in PDCSAP. The 3.685-day doubled fold repeats similar primary minima. These diagnostics preserve the discovery ephemeris; none optimizes period or epoch in validation.

The SPOC headers give a nominal radius of **3.62428 solar radii**, temperature **6,932 K**, and `CROWDSAP` **0.4923/0.5825**. Under the explicit assumptions of an opaque companion transiting that cataloged star and the corrected depth representing its true dilution-corrected transit, the area relation `R_companion = R_star × sqrt(depth)` gives **0.5735 and 0.5336 solar radii**. That is a stellar-sized occultor in this model. Catalog errors, a different eclipsed source, grazing geometry and unresolved multiplicity prevent treating this calculation as a measured companion radius or mass. [Header and pixel evidence](localization.json) · [Independent catalog/alias checks](novelty-check.json)

### Bounded target-pixel follow-up

The [pixel protocol](PIXEL_PROTOCOL.md) was recorded after the light-curve review and before pixel inspection. Exactly two native SPOC target-pixel files were acquired, one for each sector, with exact identities and hashes recorded in [the acquisition receipt](tpf-acquisition.json). Both contain 11×11 pixel stamps. No extra target or observing sector was added.

At each frozen primary and half-phase event, the diagnostic fits a weighted linear temporal baseline to cadences one to three trial durations on either side, then measures baseline-minus-event flux. The mean differences average the covered individual events. The native-pixel coverage definition yields **10/14 primary** and **11/12 secondary** events; these counts are distinct from the original ten-minute-binned detector's coverage. Both sectors put the primary and secondary lost-light peaks in the nominal target's pixel region, away from the bright distant stamp neighbors.

| Sector | Primary lost-light moment offset | Secondary lost-light moment offset |
| --- | ---: | ---: |
| 108 | 0.074 pixel | 0.048 pixel |
| 109 | 0.171 pixel | 0.304 pixel |

These offsets use signed flux moments in a 3×3 patch centered on the observed maximum. The event bootstrap is conditional on that patch and omits PRF, WCS, pointing and crowding systematics. **It is not a calibrated localization probability, and close unresolved blends remain possible.** SPOC centroid shifts and all per-event values are retained in the [localization packet](localization.json). The evidence supports a deficit near the intended source; it does not establish a unique stellar component or companion type.

![Primary and secondary difference images for TIC 231406987 in Sectors 108 and 109](tic-231406987-localization.png)

**Disposition:** retain an unconfirmed eclipse for astrophysical follow-up, with a stellar/binary interpretation favored; do not retain a clean new-planet candidate. Useful next measurements are resolved source photometry, a physically constrained transit/binary fit with revised stellar parameters, and spectroscopy or radial velocities. The current negative catalog lookups do not establish that the signal was previously unreported.

## Seven broad-modulation triggers

All seven other unmatched unvetoed triggers have continuous broad dimming and brightening across phase, without an isolated-transit baseline. The conclusion uses their full waveform, SAP recurrence, event behavior and alternative periods; it is not based solely on a Fourier model fitting better. Their intrinsic variability mechanisms and source identities remain unclassified unless an explicit prior identity is given in the novelty receipt.

| TIC | Original BLS period (days) | Sector 108 / 109 PDCSAP depth (ppm) | Sector 109 variance explained: box / discovery-selected sinusoid |
| --- | ---: | --- | ---: |
| 100510452 | 1.41470051 | 3,624 ± 385 / 3,459 ± 342 | 12.74% / 52.96% |
| 47516617 | 1.11782103 | 6,704 ± 335 / 5,462 ± 279 | 16.73% / 41.53% |
| 279371116 | 0.89701246 | 127 ± 14 / 146 ± 26 | 6.03% / 27.44% |
| 37662248 | 0.88763799 | 25,645 ± 690 / 24,273 ± 1,922 | 7.73% / 8.06% |
| 140391596 | 2.44866837 | 3,436 ± 129 / 3,752 ± 177 | 10.55% / 50.26% |
| 52684359 | 1.12690083 | 1,334 ± 143 / 1,166 ± 140 | 11.74% / 31.25% |
| 24587624 | 0.97924433 | 7,281 ± 465 / 6,118 ± 568 | 15.91% / 36.70% |

TIC 37662248 illustrates why predictive scores alone are insufficient: neither simple model explains much validation variance, but the observed phase profile still shows a broad continuous wave rather than a narrow isolated deficit. TIC 140391596 combines a broad minimum with a larger recurrent brightening. For TIC 279371116, a discovery-selected 0.891757-day period aligns the broad sectors better than the coarse BLS period. None of these observations excludes a separate weaker transit beneath the dominant modulation. [Numerical comparisons](followup.json) · [Per-source review](review.json) · [Alias/event diagnostics](triage.json)

Alias expansion identifies TIC **100510452** as **ATO J085.9089-33.5951**, a SIMBAD variable-star entry (`V*`), using its matching 2MASS and Gaia identifiers. This establishes a prior variable identity; a matching published 1.4147-day period has not been verified. TIC 279371116 resolves to **HD 24147 = HIP 17942**, whose returned generic stellar classification does not determine the cause of the present modulation. The exact ExoFOP pages for all eight unmatched clean triggers have zero TOI/CTOI rows. The receipt preserves which live EB and SIMBAD lookups were completed and which identifiers did not resolve; none is an exhaustive literature exclusion. [Primary SIMBAD alias response for TIC 100510452](https://simbad.idia.ac.za/simbad/sim-id?Ident=2MASS+J05433810-3335426&output.format=ASCII) · [All eight novelty-check receipts](novelty-check.json)

![Full-phase profiles for TIC 231406987 and three broad-modulation sources](triage-1.png)

![Full-phase profiles for the other four broad-modulation sources](triage-2.png)

The plots show 60 median phase bins of existing detrended PDCSAP, centered separately by sector, at the original, discovery-selected and doubled periods. SAP and PDCSAP share exposures. The predictive coefficients are fitted in discovery with only a scalar offset adjusted in validation; descriptive amplitude/phase refits are excluded from these scores. No weighted score is presented as a calibrated false-alarm probability.

## Eight original vetoes and their limits

| TIC | BLS period (days) | Original screening result and retained interpretation |
| --- | ---: | --- |
| 95328477 | 1.50574165 | Secondary flags in both sectors; physical mechanism and source remain unresolved. |
| 777811636 | 1.34746619 | Deep flags; `CROWDSAP` only 0.00650/0.00896. SAP depths around 0.35%/0.94% differ drastically from 53.7%/98.4% corrected depths. No physical radius follows from those corrected values. |
| 777963242 | 4.59431180 | Deep flags with severe dilution and a 1.530-day variability alternative; SAP depths around 1.12%/1.04%. Source and physical type unclassified. |
| 322825139 | 0.94148834 | Secondary flags at a period near twice **TOI-4707.01 PC's 0.4709937 days**. This is a known-candidate alias and does not establish that the candidate is a false positive. |
| 189012795 | 0.75559084 | Deep and secondary flags; even SAP deficits are about 18%. A shorter 0.188964-day wave is present; no unique physical source assignment. |
| 79689537 | 0.84058911 | Deep and secondary flags, processing dependence and a 0.140100-day alternative; physical type and source unresolved. |
| 128902999 | 1.68847300 | Odd/even and deep flags; exact TESS-EB match at 3.37915883 days, about twice BLS. Strong dilution remains a limitation. |
| 146559012 | 2.64106423 | Deep/odd-even flags; exact TESS-EB match at 5.28195232 days, plus TIC 146559015 at 27.19 arcsec and 2.64037088 days. Competing source associations are retained. |

These flags are screening outcomes, not eight confirmed physical classifications. [Original event measurements](evidence.json) · [EB matches and neighbors](eb-catalog.json) · [All 21 trigger follow-ups](followup.json)

## Controls, provenance and remaining limits

The reused WASP-18 b control again gives **0.94156265 days**, with **27/27** and **19/19** supported/covered events. No new injection-recovery experiment was run for this page. The earlier two nine-injection experiments remain separate single-background checks, not a completeness estimate for these 256 targets.

NASA confirmed-planet and TOI queries cover all 257 rows and retain six exact response receipts, from **December 14, 2026, 02:28:20–02:28:43 UTC**, the evening of December 13 in America/New_York. The EB check uses the frozen TESS-EBs v1.0 file. Alias/literature checks, their failures and their scope are recorded separately in [novelty-check.json](novelty-check.json). An empty result in any one catalog cannot establish novelty or exclude binary contamination.

The source files are attributed to **NASA, TESS, SPOC and STScI/MAST**; catalog services to the **NASA Exoplanet Archive**, **TESS-EBs**, **ExoFOP** and **SIMBAD/CDS**, as applicable to their receipts. [TESS products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [TESS-EBs](https://archive.stsci.edu/hlsp/tess-ebs) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/)

The selection SHA-256 is `b73a00388b333a9b293c82bd74b57869421354288ff28211af8c40435e6d2db4`; the completed plan SHA-256 is `6b564968455c0adc2122939e8218268e719586cb81f468d51c0c7209b0be0caa`; and the evidence SHA-256 is `3616015a3da4cf37b246ca9a6e583fca6942d4415a886f735b8a08ee3d768f84`. The recorded environment is Python 3.12.16, NumPy 2.3.5, Astropy 8.0.3, SciPy 1.17.0 and Matplotlib 3.10.8. [Environment and source hashes](environment.json)

No native FITS batches or response caches are committed. The complete selected sample, failures and incomplete checks remain reviewable. No lower-amplitude, longer-period, single-transit or masked planet is excluded, and the additional pixel analysis concerns only TIC 231406987. The reviewed interpretations are assistant-authored scientific judgments about these deposited measurements, not independent new observations.

## Reproduce the measurements

Run from the repository root with Python 3.12.16 and the recorded package versions. The completed plan checks every reacquired measurement against its historical SHA-256. Replaying from that completed plan changes the input-plan provenance hash relative to the original unpinned selection; it targets the same scientific selection and measurements, not a byte-identical orchestration record.

```sh
python -m pip install -e '.[archive]' 'numpy==2.3.5' 'astropy==8.0.3' 'scipy==1.17.0' 'matplotlib==3.10.8'
tess_replay=runs/tess-s108-s109-r384-replay
mkdir -p "$tess_replay"

OPENBLAS_NUM_THREADS=1 python results/tess-s108-s109-r128-20261213/screen.py \
  --plan results/tess-s108-s109-r384-20261213/plan.json \
  --cache "$tess_replay/fits" --workers 8 \
  --output "$tess_replay/evidence.json" --pinned-plan "$tess_replay/plan.json"

python -m open_space.tess_morphology \
  --pair "$tess_replay/plan.json" "$tess_replay/evidence.json" \
  --cache "$tess_replay/fits" --output "$tess_replay/morphology.json"

python -m open_space.tess_eb_catalog "$tess_replay/evidence.json" \
  --cache "$tess_replay/catalog-cache" --output "$tess_replay/eb-catalog.json"

OPENBLAS_NUM_THREADS=1 python results/tess-s108-s109-20261213/followup.py \
  --plan "$tess_replay/plan.json" --evidence "$tess_replay/evidence.json" \
  --fits "$tess_replay/fits" --output "$tess_replay/followup.json"

OPENBLAS_NUM_THREADS=1 python results/tess-s108-s109-r384-20261213/triage.py \
  --evidence "$tess_replay/evidence.json" --followup "$tess_replay/followup.json" \
  --fits "$tess_replay/fits" \
  --tics 231406987 37662248 100510452 47516617 279371116 140391596 52684359 24587624 \
  --output "$tess_replay/triage.json"

OPENBLAS_NUM_THREADS=1 python results/tess-s108-s109-r384-20261213/localize.py \
  --evidence "$tess_replay/evidence.json" \
  --acquisition results/tess-s108-s109-r384-20261213/tpf-acquisition.json \
  --fits "$tess_replay/fits" --tpf "$tess_replay/tpf" --fetch-missing \
  --output "$tess_replay/localization.json"
```

The two reusable scripts in earlier result folders are intentional dependencies; no old packet is modified. A fresh NASA query can be made with `python -m open_space.planet_catalog` on the replay plan and a new cache, but it is a new catalog epoch rather than a reproduction of the deposited response.

[screening.csv](screening.csv) contains all 256 exploration rows and the separate control. Raw pipeline flags, reviewed interpretations, acquisition states and missing validation fields remain distinct. `priority_astrophysical_followup` marks the unresolved eclipse; `retained_new_planet_candidate=False` is a bounded selection result, not a statement that the target lacks planets.
