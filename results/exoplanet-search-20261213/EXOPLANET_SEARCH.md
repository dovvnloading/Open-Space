# A 416-target search for a previously unreported exoplanet candidate

**Outcome: no previously unreported planet candidate was established in this bounded campaign.** We searched real public TESS light curves with Open-Space, recovered known transits, and investigated every one of the 33 exploratory signals that met the two-sector signal requirements. The strongest apparently uncatalogued transit-like source was already a published community planet candidate. Other leads were previously studied variables, aliases of continuous variability, or events carrying the original numerical vetoes. Some physical classifications remain unresolved; the result does not establish that these stars lack planets.

Campaign date: **December 13, 2026, America/New_York**. Downloads and numerical work crossed into December 14 UTC. Source: [dovvnloading/Open-Space](https://github.com/dovvnloading/Open-Space), revision [`9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`](https://github.com/dovvnloading/Open-Space/commit/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d). The original detector was unchanged.

![Measured TESS light curves: known planet WASP-18 b, previously reported community candidate TIC 415090780.01, and the variable PS Pup.](search-highlights.png)

The figure shows measured, detrended flux. Blue and orange mark separate observing sectors evaluated at the same discovery-derived period and epoch. The first two panels magnify transit windows; PS Pup is shown across a full cycle. Their axes differ. Quoted box depths average the tested window and need not equal the deepest plotted point. Error bars incorporate formal uncertainty and observed scatter, without modeling time correlation. [Offline figure recipe](plot.py)

## What was searched

Targets were selected before inspecting their light curves, using the repository's deterministic SHA-256 ordering with seed `open-space-tess-v1`. Each batch froze its sector inventory, target list and detection rules. The first batch continued the repository's existing Sector 1/2 sequence. The next two used a separate Sector 108/109 sequence. No exploration TIC is duplicated across the three batches.

| Batch | Exploration targets | Fixed sequence ranks | Both sectors measured | Discovery sector only | Initial passes without veto | Triggers with veto |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Sectors 1 → 2 | 32 | 152–183 | 32 | 0 | 2 | 1 |
| Sectors 108 → 109, first page | 128 | 0–127 | 128 | 0 | 10 | 1 |
| Sectors 108 → 109, continuation | 256 | 128–383 | 28 | 228 | 10 | 9 |
| **Total** | **416** | Three fixed samples | **188** | **228** | **22** | **11** |

The 416 targets are distinct TESS Input Catalog apertures. An aperture can contain light from several stars, so this is not a claim of 416 spatially isolated sources. The additional known control, WASP-18 b, is excluded from the exploration denominator. It reuses the same two files in all three runs and is counted once in the campaign totals.

The campaign acquired **606 unique FITS files**, totaling **1,207,071,360 bytes**. They contain **11,880,609 native samples**, of which **8,568,886** survive the quality, finite-value and positive-uncertainty cuts. These totals include the control once. There were **zero acquisition failures**. All 606 cached files were checked against their pinned byte counts and SHA-256 hashes during final accounting. [Machine-readable totals](search-summary.json) · [606 source-product receipts](source-products.csv)

For the last batch, a target that failed an indispensable discovery-sector condition did not need another download to determine that it could not pass this detector. Of its 228 discovery-only cases, **227 failed the discovery signal requirement and one had insufficient discovery coverage**. Their validation sectors were not measured. The gate was checked against the preceding complete 128-target page and would preserve all 11 of its exploratory triggers. It changes acquisition effort, not the scientific selection rule. [Gate audit](../tess-s108-s109-r128-20261213/gate-audit.json)

The remaining outcomes are **155 below the two-sector threshold**, **22 passes without veto**, and **11 triggers with veto**. All rows, including the insufficient-coverage case, are retained. [417-row table: 416 exploration targets plus one control](screening.csv) · [All 33 trigger reviews](trigger-review.csv)

## Detection and follow-up

The original `spoc-two-sector-bls-v1` detector uses SPOC two-minute PDCSAP light curves, retains `QUALITY = 0`, bins to ten minutes, and applies segment-local median detrending. Box Least Squares searches **0.75–8 days** with **1, 2 and 4 hour** trial durations. It chooses the strongest discovery-sector period, epoch and duration, then tests that unchanged timing in the next sector.

The initial signal requirement is discovery depth/error at least **7**, validation depth/error at least **5**, and at least **three supported events in each sector**. Original checks flag deep events, secondary dips, odd/even differences and inconsistent sector depths. The quoted ratios are the pipeline's ranking statistics, not calibrated discovery probabilities. [Original method and thresholds](../../docs/TESS_PROTOCOL.md) · [Unchanged detector](../../open_space/tess.py)

Every exploratory threshold trigger received diagnostic shape and catalog checks. Follow-up compared SAP with PDCSAP, inspected sign-inverted flux, tested smooth periodic alternatives and period aliases, and examined individual events. Models trained in the discovery sector predicted validation data with only a scalar zero point allowed. These follow-ups were chosen after screening and reuse the same data; they are not another independent observing campaign. SAP and PDCSAP share exposures. A Fourier model fitting better, or an inverted curve passing, was not used alone to declare a physical false positive.

## The leads that mattered

### TIC 415090780: a recurring dip already reported as a planet candidate

The fitted period is **1.752334301 days**. At the discovery-derived ephemeris, Sector 108 has a **5,310 ± 270 ppm** box depth and nine supported events; Sector 109 has **4,992 ± 161 ppm** and thirteen supported events. Both SAP and PDCSAP reproduce the dip. It passed the original numerical checks, and the inverted search did not pass. This is a real, repeatable transit-like feature in the aperture. [Measurements](../tess-s108-s109-20261213/followup.json)

An exact-TIC query of the NASA confirmed-planet and TOI tables returned no entry. However, **Salinas et al. (2025), Table 3**, already reports this same TIC with period **1.747 days**, depth **5,127 ppm**, and duration **1.80 hours**. ExoFOP lists **TIC 415090780.01** as a community TOI with planet-candidate disposition, created March 21, 2025. The measured period differs from the printed one by **0.30534%**. The target, approximate period and depth support a likely recovery; precise long-baseline continuity with the published ephemeris was not established. No claim of a newly found planet or a refined catalog ephemeris is made. [Salinas et al., DOI 10.1093/mnras/staf347](https://doi.org/10.1093/mnras/staf347) · [Primary paper, Table 3](https://arxiv.org/pdf/2502.07542) · [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=415090780) · [Novelty receipts](../tess-s108-s109-20261213/novelty-check.json)

This was the clearest example of why absence from one planet table is insufficient to establish novelty. Its physical nature and pixel-level source localization were not newly validated here.

### TIC 113178928: PS Pup, a previously studied variable

The new search selected **1.320184332 days**, with box depths **4.902 ± 0.139%** and **4.220 ± 0.210%**. Identity checks connect this TIC to **PS Pup = HD 60168 = HIP 36608**. Morris (1985) already discusses HD 60168 among ellipsoidal variable stars. The current folded light curve contains broad variability and an additional substantial dip offset from exactly half a cycle; a secondary test limited to half-phase can miss that structure. [Morris (1985), primary paper](https://articles.adsabs.harvard.edu/pdf/1985ApJ...295..143M) · [Identity and literature receipts](../tess-s108-s109-r128-20261213/novelty-check.json)

The new fitted period is not an exact match to all historical periods, and the physical components were not resolved by this analysis. The evidence does not support promoting the selected dip to a previously unreported planet candidate.

### TIC 63884928: a prior 20.16-hour eclipse-like signal with unresolved nature

This target retains an eclipse-like profile at **0.840377615 days**, or **72,608.626 seconds**. Wenchao Su's thesis, defended November 4, 2025, explicitly identifies this TIC and its TYC/2MASS aliases, and reports **72,589 ± 10 seconds** from earlier TESS data. The close periodic signal was therefore studied before this campaign. [Su thesis, Section 3.4.2 and Table 3.4](https://utheme.utoulouse.fr/files/original/4a6b71a3c1292e19dd45a5f380c723b38ba3cec3.pdf)

Its physical classification remains unresolved here. The thesis interprets it as an sdB pulsator in a binary, while Worters et al. (2026) reports an A0 spectrum for the same TIC. The dip alone does not rule out a giant planet around the nominal A-star-sized target. Its sector-dependent depth, uncertain stellar classification and missing source localization need resolution before any planetary reinterpretation. It was not dismissed merely because flexible periodic models fit it. [Worters et al., Table 1](https://arxiv.org/pdf/2612.11861) · [Detailed review and literature hashes](../tess-s108-s109-r128-20261213/triage-review.json)

### Continuous variability and known planets

TIC **93277807** and **124184293** show three smooth cycles within the selected BLS period. Discovery-only frequency searches find **0.335252065** and **0.262480079 days**, and those shorter waves recur in the later sector and in SAP. TIC **149215262** similarly has a **0.166513842-day** oscillation beneath a roughly one-day BLS alias. These selected signals do not provide isolated, transit-like events. Their intrinsic variability mechanisms and emitting stars remain unclassified. [Full-phase and alias plots](../tess-s108-s109-r128-20261213/triage-plots.png) · [Early-sector follow-up](../tess-r152-20261213/followup.json)

TIC **98796344**, the LTT 1445 aperture, shows approximately **1.4-day** modulation. It differs from the cataloged planet periods. Winters et al. (2022) already attributes a similar modulation to the BC stars, probably rotation of star C. The matching broad structure provides a known stellar alternative; this search did not independently localize it. [Winters et al.](https://arxiv.org/abs/2107.14737)

Among the 22 passes without a numerical veto, **four match confirmed planets**—TOI-2768 b, WASP-49 b, HATS-43 b and TOI-954 b—and **seven match existing TOI candidates**. One is the previously reported community candidate above. The remaining ten are the variability, alias or prior-signal cases described in the batch reports. The 11 flagged triggers include an existing TOI candidate, known eclipsing-binary matches and physically unclassified events. A numerical veto is not a confirmed false-positive classification. TESS-EB membership also does not automatically overturn a confirmed planet identification; that catalog contains some known planet hosts. [All trigger dispositions and evidence links](trigger-review.csv)

## Controls and scientific scope

The separate positive control recovered **WASP-18 b** at **0.941562653 days**, within **0.01173%** of the predefined reference period. Measured depths were **0.9693%** and **0.9429%**, with **27** and **19** supported events. The same two observations were reused across the three batches.

All **18 synthetic injection trials on two stellar backgrounds** were recovered. They used two-hour boxes at periods **1.7, 3.1 and 5.3 days**, with depths **0.1%, 0.5% and 1%**, injected before detrending. These controls demonstrate sensitivity to those specified signals; they do not estimate population completeness or a general false-alarm rate. Synthetic trials are separate from the 416 observational targets. [First nine injections](../tess-r152-20261213/evidence.json) · [Second nine](../tess-s108-s109-20261213/evidence.json)

This campaign searched one selected signal per aperture within a limited period/duration range. It can miss small or shallow planets, additional transits hidden by variability, long-period or single transits, and signals affected by detrending. Missing catalog entries are not proof of novelty. No new difference-image localization, resolved follow-up photometry, radial-velocity confirmation, or full physical planet/binary validation was completed. There is no occurrence-rate estimate or claim that the sampled systems lack planets.

## Review and reproduce the work

The compact result package preserves the selected IDs, product identities and hashes, all raw dispositions, separate review labels, event measurements, catalog response receipts, plotting scripts, and replay commands. It excludes raw FITS downloads and transient ledgers. The archived measurements describe the original 416-target campaign; later continuation and formal checks are documented separately.

| File or report | Purpose |
| --- | --- |
| [search-summary.json](search-summary.json) | Audited counts, controls, source revision, input hashes and next ranks |
| [screening.csv](screening.csv) | Every exploration target and one control; missing validation stays blank |
| [trigger-review.csv](trigger-review.csv) | The 33 threshold cases with measurements and review explanations |
| [source-products.csv](source-products.csv) | The 606 acquired file identities, sizes, hashes and cadence counts |
| [First 32-target report](../tess-r152-20261213/README.md) | Full early-sector method, measurements and replay |
| [128-target report](../tess-s108-s109-20261213/README.md) | Recent-sector first page and the prior community candidate |
| [256-target report](../tess-s108-s109-r128-20261213/README.md) | Acquisition gate, all dispositions and final physical triage |
| [verification.json](verification.json) | Repository checks and offline scientific accounting verification |
| [SHA256SUMS.txt](SHA256SUMS.txt) | Checksums of all deposited campaign files, relative to the repository root |
| [REPLAY.md](REPLAY.md) | Pinned installation, offline inspection and package instructions |
| [package.py](package.py) | Builds a local ZIP of the compact reports, evidence, figures, scripts and pinned detector source |

The recorded runtime is Python **3.12.16**, NumPy **2.3.5**, Astropy **8.0.3**, SciPy **1.17.0**, and Matplotlib **3.10.8**. Batch `environment.json` files preserve the exact core source hashes. The continuation adds a research wrapper around the original detector; its necessary-condition gate was audited, and a JSON serialization fix is recorded in its [execution notes](../tess-s108-s109-r128-20261213/execution-notes.json). Neither change altered detection thresholds.

The **eight TESS tests, four archive tests and bundled offline pilot passed**. Repository-wide unittest discovery also ran: 266 tests were reported, with one failure, 70 errors and ten skips in this partial checkout. The recorded problem events concern absent unrelated research/example files and a sparse-checkout refusal by a repository-verifier test; the single assertion failure expects text from an absent research script. They are preserved in the verification receipt and are not reported as a passing full suite. No tracked core, test, data or protocol file was modified. Independent review reconciled all scientific counts and dispositions; strict JSON parsing and Python syntax parsing succeeded for the deposited result files.

From a checkout of the pinned source with the deposited `results/` directories, the following regenerates the consolidated tables from the evidence without network access:

```sh
python results/exoplanet-search-20261213/summarize.py
```

With the acquired products cached, this also verifies every file's bytes and hash:

```sh
python results/exoplanet-search-20261213/summarize.py \
  --check-fits runs/tess-r152-20261213/fits
```

The batch reports contain complete search replay commands that download missing public products and verify the pinned hashes. The original known control and numerical core can be rerun without catalog knowledge. Live catalog queries must be kept separate from the deposited query epoch. The figure script verifies its six plotted FITS files and frozen plan/evidence relationships before plotting.

The next untouched sequence ranks are **184 for Sectors 1/2** and **384 for Sectors 108/109**. A continuation should retain the frozen inventory and seed, use a new run directory, preserve the discovery/validation separation, and check community candidates and prior variability literature before claiming novelty. Reinterpreting TIC 63884928 would instead require source-localized photometry and physical planet/binary modeling; current evidence does not settle it.

## Data credit

These are public **NASA TESS** observations processed by the **Science Processing Operations Center (SPOC)** and distributed by **STScI's Mikulski Archive for Space Telescopes (MAST)**. Catalog checks use the NASA Exoplanet Archive, ExoFOP, TESS-EBs, SIMBAD and the primary publications cited above. Original source documents are linked and fingerprinted where retrieved; full copyrighted literature is not redistributed. [MAST TESS data products](https://archive.stsci.edu/missions-and-data/tess/data-products) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) · [TESS-EBs](https://archive.stsci.edu/hlsp/tess-ebs)
