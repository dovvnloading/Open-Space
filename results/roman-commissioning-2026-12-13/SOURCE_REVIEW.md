# Roman commissioning source review

Campaign: `roman-commissioning-2026-12-13`  
Branch: `research/roman-commissioning-2026-12-13`  
Review PR: [#234](https://github.com/dovvnloading/Open-Space/pull/234)  
Reviewed: 2026-12-13, America/New_York. Observation dates below are UTC.

## What was released

The new public data are **real Roman commissioning observations**. MAST opened the archive on December 8, 2026, following the first-image announcement on December 7. Formal science operations are scheduled for January 1, 2027. These observations must not be confused with OpenUniverse, Roman I-Sim or microlensing-challenge simulations. The current products are prompt products, not a uniform survey data release. [MAST announcement][release] · [Data access FAQ][faq]

Prompt products can be replaced during reprocessing. Preserve input bytes or a durable exact-byte route, SHA-256 digests, stable product identifiers, retrieval time, pipeline version and CRDS context. A filename alone does not freeze the input. The archive guide expects coordinated data releases no earlier than late 2027. [Archive guide][quickstart]

The curated collection contains observations through December 1 and provides per-dataset visit lists. Program IDs can include unrelated commissioning activities. The documentation reports reprocessing with `romancal` 1.2.0. L3 imaging products combine a single visit; their catalogs are L4. L4 detection settings were tuned on pre-launch simulations and need observational validation. Higher-level spectroscopic products are pending, expected starting in January 2027. [Curated collection][curated]

## Initial track selection

This ranking is an operational assessment, not evidence of candidates. Confirm actual product availability before freezing the search configuration.

| Track | Curated selection | Observations | Initial measurement and falsification |
| --- | --- | --- | --- |
| COSMOS variability | Dataset G, PID **1049**, approximately RA 150.21°, Dec +2.28° | Oct 24 and Nov 12; F062/F158; 8 visits, 32 exposures; 19-day separation | Match sources by sky position, compare the same filter after local ensemble calibration, then verify changes in disjoint exposures and image cutouts. Test for PSF, blend and detector effects. |
| LMC time series | Dataset M, PID **1018**, approximately RA 80.4°, Dec −69.6° | Nov 17 and Nov 29–30; F146; 795 exposures; about 2-minute cadence | Measure within-epoch variability and recurrence. Freeze a position and period/event prediction before evaluating held-out exposures. Compare neighboring stars and dither-dependent behavior. |
| Moving objects | Dataset K, PID **1083**, approximately RA 303.12°, Dec −19.93° | Sep 30–Oct 1; F146/F106/F158; 120 exposures of 294 s | Require multiple time-ordered detections consistent with motion in a common sky frame. Compare against stationary sources and known-object predictions for Roman's observing location. |

COSMOS is a small, targeted two-epoch image-differencing dataset observed at final focus. Its two epochs nevertheless used different attitude-control configurations. [Image mosaics][mosaics]

The moving-object observations predate the first focus adjustment and were undithered; do not substitute a visit coadd for the individual-exposure motion test. PID 1083 also contains Orion visits. LMC's first execution includes a final exposure pointed toward Beta Carinae that is outside the LMC dataset. M13 (PID 1055) is a possible later variability track, but its second epoch has substantial thermal/focus differences. [Time series][timeseries]

### Exact moving-object visits

Keep visit IDs as strings, preserving leading zeros:

```text
0108301001001001001
0108301002001001001
0108301003001001001
```

The official visit lists are the authoritative selection inputs:

- [COSMOS visits G](https://roman-docs.stsci.edu/files/278176851/278176864/1/1796739026532/visits_G.csv)
- [LMC visits M](https://roman-docs.stsci.edu/files/278176851/278176858/1/1796739026355/visits_M.csv)
- [Moving-object visits K](https://roman-docs.stsci.edu/files/278176851/278176860/1/1796739026414/visits_K.csv)

These URLs were resolved from the official curated page; the source-review web reader could not retrieve the CSV bodies. The three K visit IDs are independently printed in the official HTML table. Retrieving, hashing and enforcing the complete visit lists remains an acquisition task. [Visit-list definitions][curated]

## Data access

Use `astroquery >= 0.4.12` and `MastMissions(mission="roman_wfi")`. The official [MAST Roman notebook][notebook] verifies the column names `program`, `dataset_category`, `fileSetName`, `detector`, `optical_element`, `exposure_start_time` and `productLevel`. Inspect `get_column_list()` and returned product metadata rather than assuming a schema.

```python
from astroquery.mast import MastMissions

missions = MastMissions(mission="roman_wfi")
columns = missions.get_column_list()
datasets = missions.query_criteria(
    program=1049,
    dataset_category="skycell",
    select_cols="all",
    limit=5000,
)
products = missions.get_product_list(datasets)
catalogs = missions.filter_products(products, extension="parquet")
```

This is a documented access pattern, **not a recorded successful acquisition**. Use `detector` instead of `skycell` for exposure products. Page queries with `offset` until completeness is established; save requests, responses and failure states. Commissioning is included in API searches by default, although the web form requires an explicit commissioning selection or program ID. [API documentation][astroquery] · [FAQ][faq]

`get_cloud_uri_map()` may return expiring presigned HTTPS URLs. Keep those out of Git, logs and candidate tables; retain stable product names and input hashes. Use `pyarrow` to read Parquet files with schema metadata: the documented `get_product()` path can omit parent-image metadata. MAST preview PNGs are not a reliable data-quality diagnostic. [API documentation][astroquery] · [Access issues][accessissues]

## Instrumental alternatives to test

| Documented issue | Consequence for candidate screening |
| --- | --- |
| Ice changes detector throughput with wavelength and time; changes can reach 10–15% in F062/F087 over about a month | Calibrate cross-epoch comparisons against a local, magnitude- and detector-matched ensemble. A small raw flux difference is insufficient. |
| Focus adjustments, thermal tests and changing pointing jitter | Evaluate PSF shape and aperture dependence; do not infer source variability from different fitting biases. |
| L2-based L4 PSF photometry uses simulated ePSFs without jitter convolution | Preserve aperture and PSF measurements separately; prioritize independent image measurements for strong leads. |
| WFI12 guide-window ghost; WFI18 residual first-read signal; bright-source banding | Preserve detector positions and flags; inspect candidate pixels and recurrent detector structures. |
| Excessive jump flags from pointing motion; incomplete DQ characterization | Inspect contributing exposures and mask sensitivity. Absence of a flag is not proof that a detection is astrophysical. |

For jump-related losses, the documentation describes `data + dumo` as a possible L2 workaround. It is not a universal correction and must be a separately recorded comparison if used. [Commissioning conditions][conditions] · [Exposure-product issues][exposureissues]

## Completed and pending evidence

**Completed in this source review:** verified that the release contains real observations; identified official dataset definitions and visit selectors; read current calibration/access caveats; checked the official Astroquery notebook and API documentation; read repository research instructions and the worked example of a catalog omission masquerading as novelty.

**Not established by this review:** complete archive enumeration, successful download of observational products, input hashes, candidate measurements, image-level vetting, null-control performance, independent repeatability, or source novelty. Acquisition and analysis artifacts elsewhere in this campaign may subsequently document these steps. Do not promote a candidate based on this document alone.

For each retained lead, distinguish completed checks from pending ones. A failed query is not an empty catalog result; an empty query is not proof of novelty. Report source counts separately from detections, visits, detectors and skycells. Repeat processing or multiple agents inspecting the same exposure do not create independent observational evidence. See [campaign protocol](PROTOCOL.md).

[release]: https://archive.stsci.edu/blog/2026/12-Dec/roman-release.html
[faq]: https://roman-docs.stsci.edu/roman-news-hub/roman-data-access-faq
[quickstart]: https://outerspace.stsci.edu/spaces/Roman/pages/473858394/Quick%2BStart%2BGuide
[curated]: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets
[mosaics]: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/image-mosaics-datasets
[timeseries]: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets
[notebook]: https://github.com/spacetelescope/mast_notebooks/blob/main/notebooks/Roman/MAST_metadata_search/MAST_metadata_search.ipynb
[astroquery]: https://docs.astropy.org/projects/astroquery/en/latest/mast/mast_missions.html
[conditions]: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/commissioning-data-considerations
[exposureissues]: https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-for-wfi-exposure-level-data-products
[accessissues]: https://roman-docs.stsci.edu/roman-news-hub/known-issues/known-issues-in-accessing-roman-data
