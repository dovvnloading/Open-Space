# Roman commissioning: measured screening results

Both frozen tracks have now executed. The LMC screen produced **24 provisional
variability leads among 25,943 assessed sources**, with **13 of the 24** repeating
under the stricter zero-jump check. COSMOS produced **one provisional F062 lead**
and **no F158 passes**, with both filters assessed. These are catalog-level
leads; no new variable, period, motion or confirmed discovery is claimed.
This report is the current entry point; the recovery checkpoint is historical.
The [4 KiB current-status index](current_status.json) contains the final counts,
claim limits and hashes of seven small result files for a bounded resume.

The complete, compact review is [LMC_REVIEW.csv](LMC_REVIEW.csv), with accounting
and input hashes in [review_summary.json](review_summary.json). It preserves all
24 leads, including flag-sensitive and inconclusive cases. The review adds
dispositions to the measured table without changing the frozen selection,
thresholds, selected block pairs or measurements.

## LMC: actual measurements and coverage

[Execution 49299739145](https://github.com/dovvnloading/Open-Space/actions/runs/49299739145)
ran numerical code at `42acafdd16493fc628fa853faa3373274d18c684`. It restored the
20 selected WFI01/F146 catalogs, verified their original receipt checksums, and
read 938,986,239 bytes within the 1,000,000,000-byte track budget. All 20 products
were retrieved and registered. The compact
[status](execution/49299739145-1/lmc/status.json),
[summary](execution/49299739145-1/lmc/summary.json), and
[provenance](execution/49299739145-1/lmc/provenance.json) record the measurements,
software versions, input hashes and derived-artifact hashes.

| Source disposition | Count |
| --- | ---: |
| Sources in the reference exposure | 97,092 |
| Insufficient photometric coverage | 67,413 |
| Insufficient held-out coverage | 3,734 |
| Photometrically eligible | 25,945 |
| Eligible but missing local calibration | 2 |
| Assessed with usable calibration | 25,943 |
| Assessed: no large discovery contrast | 25,580 |
| Assessed: contrast not repeated in held-out exposures | 113 |
| Assessed: aperture measurement does not support the contrast | 226 |
| Assessed: provisional variability lead | 24 |

The three rejection counts plus 24 leads sum to 25,943 assessed sources. The two
calibration failures remain unassessed. Accordingly the machine result keeps
the whole-scope `candidate_sources` field null while reporting the measured
`candidate_records: 24`. The screen only covers objects in reference exposure
0; transients absent from that exposure are outside its scope.

### Repeatability and controls

The [method](lmc/METHOD.md) froze four five-exposure blocks, disjoint discovery
and held-out exposures, a discovery-selected PSF block pair, and aperture
confirmation of that same pair. Local calibration uses discovery-selected
stable ensembles, with no global fallback for unsupported cells. Quoted
uncertainties include empirical block floors; full calibration covariance is
not modeled. Ranking scores are not calibrated Gaussian significances.

Under the separately calibrated zero-jump screen, **13 primary leads repeat
with the same selected block pair and sign**, **3 do not repeat**, and **8 lack
sufficient stricter coverage or calibration**. Non-recovery is a sensitivity flag, not proof of an artifact. The zero-jump screen has 14,533
photometrically eligible sources, 14,478 assessed sources and 55 unassessed
calibration cases. It produces 15 leads overall, including two outside the
primary 24; those two have not been silently promoted into the primary review.

All 16 conditional residual-sign-flip controls returned zero triggers among
25,943 eligible sources. Calibration was held fixed, so this is a limited noise
diagnostic and does not supply a survey false-alarm probability.

All 24 primary selected pairs compare block 0 on November 17 with a block on
November 29–30 (UTC): five use 0→1, ten use 0→2, and nine use 0→3. Thus an epoch-dependent
calibration difference remains a competing explanation. Disjoint exposure
confirmation is useful but is not independent telescope confirmation. The 24
leads occupy 18 reference cells and the 13 strict survivors occupy 10; no cell
has more than two. No spatial significance is inferred without cell-specific
eligible-source denominators.

### Highest-ranked strict survivors

Signed magnitude differences are later block minus earlier block; negative
values indicate brightening. Rows below are ordered by held-out ranking score
within the 13 strict survivors. Coordinates and full precision remain in the
review CSV.

| Campaign ID | RA (deg) | Dec (deg) | Blocks | Discovery Δmag ± error | Held-out Δmag ± error |
| --- | ---: | ---: | --- | ---: | ---: |
| ROMAN-LMC-0059127 | 80.410834 | −69.453493 | 0→1 | −0.4453 ± 0.0239 | −0.3924 ± 0.0268 |
| ROMAN-LMC-0028045 | 80.428718 | −69.480959 | 0→1 | +0.3468 ± 0.0235 | +0.2985 ± 0.0258 |
| ROMAN-LMC-0053185 | 80.399980 | −69.529286 | 0→2 | +0.2147 ± 0.0233 | +0.2020 ± 0.0239 |
| ROMAN-LMC-0077831 | 80.387353 | −69.500909 | 0→3 | −0.2170 ± 0.0335 | −0.2127 ± 0.0317 |
| ROMAN-LMC-0070523 | 80.408894 | −69.452626 | 0→2 | −0.2888 ± 0.0246 | −0.2554 ± 0.0393 |

## Source-specific catalog follow-up

The LMC review combines four preserved attempts in chronological order, keeping
the latest successful result for each source and catalog. A subsequent failure
cannot erase a valid earlier result. There are **72 successful lookups out of
72 required**, covering **all 24 LMC leads** in VSX and the two Gaia variability
tables. **23 have no returned match** in those tables and one has the possible
counterpart described below. The final targeted pass completed the two
previously unresolved sources without changing the photometric selection.

| Attempt | Scope and outcome |
| --- | --- |
| [49302377658](followup/49302377658-1/summary.json) | All 24 sources, CfA endpoint: 15 complete, 9 incomplete because of database errors or timeouts; one possible counterpart. |
| [49305684335](followup/49305684335-1/summary.json) | All 24 sources, CDS endpoint: all 72 requests returned HTTP 404; no successful coverage added. |
| [49308684155](followup/49308684155-1/summary.json) | Only the nine incomplete first-pass sources, one worker on CfA: six fully complete in that attempt, three with a failed query. Combining prior successes recovers seven of the nine and leaves two incomplete at that stage. |
| [49325512568](followup/49325512568-1/lmc/summary.json) | Only the two remaining incomplete LMC sources: both completed successfully. The same bounded workflow also completed all three lookups for the single COSMOS lead. |

Each query used the same 2-arcsec radius. The final LMC review retains 46 earlier
successful lookups despite a later failed attempt. Exact selected query sources
and every attempt's statuses are recorded per row in the review CSV. All earlier
failures remain visible in the attempt history.

The first pass proposed a counterpart for **ROMAN-LMC-0076940**: VSX names Gaia
DR3 **4657987350829299328** with class **CEP**, and both queried Gaia variability
tables return the same object. The separations are approximately 1.81 arcsec in
VSX and 1.83 arcsec in Gaia, near the edge of the 2-arcsec retrieval radius. No
published period was returned in the queried output. These are three table
records for one possible counterpart, not three independent identifications.
Crowding and unpropagated proper motion prevent accepting the association
automatically.

Every association remains a proposal. Successful empty queries establish only
that the selected tables returned no entry within the specified search radius.
OGLE, TNS and source-specific literature checks remain unperformed; catalog
absence does not establish novelty. Each reviewed row therefore retains
`novelty_status: not_established`.

## COSMOS: completed screening

[Execution 49313934431](https://github.com/dovvnloading/Open-Space/actions/runs/49313934431)
completed at code revision `0714dd0e42add34a24bc1ff4a8391a4a35affad6`.
All 910 selected catalogs were retrieved: 443,158,665 response bytes, with a
conservative transfer reservation of 444,645,099 bytes, within the unchanged
1,000,000,000-byte budget. The frozen discovery selection uses October 24 and
November 12, 2026 visit coadds in F062 and F158. Numerical execution and result
publication both succeeded.

The [compact summary](execution/49313934431-1/cosmos/summary.json) establishes
**one associated candidate group, zero two-filter candidates, and no unassessed
filters**. Counts in the table below are per-filter source assessments; adding
the columns does not produce a unique sky-object census.

| Measure | F062 | F158 |
| --- | ---: | ---: |
| Reference detections in the first visit | 69,477 | 107,468 |
| Unambiguously matched in all four visits | 1,665 | 3,487 |
| Eligible after the frozen quality cuts | 190 | 247 |
| Calibration sources | 112 | 144 |
| Provisional filter passes | **1** | **0** |
| Same-epoch large-change control pairs | 6 / 380 | 4 / 494 |

Both filters have `screen_status: screened`, so the F158 zero is an assessed
zero within its eligible population. Coverage is narrow: 67,812 F062 and
103,981 F158 reference detections lack an unambiguous four-visit association.
The screen excludes missing-reference and one-epoch transients. Same-epoch
control pairs diagnose instability; their counts are not a calibrated
false-discovery rate for cross-epoch selection.

### The retained COSMOS lead

The [complete one-row candidate table](execution/49313934431-1/cosmos/candidates.csv)
contains **RMC-COS-00001**, at **RA 150.305692101 deg, Dec +2.11854929589 deg**.
Its F062 magnitude changes from **19.1261** to **19.3487**: a fading of
**+0.2226 ± 0.0443 mag**, with ranking score **5.024**. This score is close to the
frozen threshold of 5 and is not a calibrated discovery significance. There is
no established cross-filter confirmation. Image-level checks, independent
photometry, and prior-report review remain necessary.

The [source-specific catalog packet](followup/49325512568-1/cosmos/summary.json)
records **three successful empty lookups** in VSX and the two Gaia variability
tables, with zero accepted associations. Across both tracks, the final review
therefore covers **all 25 retained leads and all 75 required lookups**. There are
24 complete empty searches and one possible known-variable counterpart. These
are limited table searches, not a general claim that the objects are unknown.
OGLE, TNS and literature review remain separate, unperformed checks; novelty
is `not_established`.

### Preserved execution failures and their correction

The preceding corrected run timed out during acquisition after reporting at
least 800 of 910 products. The next acquired all products but stopped because
one catalog omitted aperture columns. A
[single-product metadata diagnostic](diagnostics/cosmos-schema-49313008098.json)
read only 35,974 footer/trailer bytes and proved that catalog has zero rows.
The reader now preserves such products as explicit `empty_catalog` entries,
using typed empty columns only when the footer proves zero rows. Nonempty
products missing required measurements still fail, and units are validated for
every aperture column present. No aperture substitute, source-selection change,
or relaxed photometric threshold was introduced. Earlier failure packets remain
saved under their original execution IDs.

## Reproducibility and preserved evidence

The numerical workflow stores compact packets under `execution/<run>-<attempt>/`
and full derived ledgers in its named evidence artifacts (30-day retention; the
COSMOS artifact expires January 13, 2027). The reports, all retained candidate
tables, compact results, hashes and reproduction code are committed. Original catalogs are
excluded from those artifacts and were never loaded into chat. The complete
LMC source ledger is in `roman-lmc-evidence`, together with candidate exposure
measurements, registration, calibration, manifests and receipt evidence.

The compact LMC candidate table contains all 24 rows, below its 25-row cap. Its
exact SHA-256 is
`bb899dc771d6381a6018fd23d795424b2d4ccda487e87190b9266499206bbaa7`.
The full-artifact candidate-table hash in the provenance refers to the LF file;
the compact CSV uses CRLF. Normalizing line endings reproduces the full-table
hash. The follow-up plan and review manifest pin the actual compact bytes.

Historical source hashes now reference their exact immutable Git commits rather
than ambiguous current-checkout paths. All original hashes and execution
revisions are unchanged. The five source digests that differed from today's
files were independently verified against the bytes at their recorded commits;
source references are qualified across the LMC, COSMOS and query records.
The repository verifier and its integrity checks were not weakened. These
commit-qualified references describe external historical source receipts, not
checksums of today's files.

COSMOS provenance also separates full-evidence artifact-member hashes from
compact-packet hashes. Its full candidate file uses LF line endings, while the
compact CSV uses CRLF; the compact summary adds only publication row-count and
truncation fields. Both original hashes were reproduced from the compact files
by reversing those packaging changes. Original derived-file hashes are retained
with explicit artifact-member scope, and the exact compact candidate, summary
and status bytes have separate hashes. No measurement was changed.

The first execution's schema failures remain under `execution/49296563914-1/`.
A separate metadata-only probe read 62,461 footer/trailer bytes and established
the LMC coordinate-unit serialization; its result is
[diagnostics/lmc-schema-49298423389.json](diagnostics/lmc-schema-49298423389.json).
The reader treats serialized `None` as absent, rejects explicit radians, and
checks every product's median coordinate against the frozen field center
without filtering or transforming sources. COSMOS missing quality metadata
is represented as unknown and excluded, never silently treated as zero flags.

### Commands

Synthetic verification uses small fabricated inputs and mocked network
responses:

```sh
python -m unittest discover -s results/roman-commissioning-2026-12-13 -p 'test_*.py' -v
python results/roman-commissioning-2026-12-13/verify_checkpoint.py
```

`verify_checkpoint.py` verifies the historical recovery manifest only; it is not
a validator of the new observational result. Measured execution uses the pinned
`requirements-execution.txt` and the `run_lmc.py` / `run_cosmos.py` wrappers with
separate `--run-dir` and `--publish-dir` paths. Those wrappers perform bounded
archive transfers, so they are not part of the small offline checks above.

All **83 focused synthetic tests pass**, including acquisition-budget concurrency,
schema and quality handling, disjoint validation, strict-quality sensitivity,
failure preservation, capped follow-up, and review composition. Workflow YAML
and changed Python files also validate. These checks establish software behavior
on controlled examples, not observational truth or scientific significance.

To reproduce the compact review without any network or bulk catalog access:

```sh
python results/roman-commissioning-2026-12-13/review_lmc.py \
  --lmc results/roman-commissioning-2026-12-13/execution/49299739145-1/lmc \
  --vetting results/roman-commissioning-2026-12-13/followup/49302377658-1 \
  --vetting results/roman-commissioning-2026-12-13/followup/49305684335-1 \
  --vetting results/roman-commissioning-2026-12-13/followup/49308684155-1 \
  --vetting results/roman-commissioning-2026-12-13/followup/49325512568-1/lmc \
  --output results/roman-commissioning-2026-12-13
```

This reads only five summaries and five small tables, each subject to explicit
size and row limits. The full measurement ledger is unnecessary for this review.

## What the result supports, and the next scientific test

This PR now contains measured screening evidence for both frozen tracks, a
complete 24-row LMC review, the single retained COSMOS lead, and completed
lookups in the three specified variability tables for all 25 leads. The strongest
next test is image-level inspection of the 13 strict LMC survivors and comparison
stars across the November 17 and November
29–30 epochs, alongside image checks and independent December exposure photometry
for the COSMOS lead. Proper-motion-aware association and independent photometry
are required before stronger claims. Pixel inspection, independent observational
validation, period searches and a moving-object screen remain unperformed.
