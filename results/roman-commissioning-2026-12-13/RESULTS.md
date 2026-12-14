# Roman commissioning: measured screening results

This report replaces the historical recovery checkpoint as the current entry
point. The frozen LMC screen produced **24 provisional variability leads among
25,943 assessed sources**. **13 of the 24** repeat under the stricter zero-jump
quality check. These are catalog-level leads; no new variable, period, motion or
confirmed discovery is claimed.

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

The review combines three preserved attempts in chronological order, keeping
the latest successful result for each source and catalog. A subsequent failure
cannot erase a valid earlier result. There are **70 successful lookups out of
72 required**, covering **22 of 24 sources completely** in VSX and the two Gaia
variability tables. Of those 22, **21 have no returned match** and one has the
possible counterpart described below. The remaining gaps are
`ROMAN-LMC-0014392` in Gaia classification and `ROMAN-LMC-0053185` in VSX.

| Attempt | Scope and outcome |
| --- | --- |
| [49302377658](followup/49302377658-1/summary.json) | All 24 sources, CfA endpoint: 15 complete, 9 incomplete because of database errors or timeouts; one possible counterpart. |
| [49305684335](followup/49305684335-1/summary.json) | All 24 sources, CDS endpoint: all 72 requests returned HTTP 404; no successful coverage added. |
| [49308684155](followup/49308684155-1/summary.json) | Only the nine incomplete first-pass sources, one worker on CfA: six fully complete in that attempt, three with a failed query. Combining prior successes recovers seven of the nine and leaves two incomplete overall. |

Each query used the same 2-arcsec radius. The final review retains 48 earlier
successful lookups despite a later failed attempt. Exact selected query sources
and every attempt's statuses are recorded per row in the review CSV. The two remaining gaps retain their explicit incomplete status.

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

## COSMOS

The frozen COSMOS selection has 910 skycell catalogs advertised at
443,158,665 bytes. The first corrected numerical attempt
([49299739145](https://github.com/dovvnloading/Open-Space/actions/runs/49299739145))
hit the 45-minute runner limit during acquisition after reporting at least 800
products. It never reached screening. The COSMOS-only continuation
([49310384590](https://github.com/dovvnloading/Open-Space/actions/runs/49310384590))
retrieved all 910 products with 12 bounded workers, then stopped in projection
because one catalog omitted aperture columns.

The [single-product metadata diagnostic](diagnostics/cosmos-schema-49313008098.json)
read only 35,974 footer/trailer bytes and established that the named catalog has
**zero rows**. The reader now preserves such a catalog as an explicit
`empty_catalog`, using typed empty columns only when the footer proves zero
rows. Nonempty products missing required measurements still fail, and units
are validated for every aperture column present. No aperture substitute or
scientific cut was introduced.

The next COSMOS-only execution is pending. No eligible-source count, candidate
count or null result is claimed for this track until a saved screening result
establishes it. Previous failure packets remain under their execution IDs.

## Reproducibility and preserved evidence

The numerical workflow stores compact packets under `execution/<run>-<attempt>/`
and full derived ledgers in its named evidence artifacts. Original catalogs are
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
21 source references were qualified across the existing LMC and query records.
The repository verifier and its integrity checks were not weakened. These
commit-qualified references describe external historical source receipts, not
checksums of today's files.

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
  --output results/roman-commissioning-2026-12-13
```

This reads only four summaries and four small tables, each subject to explicit
size and row limits. The full measurement ledger is unnecessary for this review.

## What the result supports, and the next scientific test

This PR now contains measured LMC screening evidence and a complete review of
its 24 retained leads. The strongest next test is image-level inspection of the
13 strict survivors and comparison stars across the November 17 and November
29–30 epochs, followed by proper-motion-aware catalog association and independent
photometry. No pixels, independent observations, period search or moving-object
screen have been examined in this bounded run. Those evidence gaps limit the
scientific claim; they do not erase the measured leads or turn failed queries
into empty results.
