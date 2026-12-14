# Roman commissioning discovery search — work log

Campaign opened 2026-12-13 (America/New_York). Base repository revision: `9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`.

## Durable work contract

Work on `research/roman-commissioning-2026-12-13` and preserve progress in the associated pull request. Commit the protocol before measurements, then commit archive receipts, code, compact measured evidence and review decisions incrementally. Keep bulk downloads in ignored `runs/`; preserve stable archive identifiers, queries and SHA-256 hashes in this campaign. Do not rely on chat history as the research record.

## Question

Which sources in newly public Roman commissioning observations have repeatable variability, motion or unusual photometry that warrants independent follow-up? A screening flag is a lead, not a confirmed discovery. Previously reported objects, artifacts, insufficient coverage and failed queries remain visible in the search ledger.

## Checkpoint 1 — repository and release review

- Read the repository's `AGENTS.md`, `CONTRIBUTING.md`, `docs/SCIENCE.md`, `docs/FIRST_INVESTIGATION.md` and `docs/DISCOVERY.md`.
- The main-branch tree contains no existing Roman campaign; no Roman-named branch was returned in the first 100 branch records.
- STScI's [2026-12-08 release notice](https://archive.stsci.edu/blog/2026/12-Dec/roman-release.html) identifies public commissioning observations and requires Astroquery 0.4.12 or newer for the mission-specific API.
- The [curated commissioning collection](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets) includes repeated COSMOS imaging (program 1049), LMC time series (1018), and an ecliptic moving-object sequence within program 1083. Dataset-specific visit lists must constrain selection when programs contain unrelated observations.
- Current task: verify live archive access and product schemas, freeze a bounded selection, execute the screening and preserve candidate and rejection evidence.

## Checkpoint 2 — preserved acquisition work

The three original PR commits culminated in `10bbc4da3ace638365c4838044c1fdac38064cee`. They preserved source and novelty review, COSMOS inventories/plans and screening code, an LMC selection and acquisition receipts, and field-reference query metadata. The original opening description above is historical; it did not reflect this later acquisition work.

The COSMOS summary records 1,774 datasets and 910 skycell catalogs advertised at 443,158,665 bytes. The LMC summary records 20 selected, 20 retrieved, zero failures and 938,986,239 bytes. These are recorded prior acquisition facts, not observational measurements independently reproduced during recovery. The LMC curated visit-list mismatch and flag amendment remain in `lmc/SELECTION.md`.

## Checkpoint 3 — bounded recovery, 2026-12-14

Recovered the PR from small documents, source files, summaries/configuration and file listings. No large inventory, raw archive response, source catalog or original observation was opened, and no replacement observational data was downloaded. The original cached catalogs are unavailable in this workspace.

Added [the consolidated checkpoint](CHECKPOINT.md), a compact [machine-readable status](checkpoint.json), and `verify_checkpoint.py`, which reads only seven capped metadata files. The status preserves unknown scientific counts as `null`. It records the missing Gaia field-reference CSV and response, the absent COSMOS screening outputs, and the absent LMC screening implementation.

Fixed acquisition receipt preservation and restoration checks, empty COSMOS coverage handling, and candidate/field-query resume edge cases. All 23 focused offline synthetic tests passed, Python compilation passed, and the six pinned metadata hashes verified. Commands, scope and remaining work are in `CHECKPOINT.md`. Thresholds, frozen selections and existing observational evidence were not changed.

## Checkpoint 4 — executable frozen analysis, 2026-12-14

Implemented the missing LMC numerical screen and documented its algorithm choices in [lmc/METHOD.md](lmc/METHOD.md) before opening observational photometry. Added independent held-out, aperture, sign-flip and zero-jump tests with full source accounting. Hardened COSMOS projection to process one narrow product/visit at a time and preserve inconclusive calibration outcomes.

All 51 focused synthetic tests passed before execution. New bounded runners enforce the existing product selections, original receipt checks and per-track 1,000,000,000-byte transfer budgets. A branch-local GitHub workflow runs software checks first, executes both selections outside chat, retains full derived ledgers as artifacts and commits only capped compact packets under `execution/<run>-<attempt>/`. Raw catalogs stay out of chat and published artifacts. No threshold or selection was changed.

## Checkpoint 5 — execution and schema diagnostics

Workflow `49296563914` restored all LMC inputs (938,986,239 bytes, matching the original receipt checksums) and acquired all COSMOS inputs (443,158,665 bytes). Both stopped before source-screening results: LMC rejected serialized `None` coordinate units; COSMOS encountered missing `image_flags2` columns. Compact failure packets are saved under `execution/49296563914-1/`. These were not zero-candidate searches.

Workflow `49298423389` diagnosed the LMC schema from 62,461 footer/trailer bytes, without column data. Its record is `diagnostics/lmc-schema-49298423389.json`. The reader now handles the measured unit representation. COSMOS records unavailable quality flags as unknown and excludes affected rows while retaining product/source accounting. Regression tests cover both observed failures; a corrected execution follows.

## Checkpoint 6 — measured LMC result and bounded counterpart review

Workflow `49299739145` completed LMC screening at code revision
`42acafdd16493fc628fa853faa3373274d18c684`. All 20 original input checksums
verified. Of 97,092 reference sources, 25,945 were photometrically eligible,
25,943 were assessed, and 24 produced provisional variability leads. Two
eligible sources lack local calibration, so the whole-scope candidate count
remains null. The stricter zero-jump check repeats 13 primary leads; 3 fail to
repeat and 8 are inconclusive. All 16 conditional controls produced zero
triggers; these do not calibrate a false-alarm probability.

The workflow committed the compact LMC result under
`execution/49299739145-1/lmc/`. Its full source, measurement and calibration
ledgers are in the named derived-evidence artifact. No bulk dataset was opened
in chat. COSMOS timed out during acquisition after reporting at least 800 of
910 products; that track did not reach projection or screening. Its explicit
failure is preserved. A COSMOS-only retry increases bounded transfer concurrency
and the runner time allowance while retaining the frozen selection and 1 GB
transfer budget.

Source-specific VSX and Gaia variability queries are preserved in
`followup/49302377658-1/`, `followup/49305684335-1/`, and
`followup/49308684155-1/`. The first pass had backend failures; the primary CDS
attempt returned HTTP 404; the final one-worker CfA retry queried only the nine
incomplete sources. [The composed review](LMC_REVIEW.csv) combines successful
per-catalog results without overwriting success with a later failure. It
establishes 70 of 72 required lookups, 22 fully queried sources, 21 complete
empty searches, one possible known-variable counterpart and two incomplete
sources. No association is automatically accepted; novelty is not established.
Exact source hashes and attempt history are in [review_summary.json](review_summary.json).

The historical `checkpoint.json` and its verifier continue to describe the
initial metadata recovery; they are not the current scientific status.

## Checkpoint 7 — empty COSMOS catalog diagnosis

COSMOS-only workflow `49310384590` retrieved all 910 selected catalogs within
the 443,158,665-byte advertised total, then stopped because one skycell omitted
the required aperture columns. A metadata-only diagnostic in workflow
`49313008098` read 35,974 footer/trailer bytes, no column data, and proved that
this product has zero rows. The diagnostic is committed under `diagnostics/`.

The minimal correction permits missing aperture columns only in footer-proven
empty catalogs, preserves explicit empty-product provenance and visit coverage,
and still rejects nonempty products without required measurements. The frozen
photometric rules and byte budget remain unchanged. [RESULTS.md](RESULTS.md) is
now the report entry point; its COSMOS section remains explicit about pending
measurement until the corrected numerical job completes.

All 83 campaign tests passed after the empty-catalog correction, including the
existing projection tests with truthful synthetic footer and table row counts.

## Checkpoint 8 — historical provenance scope

Repository checks found five source digests being incorrectly compared against
the current checkout, although they describe earlier execution revisions. Each
of those five historical source blobs was fetched by its exact recorded commit
and verified against its unchanged SHA-256. The two LMC execution records and
three query records now qualify all 21 source references with immutable commit
URLs. Original hashes, run revisions, input receipts and every other provenance
field are unchanged. The unmodified resolver/JSON collector retains all 21
digest assertions; no verifier rule was disabled or weakened.

## Checkpoint 9 — both frozen numerical tracks completed

COSMOS workflow `49313934431` completed successfully at code revision
`0714dd0e42add34a24bc1ff4a8391a4a35affad6`. It retrieved all 910 catalogs,
read 443,158,665 response bytes, and reserved 444,645,099 bytes conservatively,
within the original 1 GB transfer budget. Both filters were assessed: F062 has
190 eligible sources and one provisional pass; F158 has 247 eligible sources and
zero passes. Source counts are per-filter assessments, not a combined unique
sky census. Association yields one candidate group and zero two-filter groups.
Same-epoch controls show 6/380 and 4/494 large-change pairs; these do not calibrate
a false-discovery rate.

The retained source `RMC-COS-00001` fades by 0.222604 ± 0.044312 mag in F062,
with ranking score 5.023568. Its score is near the frozen threshold and lacks
cross-filter confirmation. Full measured coverage and limitations are in
[RESULTS.md](RESULTS.md); the complete candidate table is one row.

## Checkpoint 10 — final limited-catalog review and closeout

Workflow `49325512568` queried only the two unresolved LMC sources and the one
COSMOS lead, sequentially with one worker and the existing three-table scope.
All nine requests succeeded, reading 20,736 response bytes. The final LMC review
now has 24/24 complete sources and 72/72 successful lookups, with 23 empty results
and one possible Cepheid counterpart. COSMOS has three successful empty lookups.
Across the 25 retained leads, all 75 required lookups are complete; no association
is automatically accepted and novelty remains unestablished.

The regenerated LMC review preserves every original ID, coordinate, photometric
measurement, ranking, selected pair and sensitivity tier. It retains all prior
attempts and their failures. Source digests in the new records are qualified by
their immutable execution commits. COSMOS provenance distinguishes full-evidence
member hashes from the compact CSV line endings and summary publication fields;
both original candidate/summary hashes were reproduced exactly, and exact
compact-file hashes were added without changing any measurement or verifier.

The final [current-status index](current_status.json) is 4,109 bytes and pins
seven small result/review files. Start there or in the report without opening
inventories, ledgers or bulk catalogs. All 83 focused campaign tests pass;
both numerical jobs and the final counterpart job succeeded. Image validation,
independent observations, OGLE/TNS/literature review, period searches and moving
objects remain outside the completed claim scope.
