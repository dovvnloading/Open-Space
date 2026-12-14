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

## Scientific status pending corrected execution

**Screening remains pending; the eligible-source and candidate counts are not established.** No completed source-screening outputs are committed in this PR. Software verification is separate from observational validation. The reviewable deliverable is an acquisition and software checkpoint with explicit missing evidence, not a completed discovery campaign. Update scientific counts only from saved, reproducible measurements.
