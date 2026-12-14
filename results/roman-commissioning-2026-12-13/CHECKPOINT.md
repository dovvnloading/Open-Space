# Roman commissioning recovery checkpoint

**Historical recovery snapshot — superseded for current status.** Start with
[the 4 KiB current status](current_status.json), [the measured results](RESULTS.md),
[the complete 24-row LMC review](LMC_REVIEW.csv),
and [the current work log](WORK_LOG.md). LMC implementation and screening have
since been completed, with measured coverage gaps stated in the results. The
metadata-only `checkpoint.json` and its verifier preserve the initial recovery
state; their pending statuses and blockers below are historical.

**Status at the initial recovery:** observational screening was unfinished and
eligible/candidate source counts were not established. The snapshot preserved
acquisition work and tested utilities without a completed discovery result.
The recovery on 2026-12-14 examined small documents, source code, configuration,
acquisition summaries and file listings. It did not open the large inventories,
raw responses, source catalogs or original observations, or download replacements.

Start here and in [checkpoint.json](checkpoint.json), rather than opening the
inventory or catalog files. Original evidence was audited at revision
`10bbc4da3ace638365c4838044c1fdac38064cee`.

## What survived

| Component | Preserved evidence | What it establishes |
| --- | --- | --- |
| Research design | [Protocol](PROTOCOL.md), [source review](SOURCE_REVIEW.md), [novelty plan](NOVELTY_REVIEW_PLAN.md) | Question, selection rules, caveats and proposed follow-up; not measurements. |
| COSMOS acquisition | [Summary](acquisition_summary.json), frozen plans and receipts | Recorded inventory of 1,774 datasets; 910 skycell catalogs advertised at 443,158,665 bytes. The summary does not establish completed downloads of all 910 catalogs. |
| COSMOS screen | [Configuration](cosmos_config.json), [code](cosmos_screen.py) | Projection and exploratory four-visit screening implementation. No projection manifest, candidate table, rejection ledger, control result or screening summary is committed. |
| LMC acquisition | [Selection rationale](lmc/SELECTION.md), frozen selection, receipts, [summary](lmc/acquisition_summary.json) | Prior run records 20 selected and 20 retrieved catalogs, zero failures, totaling 938,986,239 bytes. Original cached inputs were not available or revalidated in this recovery. |
| LMC screen | [Initial configuration](lmc/screen_config.initial.json), [amended configuration](lmc/screen_config.json) | A planned held-out-exposure and zero-jump sensitivity test. Its screening implementation and measured outputs are absent. |
| Field references | [Reference manifest](cosmos-catalog-reference/field_reference.json), three small CSVs and receipts | Contextual catalog queries, not source-specific novelty decisions. The preserved snapshot is incomplete; see below. |
| Candidate vetting | [Code](vet_catalogs.py) | Resumable counterpart-query utility. No measured candidate list or source-specific novelty outcomes are committed. |

The LMC selection is a bounded sample from live field metadata. Its official
curated visit-list request failed, and its archive field count differs from the
curated description. Preserve that limitation and the premeasurement flag
amendment in [SELECTION.md](lmc/SELECTION.md).

## Missing field evidence

The reference manifest records a successful 3,200-row Gaia source query, but
these referenced files are absent from the PR:

- `cosmos-catalog-reference/gaia_sources.csv`
- `cosmos-catalog-reference/receipts/a8419ea77024ba43c0dc9f3b8bf9d68b8f378964ce74e6cfa01b738c0ce16c57.response`

Their recorded hashes and metadata remain preserved. Do not treat the manifest's
success state as proof that these bytes were retained or checked here. Restore
the identical bytes with the recorded hashes, or run a separately identified new
query in a new output directory. The field footprint is not established as
complete, and Gaia positions have not been propagated to the Roman epoch.

## Recovery changes and verification

- Acquisition restores now enforce the original successful receipt's product
  identity and checksum. Corrupt pinned caches fail explicitly; rejected archive
  bytes do not replace original evidence. Retry details remain separate.
- COSMOS metadata requests can retry recorded failures while preserving the
  failed request evidence. An external cache directory is supported.
- Empty association catalogs and zero-eligible filters retain coverage and
  exclusion evidence. Unassessed candidate counts are `null`; a completed screen
  with no triggers reports zero. Partial filter coverage remains explicit.
- Header-only candidate CSVs produce a recorded no-op without catalog requests.
  Malformed rows fail clearly. Incomplete field evidence cannot silently replace
  the preserved reference history.
- The bounded checkpoint verifier checks only its manifest and the six named
  metadata files, each capped at 16 KiB. It verifies metadata consistency, not
  original catalog checksums or scientific results.

From the repository root:

```sh
python results/roman-commissioning-2026-12-13/verify_checkpoint.py
python -m unittest discover -s results/roman-commissioning-2026-12-13 -p 'test_*.py' -v
```

All 23 focused tests passed during recovery, along with Python compilation and
verification of the six pinned metadata hashes. The tests use tiny fabricated
inputs and mocked network services. COSMOS
tests need NumPy, pandas and SciPy; they do not need PyArrow or astronomical
datasets. PyArrow is needed for the separate observational projection stage.
These software tests do not validate a source or calibrate a false-alarm rate.
The repository-wide observational pilot was not rerun in this bounded recovery.

## Exact remaining work

1. Locate the original ignored cache outside this chat, then verify selected
   product names, lengths and hashes against the frozen receipts. This recovery
   supplies no authorization to enlarge the selection or download budget.
2. For COSMOS, produce the pinned column projections and manifest, run the frozen
   screen, and preserve the complete coverage, exclusion, candidate and control
   summaries. Keep bulk projections and source ledgers in the run cache; publish
   compact derived evidence and hashes. Do not infer zero candidates from missing
   outputs or zero eligible coverage.
3. Implement and test the LMC screen against the frozen configuration before
   evaluating observations: reciprocal registration, ensemble calibration,
   disjoint discovery/validation samples, aperture agreement, null diagnostics
   and the zero-jump sensitivity check. Do not replace it with the COSMOS screen;
   the observing units and test designs differ.
4. Restore or separately repeat the incomplete field-reference snapshot. Only
   after a measured candidate list exists, perform source-level counterpart and
   literature searches, image checks and independent follow-up. Preserve failures
   and rejected explanations alongside surviving leads.

The moving-object branch has not been executed. No period, new-source, motion or
confirmed-discovery claim follows from this checkpoint. See the frozen
[protocol](PROTOCOL.md) for the required falsification tests.
