# Roman commissioning exploratory search protocol

## Scope and inputs

Use actual public Nancy Grace Roman Space Telescope WFI commissioning observations released through MAST in December 2026. Exclude simulations, defocused first images and unrelated visits. Prefer the official curated collection and post-focus observations. Enumerate observations and products with the Roman-specific MAST interface; preserve the request, complete response, retrieval time, product identities and input digests. Distinguish exposures, visits, skycells and catalog rows when counting coverage. Reprocessing the same exposure does not provide independent evidence.

Initial discovery tracks, contingent on actual product availability:

1. Repeat COSMOS field imaging, program 1049, for photometric changes between epochs.
2. LMC high-cadence observations, program 1018, for repeatable variability and short events.
3. Ecliptic sequence, program 1083 and only the three curated moving-object visits, for consistent motion.

The exact usable track, products, masks, units and numerical cuts must be frozen in a machine-readable configuration before inspecting candidate rankings. Selection changes are documented as exploratory amendments; a tuned threshold is not a calibrated false-alarm rate.

## Required evidence and falsification

- Work from measured photometry or pixels and preserve quality flags, finite-value checks, local coverage and blending diagnostics.
- Require disjoint exposures for repeatability. Test shifts in background, calibration, focus, detector location, mask handling and common-mode behavior that can mimic variability or motion.
- Use null/control populations with the same measurement procedure. Report their eligibility and trigger counts. Do not translate formal per-source scores into survey-wide significance without calibration.
- Keep missing or failed catalog queries separate from successful queries returning no match. A catalog miss does not establish novelty. Search prior catalog and literature records for the strongest leads, preserving receipts.
- Log every screened entity or a reproducible full selection ledger with the eligibility denominator. Assign stable campaign identifiers; keep known/rejected/inconclusive cases and reasons. Multiple detections of one source do not count as multiple candidates.
- For each retained lead, include sky coordinates, source/product IDs, observing epochs, measured quantity and uncertainty, supporting observations, ranking rule, quality issues, novelty-review state, competing explanation and a concrete next test.

## Evidence boundaries

Commissioning data have evolving calibrations, focus, guiding and detector response. Catalog-only anomalies receive a provisional screening disposition until image-level checks and independent follow-up support stronger claims. Candidate volume is an outcome of the data and stated cuts, never a quota. No synthetic or invented object is entered into the observational ledger.

## Persistence and reproduction

Commit compact evidence at each completed stage and update `WORK_LOG.md`. Preserve an offline replay of the screening against hash-checked frozen inputs where feasible. Keep bulk archive files outside Git and preserve stable retrieval instructions. Review code and arithmetic independently before the final PR report.
