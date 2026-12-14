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

## Current scientific status

No candidate measurements have yet been made in this campaign. Counts and dispositions will be updated only from saved, reproducible archive analysis.
