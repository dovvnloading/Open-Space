# Minimal counterpart and novelty review

Status: **plan only; no catalog queries or candidate novelty decisions are established by this file**. Apply after source coordinates and the analysis selection have been frozen. See [SOURCE_REVIEW.md](SOURCE_REVIEW.md) for Roman data limitations and [PROTOCOL.md](PROTOCOL.md) for the campaign evidence rules.

## Keep three questions separate

1. **Is this the same astronomical source?** Match coordinates with epoch, astrometric uncertainty, morphology and crowding in view. Retain competing associations.
2. **Is the measured behavior already known?** Search the matched source's variability/transient records, periods, aliases and references. An existing galaxy or star catalog entry alone does not answer this question.
3. **Is the current signal astrophysical?** Catalog work does not replace disjoint-exposure repetition, pixel inspection, blend checks and tests of calibration/PSF changes.

## First-pass catalog set

| Field | Required first pass | What the result can establish |
| --- | --- | --- |
| LMC | [OGLE Collection of Variable Stars](https://ogledb.astrouw.edu.pl/~ogle/OCVS/), including relevant class lists and earlier OGLE collections where available | Published variability, classification, periods and light curves. Check actual spatial coverage and available source classes; do not treat an omitted class as a negative result. |
| LMC and COSMOS | [AAVSO VSX](https://aavso.org/search-and-download-data/) and Gaia variability tables | Known variable-source candidates and aliases. Compare both position and measured behavior; preserve period aliases explicitly. |
| COSMOS | [IRSA COSMOS archive](https://irsa.ipac.caltech.edu/data/COSMOS/overview.html), including COSMOS2020 Classic/Farmer | Existing sources, plausible hosts, blending and prior multi-band photometry. Host identification does not by itself veto a new transient. |
| COSMOS transient-like leads | [Transient Name Server](https://www.wis-tns.org/content/tns-getting-started) | Existing transient names and prior public reports. Record query failure or unavailable credentials separately from a successful empty search. |
| Strongest leads in either field | Coordinate and alias searches in SIMBAD/NED as appropriate and source literature | Published identities and behavior that the first-pass catalogs may not include. Preserve references and the exact queries. |

The COSMOS collaboration also provides the [COSMOS-Web/COSMOS2025 catalog](https://cosmos.astro.caltech.edu/page/cosmosweb-dr), with documentation at [the release site](https://cosmos2025.iap.fr/catalog.html). That site reports an in-place update to v1.1 on May 4, 2026. Pin the retrieved version and hash. Its catalog download page currently has a contact form/captcha; no interaction with or bypass of that gate was performed in this review. The IRSA archive provides a practical initial public route. COSMOS-Web covers a subset of the wider COSMOS field, so a non-match outside its footprint has no novelty implication.

## Reuse repository code carefully

`open_space.variable_catalog.search()` already queries VizieR VSX (`B/vsx/vsx`), Gaia DR3 variability summary (`I/358/varisum`) and Gaia classifications (`I/358/vclassre`), retaining response receipts and distinguishing errors from empty results. Its command-line entry point expects TESS evidence, so call the Python function for Roman rows rather than forcing Roman data into that schema.

```python
from open_space.variable_catalog import search

receipt = search(
    ra_deg=candidate["ra_deg"],
    dec_deg=candidate["dec_deg"],
    cache_dir=cache_dir,
    radius_arcsec=2.0,
    period_days=candidate.get("period_days"),
)
```

The 2-arcsecond radius here is a **proposed counterpart-retrieval envelope**, not a calibrated identification threshold. Freeze the final radius after measuring the Roman-to-reference astrometric residuals. Preserve all nearby matches; do not automatically label the nearest as the counterpart. Use a separate wider context query when inspecting neighboring contaminants. The helper's default 20-arcsecond radius and CLI default 42-arcsecond radius were intended for other data and must not become Roman identification tolerances.

The helper does not query OGLE directly, propagate Gaia proper motions, establish catalog coverage, or perform a complete novelty review. `requires_tic_id` entries describe TESS-only catalogs that were not searched; they do not represent negative matches. Do not assign a TIC ID from a loose coordinate match simply to populate them.

## Matching and receipts

- Keep Roman positions and their observing epoch. For foreground stars with known proper motions, propagate reference positions to the Roman epoch and preserve the original reference coordinates and motion values. Missing proper motion remains an explicit limitation.
- Establish a common astrometric frame using unambiguous local sources. Define match tolerance from measured registration errors and catalog/source uncertainty; inspect close blends rather than expanding the radius until something matches.
- Record every proposed counterpart with separation, positional convention/epoch, catalog ID, class, period, catalog reference, and whether another plausible source lies nearby. For a periodic lead, report measured-to-published period ratios and explicit half/double-period alternatives; avoid an identification based only on a short-baseline fitted period.
- Save query text/parameters, service URL, retrieval time, catalog version, raw response checksum/path, returned-row count, truncation indicator and coverage assessment. Prefer a complete cached field query over repeated overlapping cones when scaling to many candidates.
- For a crowded-field estimate of accidental proximity, repeat the positional matching on predeclared offset positions within comparable usable coverage. This is a diagnostic of association contamination, not an astrophysical false-discovery rate.

## Dispositions

Use separate fields for signal quality and novelty review. Suggested novelty values are `pending`, `query_failed`, `catalog_coverage_unknown`, `ambiguous_counterparts`, `known_source_behavior_unchecked`, `known_variable_or_transient`, and `no_match_in_completed_queries`. The final value does **not** mean a new discovery.

For COSMOS, two observing epochs can establish a measured photometric change after instrumental checks but generally cannot determine a unique transient class or period. For LMC, a source matched to a known variable can remain scientifically useful without entering the count of potentially new variables. A candidate whose catalog checks are incomplete stays in the screening ledger with those checks pending.

## Execution status

Completed: inspected the repository's variable-catalog helper and verified the official OGLE, AAVSO, COSMOS and TNS resource documentation.

Pending: freeze source coordinates; choose uncertainty-based retrieval/match tolerances; obtain catalog responses and coverage evidence; propagate motions; inspect counterparts; compare variability; review aliases/literature; record individual candidate dispositions. No external catalog registration, upload, submission or message was performed.
