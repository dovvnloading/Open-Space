# Prespecified continuation: TESS Sector 108/109 ranks 384–639

## Question and frozen sample

Continue the search for a previously unreported transiting-planet candidate using the next 256 targets in the existing Sector 108/109 sequence. Freeze zero-based ranks **384–639**, seed `open-space-tess-v1`, and the exact inventory bytes cached for the first Sector 108/109 page before acquiring or inspecting these targets' photometry. The next unexamined rank after this page is **640**. Include the cached WASP-18 b target, TIC 100100827 in Sectors 2/3, separately as a positive control. Record exact-TIC overlaps with all 416 exploration targets in the preceding three pages; preserve selected ranks even if an overlap exists.

The source detector and archive implementation are pinned to revision `9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`, with their measured hashes in the freeze receipt. The numerical detector, sample ordering, and thresholds are unchanged. This protocol is written before new flux inspection. The run and result directory suffix denotes the user's December 13, 2026 session in America/New_York; the receipt also records UTC time.

## Discovery-first acquisition and fixed validation

For every exploration target, acquire and checksum the Sector 108 SPOC light curve, apply the existing quality/finite-value cuts, ten-minute binning, local median detrending, and the existing 0.75–8-day BLS search with 1/2/4-hour boxes. The existing necessary discovery condition requires sufficient coverage, local depth/error at least 7, and at least three individually supported events at depth/error at least 2. If it fails, preserve the discovery result and explicitly leave Sector 109 unacquired. Unacquired validation products are not measured nondetections.

Every discovery-eligible target receives the unmodified full two-sector analysis at its discovery-defined ephemeris, including original vetoes and inverted-flux control. The cached named control always receives its full pair. Do not reject discovery-eligible targets using catalog membership, morphology or a new threshold before validation. Use the already audited discovery-first orchestration script from the preceding page without editing it. Preserve all acquisition or measurement errors and retries, and record sufficient-coverage counts and the number of actual sector pairs.

## Trigger review and bounded interpretation

Review every two-sector threshold crossing, including numerical vetoes. Query NASA confirmed-planet/TOI tables and the pinned TESS-EB catalog. For unmatched or ambiguous signals, expand exact TIC identifiers to aliases and inspect primary literature and community candidates as resources permit. Record failed or incomplete queries. A catalog miss is not evidence of novelty; an EB catalog entry is not, by itself, a physical reclassification of a confirmed planet.

Use the existing follow-up implementation with explicit paths to compare discovery-trained box and periodic predictions in Sector 109, SAP/PDCSAP consistency, individual events, secondary/odd-even behavior and plausible aliases. Evaluate the full phase profile of unresolved signals. Fourier preference or inverted-flux recovery alone cannot reject a transit. SAP and PDCSAP share exposures, and post-selection model diagnostics are not calibrated false-alarm probabilities. New source localization, alternative detrending, or independent observations must be clearly separated from completed checks.

The budget is exactly 256 exploration targets, the reused positive control, and targeted review of this page's triggers. No new synthetic injections or broad population-completeness claim is prespecified. Earlier injection successes remain separate experiments on two backgrounds. Preserve the sample, provenance, every disposition, and unresolved physical interpretations. Report any retained signal as a candidate requiring follow-up, not a confirmed planet. Do not open another target page without a separate continuation decision.
