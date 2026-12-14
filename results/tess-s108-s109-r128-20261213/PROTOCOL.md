# Discovery-first continuation in TESS Sectors 108/109

## Prespecified sample and purpose

After the first 128 recent-sector targets produced only known transits, broad variability, a known eclipsing binary, and the previously published/community-catalogued candidate TIC 415090780, select the next 256 ranked stars. Freeze Sector 108/109 inventory bytes from the preceding campaign, the same `open-space-tess-v1` seed, and zero-based ranks 128–383 inclusive before inspecting new photometry. Include WASP-18 b Sectors 2/3 separately as a cached control. The purpose remains a previously unreported planet candidate.

## Economical acquisition, unchanged detector

For every exploratory target, acquire the discovery-sector product and run the same quality filtering, detrending, BLS grid, and local event-depth calculation as source revision `9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`. If discovery depth/error is below 7 or fewer than three events are supported at depth/error >=2, the existing two-sector rule cannot pass. Record `below_discovery_threshold` and do not acquire validation solely for that target. Missing validation data in such cases are an intentional acquisition bound, not a measured nondetection in that sector.

For every discovery-eligible target, acquire the second product and run unmodified `open_space.tess.run_target`, including all original vetoes and the inverted-flux control. Do not discard a discovery-eligible source using a catalog or shape score before its fixed-ephemeris validation. Record insufficient coverage, acquisition failures, and analysis failures explicitly. The previous complete 128-target page is used to verify that the necessary-condition gate would retain all of its full two-sector triggers; it is not used to tune a threshold.

## Follow-up and limits

Inspect all two-sector triggers. Cross-check NASA confirmed planets and TOIs, the frozen TESS eclipsing-binary list, ExoFOP community TOIs, exact identifiers and aliases in the literature. Compare fixed discovery-trained box and low-order periodic models in validation data; inspect SAP, individual events, aliases, detrending sensitivity, contamination, and pixels where required. A catalog miss cannot establish novelty, and a flexible Fourier fit alone cannot reject a transit.

The budget is 256 exploration targets, one cached known control, and targeted follow-up. Preserve checkpoints, all source hashes, all selected IDs, all dispositions, and the scientific limits of unfinished checks. The earlier two campaigns supply their separate positive and injection controls; do not extrapolate their 18 successful injections on two backgrounds to survey-wide completeness.

No full-survey null or occurrence-rate claim is intended. If no new candidate survives, report that outcome for this explicitly bounded sample without relabeling known candidates or variability as discoveries.
