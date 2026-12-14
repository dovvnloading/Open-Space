# New-candidate search in TESS Sectors 108 and 109

This is a separate fixed sample selected after the 32-star Sector 1/2 continuation produced no clean transit candidate. The user specified a previously uncatalogued candidate as the goal. This campaign uses recent public observations, rather than retuning the initial page.

Before examining any of these new light curves, select the first 128 targets in the joint Sector 108/109 two-minute SPOC inventory, sorted by SHA-256 of `open-space-tess-v1:TIC` and excluding control TIC 100100827. Freeze inventory bytes and product identifiers. Search Sector 108, and assess Sector 109 at the fixed discovery ephemeris. Include the separately named WASP-18 b Sectors 2/3 control without counting it in this exploration sample.

Use unmodified `open_space.tess` at source revision `9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`, algorithm `spoc-two-sector-bls-v1`, with the original 0.75–8 day period range, 1/2/4-hour durations, quality selection, detrending, event requirements and numerical vetoes. Run inverted-flux controls and the nine standard synthetic injections on the first exploratory target. Record all targets, acquisition failures, source checksums, and software versions.

The planned follow-up of threshold crossings includes current NASA confirmed-planet/TOI matching, frozen eclipsing-binary catalog matching, fixed-ephemeris box versus low-order Fourier prediction, an independent discovery-only 0.05–8 day sinusoid search, SAP consistency, and inspection of individual events. These follow-ups are exploratory and do not redefine the initial detector's dispositions. A Fourier model preference alone is not a universal transit veto. Alternative reductions share exposures and are not independent observations.

Retain a previously uncatalogued planet candidate only if the transit interpretation remains plausible after checking available source localization, nearby contamination, later or earlier observations, aliases, and catalog/literature history. Record missing checks explicitly. Incomplete localization, catalog misses, or nominally high signal-to-error ratios do not establish novelty or planetary nature. No new confirmed planet can be inferred from this automated screen alone.

The budget is 128 exploratory stars plus the separate control and nine injections. No population completeness or occurrence-rate claim is planned. A negative result is limited to this detector, these products, and these targets.
