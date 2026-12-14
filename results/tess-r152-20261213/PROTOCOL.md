# TESS Sector 1/2 continuation: ranks 152–183

## Question and selection

Does the next fixed page of 32 stars in Open-Space's published search sequence contain a previously unreported, transit-like signal that survives prediction in a second observing sector?

This protocol is recorded before inspecting the new light curves. Use unmodified `open_space.tess` at revision `9738e0ee98e5619601d3c6c0c07b9c385a9acc2d`, algorithm `spoc-two-sector-bls-v1`. The population is the intersection of the Sector 1 and Sector 2 two-minute SPOC inventories, excluding the named control. Sort ascending by SHA-256 of `open-space-tess-v1:TIC`, and select zero-based ranks 152 through 183 inclusive. A fresh comparison verified that the inventory hashes and ranks 0–151 match the released plans, and that the new page has no overlap.

The observing unit is one TIC aperture in one sector. Two reductions or analyses of the same cadences are not independent observations.

## Fixed initial measurement

Use the unchanged rules in `docs/TESS_PROTOCOL.md`: QUALITY = 0, finite flux and TDB time, positive finite flux errors; ten-minute bins; segment-local median detrending; discovery-sector BLS periods 0.75–8 days and durations 1, 2, or 4 hours. Freeze the strongest Sector 1 period, epoch, and duration before assessing Sector 2.

A raw two-sector selection requires discovery depth/error >= 7, validation depth/error >= 5, and at least three individually supported events in both sectors. Preserve secondary-eclipse, odd/even, deep-event, and sector-depth flags. Keep the inverted-flux result separately, including cases where that diagnostic also passes.

## Controls and falsification

- Run TIC 100100827 (WASP-18 b), Sectors 2/3, as a separate positive control through the same blind search. Its reference period is 0.9414522 days. It is excluded from the exploration count.
- Run the repository's nine synthetic two-hour transit injections on the first exploration target, at periods 1.7, 3.1, and 5.3 days and depths 0.1%, 0.5%, and 1%. Keep these simulated signals out of the observational candidate register. They do not establish population completeness.
- For threshold-crossing sources, compare discovery-trained box and Fourier shapes on the fixed later sector, and query the frozen TESS eclipsing-binary catalog and current NASA confirmed-planet/TOI tables.
- Before treating any survivor as a planet candidate, inspect raw SAP versus corrected PDCSAP, individual events, reasonable detrending alternatives, nearby stars, difference-image localization, additional epochs, aliases, and prior literature. Record uncompleted tests as pending. A missing catalog entry or failed lookup is not evidence of novelty.

Failure to repeat the predicted dip, binary-like structure, stronger periodic stellar variability, or an off-target flux deficit can overturn a planet interpretation. A confirmed planetary discovery requires evidence beyond this initial screen.

## Output and bounds

Retain all 32 exploration targets, all input product identifiers and SHA-256 hashes, the known control, negative and inconclusive results, and software versions. The initial budget is one 32-target page plus the control and nine injection trials. This is a standalone transit screen; it does not run or advance the full discovery coordinator's cursor.

Any follow-up selected after the screen must be labeled exploratory and must not silently change this page's selection rules. A null result means only that this bounded detector found no qualifying new planet candidate. It cannot establish that these stars have no planets, or constrain an all-sky planet occurrence rate.
