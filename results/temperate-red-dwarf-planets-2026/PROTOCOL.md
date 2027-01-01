# Do faint red dwarfs near the Sun have temperate small planets that TESS recorded and nobody has reported?

Protocol, frozen 2027-01-01 before any star outside the development set was measured.

Bright TESS stars have been searched many times. One public search covers four million stars down to TESS magnitude 13.5. The smallest stars are fainter than that, and they are where a temperate planet is easiest to see: its year lasts only days to weeks and its transit is deep. **Question: which nearby red dwarfs show a repeating transit-like dip, at a period where the planet would get 0.2 to 2 times Earth's light, in the raw TESS images of sectors 1 to 111?**

A transit gives a size and an amount of light. It cannot show water, air or life. Every find here is a *candidate*.

## Stars

`build_catalog.py` reads the TESS Input Catalog copy on AWS (1.73 billion rows) and keeps parallax > 12.5 mas, absolute K magnitude 6.2 to 11.5 and T < 17. `build_stars.py` gives radius (Mann et al. 2015) and mass (Mann et al. 2019) from absolute K, and temperature and luminosity from a table of absolute K. `build_coverage.py` removes split or duplicate entries, parallaxes below 15 sigma and colours that do not fit a red dwarf, and counts the sectors on silicon from the image WCS. That leaves 73,248 stars.

**Sample: the 13,584 stars on which a planet of 1.5 Earth radii at Earth's insolation is predicted to reach signal-to-noise above 5** (`targets.csv.gz`). The choice uses brightness, size and number of sectors only.

**Development set:** 64 stars drawn with a fixed seed, plus LP 890-9 and LP 698-18 (`dev = 1`), and TRAPPIST-1, which has one sector and falls outside the sample. Settings were chosen on them. Anything found there is labelled development and is not a blind find.

## Measurement

- Raw full-frame image cubes `tess/public/mast/tess-sSSSS-C-C-cube.fits`, bucket `stpubdata`, every sector from 1 to 111 that contains the star. A 9 × 9 pixel cutout per sector, quality flag 0 only.
- `phot.py`: subtract the median image, then fit every frame with a point-source profile at the star's proper-motion-corrected position, a sloping background and two pointing-shift terms. Flux is scaled by the catalogue TESS magnitude, so a neighbour's light does not dilute a depth. A 3 × 3 pixel aperture is kept as a second measurement.
- `srch.py`: drop frames with high background, bad fits or large pointing shifts and the hours next to gaps; clip upward flares; average to 10 minutes; remove rotation with harmonics where it is strong; subtract a one-day running biweight.
- Box depths for durations of 0.5 to 2.8 hours are divided by their own scatter in each sector, so red noise lowers the significance. One event can contribute at most 5 sigma.

## Search

Periods from 1.2 days to the period where the star gives 0.2 of Earth's insolation (15 to 45 days), all sectors on one clock. The period step allows a drift of at most 0.35 durations at the ends of the baseline. The box length follows the star's density. **Statistic: the combined significance without the strongest event, rescaled by √(n/(n−1)), with at least three events.** After a signal at 7 or more, its transits are masked and the star is searched again, up to three times.

For every star the same search also runs on:

- **the light curve turned upside down**, which has no transits and measures false alarms;
- **one synthetic planet** added to the unfiltered flux, 0.8 to 2.5 Earth radii and 0.25 to 2.5 times Earth's light, random inclination and phase, which measures what could have been found.

## Selection (frozen)

Every peak with statistic ≥ 7.0 is vetted, real and upside-down alike, by the same program. A peak **passes** when:

1. depth and star give a radius ≤ 4 Earth radii;
2. the best box is no longer than 1.6 times the longest transit the star's density allows at that period;
3. the event-to-event reduced χ² is ≤ 2.0;
4. the 3 × 3 aperture shows the dip at the same times, at ≥ 0.5 and ≤ 1.7 times the depth, and with ≥ 3 sigma;
5. running windows of 0.6 and 1.6 days keep ≥ 75% of the statistic;
6. no dip at half phase above 3.5 sigma unless it is under 30% of the depth, and odd and even events agree within 3 sigma;
7. the first and the second half of the events each reach 2.5 sigma and agree within 3 sigma;
8. the period is not within 1% of 1/3, 1/2, 1, 2 or 3 times a rotation period measured in the same light curve with amplitude above the transit depth;
9. the in-transit background is not raised by more than 3 sigma, and no more than a third of the significance comes from events within a day of a data gap;
10. the source of the dimming, fitted in the difference image, is within 1 pixel (21″) of the star or within 3 sigma of it.

The ratio of upside-down to real peaks that pass is the **false-alarm estimate**. It is quoted for the whole sample and for the temperate range.

Each survivor then gets, by hand: every individual event; the pixels; neighbours in Gaia that could make the dip; other stars on the same detector at the same times; Gaia DR3 binarity; other telescopes' photometry where it can be reached; and a search for earlier reports (NASA Exoplanet Archive, ExoFOP TOI and community TOI, published and public candidate lists, arXiv, Skydex). A reviewer that has not seen the conclusion then tries to break it, mixed with rejected signals. Its verdicts are filed in this folder.

**A survivor is called a planet candidate only if it passes all of this.** Nothing is called confirmed or validated here. If nothing survives, that is the result.
