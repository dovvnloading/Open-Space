# Do faint red dwarfs beyond 100 parsecs in the northern sky have transiting planets nobody has reported?

Protocol, frozen 2027-01-01 before the sample was searched.

Red dwarfs are small, so a giant planet blocks 2 to 10% of their light, and even a faint one shows it. Surveys have stopped short of the faint ones. The T16 Planet Hunt (arXiv:2604.18579) covered every star down to TESS magnitude 16, but only in the southern year. The GEMS survey (arXiv:2509.08773) searched red dwarfs out to 100 parsecs and left the rest for later. The Ogiebo survey (December 2026) searched the north to magnitude 15.4 and lists no planet of a red dwarf. NASA's own list has about 50 planet candidates in our sample. Almost all are brighter than magnitude 15.1, while two thirds of these stars are fainter. **Question: which of these stars show a repeating planet-sized dip that is still there in newer TESS images and in a second telescope?**

**Expected yield, estimated before the run:** 0.065% of red dwarfs have a giant planet within 5 days (GEMS), about 7% of those are lined up to cross, and about 420,000 stars have data. That gives about 20 hot giants, fewer than half of them already known, plus giants on longer orbits and some Neptunes. A giant in the livable zone could appear. An Earth could not.

## Stars

`build_catalog.py` reads Gaia DR3 (AWS copy): parallax above 10 sigma, TESS magnitude below 16, absolute G between 8.2 and 14, colour above 1.4, ecliptic latitude above 4 degrees. We keep RUWE below 1.4, distance over 100 parsecs, galactic latitude over 8 degrees from the plane, and at least one sector from 14 to 55 on silicon. **Sample: 728,147 stars** (`targets.parquet`). The public copy of the light curves is incomplete, so about 60% of them have data.

Radius, mass and luminosity come from absolute G with a main-sequence table. Finalists get them from 2MASS K (Mann et al. 2015, 2019).

**Development stars:** the 70 stars with a NASA candidate (`known_toi.csv`) and the first 1,000 stars of shard 7 of 500. Settings were chosen on them. One of those, Gaia DR3 1713673882177661056, was seen to have a strong 28.9-day signal before this protocol was frozen. It is labelled if it survives.

## Search (sectors 14 to 55 only)

- TESS-Gaia light curves (TGLC, `mast/hlsp/tglc`), the neighbour-subtracted aperture flux, divided by the flux the catalogue magnitude predicts. `tg.py` drops flagged frames, the hours next to gaps and high background, averages to 30 minutes, removes fast rotation with two harmonics and subtracts a one-day running biweight.
- `badtimes.py` lists the half-hours when many stars of one detector dip together. They are removed (6% of the data).
- `wide.py`: box lengths of 1 to 4 hours, periods of 0.7 to 40 days, all sectors on one clock. **Statistic: the significance without the strongest event, rescaled by sqrt(n/(n-1)), at least three events.** One event counts at most 8 sigma. A star with a signal above 7 is masked and searched once more.
- Every second star is also searched **upside down**, which measures false alarms. Every eighth star gets **one planted planet** of 3 to 14 Earth radii and 0.8 to 38 days.

## First selection (frozen)

Real and upside-down peaks alike pass when:

1. statistic at least 7.5, or 9 with fewer than six events;
2. radius at most 22 Earth radii for the star's table radius;
3. event-to-event reduced chi-square at most 4;
4. odd and even events agree within 4 sigma, both halves of the events reach 3 sigma and agree within 5 sigma;
5. no dip at any other phase above 6 sigma or 0.3 of the statistic, whichever is larger, and the scatter of the other phases is below 2;
6. the period is not within 1.5% of 1/2, 1, 2 or 3 times a rotation period found in the same data, unless the statistic is 15 or more;
7. the signal is not at the same period and time as a stronger one on a star within 3 arcminutes.

## Second selection: separate photometry and held-out data (frozen)

Everything that passes is measured again from the raw image cubes with this repository's own code (`phot.py`, used in `temperate-red-dwarf-planets-2026`), in every sector from 14 to 111.

- **Held-out test.** The orbit is refined on sectors up to 55 only. Sectors 56 and later are then opened. The dip must be there, inside the window the orbit's error allows, at 4 sigma or more, above all of 100 other phases treated the same way, and with a depth within a factor of 1.6. A star without sectors after 55 is reported as *not tested* and cannot be rated above lead.
- **All sectors together:** the same chi-square, odd-even and other-phase rules, and the source of the missing light within 1 pixel (21 arcseconds) of the star or within 3 sigma of it.

Upside-down peaks go through the same steps. Their number is the false-alarm estimate.

## Third selection: is it a planet, and of this star?

By hand and by script, each outcome recorded for each star:

1. **Second telescope.** Zwicky Transient Facility DR23 (1 arcsecond pixels) folded on the TESS orbit. Where a dip of the TESS depth would give 4 sigma or more, it must be there at 3 sigma or more, on this star, in agreement in depth, and not on a neighbour. Green and red depths must agree within 3 sigma.
2. **Not a star.** A companion of equal radius that is a small star would glow: no second dip deeper than a planet allows, no brightness wave at the orbital period of the size a companion above 80 Jupiter masses would raise where that is measurable, no velocity scatter in Gaia DR3 that demands one.
3. **Size:** a transit fit with the star's density as prior gives a radius below 1.5 Jupiter radii (1.25 for a solid rating).
4. **Earlier reports:** NASA candidate list, community candidates, public candidate lists and repositories, Gaia DR4 candidate papers, arXiv and web search by star name.
5. **Blind review** by a reviewer who does not know our conclusions, with decoys mixed in.

**Ratings.** *Strong candidate*: passes all, including the held-out test and the second telescope. *Candidate*: passes all that could be tested, with the held-out test passed. *Lead*: anything less. A radius cannot separate a giant planet from a brown dwarf, and nothing here measures a mass. No survivor will be called a confirmed planet.

## Changes made before any search output was read

The second-selection code was tested on the development stars with a NASA candidate while the search ran (2027-01-02 00:10 UTC, scan output not yet written). Three rules of the second selection were adjusted there, because real planets failed them at high signal-to-noise:

- the held-out depth must agree within a factor of 1.6; the extra 3 sigma condition is dropped, since box depths of short transits move by 20 to 40% with timing;
- chi-square and odd-even use the same 8 sigma cap per event as the search; other phases are counted from two box lengths away from the dip, not 1.3;
- the scatter of other phases may exceed 2 when it is below a tenth of the statistic.

With these, 22 of the 24 NASA-listed signals in that set that have held-out data pass the held-out test.
