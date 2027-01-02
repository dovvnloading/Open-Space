# TIC 32032816: a likely planet, not yet confirmed

**Verdict: likely planet.** We tried to explain the dips away with a hidden star, a neighbour, noise and instrument effects. None worked. A planet remains the best explanation by a wide margin, but the last tests need telescopes, not archives. *Candidate.*

It is hot and is not a livable world.

## What it would be like

| | |
| --- | --- |
| Width | 1.56 ± 0.10 Earths |
| Year | 8.14028 days |
| Light received | 3.0 ± 0.3 times Earth's (Venus gets 1.9) |
| Temperature with no air | about 60 °C if it reflects like Earth, 94 °C if black; up to about 195 °C on the day side of bare rock |
| Mass | not measured. About 5 Earths if rocky, about 3 if rich in water |
| Star | red dwarf, 0.26 of the Sun's mass, 3,170 K, 63.8 parsecs (208 light-years) |

Its width sits right at the point where planets change from mostly rock to having deep gas or water layers, so either is possible. Only a mass would tell.

The star is quiet. We found about 20 small flares in 702 days of data and no clear rotation between 0.1 and 13 days. That suggests it is not young. We can't give an age.

## What we tested

| Could it be… | Result |
| --- | --- |
| **noise?** | 91 dips over seven years add up to 12.4σ. The depth is the same in all four observing seasons. Nothing at 549 other points of the orbit passes 3.0σ. ([dips.json](dips.json)) |
| **two stars eclipsing each other?** | Odd and even dips match (2.1 ± 0.3 and 2.5 ± 0.3 parts per thousand). There is no second eclipse half an orbit later (−0.1 ± 0.2). The dip has a flat bottom and the right length for this star. |
| **a companion star?** | Against 533 similar stars in Gaia DR3, its position noise, colour and brightness are ordinary. Its speed scatters by 11 km/s over 15 visits; the usual figure is 14. A small star in an 8-day orbit would add about 20. ([gaia_context.json](gaia_context.json)) |
| **a neighbouring star?** | Two faint stars sit 11 to 14 arcseconds away. They would need to lose about 30% and 70% of their light, and the missing light is measured closer to this star than to them. Legacy Survey images show no other star within 10 arcseconds. |
| **more planets?** | No second signal. The timing holds to within about 6 minutes, so nothing large is tugging on it. |

**What would make us wrong.** About one in four red dwarfs has a companion star, and one close enough to hide is not ruled out. The planet could then be larger than we say, or orbit the companion. Gaia's measure of image shape is on the high side (85th percentile), which is weak but worth checking.

## Chance of a false alarm

The [calculation](falsepos.py) weighs a planet against eclipsing stars, unseen companions, background stars and neighbours. ([results](falsepos.json))

| | Candidate | TOI-237 b, a confirmed planet | TIC 467372794, a signal we rejected |
| --- | ---: | ---: | ---: |
| not a planet of this star | 8% | 4% | 99% |
| not a planet in this system at all | 0.005% | 0.004% | 99% |
| same, with pessimistic assumptions | 0.1% | 0.06% | 99.9% |

**Quote the middle row as "below 1%", not as printed.** The sum leaves out instrument faults, and its assumptions could be wrong by ten times.

Nearly all of the 8% is a real planet circling an unseen companion star. Astronomers usually call a planet validated when this top figure is below 1%. This one is not there yet.

Our first version of this sum gave 1 in 80 million. That was wrong. A reviewer who did not know our conclusion found that it counted planets on other stars as successes and made other generous choices. The table uses the corrected code. ([audit](review/audit.md))

The same reviewer judged this signal, TOI-237 b and the rejected one without being told which was which. It called them likely planet, likely planet and likely false. ([verdicts](review/verdicts.json))

## Who saw it first

**Lastovka, Barclay, Wilson and Gilbert did**, in October 2026 ([arXiv:2610.28518](https://arxiv.org/abs/2610.28518)). Their candidate table lists this star with a radius of 1.42 Earths and a false-alarm chance of 10%. It prints the period as 8.0000 days, but its mid-dip, BTJD 1361.207, falls a whole number of 8.14028-day orbits (208) before ours, so it is the same signal. We missed this at first and said there was no earlier claim. *Corrected 2 January 2027.*

Two public searches also had the same dips in their raw output:

- **Tessa** (GitHub user Rishi943), run dated 3 November 2026: 8.14037 days. Its automatic check marked it a fail for being too weak.
- **Transit Trials** (Derek Gathright), report dated 25 November 2026: 8.14004 days, in a list of unreviewed peaks. It was not shortlisted.

NASA's planet archive and ExoFOP have no entry or note for it. It is not among the 30 stars of arXiv:2612.26493. The RAVEN search covers only brighter stars. The NEMESIS II search looked at single sectors, where this signal is too faint to show. Gaia DR4 could not be checked, because the archive does not allow automated tools.

## What would settle it

1. **One dip from the ground,** with a telescope of about 1 metre or larger. It separates this star from the neighbours. The dip is 2.5 parts per thousand, so it needs a good night and perhaps two. Las Cumbres, SPECULOOS, TRAPPIST-South and ExTrA are suited to it.
2. **One sharp image** resolving 0.1 arcseconds, for example Zorro on Gemini South. It removes most of the unseen-companion risk, and so most of the 8%.
3. **Repeated speed measurements** for the mass. The star would wobble by only 2 to 4 metres per second. ESPRESSO on the Very Large Telescope might reach that, with many nights, because the star is faint (Gaia magnitude 15).

Its air would be hard to study even with the Webb telescope. The star is too faint for that to be a sensible target.

**Next full dips visible at night in 2027** (universal time, good to 5 minutes). [All](when_to_look.csv)

| Date | Mid-dip | Site |
| --- | --- | --- |
| 16 August | 02:28 | Sutherland, South Africa |
| 17 September | 15:56 | Siding Spring, Australia |
| 3 October | 22:40 | Sutherland, South Africa |
| 20 October | 05:25 | Cerro Tololo, Chile |
| 16 December | 05:00 | Cerro Tololo, Chile |

## Reproduce

`falsepos.py` and `when_to_look.py` run offline from the files here. `dips.py` and `gaia_context.py` read the public AWS copies of TESS and Gaia DR3. The Legacy Survey and older sky-survey images were examined by eye and are not stored here.
