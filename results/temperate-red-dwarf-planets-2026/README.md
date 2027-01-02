# No new livable planet among 13,584 nearby red dwarfs, and one hot one worth a telescope

> **Correction, 2 January 2027.** We first called TIC 32032816 a new candidate. It is not. [Lastovka et al. 2026](https://arxiv.org/abs/2610.28518) listed the same signal two months earlier, in October 2026. Our measurement is an independent recovery. The numbers below are unchanged.

Red dwarfs are where a planet in the livable zone is easiest to see: it is close in, it crosses often, and it blocks a large part of a small star. We measured **13,584 nearby red dwarfs** in every TESS full-frame image up to sector 111 (November 2026) and searched them for small planets with orbits of 1.2 to 45 days. The rules were [frozen](PROTOCOL.md) before the first star was read.

**No unreported planet candidate in the livable zone survived.** The best one, TIC 385652257, passed every automatic test at 10.7σ. Ground-based images then showed that a faint star beside it does the dimming. *Null result.*

What did survive:

- **One strong candidate, too hot to be livable: TIC 32032816.** A world about 1.6 times as wide as Earth crosses its star every 8.14 days and receives three times Earth's light. A [closer look](tic-32032816/README.md) rates it a likely planet, not yet confirmed. Lastovka and colleagues reported it first. *Independent recovery.* Two weaker ones, with no earlier report found, are listed with it.
- **Five reported livable-zone signals seen again with separate code.** The most Earth-like is **TIC 308267017**, 1.4 times as wide as Earth with the same light as Earth, 32 parsecs away. Others reported it first. *Independent recovery.*

A transit gives a size and a temperature estimate. It does not show air, water or life, and none of these objects has a measured mass.

![Three panels of brightness against hours from the middle of the dip. TIC 32032816 drops by 2.3 parts per thousand for about an hour and a half. TIC 308267017 drops by up to 10 parts per thousand for about an hour. In the third, a star beside TIC 385652257 is about 8 percent fainter in all five ground-based exposures taken during the dips.](signals.png)

## Candidates

No earlier report was found for TIC 17067132 and TIC 237098220. TIC 32032816 was first listed by [Lastovka et al. 2026](https://arxiv.org/abs/2610.28518). All three receive more light than Venus does (1.9 times Earth's), so they are not livable by any usual definition. Radius and light come from a transit fit with the star's own density as a prior. [All fits](fits.csv)

| Star | Period, days | Mid-dip, BTJD | Radius, Earths | Light, Earths | Distance, pc | Strength | Sectors dimming | Blind reviewer |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **TIC 32032816** | 8.14028 ± 0.00001 | 3054.390 | 1.56 ± 0.10 | 3.0 ± 0.3 | 63.8 | 12.5σ | 33 of 34 | solid, 11.2σ |
| TIC 17067132 | 4.42558 ± 0.00002 | 2520.990 | 1.43 ± 0.09 | 5.4 ± 0.5 | 29.4 | 8.7σ | 4 of 4 | plausible, 7.4σ |
| TIC 237098220 | 7.10363 ± 0.00002 | 2761.223 | 1.46 ± 0.09 | 4.7 ± 0.5 | 77.8 | 8.5σ | 31 of 38 | plausible, 7.7σ |

**What could still kill them**

- **TIC 32032816.** An unseen companion star inside the same image. The chance that the dips are no planet in that system at all is below 1%. The chance that it is a planet of an unseen companion instead is about 8%. [Closer look](tic-32032816/README.md). The two catalogued stars within 14 arcseconds would need eclipses of about 29% and 68%, and both sit more than 4σ from where the light goes missing. A sharp image and a spectrum would settle most of the rest.
- **TIC 17067132.** Chance. It rests on 16 dips in four sectors, and its strength is barely above the strongest consistent false signal described below.
- **TIC 237098220.** TIC 1102497057, 3 arcseconds away when catalogued and 4 magnitudes fainter, could fake the signal with a 5% eclipse. TESS cannot separate the two. One transit with a ground-based telescope would.

The same dips appear in NASA's own 2-minute light curves, which use other apertures and corrections, at 5.5σ, 7.6σ and 5.5σ in the sectors that have them. That is the same telescope, so it checks the processing and not the sky. [Table](spoc_check.csv)

**Leads, not candidates.** Four more stars show clean repeating dips that are no stronger than what noise produced elsewhere: a second signal at 7.220 days around TOI-6008 (7.5σ), two signals at 6.221 and 2.269 days around TIC 272748844 (7.7σ and 7.8σ), 5.872 days at TIC 419669657 and 1.446 days at TIC 446171667. The 7.220-day signal also sits in another group's unreviewed list of raw detections.

## Livable-zone signals that others found first

Ranked by how Earth-like the size and light are. Our contribution is a separate measurement from raw images, with the tests below.

| Star | Period, days | Radius, Earths | Light, Earths | Distance, pc | Strength | First report found |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| **TIC 308267017** | 6.6986 | 1.35 ± 0.08 | 1.02 ± 0.10 | 31.9 | 10.0σ | Claybrook, November 2026; a second signal at 2.918 days by the Marion survey |
| TIC 269155329 (LP 698-18) | 6.8588 | 1.60 ± 0.11 | 1.01 ± 0.10 | 27.8 | 8.6σ | Ranzoni, 2026; development star here, not a blind find |
| TIC 421939803 | 22.255 | 2.21 ± 0.17 | 0.79 ± 0.08 | 50.6 | 9.5σ | Marion survey, December 2026 |
| TIC 38699429 | 11.718 | 3.10 ± 0.14 | 0.71 ± 0.07 | 57.6 | 31.0σ | several, since 2024 |
| TIC 198207255 | 8.987 | 1.45 ± 0.10 | 1.56 ± 0.16 | 60.3 | 8.9σ | Kapoor, November 2026 |

The cautious livable zone for stars this cool runs from about 0.25 to 0.93 of Earth's light, and the generous one from 0.22 to 1.49. TIC 308267017 and LP 698-18 lie at the warm end, inside the generous zone. The last star lies just outside it. Planets wider than about 1.6 Earths often have thick gas envelopes, which makes the two at 2.2 and 3.1 Earths poor bets for a solid surface. Claybrook notes that TIC 308267017 may be a binary star. We saw no sign of that in Gaia DR3 or in the dips.

## The false alarm

TIC 385652257 showed dips every 9.879 days in all seven of its sectors: 1.8 Earth radii, 1.34 times Earth's light. It had been listed and rejected once before, by Kapoor, on different grounds. Two faint stars sit 3.6 and 4.2 arcseconds from it, a fifth of a TESS pixel.

The Zwicky Transient Facility resolves all three. In five exposures taken during the dips, TIC 749697953 is fainter than its usual brightness by **80 ± 9 parts per thousand**. TESS needs about 88 from that star to explain the signal. At 48 other phases the same star never exceeds 2.5σ. The red dwarf itself does not dim. A background pair of eclipsing stars is the cause. The blind reviewer found the same thing separately. [Exposures](ztf_385652257.csv)

## What the search could and could not see

**Known planets.** It recovered 85 of 86 signals already on NASA's list for these stars, and all 57 of the confirmed planets among them. [Every one](recall.csv)

**Planted planets.** One synthetic planet was added to each star's data before processing. The table gives the share recovered. [Counts](completeness.csv)

| Radius, Earths | Light 0.25–0.5 | 0.5–1 | 1–1.5 | 1.5–2.5 |
| --- | ---: | ---: | ---: | ---: |
| 0.8–1 | 1.8% | 2.9% | 3.2% | 6.4% |
| 1–1.25 | 3.5% | 9.1% | 13.4% | 18.3% |
| 1.25–1.5 | 10.6% | 17.6% | 27.2% | 35.9% |
| 1.5–2 | 21.9% | 41.9% | 57.3% | 69.7% |
| 2–2.5 | 43.0% | 74.7% | 84.0% | 88.7% |

These are planets already lined up to cross their star, which most are not. An Earth twin in the cautious zone would almost always be missed. **So this null result says little about Earth-sized planets** and a fair amount about those wider than 1.5 Earths.

**False alarms.** Each light curve was also searched upside down, where no planet can appear. Among signals with ten or more dips, 59 upside-down ones passed all ten gates. Sixteen of the 53 distinct ones also passed the later test against every other phase. They reach 8.3σ, except one at 12.0σ whose sectors disagree with each other (χ² 4.1 per degree of freedom; TIC 32032816 has 0.9). That is why signals under 8.4σ are called leads. This bar was set after the output was read and only removes signals. With fewer than ten dips, upside-down passes outnumber real ones 489 to 32, so none of those is claimed as new.

## How each signal was judged

[signals.csv](signals.csv) gives all 113 signals that passed the gates with five or more dips and match no NASA candidate on the same star, each with its outcome.

| Outcome | Signals |
| --- | ---: |
| reported before by someone else | 43 |
| light missing from another star | 37 |
| stellar variability | 14 |
| eclipsing binary | 5 |
| planet already confirmed | 5 |
| lead | 5 |
| new candidate | 2 |
| noise level | 2 |

- **Every other phase** ([phase_noise.csv](phase_noise.csv)): the dip is measured at all other points of the same orbit. This exposed eclipsing pairs with off-centre second eclipses, which the frozen gates had let through.
- **Position** ([fits.csv](fits.csv), [position_yardstick.csv](position_yardstick.csv)): where the light goes missing. For 31 known planets the measured position scatters by about 3.6 arcseconds on each axis, so that is added to every error.
- **Same-detector controls** ([controls.csv](controls.csv)): the exact dip times on the ten nearest sample stars of each candidate and of TIC 308267017. None of the 40 reaches 3σ.
- **Shuffled sectors** ([scramble.csv](scramble.csv)): moving each sector by a random time gave 15 signals above 7σ in 500 stars, nearly all with three or four dips.
- **Blind review** ([verdicts](review/verdicts.json), [cases](review/cases.csv), [code](review/review.py)): a separate AI reviewer got 16 signals, real and rejected mixed, without our conclusions. It wrote its own detrending. It called five of them false, including TIC 385652257, one weak and TIC 32032816 solid. It shares our image reader, so an error there would not be caught.

**Earlier reports** were searched on 31 December 2026 and 1 January 2027: NASA Exoplanet Archive, ExoFOP target pages and their observing notes, fifteen public search repositories, the 30 stars of arXiv:2612.26493, Skydex, Zenodo and arXiv through web search. ExoFOP's notes mattered: four of our survivors had been posted there in December by Z. Kaya without appearing in its candidate tables. TIC 32032816 and TIC 17067132 appear in other groups' raw detection lists at the same periods, without being named as candidates. This search missed the candidate table of [Lastovka et al. 2026](https://arxiv.org/abs/2610.28518), found a day later. It lists TIC 32032816 with a period printed as 8.0000 days and a mid-dip at BTJD 1361.207, which is a whole number of 8.14028-day orbits (208) before ours, a radius of 1.42 Earths and a false-alarm chance of 10%.

**Not checked.** Gaia DR4 light curves, which the archive does not allow automated tools to fetch. The full table of the RAVEN search, which covers TIC 17067132 and TOI-6008. Any of these could hold an earlier report.

## Reproduce

```bash
python -m pip install -r requirements.txt
python analyze.py
python figure.py
```

These two run offline from the files here. The search itself reads about 156,000 star-sectors from the public AWS copy of TESS and ran on GitHub Actions ([scan](../../.github/workflows/temperate-red-dwarf-planets.yml), [vetting](../../.github/workflows/temperate-red-dwarf-vetting.yml)). `vet.py`, `phase_noise.py`, `characterize.py`, `position_yardstick.py`, `spoc_check.py`, `controls.py` and `ztf_neighbour.py` each state their inputs in the first lines. The checks made only for TIC 32032816 are in [their own folder](tic-32032816/README.md).

Data: TESS full-frame images and 2-minute light curves (MAST), TESS Input Catalog 8.2, Gaia DR3, ZTF DR23. Stellar sizes and masses follow Mann et al. 2015 and 2019.
