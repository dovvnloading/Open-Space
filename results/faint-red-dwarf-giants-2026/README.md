# Fourteen new planet candidates around faint northern red dwarfs, none of them livable

Red dwarfs are small, so a large planet blocks several percent of their light and shows up even around a faint one. Earlier surveys mostly stopped short of the faint ones in the northern sky. We searched TESS images of **458,041 red dwarfs** beyond 100 parsecs for repeating dips. The rules were [frozen](PROTOCOL.md) before the run.

**Fourteen dips have no earlier report in the sources we searched and survived every test we could run.** Seven are strong candidates: a second telescope on the ground also sees the star fade on the same schedule. *Candidate.*

**None is livable.** All fourteen receive at least 2.4 times Earth's light. The one signal that looked like a giant planet with Earth-like light, TIC 289512022, [failed a late test](#the-one-that-looked-livable).

**None is confirmed.** A dip gives a size, not a mass. The seven largest are 0.96 to 1.22 times as wide as Jupiter, and a brown dwarf (a failed star) has that same size. Only a measured mass separates the two.

![Fifteen panels of brightness against hours from mid-dip. Fourteen show clear single dips from 0.4 to 12 percent deep, with the fitted planet transit drawn over them. The fifteenth, in orange, shows the rejected star TIC 289512022 fading by about 1.2 percent when its companion passes behind it.](signals.png)

## Strong candidates

They passed every frozen test, including dips in newer TESS images that the search had not used and dips in the Zwicky Transient Facility (ZTF). J means widths of Jupiter, E widths of Earth. The ground column is the ZTF depth divided by the TESS depth; 1 is a perfect match. [All numbers](candidates.csv)

| Star | Period, days | Mid-dip, BTJD | Width | Light, Earths | Distance, pc | TESS | Newer TESS images alone | Ground | Blind reviewer |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **TIC 355868304** | 9.24231 ± 0.00004 | 2523.995 | 1.11 ± 0.08 J | 7.3 | 339 | 11.2σ | 8.0σ | 0.81 ± 0.19 | plausible |
| **TIC 288674653** | 10.57705 ± 0.00002 | 2670.653 | 0.96 ± 0.04 J | 9.6 | 371 | 25.4σ | 17.9σ | 1.07 ± 0.32 | solid |
| **TIC 468874215** | 3.949834 ± 0.000005 | 2562.623 | 1.10 ± 0.05 J | 15.7 | 247 | 28.2σ | 21.2σ | 0.98 ± 0.07 | solid |
| **TIC 418301338** | 4.397694 ± 0.000003 | 2714.901 | 0.99 ± 0.04 J | 18.1 | 264 | 37.1σ | 28.3σ | 0.70 ± 0.09 | solid |
| **TIC 257060490** | 0.984993 ± 0.000001 | 2633.984 | 0.96 ± 0.03 J | 51.9 | 122 | 102.3σ | 77.0σ | 0.94 ± 0.03 | solid |
| **TIC 387899332** | 2.298088 ± 0.000003 | 2700.082 | 1.15 ± 0.04 J | 89.9 | 524 | 30.2σ | 26.2σ | 0.63 ± 0.08 | solid |
| **TIC 153977535** | 1.566395 ± 0.000005 | 2539.493 | 5.5 ± 0.4 E | 129.6 | 377 | 10.4σ | 4.5σ | 1.28 ± 0.38 | plausible |

**What could still kill them**

- **TIC 257060490** is the likeliest brown dwarf. Its star spins once in 1.16 days, close to the 0.985-day orbit, and a heavy companion can drag a star's spin toward its orbit. Its strength is not in doubt, and a small star is ruled out because it would show a second dip.
- **TIC 387899332 and TIC 418301338** look 37% and 30% shallower from the ground than in TESS. For confirmed planets in this sample the same ratio is 0.81 to 1.09. Either the widths are overstated by up to a fifth, or part of the dip is not understood.
- **TIC 418301338** also has a weak brightness wave near its orbital period. We could not tell whether it is real.
- **TIC 355868304** has only 14 dips, and they are deeper in the newer images than in the older ones (by 3.3σ in the reviewer's measurement).
- **TIC 153977535** is the weakest here. Its ground detection is 3.4σ.
- **A dim small star** instead of a planet is ruled out for TIC 257060490 and, narrowly, for TIC 468874215. For the other four giants its second dip would be hidden in the noise. A brown dwarf would be hidden in all of them.

## Candidates the ground could not test

Six are too shallow for ZTF or have no ZTF data, and one fell just outside the frozen rule. All but the first are Neptune-sized, too small for a brown dwarf or a star.

| Star | Period, days | Mid-dip, BTJD | Width | Light, Earths | Distance, pc | TESS | Newer TESS images alone | Blind reviewer |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **TIC 155987247** | 9.84779 ± 0.00001 | 2690.655 | 1.22 ± 0.19 J | 2.4 | 138 | 17.5σ | 12.9σ | plausible |
| **TIC 399788250** | 12.25739 ± 0.00003 | 2669.662 | 3.7 ± 0.2 E | 6.7 | 159 | 16.3σ | 12.1σ | solid |
| **TIC 335964312** | 3.705076 ± 0.000006 | 2674.631 | 3.9 ± 0.2 E | 7.9 | 131 | 15.7σ | 9.8σ | solid |
| **TIC 142749337** | 5.56990 ± 0.00002 | 2511.720 | 5.6 ± 0.3 E | 9.2 | 214 | 11.6σ | 5.6σ | plausible |
| **TIC 156494322** | 7.07260 ± 0.00002 | 2525.749 | 4.3 ± 0.2 E | 17.1 | 170 | 15.0σ | 6.2σ | solid |
| **TIC 219495914** | 3.840776 ± 0.000008 | 2704.297 | 4.0 ± 0.2 E | 18.0 | 101 | 15.2σ | 8.0σ | solid |
| **TIC 258875279** | 1.557780 ± 0.000003 | 2673.581 | 4.9 ± 0.3 E | 134.3 | 326 | 15.5σ | 10.9σ | solid |

- **TIC 155987247** gets the least light of all. The frozen ground test had too little power because the dip is short. A model fit made afterwards finds it in ZTF at 6.7σ with the right depth. The dip is about 1.6 times too short for a round orbit, so the orbit is stretched or the planet only grazes the star, and its width is uncertain. A small star is ruled out.
- **TIC 142749337** rises in the middle of its dip by 3.8σ more than a planet should allow.
- For all seven, an unseen companion star inside the same image could make the planet larger than stated or put it around the other star.

**Leads, not candidates.** Thirteen more signals are real dips but are too wide, too close to a neighbour or lack newer images. They are marked `lead` in [signals.csv](signals.csv). One of them, TIC 230066370, gets 0.74 times Earth's light in a 30.8-day orbit. Its dip is V-shaped and half as long as it should be, so its width is anywhere from 0.9 to 2 Jupiters.

## The one that looked livable

TIC 289512022 fades by about a fifth every 20.9 days. The companion is 1.27 times as wide as Jupiter and gets 0.80 times Earth's light. TESS and ZTF agree on the dip, and it passed every frozen test.

The blind reviewer pointed to a faint second dip. We measured the whole orbit in steps: the star also fades by about 12 parts per thousand at 43% of the orbit. All nine passes show it, at 4.9σ, and the strongest rise anywhere else is 3.1σ. ([second_dip.csv](second_dip.csv)) Something that dims the system when it goes behind the star gives off its own light. That points to a brown dwarf or a very small star, not a planet.

Three more finalists fell to tests added at this stage. They only remove signals.

- **TIC 165760486 and TIC 248048675:** the star's spin matches the orbit to within 0.3%. A Jupiter-mass planet is too light to lock a star's spin this way, so a heavier companion is more likely. ([spin.csv](spin.csv)) ExoFOP also shows eight spectra of TIC 248048675, so somebody is already observing it.
- **TIC 219518777:** the star spins once in two "orbits". Two nearly equal stars eclipsing each other every 3.11 days would look like this.

## How the signals were judged

[signals.csv](signals.csv) gives all 255 survivors of the second selection with one outcome each.

| Outcome | Signals |
| --- | ---: |
| too large for a planet (over 1.5 Jupiters) | 84 |
| second telescope sees no such dip | 56 |
| reported before by someone else | 41 |
| on NASA's candidate list | 22 |
| lead | 13 |
| light missing from a neighbour | 13 |
| strong candidate | 7 |
| candidate | 7 |
| star spins in step with the orbit | 3 |
| second telescope disagrees on depth | 3 |
| upside-down control | 3 |
| companion shines | 2 |
| too weak | 1 |

The steps, with real signals and the upside-down controls side by side:

| Step | Real | Upside down |
| --- | ---: | ---: |
| [first selection](first.parquet), seven frozen rules | 2,873 | 870 |
| [second selection](vetted.csv.gz): our own photometry, newer images, place of the lost light | 252 | 3 |

**False alarms.** No planet can appear in an upside-down light curve. Half the stars were searched that way too. Three such signals passed the second selection, at no more than 5.0σ in our own photometry. The weakest candidate has 10.4σ.

**Neighbours.** TESS pixels are 21 arcseconds wide, so many dips belong to another star. For each finalist we compared where the light goes missing with every Gaia star bright enough to cause it. ([neighbours.csv](neighbours.csv)) The test works: two of our "giant planets" turned out to be light from known small planets of brighter stars next door, TOI-1246 and TOI-7693.

**Blind review.** A separate AI reviewer got 28 cases without our conclusions, mixed with known planets and rejected signals. ([verdicts](review/verdicts.json), [cases](review/cases.csv), [code](review/review.py)) It rejected all five planted false signals of known cause, passed the three known planets, and called none of the fourteen false. It shares our image reader, so an error there would not be caught.

## What the search could and could not see

**Known planets.** Of 44 listed signals on stars with data, the search saw 36 and 28 passed the first selection. ([recall.csv](recall.csv)) The missed ones are mostly shallow, long-period or have little data. So about a third of planets like the listed ones would be lost here.

**Planted planets.** 57,388 synthetic planets were added to real light curves. The table gives the share recovered by the search itself. [Counts](completeness.csv)

| Width, Earths | 0.8–2 days | 2–5 | 5–10 | 10–20 | 20–38 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3–5 | 8.8% | 4.9% | 3.0% | 1.7% | 0.5% |
| 5–7 | 30.2% | 23.2% | 12.9% | 8.0% | 4.7% |
| 7–9 | 56.8% | 39.9% | 30.9% | 19.7% | 9.4% |
| 9–11 | 68.0% | 64.0% | 42.1% | 26.3% | 17.3% |
| 11–14 | 82.2% | 74.6% | 56.3% | 39.1% | 24.3% |

These planets were already lined up to cross their star, which most are not. **The search says nothing about Earth-sized planets.** It could not see one.

## Earlier reports

Searched on 1 and 2 January 2027: NASA's candidate list, the ExoFOP page of each of the 14 stars, 21 public search repositories, the star lists of arXiv:2610.28518 and other 2026 candidate papers, Zenodo and the web. Forty-one of our signals were already in somebody's list, 22 more on NASA's. TIC 219495914 is in one group's raw detection list at a different period.

**Not checked.** Gaia DR4, released in December 2026, which the archive does not let automated tools fetch. Parts of ExoFOP's full community list. Unpublished target lists of giant-planet surveys. Any of these could hold an earlier report.

**What this is not.** Nothing here has been sent to ExoFOP or to any team.

## What would settle them

1. **A mass**, from speed measurements. A Jupiter-mass planet would move these stars by roughly 130 to 500 metres per second, a brown dwarf by thousands, and a Neptune by only 5 to 30. The stars are faint (TESS magnitude 13.6 to 16), so this needs an infrared spectrograph on an 8 to 10 metre telescope. Two or three spectra are enough to expose a brown dwarf.
2. **One sharp image** of each, to look for a hidden companion star.
3. **One dip from the ground** for the Neptune-sized ones, to prove which star fades. A 1 to 2 metre telescope can do it.

## Changes from the protocol

- Three rules of the second selection were adjusted on known planets before any search output was read. The [protocol](PROTOCOL.md) lists them.
- After the output was read we added the whole-orbit second-dip test, the spin test and the star-by-star neighbour test. They only remove signals.
- We also added a transit model fit of the ZTF data ([ztf_model.csv](ztf_model.csv)). It raised no rating.
- `characterize.py` was corrected after the fits: its model also drew a dip when the planet is behind the star. The fits use only the hours around each dip and are not affected.
- A hundred signals of the first selection could not be measured again because our photometry shows no dip at that star. The eight we checked by hand were light from a neighbour.

## Reproduce

```bash
python -m pip install -r requirements.txt
python judge.py
python finalize.py
python figure.py
```

These run offline from the files here. The search read 1,899,860 star-sectors of public TESS-Gaia light curves on GitHub Actions ([search](../../.github/workflows/faint-red-dwarf-giants.yml), [second selection](../../.github/workflows/faint-red-dwarf-vetting.yml), [third](../../.github/workflows/faint-red-dwarf-third.yml)). The other scripts state their inputs in the first lines.

Data: TESS full-frame images and TESS-Gaia light curves (MAST), TESS Input Catalog 8.2, Gaia DR3, ZTF DR23. Stellar sizes and masses follow Mann et al. 2015 and 2019.
