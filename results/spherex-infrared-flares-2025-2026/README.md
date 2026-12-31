# SPHEREx sees a tenth of the light predicted for a torn-apart star, and 18 galaxies flared with no report found

**TDE 2025aarm** is one of the nearest known tidal disruption events, in which a black hole tears a star apart. A December 2026 paper fitted a 560 K dust component to a ground-based spectrum that ends at 2.5 μm. Extended to 4.7 μm, that fit implies 22.8 mJy. SPHEREx images taken 16 to 21 days before the spectrum show **2.21 ± 0.15 mJy**. The observations are not simultaneous, so this tests the extrapolation; it does not show an error in the paper's spectrum. *Measured.*

The measurement comes from a search of half the sky, 28.6 million infrared sources, for galaxies that changed after NEOWISE stopped watching in August 2024. **Eighteen more galaxies flared after ten steady years, and we found no report of any of them.** Their brightest SPHEREx fluxes are 1.7 to 5.3 times the NEOWISE level. Sixteen brightened between SPHEREx passes. Two were already fading and were added after the results were read. They are *candidates*. Infrared photometry cannot tell a disrupted star from a hidden supernova, a nucleus switching on or ordinary variability of an active nucleus too faint to be catalogued.

[Flare table](flares.csv) · [Flux in every pass](passes.csv) · [Every exposure](photometry.csv.gz) · [Protocol and its three amendments](PROTOCOL.md)

## TDE 2025aarm

![Left: flux at 4.1 μm against year, flat near 5 mJy from 2014 to 2024, then 6, 8 and 17 mJy in three SPHEREx passes. Right: flare light against wavelength. The published dust model climbs to 26 mJy at 5 μm, while SPHEREx measures 2 mJy two to three weeks earlier and 12 mJy half a year later.](tde2025aarm.png)

The host is WISEA J043212.40−052239.7, at 59 Mpc. The event was discovered on 1 October 2025 and peaked in visible light at MJD 61008.4. The nucleus did not vary in 21 NEOWISE visits from 2014 to 2024 (scatter 0.024 mag). SPHEREx saw it once before the discovery and twice after. The table gives the flux above the pre-discovery pass.

| Wavelength, μm | SPHEREx, days +76 to +92, mJy | Published dust model, mJy | SPHEREx, days +263 to +281, mJy |
| ---: | ---: | ---: | ---: |
| 2.08 | 0.53 ± 0.32 | 0.24 | 2.74 ± 0.29 |
| 3.08 | 1.36 ± 0.17 | 4.36 | 7.94 ± 0.26 |
| 4.14 | 2.02 ± 0.14 | 15.83 | 10.63 ± 0.23 |
| 4.69 | 2.21 ± 0.15 | 22.82 | 11.62 ± 0.21 |

A blackbody fits all four wavelengths in each pass, at 952 K (870–1,041) and then 1,003 K (973–1,033). That is a colour, not a measured grain temperature: with dust emissivity rising as frequency to the power 1 to 2, the first pass gives 760 to 632 K. The luminosity hardly depends on this. It is 6.8 to 8.5 × 10⁴¹ erg/s in the first pass, against the published 1.07 × 10⁴³ erg/s, and 3.8 to 4.6 × 10⁴² erg/s in the second. The source was about five times more luminous at nine months than at three. We found no other mid-infrared measurement of this event.

**Why the two probably differ.** At 560 K the published spectrum covers only the steep short-wavelength edge of the dust emission, so its temperature and luminosity rest on extrapolation. The authors say this themselves, call the result model-dependent and ask for mid-infrared data. At 2.1 μm, where the two overlap, they agree within SPHEREx's wide error. [arXiv:2612.02412](https://arxiv.org/abs/2612.02412)

**What limits the comparison.**

- The spectrum was taken 96 days after the peak in the galaxy's own time. The 4.7 μm images end 16 days before it and the 3.1 μm images 5 days before it. For the published model to hold on that date, the 4.7 μm flux would have to grow tenfold in about 16 days and then halve by day +270. That is unlikely. It is not excluded.
- The model has its own uncertainty, ±0.13 dex in luminosity and about 20 K in temperature. That puts the ratio at 4.7 μm between about 7 and 15.
- The errors above are twice the formal ones, because quiet pairs of passes scatter about twice as much as the formal errors allow. The flux scale is tied to catalogue stars and adds about 5%.
- Dust too cold to show at 5 μm would be missed by both.

## The eighteen

![Eighteen panels of 4.1 μm flux relative to the ten-year NEOWISE level. They stay near 1 from 2014 to 2024 and then stand between 1.7 and 5.3 at their brightest in 2025 or 2026. Two of them peak in the first SPHEREx pass and decline.](unreported-flares.png)

"Peak" and "latest" are SPHEREx fluxes at 4.1 μm over the NEOWISE median. "Between passes" is the brightest SPHEREx pass over the faintest and involves no other telescope. The excess is the difference between the brightest and faintest pass, so it is a lower limit on the flare. The temperature is the observed blackbody colour of that excess. Luminosity needs a published redshift.

| WISEA source | z | Peak | Latest | Between passes | Excess, mJy | Colour, K | Luminosity, erg/s | W1 − W2, mag | Visible light and notes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| J212453.35−572942.7 | — | 5.27 | 5.27 | 1.71 | 1.23 | 810 | — | 0.03 | south of ZTF |
| J171545.93+144238.9 | — | 4.01 | 4.01 | 2.71 | 0.73 | 1,080 | — | 0.34 | no ZTF alert |
| J202214.83−084510.3 | — | 2.99 | 1.96 | 2.83 | 1.18 | 1,400 | — | 0.18 | ZTF26aanudht, 32 detections, March to June 2026; development tile |
| J224509.55−030115.6 | — | 2.80 | 1.29 | 2.16 | 0.56 | 1,140 | — | 0.54 | fading; ZTF24aaxzsjc, 37 detections, July 2024 to August 2026 |
| J011414.01−204942.1 | — | 2.64 | 2.64 | 2.60 | 0.52 | 910 | — | 0.46 | no ZTF alert |
| J112052.23+192850.2 | 0.069 | 2.37 | 2.37 | 1.55 | 1.34 | 990 | 1.4 × 10⁴³ | 0.32 | no ZTF alert |
| J025024.64−655544.3 | — | 2.30 | 1.70 | 1.91 | 0.55 | 910 | — | 0.51 | south of ZTF |
| J111513.87+752541.4 | — | 2.17 | 2.17 | 1.71 | 0.41 | 1,410 | — | 0.22 | no ZTF alert |
| J125919.42+311639.8 | 0.051 | 2.17 | 1.89 | 1.44 | 0.77 | 1,330 | 6.6 × 10⁴² | 0.18 | no ZTF alert |
| J135614.52+341323.0 | 0.034 | 2.14 | 2.14 | 1.70 | 1.84 | 890 | 4.6 × 10⁴² | 0.08 | ZTF26aabsfcu, 3 detections, January to February 2026 |
| J172232.65+181359.2 | 0.045 | 2.11 | 2.11 | 1.68 | 1.25 | 800 | 6.1 × 10⁴² | 0.15 | ZTF24aakaiha, 46 detections, April to August 2024 |
| J160139.18+383402.7 | 0.132 | 2.05 | 1.29 | 1.59 | 0.70 | 1,440 | 4.4 × 10⁴³ | 0.33 | fading; no ZTF alert |
| J031711.60+113720.0 | — | 2.01 | 2.01 | 1.56 | 0.54 | 1,300 | — | 0.58 | no ZTF alert |
| J004312.16−505131.7 | 0.115 | 2.00 | 2.00 | 1.84 | 0.88 | 780 | 3.5 × 10⁴³ | 0.61 | south of ZTF |
| J021441.13+151729.1 | 0.068 | 1.95 | 1.95 | 1.61 | 0.57 | 830 | 6.6 × 10⁴² | 0.24 | no ZTF alert; host of PTF10abwy (2010) |
| J142228.44−174000.3 | 0.031 | 1.92 | 1.92 | 1.71 | 1.97 | 880 | 4.1 × 10⁴² | 0.19 | one isolated ZTF detection in 2019; NVSS radio source |
| J215227.05−050913.9 | 0.172 | 1.79 | 1.79 | 1.64 | 0.55 | 1,010 | 4.6 × 10⁴³ | 0.44 | no ZTF alert |
| J221325.60−585806.6 | 0.087 | 1.70 | 1.70 | 1.50 | 0.49 | 1,090 | 1.0 × 10⁴³ | 0.19 | south of ZTF |

**How far to trust the factors.** Quiet galaxies do not read exactly 1 on this scale. The nine galaxies rejected below as artefacts have a clean faint pass, and it reads 0.97 to 1.25 times NEOWISE, with a median of 1.18. The "peak" and "latest" columns may therefore be up to about 25% too high. The "between passes" column has no such offset: every source changed by 1.4 to 2.8 times within the SPHEREx data alone. Only J2124−5729 owes most of its factor to the comparison with NEOWISE. Its faintest SPHEREx pass already stood at 3.08.

The ones to look at first:

- **J2124−5729** is five times its old level and brightest in its latest pass. It is out of reach of ZTF and has no redshift.
- **J1715+1442** is four times brighter, also brightest in its latest pass, with no ZTF alert. That is consistent with a flare hidden by dust.
- **J1422−1740** and **J1356+3413** are the nearest of those brightest in their latest pass, at 135 and 149 Mpc. Both rose by about 70% between the last two passes. J1422−1740 is a radio source, so it may host an active nucleus.
- **J2022−0845** has a visible counterpart, ZTF26aanudht, with 32 detections that we do not find registered as a transient. It lies in a development tile, so it is not a blind find.

Thirteen of the sixteen are brightest in their latest pass. J2022−0845, J0250−6555 and J1259+3116 had already declined.

Weaker cases: four sources have W1 − W2 above 0.5 mag (J0043−5051, J0317+1137, J0250−6555, J2245−0301), the colour limit for an active nucleus in the repository's earlier flare search. J2245−0301 also has ZTF alerts over two years. Variability of a faint active nucleus is a strong alternative for these four. J1120+1928 is poorly described by a single temperature. J0214+1517 had already risen in NEOWISE's last two years.

## The search

SPHEREx has photographed the whole sky every six months since April 2025. The last public batch is dated 16 December 2026 and completes the third pass. We measured single exposures at 3.82–4.42 μm over 98 sky tiles away from the Milky Way, about 21,000 square degrees, and compared each source with itself between passes. The rules were committed before the search ran. Three amendments followed; the third was written after the results were read and says so. [Protocol](PROTOCOL.md)

| Step | Sources left |
| --- | ---: |
| Sources measured (190,862 exposure reads, 25,621,451 pass-to-pass comparisons) | 28,612,016 |
| Changed by at least 1.4 times and 0.5 mJy on the uncorrected scale, isolated, seen at least 8 times | 6,485 |
| Not a detector ghost by detection pattern | 2,198 |
| Same change in forced photometry and at a second wavelength | 1,016 |
| Brightened, steady in NEOWISE for ten years, not a star | 40 |
| Passes the first-exposure and control tests on forced photometry | 31 |

Of the 31, eight are known active nuclei or quasars, seven are known events and sixteen are the unreported flares above.

**The faders were chosen after the fact.** The matching list for sources that faded has 17 entries, and 11 pass the final tests. Five of the 11 peak at least 1.4 times above their NEOWISE level. One is the known transient AT 2025wac. Two are active: ESO 246-4, a Seyfert 1 galaxy that reached 3.5 times its ten-year level in mid-2025, and IC 1337, an X-ray source with 466 ZTF detections, in a development tile. The remaining two are counted among the eighteen. A sixth, at RA 321.262°, Dec +3.792°, falls just short at 1.36, most of which the offset described above could explain. [Fading sources](fading-controls.csv)

**The blind search finds what it should.** It returned TDE 2025aarm, TDE 2026twd, SN 2025kem, ATLAS26gwe, AT 2026mxr and AT 2026bcr without using their positions. It also returned SDSS J233138.01+010457.5, which an independent contributor to the Skydex ledger had posted on 26 December 2026. That one is counted as known. Of the other three post-2023 flares in that Skydex entry, one missed our cut at a ratio of 1.39 and two are not among our measured changes. The search is therefore incomplete.

**Most changes are ghosts.** A bright star leaves a residual on the detector. SPHEREx steps by a fixed amount between exposures, so the residual lands at one fixed place on the sky and looks like a new source. It gives itself away by being absent from the first exposure of each sequence. 4,287 of 6,485 changes were ghosts, and forced photometry showed the same for eight of the nine confirmed brightenings with no catalogued source behind them. The ninth is a saturated star. We report no hostless transient.

**Sensitivity.** Artificial sources were added to every tile and sent through rules 1–5. In the 96 blind tiles, where at least 8 exposures covered the spot, 56% of sources with uncorrected flux of 1.0–1.5 mJy on empty sky were recovered and 63% of those above 2.5 mJy; on top of catalogued galaxies the figures are 74% and 87%. Below 0.7 mJy almost nothing on empty sky is recovered. Uncorrected fluxes, used for the cuts and here, are 1.27 times the corrected fluxes in the tables. These figures leave out the later ghost and confirmation cuts, so the true completeness is lower.

**Fading control.** Artefacts have no reason to prefer one direction in time. The same cuts gave 40 brightening and 17 fading sources before the final tests, and 31 against 11 after them.

## Attempts to break it

- **Blind review.** A separate reviewer received 41 positions without our verdicts, wrote its own photometry from the raw images at 4.1 and 4.7 μm and read the SPHEREx quality flags, which our pipeline does not use. It called 32 real and 9 artefacts. It reported the same split as ours, and found the instrument's own persistence flag on seven of the nine. Its source-by-source verdicts were not saved as a table, so this cannot be rechecked from the folder. The two faders were not part of this review.
- **Field stars.** In the reviewer's images, 2,515 stars around the targets repeat between passes with a median ratio of 1.007 and a scatter of 0.037. The flares changed by factors of 1.4 and more.
- **Control positions.** Every flare was re-measured at eight positions 30 arcsec away in the same images. The typical change there is at most 25% of the flare in detectors 5 and 6.
- **Review of this report.** A second reviewer, another AI session of this project, checked the text, code and tables before merging. It lowered the TDE 2025aarm item from *Correction* to *Measured*, moved ESO 246-4 to the active nuclei, found one bad exposure that had doubled the excess of J2213−5858, and asked for wider errors. The text above includes those changes. Neither review is outside peer review.
- **A second array.** Every flare is present in at least one other detector, which sees the position in different exposures.

## Limits

- SPHEREx pixels are 6.2 arcsec. The flares coincide with catalogued galaxies, but we cannot place them at the nucleus or exclude a supernova in the disc.
- "Unreported" means we found no record of the flare in the Transient Name Server (5 arcsec), SIMBAD, NED or the Skydex ledger on 31 December 2026, or in arXiv and web searches on the topic. Four of the eighteen have repeated ZTF alerts and a fifth has a single one. Those are automatic and public. Unpublished lists may hold others. [What was searched](searches.csv)
- Ten of the eighteen have a redshift. The rest are taken as galaxies from their colours and catalogue shapes, and have no luminosity here.
- VSX, ATel, Gaia Data Release 4 and the Roman survey data were not searched. A radio check was made for J2022−0845 only.
- Four targets are south of ZTF, so nothing is known here about their visible light.

## Next tests

A spectrum of each galaxy would narrow the explanations: broad hydrogen and helium lines or coronal lines for a disruption or an active nucleus, narrow lines and carbon monoxide for a supernova. Further epochs would show which ones fade once and which keep varying. TDE 2025aarm needs a 3–12 μm spectrum. No outside person or service has been told of these results.

## Replay

Offline, from the committed photometry, in under a minute:

```sh
python results/spherex-infrared-flares-2025-2026/analyze.py --check
```

`python figure.py` redraws both figures. `python select_changes.py scan/candidates.csv.gz selected.csv scan/lightcurves.csv.gz` repeats rules 1–5 and 1b. The full search reads public files from the `nasa-irsa-spherex` bucket and runs as 98 jobs in [the workflow](../../.github/workflows/spherex-infrared-flares.yml): `index.py` lists the exposures, `tile.py` measures one tile, `collect.py` merges them, then `persistence.py`, `follow.py`, `wise_history.py` and `measure.py` follow in that order. `spxlib.py` was changed after the run so that a missing file fails at once; no result depends on it.

SPHEREx fluxes in the final tables are divided by the median ratio to catalogue fluxes of 36 quiet stars, one factor per detector ([calibration](calibration.csv)). Luminosities use 70 km/s/Mpc and a matter density of 0.3.

This work uses data from SPHEREx, a joint project of the Jet Propulsion Laboratory and the California Institute of Technology, funded by NASA; WISE and NEOWISE; and Gaia Data Release 3, all read from public cloud copies; with SIMBAD, NED, the Transient Name Server and the ALeRCE broker for ZTF. [IRSA](https://irsa.ipac.caltech.edu) · [TNS](https://www.wis-tns.org) · [ALeRCE](https://alerce.science)
