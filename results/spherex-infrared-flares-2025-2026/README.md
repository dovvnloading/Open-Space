# A torn-apart star's dust glows ten times fainter than published, and 19 galaxies lit up unreported

The nearest recent tidal disruption event, **TDE 2025aarm**, has been brightening in the mid-infrared since early 2026. A December 2026 paper inferred a 560 K dust shell from the edge of a ground-based spectrum that stops at 2.5 μm. Such a shell would shine at 22.5 mJy at 4.7 μm. SPHEREx images taken 15 to 20 days before that spectrum show **2.21 ± 0.08 mJy**. The dust they show is hotter, 959 K, and gives off 8.5 × 10⁴¹ erg/s, about a thirteenth of the published 1.07 × 10⁴³ erg/s. *Correction.*

The measurement comes from a search of half the sky, 28.6 million infrared sources, for galaxies that changed after NEOWISE stopped watching in August 2024. **Nineteen more galaxies flared by 1.7 to 5.3 times after ten steady years, and we found no report of any of them.** Sixteen were caught brightening and three fading. Their extra light has the colour of dust at 790 to 1,480 K. They are *candidates*: infrared photometry cannot tell a disrupted star from a hidden supernova or a nucleus switching on.

[Flare table](flares.csv) · [Flux in every pass](passes.csv) · [Every exposure](photometry.csv.gz) · [Protocol and its three amendments](PROTOCOL.md)

## TDE 2025aarm

![Left: flux at 4.1 μm against year, flat near 5 mJy from 2014 to 2024, then 6, 8 and 17 mJy in three SPHEREx passes. Right: flare light against wavelength. The published dust curve climbs to 25 mJy at 5 μm while SPHEREx measures 2 mJy at the same time and 12 mJy half a year later.](tde2025aarm.png)

The host is WISEA J043212.40−052239.7, at 59 Mpc. The event was discovered on 1 October 2025 and peaked in visible light at MJD 61008.4. The nucleus did not vary in 21 NEOWISE visits from 2014 to 2024 (scatter 0.024 mag). SPHEREx saw it once before the discovery and twice after. The table gives the flux above the pre-discovery pass.

| Wavelength, μm | Days +76 to +92, mJy | Published dust, day +96, mJy | Days +263 to +281, mJy |
| ---: | ---: | ---: | ---: |
| 2.08 | 0.53 ± 0.16 | 0.24 | 2.74 ± 0.15 |
| 3.08 | 1.36 ± 0.08 | 4.30 | 7.94 ± 0.13 |
| 4.14 | 2.02 ± 0.07 | 15.62 | 10.63 ± 0.12 |
| 4.69 | 2.21 ± 0.08 | 22.52 | 11.62 ± 0.11 |

One blackbody fits all four wavelengths in each pass: 959 K (907–1,010) and then 1,000 K (981–1,023). The luminosity grew from 8.5 × 10⁴¹ to 4.6 × 10⁴² erg/s, so the echo was still rising nine months after the peak. We found no other mid-infrared measurement of this event.

**Why the two disagree.** At 560 K the published spectrum covers only the steep short-wavelength edge of the dust emission, so its temperature and luminosity rest on extrapolation. The authors call that component model-dependent. SPHEREx covers the peak. [arXiv:2612.02412](https://arxiv.org/abs/2612.02412)

**How this could be wrong.**

- The two were not simultaneous. The 4.7 μm images end on day +81 and the 3.1 μm images on day +92; the spectrum is from day +96. To rescue the published shell, the flux would have to grow tenfold in about 15 days and halve again by day +270.
- The published luminosity carries ±0.13 dex. The gap is 1.1 dex.
- Any dust too cold to show at 5 μm would be missed by both.
- The SPHEREx flux scale is tied to catalogue stars. We allow 5% for it, far below a factor of ten.

## The nineteen

![Nineteen panels of 4.1 μm flux relative to the ten-year NEOWISE level. Each is flat at 1 from 2014 to 2024 and then rises to between 1.7 and 5.3 in 2025 and 2026. Three of them peak in the first SPHEREx pass and decline.](unreported-flares.png)

"Peak" and "latest" are SPHEREx fluxes at 4.1 μm over the NEOWISE median. The excess is the change between the brightest and faintest SPHEREx pass, so it is a lower limit on the flare. Luminosity is for a blackbody through that excess and needs a published redshift.

| WISEA source, brightening | z | Peak | Latest | Excess, mJy | Dust, K | Luminosity, erg/s | Visible light and notes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| J212453.35−572942.7 | — | 5.27 | 5.27 | 1.23 | 820 | — | south of ZTF |
| J171545.93+144238.9 | — | 4.10 | 4.10 | 0.76 | 1,060 | — | no ZTF alert |
| J202214.83−084510.3 | — | 2.99 | 1.96 | 1.18 | 1,400 | — | ZTF26aanudht, 32 detections, March to June 2026; development tile |
| J011414.01−204942.1 | — | 2.64 | 2.64 | 0.52 | 930 | — | no ZTF alert |
| J112052.23+192850.2 | 0.069 | 2.37 | 2.37 | 1.34 | 1,060 | 1.4 × 10⁴³ | no ZTF alert |
| J025024.64−655544.3 | — | 2.32 | 1.70 | 0.55 | 910 | — | south of ZTF |
| J111513.87+752541.4 | — | 2.17 | 2.17 | 0.41 | 1,340 | — | no ZTF alert |
| J125919.42+311639.8 | 0.051 | 2.17 | 1.89 | 0.77 | 1,330 | 6.7 × 10⁴² | no ZTF alert |
| J135614.52+341323.0 | 0.034 | 2.15 | 2.15 | 1.85 | 900 | 4.6 × 10⁴² | ZTF26aabsfcu, 3 detections, January to February 2026 |
| J172232.65+181359.2 | 0.045 | 2.11 | 2.11 | 1.25 | 820 | 6.1 × 10⁴² | ZTF24aakaiha, 46 detections, April to August 2024 |
| J031711.60+113720.0 | — | 2.01 | 2.01 | 0.54 | 1,290 | — | no ZTF alert |
| J004312.16−505131.7 | 0.115 | 2.00 | 2.00 | 0.88 | 790 | 3.4 × 10⁴³ | south of ZTF |
| J021441.13+151729.1 | 0.068 | 1.95 | 1.95 | 0.56 | 830 | 6.5 × 10⁴² | no ZTF alert; host of PTF10abwy (2010) |
| J142228.44−174000.3 | 0.031 | 1.92 | 1.92 | 1.97 | 870 | 4.1 × 10⁴² | one isolated ZTF detection in 2019; NVSS radio source |
| J215227.05−050913.9 | 0.172 | 1.79 | 1.79 | 0.55 | 990 | 4.6 × 10⁴³ | no ZTF alert |
| J221325.60−585806.6 | 0.087 | 1.70 | 1.70 | 1.10 | 1,030 | 1.3 × 10⁴³ | south of ZTF |

| Source, fading | z | Peak | Latest | Excess, mJy | Dust, K | Luminosity, erg/s | Visible light and notes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| ESO 246-4 | 0.021 | 3.54 | 1.58 | 22.79 | 1,110 | 2.5 × 10⁴³ | Seyfert 1; south of ZTF |
| J224509.55−030115.6 | — | 2.80 | 1.29 | 0.56 | 1,140 | — | ZTF24aaxzsjc, 37 detections, July 2024 to August 2026 |
| J160139.18+383402.7 | 0.132 | 2.05 | 1.30 | 0.66 | 1,480 | 4.3 × 10⁴³ | no ZTF alert |

The ones to look at first:

- **J2124−5729** is five times its old brightness and still rising. It is out of reach of ZTF and has no redshift.
- **J1715+1442** is four times brighter and still rising, with no ZTF alert. That is what a flare hidden by dust looks like.
- **J1422−1740** and **J1356+3413** are the nearest that are still rising, at 135 and 149 Mpc. Both rose by about 70% between the last two passes.
- **J2022−0845** has a visible counterpart, ZTF26aanudht, with 32 detections that no one registered as a transient. It lies in a development tile, so it is not a blind find.
- **ESO 246-4** is a known Seyfert 1 galaxy (also ESO 021401−4549.9). It was 3.5 times its ten-year level in mid-2025 and has faded since. An active nucleus varies on its own, but this one had stayed level for a decade.

Weaker cases: J1120+1928 and J2213−5858 are poorly described by a single dust temperature. J0214+1517 had already risen about 15% in NEOWISE's last two years.

## The search

SPHEREx has photographed the whole sky every six months since May 2025. The last public batch is dated 16 December 2026 and completes the third pass. We measured single exposures at 3.82–4.42 μm over 98 sky tiles away from the Milky Way, about 21,000 square degrees, and compared each source with itself between passes. The rules were committed before the search ran. Three amendments followed; the third was written after the results were read and says so. [Protocol](PROTOCOL.md)

| Step | Sources left |
| --- | ---: |
| Sources measured (190,862 exposure reads, 25,621,451 pass-to-pass comparisons) | 28,612,016 |
| Changed by at least 1.4 times and 0.5 mJy, isolated, seen at least 8 times | 6,485 |
| Not a detector ghost by detection pattern | 2,198 |
| Same change in forced photometry and at a second wavelength | 1,016 |
| Brightened, steady in NEOWISE for ten years, not a star | 40 |
| Passes the first-exposure and control tests on forced photometry | 31 |

Of the 31, eight are known active nuclei or quasars, seven are known events and sixteen are the unreported flares above. The three faders come from the matching list of 17 fading sources.

**The blind search finds what it should.** It returned TDE 2025aarm, TDE 2026twd, SN 2025kem, ATLAS26gwe, AT 2026mxr and AT 2026bcr without using their positions. It also returned SDSS J233138.01+010457.5, which an independent contributor to the Skydex ledger had posted on 26 December 2026. That one is counted as known. Of the other three post-2023 flares in that Skydex entry, one missed our cut at a ratio of 1.39 and two are not among our measured changes. The search is therefore incomplete.

**Most changes are ghosts.** A bright star leaves a residual on the detector. SPHEREx steps by a fixed amount between exposures, so the residual lands at one fixed place on the sky and looks like a new source. It gives itself away by being absent from the first exposure of each sequence. 4,287 of 6,485 changes were ghosts, and forced photometry showed the same for all eight confirmed brightenings with no catalogued source behind them. We report no hostless transient.

**Sensitivity.** Artificial sources were added to every tile and sent through rules 1–5. In the 96 blind tiles, where at least 8 exposures covered the spot, 56% of sources of 1.0–1.5 mJy on empty sky were recovered and 63% of those above 2.5 mJy; on top of catalogued galaxies the figures are 74% and 87%. Below 0.7 mJy almost nothing on empty sky is recovered. These figures leave out the later ghost and confirmation cuts, so the true completeness is lower.

**Fading control.** Artefacts have no reason to prefer one direction in time. The same cuts gave 40 brightening and 17 fading sources before the final tests, and 31 against 11 after them. [Fading sources](fading-controls.csv)

## Attempts to break it

- **Blind review.** A separate reviewer received 41 positions without our verdicts, wrote its own photometry from the raw images at 4.1 and 4.7 μm and read the SPHEREx quality flags, which our pipeline does not use. It called 32 real and 9 artefacts. The split was identical to ours. The instrument's own persistence flag marks seven of the nine.
- **Field stars.** In the reviewer's images, 2,515 stars around the targets repeat between passes with a median ratio of 1.007 and a scatter of 0.037. The flares changed by factors of 1.5 and more.
- **Control positions.** Every flare was re-measured at eight positions 30 arcsec away in the same images. The typical change there is at most 25% of the flare in detectors 5 and 6.
- **A second array.** Every flare is present in at least one other detector, which sees the position in different exposures.

## Limits

- SPHEREx pixels are 6.2 arcsec. The flares coincide with catalogued galaxies, but we cannot place them at the nucleus or exclude a supernova in the disc.
- "Unreported" means absent from the Transient Name Server (5 arcsec), SIMBAD, NED and the Skydex ledger on 31 December 2026, and from arXiv searches on the topic. Private lists may hold some of them.
- Eleven of the nineteen have a redshift. The rest have no luminosity here.
- VSX, ATel, Gaia Data Release 4 and the Roman survey data were not searched. A radio check was made for J2022−0845 only.
- Four targets are south of ZTF, as is ESO 246-4, so nothing is known here about their visible light.

## Next tests

A spectrum of any of the sixteen brightening galaxies would separate the explanations: broad hydrogen and helium lines or coronal lines for a disruption or a new active nucleus, narrow lines and carbon monoxide for a supernova. TDE 2025aarm needs a 3–12 μm spectrum. No outside person or service has been told of these results.

## Replay

Offline, from the committed photometry, in under a minute:

```sh
python results/spherex-infrared-flares-2025-2026/analyze.py --check
```

`python figure.py` redraws both figures. `python select_changes.py scan/candidates.csv.gz selected.csv scan/lightcurves.csv.gz` repeats rules 1–5 and 1b. The full search reads public files from the `nasa-irsa-spherex` bucket and runs as 98 jobs in [the workflow](../../.github/workflows/spherex-infrared-flares.yml): `index.py` lists the exposures, `tile.py` measures one tile, `collect.py` merges them, then `persistence.py`, `follow.py`, `wise_history.py` and `measure.py` follow in that order. `spxlib.py` was changed after the run so that a missing file fails at once; no result depends on it.

SPHEREx fluxes in the final tables are divided by the median ratio to catalogue fluxes of 36 quiet stars, one factor per detector ([calibration](calibration.csv)). Luminosities use 70 km/s/Mpc and a matter density of 0.3.

This work uses data from SPHEREx, a joint project of the Jet Propulsion Laboratory and the California Institute of Technology, funded by NASA; WISE and NEOWISE; and Gaia Data Release 3, all read from public cloud copies; with SIMBAD, NED, the Transient Name Server and the ALeRCE broker for ZTF. [IRSA](https://irsa.ipac.caltech.edu) · [TNS](https://www.wis-tns.org) · [ALeRCE](https://alerce.science)
