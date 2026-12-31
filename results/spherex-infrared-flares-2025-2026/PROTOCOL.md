# Which galaxies lit up in the infrared after NEOWISE stopped watching?

Protocol, frozen 2026-12-31 before any tile other than the development tile was measured.

NEOWISE ended in August 2024. It was the only all-sky monitor near 4 μm, the light in which dust-hidden tidal disruption events and newly fed galactic nuclei show. SPHEREx has since imaged the whole sky three times (May 2025 to November 2026). Its last public batch (release QR3, files dated 16 December 2026) completes the third pass. **Question: which sources away from the Milky Way's plane, galaxy nuclei above all, changed strongly near 4.1 μm between SPHEREx passes, after a decade of quiet in NEOWISE?** This continues the repository's 2014–2024 [NEOWISE nuclear-flare search](../neowise-nuclear-flares/README.md).

## Data

- SPHEREx Level-2 single exposures, detector 5 (3.82–4.42 μm), releases DR1 and QR3, bucket `nasa-irsa-spherex`. Every exposure touching a tile is used.
- Sky: the 98 nested HEALPix nside = 4 tiles with at least 95% of their area at |b| > 18° and at least 95% at ecliptic latitude below 70°. About 21,000 square degrees. The plane has already been searched by others and the ecliptic poles have a different cadence.
- **Tile 141 (RA 56°, Dec −19°) is the development tile.** Thresholds were chosen on it. Anything found in it is labelled as development and not counted as a blind find.
- Reference: AllWISE (2010). History: NEOWISE single exposures, years 1–11 (2013–2024). Confirmation: SPHEREx detectors 4 (2.42–3.82 μm) and 6 (4.42–5.00 μm), separate arrays that see each position in other exposures than detector 5 does.

## Measurement

`tile.py` subtracts a local background, finds peaks above 5σ in each exposure, fits a pixel-integrated Gaussian, links detections within 4″, and takes the median flux per pass (a pass ends at a gap of 40 days). No exposure is stacked. A moving object leaves different positions in successive exposures and is not linked.

## Selection (frozen)

A source is a **change** when, between its brightest and faintest pass:

1. brighter pass: at least 8 detections, in at least half of the exposures that cover it, median fit residual `c` ≤ 0.8;
2. flux ratio ≥ 1.4 and difference ≥ 500 μJy;
3. difference ≥ 6σ, with 3% of the flux added in quadrature. For a source absent in the faint pass (at most a quarter of ≥ 6 covering exposures detect it), brighter-pass flux ≥ 1,000 μJy at ≥ 8σ;
4. neighbours in AllWISE (4.6 μm): none above half the flux difference at 3–15″, none above 50 mJy within 60″, none above 1 Jy within 180″;
5. an AllWISE source within 2.5″, or none within 10″ (a new source).

A change is **confirmed** when detector 4 or 6 shows a change of the same sign at ≥ 3σ and the other does not contradict it at ≥ 3σ.

A confirmed change is a **new flare candidate** when:

6. it brightened: the faintest pass precedes the brightest, or the brightest SPHEREx pass exceeds the 2010 and NEOWISE level by the factor in rule 2 after correction to the same wavelength;
7. NEOWISE was quiet: at least 12 usable visits, robust scatter of visit medians at 4.6 μm ≤ 0.10 mag, no visit more than 0.3 mag from the median (visits fainter than W2 = 14.5 are judged against their own errors);
8. it is not a star: no Gaia DR3 parallax or proper motion above 5σ within 2″, unless the AllWISE or 2MASS source is extended.

Changes that fail 6–8 are listed by type, not discarded.

### Amendment 1 (2026-12-31, before any output of the all-sky run existed or was read)

The development tile shows two ways for the "absent in the faint pass" branch to fool rules 1–5: slow asteroids near their stationary points, linked by chance within a few hours, and stars whose linked group was split between passes. Added:

- **1b.** the brighter-pass detections span at least 2 days, and their positions scatter by at most 1.3″ rms per axis;
- **5b.** photometry forced at the fixed position in every detector 5 exposure of both passes, compared at matched wavelength, must again give a ratio ≥ 1.4 and a difference ≥ 5σ.

### Amendment 2 (2026-12-31, after measuring tile 191 separately and before any output of the all-sky run was read)

Tile 191 was run early on another machine as a cross-check. It showed 74 sources with no AllWISE counterpart, bright in one pass and absent in the others. In the exposures themselves the cause is plain: each is missing from the first exposure of every pointing sequence and present in all later ones. That is detector persistence. A bright star leaves a residual on its old pixels, and because SPHEREx steps by a fixed amount between consecutive exposures, the residual lands at one fixed sky offset in every later exposure. A real source is in the first exposure as well. Added:

- **5c.** a source is rejected as a **ghost** when fewer than 40% of its pointing sequences (at least two, each containing a first exposure) are complete, that is, detected in every exposure covering it ([`persistence.py`](persistence.py)). Sources with fewer than two such sequences are marked untested and must pass the same test on forced photometry.

**Tile 191 therefore joins tile 141 as development.** 96 tiles remain blind.

### Amendment 3 (2026-12-31, written after the all-sky output was read; not blind)

These choices were made while looking at the shortlist. They tighten the selection and never add a source that failed an earlier rule, except where stated.

- **First-exposure test for every shortlisted source.** Rule 5c works on linked detections, and some ghosts passed it. Forced photometry in detectors 4, 5 and 6 must give a first-exposure flux between 0.70 and 1.40 times the flux of the later exposures.
- **Control criterion.** The protocol asked for eight wrong-place controls without a threshold. A source now passes when the median absolute change at the eight positions is at most 25% of its own change in detectors 5 and 6. The positions are fixed on the sky. A first version fixed them on the detector, which was wrong because the field rotates between passes.
- **Flux scale.** Forced fluxes are divided by the median ratio to catalogue fluxes of 36 quiet stars near the sources, one factor per detector.
- **Detector 3** (1.63–2.43 μm) was added to the final photometry to measure dust temperature.
- **Fading sources** were followed up after the results were read. Rule 6 allows a source whose brightest SPHEREx pass exceeds its NEOWISE level by 1.4 times, whichever way it moves between passes. Five of the 11 fading sources that pass the final tests do so. The README says what became of each.
- **Outliers and errors**, added in the review before merging. Exposures more than half the pass median and 6 robust sigma away from it are dropped. Formal errors are doubled, because quiet pairs of passes scatter about twice as much.
- **ATLAS25ewd** was kept as an extra known event. It has nine NEOWISE visits, fewer than rule 7 requires.
- The pipeline never read the SPHEREx `FLAGS` plane. The independent reviewer did.

## Falsification and accounting

- **Injections.** Each tile carries 600 artificial sources on blank sky and 600 on AllWISE hosts, in the third pass only (flux 0.4–8 mJy, log-uniform). Recovery is reported against flux.
- **Fading controls.** The detector and rules are symmetric in time. Artefacts have no preferred direction, so the number of sources that *faded* from a level above their own NEOWISE history measures the contamination.
- **Wrong-place controls.** Each confirmed flare is re-measured at 8 positions 30″ away in the same exposures.
- **Known objects.** Recovery of catalogued flaring blazars and variable stars is a positive control. Every survivor is searched in SIMBAD, NED, the Transient Name Server, VSX, the Skydex ledger and arXiv before any claim of novelty; services that cannot be reached are named.
- **Independent attack.** A separate reviewer gets the evidence without the conclusion and tries to break each survivor.
- The search counts every source and pass pair examined. A tile that fails is reported as missing, not as empty.

A flare is a **Candidate** by the repository's labels. Infrared photometry alone cannot separate a disrupted star from a hidden supernova or a nucleus switching on. If nothing survives, the result is a null with its measured sensitivity.
