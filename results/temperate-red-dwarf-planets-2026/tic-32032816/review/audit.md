# Audit of falsepos_audit.py

Numbers are the false-positive probability for X / Y / Z. "Strict" = not a planet of the catalogued star. "As delivered" = X 0.113, Y 4.4e-7, Z 1.3e-8. Corrected copy: falsepos_fixed.py (each fix is a switch; delivered numbers are reproduced with all switches off).

1. **Lines 54-55, definition of FPP.** Every scenario whose name starts with "planet" counts as a success, including a planet on a hidden background star and on an unseen companion. TRICERATOPS counts only planets on the target (with or without an unseen companion) as success. Effect, same run: X 0.113 -> 0.9999; Y 4.4e-7 -> 0.018; Z 1.3e-8 -> 0.090. X's own output gives the target planet a 0.01% share, yet reports FPP 11%. Largest error.
2. **Lines 26, 53, known neighbours are left out unless `near` is supplied, and nothing warns.** `run(row,P,t0,D,rho)` ignores every catalogued star. For X that omits the T=16.5 star 8.9" away, which takes ~98% of the probability once included. When `near` is used: only eclipsing binaries are tried there, not planets; the ratio ignores how much of the neighbour's light falls in the photometry (0.96 at 9", 0.89 at 14", ~0.4 at 35"); and the position weight is applied to neighbours but not to the target. Adding them properly: X strict stays >0.999; Z unchanged (neighbour share 1e-9 to 3e-4); Y has no neighbour.
3. **Lines 40-47, circular orbits only.** Duration is the strongest evidence here, and eccentricity changes it. Works both ways. Z 1.3e-8 -> 8.5e-8 (their definition), strict 0.090 -> 0.068; Y strict 0.018 -> 0.027. X: with neighbours included, strict 0.9999 / 0.992 / 0.954 for half-normal eccentricity widths 0.1 / 0.2 / 0.3. Without the neighbour the eccentricity fix alone gives 0.07 for X, but on 3 effective samples: not usable.
4. **Lines 22, 34, secondary eclipse tested only at phase 0.5.** Eccentric binaries have it elsewhere. Half circular + half any phase: Z 1.3e-8 -> 4.2e-7 (x30, largest single effect on Z under their definition), X 0.11 -> 0.21, Y x1.3.
5. **Lines 9, 41, planet rate.** 0.3 per lnP per lnR up to 2 Earth radii is an early-M-dwarf value; around 0.16-0.26 solar-mass stars planets above ~1.5 Earth radii are rarer. With 0.1: FPP (their definition) x3 for Y and Z. Strict value unchanged, because both sides scale.
6. **Line 43, 47, binary rate.** 0.004 per lnP is reasonable for M dwarfs, low by ~2 for field stars of 0.5-1.1 solar masses, and close pairs are commoner inside triples. Doubling, with x3 for triples: x2 for Y and Z.
7. **Line 52, hidden field star radius and type.** 1.5" is too small for faint stars (Gaia is incomplete to ~2.5" at 4+ mag contrast), and the stars are all main-sequence. 2.5" beyond 3 mag plus 20% evolved stars: hidden-field share x1.3-1.5; X 0.11 -> 0.18.
8. **Lines 33-35, 47, binary at twice the period.** The model folded at P should be the mean of both eclipses, not the primary alone; |difference| should be averaged over both signs; peak depth is compared with box-mean depth; and mass ratios below 0.7 are dropped although blending can hide unequal eclipses. Together <25% change.
9. **Lines 43, 46, 50-52, light budget.** For a blended pair the total light omits the secondary's light (fc/(1+fc)/(1+f2) instead of fc/(1+fc(1+f2))). <35% change.
10. **Line 49, prior normalisation.** The single-star planet scenario has weight 1 and the companion scenarios are added on top; it should be 1 - fb*hid. Strict Y 0.016 -> 0.018, Z 0.096 -> 0.111.
11. **Line 20-21, errors are white.** Real scatter at other phases is 1.07-1.19 times larger. Factor <2 on their definition.
12. **Missing scenarios.** (a) White dwarf companion: about Earth-sized, so it mimics the depth of Y and Z. It would have to be over 7 mag fainter than the star in the TESS band to hide its own eclipse, fainter than the oldest white dwarfs; also a velocity semi-amplitude of ~70-85 km/s, which Gaia's normal velocity scatter rules out for Z. Negligible, but must be stated. (b) Instrumental false alarm: not in the sum, so nothing below ~1e-3 can be claimed from it.
13. **Line 55, `transit_dchi2`** is twice the log of a prior-weighted evidence, not a chi-square difference. Label only.
14. **Lines 1-6, docstring** says the command is falsepos.py and does not say how FPP treats other hosts.

Checked and correct: constants 4.2074 and 0.009168; circle-overlap area, including occulter larger than star; geometry factor (1+k)/aR with b flat in 0..1+k; importance weight ln 40; companion fraction inside 0.7" (0.7e3/parallax in au); binary secondary depth capped by overlap; free baseline level; effective sample sizes 50-3000 in the delivered runs.

## All fixes together
| case | delivered | their definition | not in this system | strict | pessimistic* in-system / strict |
|---|---|---|---|---|---|
| X | 0.113 | 0.42 | 0.99 | 0.99 (0.95-0.9999) | 0.999 / 0.999 |
| Y | 4.4e-7 | 1.3e-5 | 4e-5 | 0.031 | 7e-4 / 0.033 |
| Z | 1.3e-8 | 1.9e-5 | 5e-5 | 0.080 | 1e-3 / 0.083 |

*planets 10 times rarer than the corrected rate, binaries 3 times commoner, noise 1.5 times larger.

## What to say in public
- Y: below 1% that it is not a planet in this system; below 5% that it is not a planet of this star.
- Z: below 1% and below 10%.
- X: above 90% that it is not a planet of this star.
The 1% is set by judgement (unmodelled systematics, priors uncertain by 10 or more), not by the calculation. Do not quote 1e-5 or smaller.
Neither Y nor Z is "validated" under the usual <1% FPP rule in its strict form, until high-resolution imaging removes the unseen-companion case.
