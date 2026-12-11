# Manuscript formalization

The [revised methodology paper](../papers/methodology/Open-Space_Manuscript_Revised.tex) is a historical account of commit [38f8a49](https://github.com/dovvnloading/Open-Space/commit/38f8a49f3fb08262461101d014bac4594fb84db1). Its [pre-submission audit](../papers/methodology/Open-Space_Validation_Report.md) describes the separately recomputed observational evidence. This extension supplies exact, kernel-checkable claims over the same deposited records. It is not a proof of the entire paper, of the Python transcription, or of the physical hypotheses.

From the repository root, with Lean 4.19.0 (the pinned toolchain) and Python 3.10+:

```sh
bash formal/check.sh
bash formal/manuscript_check.sh
python papers/methodology/openspace_audit_v2.py .
```

The second command checks the additional manuscript certificates alone; the first includes the repository's original formal checks. The Python command needs the historical Git commit available (a full checkout or `git fetch --filter=blob:none --no-tags --depth=1 origin 38f8a49f3fb08262461101d014bac4594fb84db1`). The generator uses current file bytes only when their Git blob hash matches the pinned input; otherwise it reads the historical blob. A missing or different blob fails closed. No astronomical downloads or mathlib are required for the Lean checker.

| Manuscript statement | Lean theorem | Exact inputs and limits |
| --- | --- | --- |
| 249 classified statements (107, 46, 20, 27, 49) | `manuscriptCatalogExact` | Extracted labels in pinned README; no discovery count or priority. |
| NICER +69.184 s and 843/944, source exclusion and paired counts | existing `nicerClockOffset`, `nicerCatalogExact` | Existing certificates remain in the original checker. |
| NICER 1132 rows, 159 observation groups, 120/121 positive medians, 783 four-window rows and their four sums | `manuscriptNICERExact` | All four integer counts or absent values; grouping by validated observation ID; median sign uses exact integer order statistics. No significance or event-level independence. |
| MeerKAT 649/693 outside, 673 beyond 5 arcmin, odd-sample middle rank 88.77600 arcmin, maxima 179.97642 arcmin and 0.02545 arcsec | `manuscriptMeerKATExact`, `manuscriptRoundedMembershipStable` | Exact scaled deposited distances, projected coordinates and dimensions; all footprint flags reproduced from rounded coordinates and no coordinate within one millipixel of an edge. General lemma applies under the stated rounding bound. No proof of spherical projection, native data, or absolute astrometry. |
| SDSS 24 galaxies across 3 visits, seven of eight predictions recurring, 65/173 baseline hits, controls 0/172 and 0/175, 65 residual misses and sign agreement | `manuscriptSDSSExact`, `manuscriptSDSSPerPrediction` | Individual outcome rows, visit and object IDs and residual signs; strict-mask outcomes and exact one-to-one join checked. No proof of detector implementation or model validity. |
| Gaia benchmark 364 → 235 → 31 → 2 → 2, no stage violations; recovery 0.0085 rounded | `manuscriptGaiaBenchmarkExact`, `manuscriptGaiaRecoveryRounded` | Exact stage flags and rational rounding bound, not population completeness. |
| Gaia 675 distinct configurations, imaging outcomes 344/242/80/9, 7 light+model, 5 anchored, 1 unlisted | `manuscriptGaiaConfigurationsExact` | Deposited configurations; no proof of lens identity or classification. |

The source [Manuscript.lean](OpenSpace/Manuscript.lean) specifies how to aggregate encoded rows. The [generator](manuscript_generate.py) validates and transcribes the pinned CSV and JSON inputs into an ephemeral Lean file. Each small block has a proposed Python summary that Lean independently checks by reduction; the aggregate target is frozen separately from the Python calculation. IDs, row parsing, units, joins and data provenance remain trusted adapter responsibilities.

The checker requires Lean's kernel to accept the theorems, warnings as errors, [axiom auditing](manuscript_axioms.py) (no axioms for exact certificates, standard Lean foundations only for the general lemma), and six negative controls. Each negative control changes one valid in-memory record before generating a case-specific certificate and must fail on a false proposition; original committed inputs are untouched. No `sorry`, custom axioms or `native_decide` are permitted. A green run of the exact revision is required before describing these certificates as checked; code alone is not a certificate of success.

Source of truth for the historical claim values: the manuscript, its audit receipt and the frozen vectors in the generator. Archive revisions after the manuscript require a separate review, not silent updating of the targets. Outstanding independent observational reproduction, expert review and author approval remain unchanged.
