# Open-Space: Tracking Evidence and Exclusions in Reproducible Archival Astronomy

**Matthew Wesney — revised 12 December 2026 for author review.**

This directory preserves the project-wide methodology manuscript and its pre-submission numerical audit. The paper studies the evidence and software archive at historical revision [38f8a49](https://github.com/dovvnloading/Open-Space/commit/38f8a49f3fb08262461101d014bac4594fb84db1), not a changing count of claims at HEAD. Neither inclusion here nor a successful numerical check constitutes peer review, independent telescope-data reproduction, or a claim that the article has been accepted.

- [Editable LaTeX manuscript](Open-Space_Manuscript_Revised.tex)
- [Pre-submission validation report](Open-Space_Validation_Report.md)
- [Numerical audit receipt](Open-Space_Audit_Receipt.json)
- [Read-only reproducibility audit](openspace_audit_v2.py)

## Publication and verification

Start with the [verification record and reviewer instructions](VERIFICATION.md). The report on practice now includes checks against the NICER electronic catalog and six cleaned-event visits, all 693 MeerKAT headers and 24 SDSS spectra, and a reconstruction of the Gaia benchmark matches. The new checks have a different scope from the original eight-file audit. The historical validation report and numerical receipt describe earlier copies. The audit now pairs the two SDSS mask outcomes for every observation and prediction. The NICER check verifies each flash date by observation identifier. The [historical audit](https://github.com/dovvnloading/Open-Space/tree/c7c95c13ef4869153d244aecc31b02649123d546/papers/methodology), receipts and eight input files remain available at their pinned revisions.

From the repository root, with the historical Git revision available:

```sh
python papers/methodology/openspace_audit_v2.py --self-test
python papers/methodology/openspace_audit_v2.py .
python papers/methodology/check_nicer_sample.py .
```

To build the PDF, use pdfLaTeX with the Elsevier elsarticle class (texlive-publishers), geometry, fontenc, lmodern, microtype, amsmath, booktabs, tabularx, array, hyperref, natbib and enumitem. Run from this directory until references stabilize.

```sh
pdflatex -halt-on-error -interaction=nonstopmode Open-Space_Manuscript_Revised.tex
pdflatex -halt-on-error -interaction=nonstopmode Open-Space_Manuscript_Revised.tex
```

The compiled PDF is regenerated from the exact source rather than committing a binary from the review environment. This public build omits personal correspondence and author-specific declarations. Use the private author copy for the final journal review. The [verification record](VERIFICATION.md) distinguishes tested archive products, untested steps and remaining publication decisions.

## Additional checks

The [NICER recount](check_nicer_events.py) and [Gaia cross-match](check_gaia_matches.py) use the pinned historical Git objects and additional astronomy libraries. The recount can download the publisher table and six pairs of cleaned-event and orbit files and validates them against the recorded hashes. The Gaia check is offline. See the [commands and observed results](VERIFICATION.md) for these and the separate SDSS and MeerKAT replays.

## Formal claims

The [Lean manuscript extension](../../formal/MANUSCRIPT.md) links the paper's numeric statements to row-level exact certificates at the pinned revision. Run `bash formal/check.sh` from the repository root. Check the workflow result for the actual revision before claiming kernel verification; the proof scope does not include raw observational data or scientific interpretation.

## Reproduction receipts and PDF build

- [Lean verification receipt](Lean_Verification_Receipt.md) records the successful exact-revision kernel and negative-control checks.
- [Methodology manuscript audit and PDF workflow](https://github.com/dovvnloading/Open-Space/actions/workflows/methodology-manuscript.yml) runs the independent audit and builds a downloadable PDF as a workflow artifact. A CI-produced PDF is a rebuild of the source, not necessarily byte-identical to a locally compiled PDF. The original numerical audit receipt remains unchanged.
