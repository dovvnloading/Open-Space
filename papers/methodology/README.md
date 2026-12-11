# Open-Space: Evidence-Centered, Reproducible Archival Astronomy with AI-Assisted Investigation

**Matthew Wesney — revised 11 December 2026; manuscript for author approval.**

This directory preserves the project-wide methodology manuscript and its pre-submission numerical audit. The paper studies the evidence and software archive at historical revision [38f8a49](https://github.com/dovvnloading/Open-Space/commit/38f8a49f3fb08262461101d014bac4594fb84db1), not a changing count of claims at HEAD. Neither inclusion here nor a successful numerical check constitutes peer review, independent telescope-data reproduction, or a claim that the article has been accepted.

- [Editable LaTeX manuscript](Open-Space_Manuscript_Revised.tex)
- [Pre-submission validation report](Open-Space_Validation_Report.md)
- [Numerical audit receipt](Open-Space_Audit_Receipt.json)
- [Read-only reproducibility audit](openspace_audit_v2.py)

## Publication and verification

Start with the [verification record and reviewer instructions](VERIFICATION.md). The current author copy clarifies NICER sample membership and the order of the time conversion, dates the MeerKAT index snapshot and adds survey references. The historical validation report and numerical receipt describe earlier copies. The original audit and all evidence files remain unchanged.

From the repository root, with the historical Git revision available:

```sh
python papers/methodology/openspace_audit_v2.py --self-test
python papers/methodology/openspace_audit_v2.py .
python papers/methodology/check_nicer_sample.py .
```

To build the PDF, use a TeX installation with pdfLaTeX, geometry, fontenc, lmodern, microtype, amsmath, booktabs, tabularx, array, hyperref, natbib, fancyhdr and enumitem. From this directory:

```sh
pdflatex -halt-on-error -interaction=nonstopmode Open-Space_Manuscript_Revised.tex
pdflatex -halt-on-error -interaction=nonstopmode Open-Space_Manuscript_Revised.tex
```

The compiled PDF is regenerated from the exact source rather than committing a binary from the review environment. Before submission, the author must approve the paper, complete author details and declarations, arrange independent original-data replay and specialist review as appropriate, and confirm journal formatting and a durable archival DOI.

## Formal claims

The [Lean manuscript extension](../../formal/MANUSCRIPT.md) links the paper's numeric statements to row-level exact certificates at the pinned revision. Run `bash formal/check.sh` from the repository root. Check the workflow result for the actual revision before claiming kernel verification; the proof scope does not include raw observational data or scientific interpretation.

## Reproduction receipts and PDF build

- [Lean verification receipt](Lean_Verification_Receipt.md) records the successful exact-revision kernel and negative-control checks.
- [Methodology manuscript audit and PDF workflow](https://github.com/dovvnloading/Open-Space/actions/workflows/methodology-manuscript.yml) runs the independent audit and builds a downloadable PDF as a workflow artifact. A CI-produced PDF is a rebuild of the source, not necessarily byte-identical to a locally compiled PDF. The original numerical audit receipt remains unchanged.
