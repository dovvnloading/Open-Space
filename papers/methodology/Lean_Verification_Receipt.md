# Lean formalization verification receipt

- Historical manuscript data revision: `38f8a49f3fb08262461101d014bac4594fb84db1`.
- Formalization source revision: [087fdf56f5e01373a2e22d81faa813fefeb73bfe](https://github.com/dovvnloading/Open-Space/commit/087fdf56f5e01373a2e22d81faa813fefeb73bfe).
- [Successful Lean mathematical certificates run](https://github.com/dovvnloading/Open-Space/actions/runs/48813832071) (11 December 2026, push event, Lean 4.19.0).
- [Certificate job log](https://github.com/dovvnloading/Open-Space/actions/runs/48813832071/job/150084050212).

The job checked the existing 23 exported theorems (14 exact, axiom-free) and their three altered-evidence negative controls. It also checked the nine new exported manuscript theorems (eight exact, axiom-free; one general theorem uses the standard Lean foundational axioms) and six new altered-evidence negative controls: catalog, NICER, MeerKAT, SDSS, Gaia benchmark and Gaia configurations. All nine negative controls rejected the false propositions. The first attempted implementation failed the warnings-as-errors linter on a redundant hypothesis; that hypothesis was removed, and the corrected revision passed. The successful run is evidence of kernel checking on that exact revision, not a guarantee of subsequent revisions.

See the [claim-to-proof map](../../formal/MANUSCRIPT.md) for individual propositions, data units and the trusted-input boundary. No assertion is made that these certificates establish the observational validity, priority, causation, selection completeness or scientific interpretation of the findings. The original [review report](Open-Space_Validation_Report.md) is preserved with a subsequent repository-review addendum; author approval for journal submission and independent original-observation replay remain outstanding.

The [manuscript build and audit workflow](https://github.com/dovvnloading/Open-Space/actions/workflows/methodology-manuscript.yml) independently runs the pinned Python audit and builds a PDF from the exact committed LaTeX. Consult the run result for those checks; this receipt records the Lean result only.
