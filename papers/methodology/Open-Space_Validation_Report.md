# Open-Space manuscript — pre-submission validation report

**Review date:** 11 December 2026  
**Manuscript:** Open-Space: Evidence-Centered, Reproducible Archival Astronomy with AI-Assisted Investigation (revised)  
**Repository:** https://github.com/dovvnloading/Open-Space  
**Pinned commit:** `38f8a49f3fb08262461101d014bac4594fb84db1` (7 December 2026; also main HEAD when checked)  
**Review disposition:** Principal deposited-data numerical claims independently recomputed and consistent. Manuscript revised. Author approval, full original-data replay, and independent expert scrutiny remain outstanding. This is an AI-assisted pre-submission audit, not peer review, certification or a guarantee of acceptance.

## Repository review addendum (11 December 2026)

The original review below records the initial manuscript-production environment; its statements about unexecuted local checks and unmodified repository files refer to that earlier session, not the current PR. At source revision [`2b6264b`](https://github.com/dovvnloading/Open-Space/commit/2b6264b033c0fc89df4b2daa4adf1ea4b7ca812c), all six PR workflows succeeded. In particular, the [methodology audit and PDF workflow](https://github.com/dovvnloading/Open-Space/actions/runs/48814570356) replayed the Python audit on the eight pinned Git blobs and compiled the PDF, and the [Lean workflow](https://github.com/dovvnloading/Open-Space/actions/runs/48814570538) passed the original and extended formal checks. The deposited-data replay and PDF compilation therefore have observed CI evidence; a full local/native-observation replay and independent expert review still remain outstanding.

The repository copyedit clarifies SDSS recurrence, strict-mask coverage (10 hits, 35 misses, 147 unsearchable), residual qualification and the lack of propagated model uncertainty; updates the manuscript's descriptions of CI and the formal extension; and notes the January 2027 issue assignment of the Xie et al. article (available online in 2026). No numerical targets, evidence files or proof code were changed. This is repository review, not approval for journal submission. The original numerical receipt remains unchanged. The source should be rebuilt on the copyedited revision and its own CI results checked.

For reproduction, run the companion audit and extended Lean checker from the manuscript-bearing checkout, with the historical commit available via the documented fetch; the historical checkout itself does not contain the new manuscript extension. The PDF listed in section 7 was the original review deliverable; in the repository it is generated as a CI artifact rather than tracked as a binary.

## 1. Review procedure and decision

The original LaTeX/PDF was reviewed against the pinned repository documentation, code, eight deposited evidence files, GitHub Actions records, and public primary literature and catalog documentation. A separate JavaScript implementation, run against repository-served CSV/JSON records in the review session, recomputed the selected results without importing the original investigation code. The geometry audit also derived coordinates directly from the extracted header parameters using a three-dimensional orthographic/SIN projection. These inputs are **derived evidence**, not newly retrieved native telescope files.

The manuscript is intentionally a project-wide report on research practice and software, not a paper announcing 249 discoveries, a general test of agent intelligence, or a claim of archive-wide observational completeness. The audit selected four illustrative cases retrospectively. The review identifies no contradiction in the principal checked aggregates. It does not establish discovery priority, validity of all upstream data, or the scientific validity of every repository entry.

The revised 10-page PDF was compiled twice with pdfLaTeX. All 21 bibliography keys are cited and resolve locally. The bibliography includes actual, externally checked publications and public data-product documentation; this is a metadata and relevance check, not an exhaustive assessment of every paper's results or every possible precedent. The revised paper remains a generic article format pending a chosen journal's author template.

## 2. Numerical cross-checks performed

| Claim | Recomputed result | Scope of validation |
| --- | --- | --- |
| Catalog composition | 107 measured, 46 candidates, 20 predictions, 27 corrections, 49 null results; total 249 | Counted labeled README bullets; not independent discoveries. |
| NICER row count | 1,132 unique observation/burst keys in 159 observation IDs | Deposited window ledger; original paper states 1,130 bursts. Difference is explicitly unresolved. |
| NICER paired comparison | 944 eligible; 843 wins, 1 tie, 100 losses; 115,351 vs 274,146 counts | Window-level counts, not independent photons or independent statistical trials. |
| NICER dominant-source exclusion | 146 eligible; 145 wins, 0 ties, 1 loss; 809 vs 8,258 counts | Excluding SGR 1935+2154, not a new data acquisition. |
| NICER per-observation check | 120/121 eligible observations with positive median paired difference | Recomputed by observation grouping. |
| NICER four-offset control | Same 783 rows; −69.184 s: 111,312; 0 s: 110,282; +69.184 s: 252,152; +138.368 s: 102,009 | Same-coverage comparison. No new significance calculation. |
| MeerKAT | 693 headers and coordinate rows, 649 outside (93.7%); 673 beyond 5 arcmin | Recomputed forward projection; zero inside/outside discrepancies. |
| MeerKAT angular separation | Median 88.77600486696 arcmin; maximum 179.97641792483 arcmin | Recomputed using vectors and atan2 of cross/dot products. |
| MeerKAT rounded table | Max angular center difference 0.00002467116 arcsec; max offset error 0.00000499701 arcmin; max listed pixel error 0.00049990539 pixel; max empirical residual table error 0.00000499572 arcsec | Agreement with stored rounding, not absolute astrometric precision. All headers supported diagonal zero-rotation SIN, all listed positions on the near hemisphere. |
| MeerKAT empirical model | Maximum separation from reflected-linear indexed coordinate 0.0254492264 arcsec | Independently recomputed from extracted headers; not the source software diagnosis. |
| SDSS | 24 unique objects, 3 visits, 192 pairs; 65 hits, 108 misses, 19 unsearchable; 7/8 recurrence | Recounted every individual record, not simply the published summary. |
| SDSS shifted controls | −1200 km/s: 0 hits, 172 misses, 20 unsearchable; +1200 km/s: 0 hits, 175 misses, 17 unsearchable | Different coverage denominators retained. |
| SDSS strict masks | 10 hits, 35 misses, 147 unsearchable | Secondary readout; no claim of uniform sensitivity. |
| SDSS residuals | All 65 linked one-to-one to original hits, all 65 model contrasts same sign; 65 misses; zero extra, missing, or duplicate residual keys | Residual classification read from deposited results, not rerun from spectra. |
| Gaia known lens benchmark | 364 unique known lenses; 235 eligible, 31 passed Gaia, 2 passed light/model and quasar anchor; zero stage-order violations | Observed recovery in this benchmark only: 0.851%. |
| Gaia configuration ledger | 675 unique image configurations; 344 without robust extended light, 242 inconclusive, 80 unavailable, 9 extended; 7 pass light/geometry; 5 anchored; 1 unlisted anchored | Recounted ledger, not independent image review; project's individual review leaves that final system inconclusive. |

The Gaia original 174,737-field parent count, NICER independent Fermi coincidences, original ephemeris and photon calculations, MeerKAT independent radio-pixel control and original FITS bytes, SDSS original fits and threshold assignments, and Gaia individual classification decisions are reported by the project. They were not all newly reconstructed in this audit.

### SDSS recurrence detail

| ID | Hits | Covered | Visits with hits |
| --- | ---: | ---: | ---: |
| G01 | 12 | 24 | 3 |
| G02 | 7 | 24 | 2 |
| G03 | 10 | 10 | 3 |
| G04 | 11 | 22 | 3 |
| G05 | 11 | 21 | 3 |
| G06 | 8 | 24 | 3 |
| G07 | 4 | 24 | 2 |
| G08 | 2 | 24 | 1 |

## 3. Input provenance

Files were requested at the pinned commit through the connected GitHub repository. GitHub returned these blob identifiers. The supplementary Python script will recompute and compare Git blob hashes from local bytes; that full local execution has not yet occurred.

| Repository path | Git blob SHA-1 |
| --- | --- |
| `README.md` | `14fa4dedf38c31fa78690101b96f74045a2a8e86` |
| `results/nicer-magnetar-microbursts/catalog-clock/windows.csv` | `0d4e703553eac3535400773c0a5a0c64a4443302` |
| `results/smgps-image-astrometry/headers.csv` | `5dc33be8f798a738cf52325165d9e168da04ab99` |
| `results/smgps-image-astrometry/coordinates.csv` | `de0dfe06bedf5717114c369e8d40013d279b16cf` |
| `results/holdout.json` | `4ecdc32b16d66fdcd0c3b3e51e63955f903cb798` |
| `results/template-residuals.json` | `8b34c075f22eb2d42323e8db91801437b6f04090` |
| `results/gaia-fpr-quasar-lenses/evidence/secondary/known_recovery_either_aperture.csv` | `dd3801b9776d004a12dc71723f8837357d0dd045` |
| `results/gaia-fpr-quasar-lenses/evidence/secondary/unique_science_configurations.csv` | `5931bff102fdf498ca886a234ccea8afdf081cd3` |

## 4. Historical CI versus new execution

The repository's GitHub API showed exactly two push workflow runs for the pinned SHA:

- [Verify claims, run 47838373657](https://github.com/dovvnloading/Open-Space/actions/runs/47838373657): success, 7 December 2026. The [catalog/checksum/numerical-claim job](https://github.com/dovvnloading/Open-Space/actions/runs/47838373657/job/146695212943) succeeded. The [conditional result replay](https://github.com/dovvnloading/Open-Space/actions/runs/47838373657/job/146695215745) was skipped (workflow excludes push events).
- [Research checks, run 47838373946](https://github.com/dovvnloading/Open-Space/actions/runs/47838373946): success, 7 December 2026. Jobs for Python [3.10](https://github.com/dovvnloading/Open-Space/actions/runs/47838373946/job/146695212751) and [3.12](https://github.com/dovvnloading/Open-Space/actions/runs/47838373946/job/146695213328) succeeded. The workflow installs archive dependencies, runs the unittest suite, offline pilot and 12-seed benchmark.
- [Initial Lean 4 workflow](https://github.com/dovvnloading/Open-Space/actions/runs/45648185212) is linked as successful by `formal/README.md`. The pinned toolchain is `leanprover/lean4:v4.19.0`. A new Lean run on the exact manuscript revision was not performed or observed in the two push workflows above.

The new manuscript audit was run in a separate execution environment against the eight connector-served records, as described in section 2. The supplementary `openspace_audit_v2.py` passed Python syntax compilation and its synthetic self-test (geometry, outside flag, paired counts, duplicate and stage-order negative controls). It has not been run on the full real checkout: Git network resolution failed in the local document-generation environment and Lean is not installed there. These constraints do not negate the deposited-data calculations, but they preclude claiming a fresh end-to-end reproduction. No repository files or workflows were modified or triggered.

## 5. Literature, scientific interpretation, and revisions

- Original NICER paper: [Chu et al. 2026](https://doi.org/10.3847/1538-4365/ae5655), ApJS 284, 25. Checked article metadata and Figure 3's printed TDB labels, as well as reported burst count of 1,130. Time conventions checked against [Rots et al. 2015](https://doi.org/10.1051/0004-6361/201424653) and [NIST historical leap seconds](https://www.nist.gov/pml/time-and-frequency-division/time-services/leap-second-and-ut1-utc-information). The paper now separates conventional TT(TAI)−UTC = 69.184 s from the precise TT/TDB conversion and from the unproven cause of the offset.
- MeerKAT: verified [Anderson et al. 2025](https://doi.org/10.1051/0004-6361/202451038), [SARAO release (2024)](https://doi.org/10.48479/0n8c-5q84), [VizieR 693-row list](https://cdsarc.cds.unistra.fr/viz-bin/w/VizieR-3?-source=J%2FA%2BA%2F693%2FA247%2Flist), [FITS WCS reference](https://doi.org/10.1051/0004-6361:20021327) and [NVSS](https://doi.org/10.1086/300337). SARAO explicitly applies CC BY-NC 4.0; the project's MIT license does not extend to those files. Corrected the dataset author/date and replaced the unconfirmed VizieR-specific DOI with the directly verified catalog-documentation link. VizieR's column definitions independently confirm the values are labeled image centers.
- SDSS: [DR17 official release citation](https://www.sdss4.org/science/data-release-publications/) confirms Abdurro'uf et al. (2022), ApJS 259, 35, DOI `10.3847/1538-4365/ac4414`; the pinned holdout protocol supplies the operational recurrence rule, score 6 and ±150 km/s tolerance. The text now reports missing coverage explicitly and does not equate model subtraction with absence of real features.
- Gaia: verified the [Focused Product Release publication](https://doi.org/10.1051/0004-6361/202347273), A&A 685, A130 (2024). The manuscript now gives the configuration funnel and unavailable/inconclusive imaging, while making the low benchmark recovery explicit. A lens candidate has not been independently classified in this review.
- Reproducibility/software: bibliographic metadata checked for [Sandve et al.](https://doi.org/10.1371/journal.pcbi.1003285), [FAIR](https://doi.org/10.1038/sdata.2016.18), [Astropy](https://doi.org/10.3847/1538-4357/ac7c74) and [Lean 4](https://doi.org/10.1007/978-3-030-79876-5_37). Added [IVOA provenance model](https://www.ivoa.net/documents/ProvenanceDM/) and [DALiuGE reproducibility tenets](https://doi.org/10.1016/j.future.2024.107684).
- Closely related AI systems now cited: [The AI Scientist](https://doi.org/10.1038/s41586-026-10265-5), [ScienceAgentBench (ICLR 2025)](https://proceedings.iclr.cc/paper_files/paper/2025/hash/f12b4df26344f3be803c06b555252efe-Abstract-Conference.html), [Xie et al., Astronomy and Computing (2026)](https://doi.org/10.1016/j.ascom.2026.101184), and [ASTRA (2026)](https://doi.org/10.1093/rasti/rzag088). This is an important revision: related systems already use deterministic tools and astrophysical validation. Open-Space's distinctive focus is claim-level evidence records and a varied case archive; the paper no longer risks implying those general ideas are unique. No head-to-head performance or priority claim is made.
- The software citation is grounded in `CITATION.cff` and the pinned Git commit. No fabricated affiliation, funding, conflict declaration, ORCID or Zenodo DOI was inserted.

## 6. Remaining submission gates

**Preferred scope:** a report on practice in *Astronomy and Computing*. The [journal description](https://shop.elsevier.com/journals/astronomy-and-computing/2213-1337) explicitly welcomes reports of positive and negative outcomes in astronomical computing. It also expects familiarity with prior work and sustainable data/code links. The manuscript is not yet adapted to a specific submission template. A more ambitious research-methods claim would require a controlled comparative evaluation.

1. **Run the reproducibility commands on the pinned checkout** and preserve logs, exact dependency versions, exit codes and warnings. The full repo is large; use an existing local clone if available. The supplement checks pinned blobs directly and does not change the checkout. Install dependencies as described in the repository; do not treat warnings or skipped steps as passed scientific tests.

   ```sh
   git checkout --detach 38f8a49f3fb08262461101d014bac4594fb84db1
   python -m pip install '.[archive]' numpy pandas scipy matplotlib
   python /path/to/openspace_audit_v2.py . --output audit-local.json
   python -m unittest discover -s tests -v
   python -m open_space pilot
   python -m open_space benchmark --seeds 12
   python -m open_space.verify --report verification.md --json verification-ledger.json
   python -m open_space.verify --checks replay --replay-timeout 120 --replay-jobs 4 --report replay.md --json replay-ledger.json
   # Install the pinned Lean toolchain before this command:
   bash formal/check.sh
   ```

   Follow the [NICER raw-data replay](https://github.com/dovvnloading/Open-Space/blob/38f8a49f3fb08262461101d014bac4594fb84db1/results/nicer-magnetar-microbursts/catalog-clock/README.md), [MeerKAT audit and archive re-fetch](https://github.com/dovvnloading/Open-Space/blob/38f8a49f3fb08262461101d014bac4594fb84db1/results/smgps-image-astrometry/README.md), [SDSS holdout and template-subtraction replay](https://github.com/dovvnloading/Open-Space/blob/38f8a49f3fb08262461101d014bac4594fb84db1/docs/HOLDOUT_RESULTS.md), and [Gaia lens investigation](https://github.com/dovvnloading/Open-Space/blob/38f8a49f3fb08262461101d014bac4594fb84db1/results/gaia-fpr-quasar-lenses/README.md). Have an independent domain reviewer check interpretation and original-source provenance, especially the two catalog corrections. A full archive reanalysis is distinct from the offline replay.
2. **Author verification and declarations.** Confirm authorship and contributors, affiliation/contact/ORCID, funding and competing interests; review and revise the manuscript in your own scientific judgment. Elsevier's [AI policy](https://www.elsevier.com/about/policies-and-standards/generative-ai-policies-for-journals) requires disclosure and author accountability. No claim that the author has already reviewed or approved the text is made. Record the roles, tools/models and human oversight for the project and paper. Retain the AI disclosure; adapt it to the chosen journal only after the author performs the review.
3. **Archive and credit.** Archive a versioned release or a lightweight evidence bundle with an appropriate permanent identifier (e.g., Zenodo DOI), respecting third-party licenses. Provide access to the selected evidence and reproducible environment. Add the applicable official [SDSS-IV acknowledgment](https://www.sdss4.org/collaboration/citing-sdss/) and survey-specific credits/technical citations; review all original data use and author contributions. The SARAO archive's CC BY-NC 4.0 terms require particular care if redistributing its images. Confirm upstream correction/erratum status with catalog maintainers and original authors before making priority or adoption claims.
4. **Final literature and venue review.** Perform an author-led ADS/bibliographic and discovery-priority review, choose the journal article type, apply its required format and declarations, and check the final source/PDF. The supplied article is a rigorous revised draft, not an accepted or externally certified manuscript.

## 7. Package contents

- `Open-Space_Manuscript_Revised.pdf`: revised manuscript for author approval.
- `Open-Space_Manuscript_Revised.tex`: editable LaTeX source.
- `Open-Space_Validation_Report.md`: this detailed review record.
- `Open-Space_Audit_Receipt.json`: structured results recorded from the second repository-data audit (not a local full-checkout execution log).
- `openspace_audit_v2.py`: supplementary offline local-checkout audit implementation; syntax and fixture self-tests passed.

Keep this report and receipt separate from the manuscript when submitting; use them to prepare the supplementary material and author response. Do not submit the draft until you are satisfied with the remaining checks.
