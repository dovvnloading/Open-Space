# Methodology paper verification record

**11 December 2026 · Author review copy**

The paper describes a workflow for keeping the evidence behind a claim open to inspection. The four cases were selected retrospectively. The catalog contains 249 labeled statements. Several can describe the same observations.

## What has been checked

| Record | Scope |
| --- | --- |
| [Evidence at 38f8a49](https://github.com/dovvnloading/Open-Space/commit/38f8a49f3fb08262461101d014bac4594fb84db1) | Historical input to the paper. The audit checks the Git identities of eight files before counting or projecting rows. |
| [Reviewed manuscript at 205c22d](https://github.com/dovvnloading/Open-Space/commit/205c22d52b4a7b300698eecae38fd1e18b368caf/checks) | All six PR workflows passed, including the [numerical audit and PDF](https://github.com/dovvnloading/Open-Space/actions/runs/48818764103) and [Lean](https://github.com/dovvnloading/Open-Space/actions/runs/48818764013). [PR 228](https://github.com/dovvnloading/Open-Space/pull/228) merged as [0be823d](https://github.com/dovvnloading/Open-Space/commit/0be823d09fd0955f61bb3074d91517c03dbe7e1d). |
| Current author copy | The deposited-data audit and a separate NICER sample check ran locally on the pinned Git objects. The new count comparison is a Python check. It has no new Lean certificate. For this revision use its own CI results. |

Use Python 3.10 or newer and Git from the manuscript checkout. In a shallow clone, first fetch the historical revision if missing.

```sh
set -eu
rev=38f8a49f3fb08262461101d014bac4594fb84db1
git cat-file -e "$rev^{commit}" 2>/dev/null || git fetch --no-tags --depth=1 --filter=blob:none origin "$rev"
python3 -B papers/methodology/openspace_audit_v2.py --self-test
python3 -B papers/methodology/openspace_audit_v2.py .
python3 -B papers/methodology/check_nicer_sample.py .
```

For the formal checks, use the [pinned Lean setup](../../formal/MANUSCRIPT.md) and run `bash formal/check.sh` in the manuscript checkout. The certificates establish statements about encoded records. Acquisition, parsing and scientific interpretation remain separate review tasks.

## NICER timing and sample definition

[Chu et al., Table 1](https://arxiv.org/pdf/2512.12291v3#page=3) reports 1,130 bursts, including 865 from SGR 1935+2154. The [deposited ledger](../../results/nicer-magnetar-microbursts/catalog-clock/windows.csv) contains 1,132 distinct observation and burst-number keys, including 867 for that source. The other source counts agree individually. The published counts were transcribed by hand into [the sample check](check_nicer_sample.py). A reviewer should check the transcription against the paper.

Entries 208 and 209 in observation 3020560101 share a start at the recorded millisecond precision but have different durations. A common timestamp alone cannot explain the two-row difference. Keep both entries. Compare the [original table fingerprint](../../results/nicer-magnetar-microbursts/inputs.json) with the version used for the article and ask the catalog team about selection or revision history.

The two Figure 3 observations, 1020240141 and 5505010502, have blank unshifted narrow counts. Their shifted counts are 8 and 33. Neither belongs to the 944 eligible pairs. A blank indicates missing coverage. Zero is a measured count.

## Original-data review to arrange

Use a fresh disposable checkout at the historical revision for the commands below. The radio scripts write CSVs. Keep any changed output and distinguish an archive update from a computational mismatch. These are proposed replays of project code. A specialist should also make a separate implementation or use a different reduction.

### NICER

Use NumPy and Astropy. From the repository root, run the [archival comparison](../../results/nicer-magnetar-microbursts/catalog-clock/README.md) in a new cache.

```sh
set -eu
cd results/nicer-magnetar-microbursts/catalog-clock
work=$(mktemp -d)
python3 measure.py "$work/cache" "$work/windows.csv" --download
cmp windows.csv "$work/windows.csv"
python3 summary.py
```

The summary reads the committed ledger, so the comparison must succeed first. Check the event and orbit digests, time references, good-time intervals, PI channels 50–800 inclusive, and target positions. Invert the nominal barycentric time first and apply offsets in spacecraft seconds. In the population test, look for 843 gains, one tie and 100 losses. For spot checks use 0020040102 (44 to 84) and 2020420105 (156 to 124). Separately reconstruct the Figure 3 epochs with an independent clock pipeline. Agreement on window counts cannot locate an error in the original pipeline.

### MeerKAT

Use NumPy and Astropy, including WCSLIB. From the root of another clean copy, run the [image-index checks](../../results/smgps-image-astrometry/README.md).

```sh
set -eu
cd results/smgps-image-astrometry
sha256sum -c SHA256SUMS
python3 harvest.py
python3 audit.py
python3 check_wcslib.py
git diff --exit-code -- headers.csv coordinates.csv
```

Compare the 15 November 2026 VizieR snapshot with a fresh retrieval by filename. Independently read the original FITS headers, compute each geometric center and project the archived listed position through the full WCS. In zero-based pixel coordinates check both axes against inclusive bounds from −0.5 to N−0.5. Report disagreements by filename. The deposited result is 649 of 693 outside and a median separation of 88.776 arcmin. A live index may have changed.

### SDSS and Gaia

- Follow the [frozen SDSS protocol](../../protocols/HOLDOUT_V1.md) and [holdout report](../../docs/HOLDOUT_RESULTS.md). Recheck 65 hits in 173 searchable pairs, 19 unsearchable pairs and 10 hits in 45 strict-mask pairs. The same-spectrum model can absorb real features. An independent fit or repeat exposure would test that limitation.
- Rebuild the [Gaia benchmark](../../results/gaia-fpr-quasar-lenses/README.md) with both apertures, deduplicate before counting, and report the progression of 364 known lenses to 235 eligible, 31 passing Gaia cuts and two recovered. Keep unavailable and inconclusive images separate. This sample cannot establish population completeness.

## Before sending

- [ ] Record the reviewer, date, code revision, archive versions, software versions, command log and mismatches for each replay. Distinguish project-code replay from independent analysis. Preserve unresolved differences in the paper.
- [ ] Confirm the author list, contributions, contact information, survey credits, funding, interests and AI use. Obtain author approval of the exact final PDF.
- [ ] Check third-party rights before archiving. The [SARAO release](https://doi.org/10.48479/0n8c-5q84) carries CC BY-NC 4.0. Keep its terms separate from the software license. Archive the approved version with its own identifier and checksums.
- [ ] Verify the selected venue's requirements, update the availability statement and rebuild the final source twice. Record any submission separately from repository integration.
