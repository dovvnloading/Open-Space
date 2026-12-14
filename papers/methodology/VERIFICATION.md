# Methodology paper verification record

**12 December 2026 · Author review**

This is a report on practice. The catalog is a historical sample of 249 labeled statements. Several statements can use the same observations. The four cases were selected retrospectively.

## Inputs and checks

- [Historical inputs at 38f8a49](https://github.com/dovvnloading/Open-Space/commit/38f8a49f3fb08262461101d014bac4594fb84db1) include the 1 December catalog. The offline audit checks the identities of eight Git blobs before parsing them. [Original audit report](Open-Space_Validation_Report.md) and [receipt](Open-Space_Audit_Receipt.json) refer to earlier copies and are preserved.
- At [c404e18](https://github.com/dovvnloading/Open-Space/commit/c404e181f28a548f1d54a1cbdf0cc6de242d1c92), the [audit and PDF](https://github.com/dovvnloading/Open-Space/actions/runs/48829239516), [Lean](https://github.com/dovvnloading/Open-Space/actions/runs/48829239582), [research checks](https://github.com/dovvnloading/Open-Space/actions/runs/48829239556) and [claim verification](https://github.com/dovvnloading/Open-Space/actions/runs/48829239641) passed. These runs predate the new checks. [Earlier verification history](https://github.com/dovvnloading/Open-Space/blob/c404e181f28a548f1d54a1cbdf0cc6de242d1c92/papers/methodology/VERIFICATION.md)
- [Revised checks at ed1c56b](https://github.com/dovvnloading/Open-Space/tree/ed1c56bc748ff46bd49c20b22e9f69c1d02c0eb0/papers/methodology) include the SDSS transition counts, the matched G03 example and the NICER date check. The event and lens scripts use additional inputs. The [Lean certificates](../../formal/MANUSCRIPT.md) do not cover these additions, archive acquisition, the Python adapters, WCS transformations or scientific interpretation.

The 12 December replays used Windows, Git 2.44.0.windows.1, Python 3.14.0, Astropy 8.0.2, WCSLIB 8.6, NumPy 2.5.4 and SciPy 1.18.1. These were AI-assisted software checks. No independent human review or complete raw-data reduction is claimed.

Use the manuscript checkout for the following commands. Python 3.10+ and Git suffice for the first three. Run the optional source comparisons with the astronomy libraries above. Only the final command below requires network access for an empty cache.

```sh
set -eu
rev=38f8a49f3fb08262461101d014bac4594fb84db1
git cat-file -e "$rev^{commit}" 2>/dev/null || git fetch --no-tags --filter=blob:none --depth=1 origin "$rev"
python3 -B papers/methodology/openspace_audit_v2.py --self-test
python3 -B papers/methodology/openspace_audit_v2.py .
python3 -B papers/methodology/check_nicer_sample.py .
python3 -B papers/methodology/check_gaia_matches.py .
python3 -B papers/methodology/check_nicer_events.py runs/manuscript-nicer --download
```

The synthetic self-test, the eight-file audit and both NICER checks and the Gaia check exited successfully. The synthetic test checks the verifier against examples and altered inputs. Only the other checks use observational records. Run `bash formal/check.sh` in a full checkout with Lean 4.19.0 for the separate kernel check.

### NICER

The [historical claim](https://github.com/dovvnloading/Open-Space/blob/38f8a49f3fb08262461101d014bac4594fb84db1/results/nicer-magnetar-microbursts/catalog-clock/claims.json#L17-L20) checked TT minus UTC on 1 May 2020 for the second flash. Its recorded start is on 24 July 2022. Both dates yield 69.184 s, as does the first flash date, 22 November 2018. The [revised claims](https://github.com/dovvnloading/Open-Space/blob/ed1c56bc748ff46bd49c20b22e9f69c1d02c0eb0/results/nicer-magnetar-microbursts/catalog-clock/claims.json) require one row per flash observation and agreement between the stated date and the start timestamp before computing the offset. The [sample checker](check_nicer_sample.py) binds 1020240141 to 2018-11-22 and 5505010502 to 2022-07-24. It explicitly tests rejection of the 2020 substitution. The event checker already used the correct dates.

The claim evaluator passed all 17 assertions with both the historical and current declarations. In the corrected version, substituting the 2020 date or swapping the two observation IDs failed the affected assertion. This is a verification correction. The 843 gains among 944 pairs and the source table discrepancy below are unchanged.

[Chu et al., Table 1](https://arxiv.org/pdf/2512.12291v3#page=3) reports 1,130 bursts. The [publisher's electronic table](https://content.cld.iop.org/journals/0067-0049/284/1/25/revision1/apjsae5655t4_mrt.txt) contains 1,132 rows. The retrieved 194,937 bytes match the [pinned receipt](../../results/nicer-magnetar-microbursts/inputs.json), SHA-256 `c7829dc51442a2b9944c07f7cd3042c87b71fcd7032f3fd8ee1141029aa2702d`. All 1,132 rows agree with the [window ledger](../../results/nicer-magnetar-microbursts/catalog-clock/windows.csv) on source, burst number, observation ID, start and duration. Table 1 was checked against the hand transcription in [check_nicer_sample.py](check_nicer_sample.py). The only differing source is SGR 1935+2154 (865 versus 867). Bursts 208 and 209 in 3020560101 have the same start to millisecond precision and durations of 260.914 and 242.513 ms. No row was dropped. The reason for the discrepancy is unknown.

[check_nicer_events.py](check_nicer_events.py) verifies [event and orbit hashes](../../results/nicer-magnetar-microbursts/catalog-clock/inputs.csv) and reconstructs window counts from cleaned events. The purposive sample covers both Figure 3 observations, the three largest groups by number of ledger rows, and one other source. Each row supplies two window widths at four offsets. An empty cell means missing coverage and a zero is an observed count.

| ObsID | Rows | Narrow pairs | Matching cells including blanks |
| --- | ---: | ---: | ---: |
| 1020240141 | 1 | 0 | 8 |
| 5505010502 | 1 | 0 | 8 |
| 3020560101 | 348 | 323 | 2,784 |
| 5020560107 | 181 | 177 | 1,448 |
| 5576010102 | 170 | 159 | 1,360 |
| 3201810106 | 11 | 10 | 88 |
| Total | 712 | 669 | 5,696 |

The two Figure 3 events have blank unshifted narrow counts and shifted counts 8 and 33. Their first qualifying clusters occur +69.184 s relative to the printed labels at millisecond precision. The calculation shares Astropy and assumed directions with the project. It uses the built-in ephemeris, geometric light travel time, a spacecraft velocity-frame correction and a solar Shapiro term. It cannot identify a processing error or establish astrophysical origin. For all 159 visits follow the [full catalog procedure](../../results/nicer-magnetar-microbursts/catalog-clock/README.md). An independent clock pipeline and the catalog team's selection history would address different questions.

### Gaia

[check_gaia_matches.py](check_gaia_matches.py) used the deposited benchmark coordinates and field dispositions. A spherical 6 arcsec match yielded 318 associations in each of the two identical parent populations of 174,737 fields. Counting each [GraL X](https://doi.org/10.1051/0004-6361/202558049) name once gave 364 benchmark lenses, 235 eligible, 31 passing Gaia, two passing light and geometry and two anchored. Every stage flag agreed. Sorting DR3 image identifiers gave 132 and 608 unique configurations with 65 in common, a union of 675. Seven passed light and geometry, five were anchored and one lacked a prior match. This checks aggregation and matching. It does not refit the images or classify PGC 2231560.

## Archive replays at the historical revision

Use a disposable checkout of the historical revision for the next two procedures. The radio scripts write tables. Keep the original files for comparison. Use binary-preserving checkout settings and retain any discrepancy before interpreting possible archive changes.

### MeerKAT

```sh
set -eu
cd results/smgps-image-astrometry
sha256sum -c SHA256SUMS
python3 harvest.py
python3 audit.py
python3 check_wcslib.py
git diff --exit-code -- headers.csv coordinates.csv
```

The [index](https://doi.org/10.26093/cds/vizier.36930247) and all 693 [SARAO headers](https://doi.org/10.48479/0n8c-5q84) were retrieved again. Asterisks in remote filenames are invalid on Windows. In the disposable copy only, the local cache used `filename.replace("*", "%2A")` while the request and table retained the original filename. Both output files matched the recorded Git blob IDs exactly. WCSLIB reproduced the centers to 0.000025 arcsec. Of 693 listed centers, 649 were outside, with median displacement 88.776 arcmin across all files. This did not repeat the external NVSS comparison or establish absolute sky accuracy. [Original analysis](../../results/smgps-image-astrometry/README.md)

### SDSS

```sh
set -eu
python3 -m examples.fetch_holdout fetch --output runs/holdout
python3 -m open_space.holdout runs/holdout > runs/holdout.json
python3 -m examples.template_residuals runs/holdout runs/holdout.json > runs/template-residuals.json
python3 - <<'PY'
import json
from pathlib import Path
for f in ("holdout.json", "template-residuals.json"):
    if json.loads(Path("results", f).read_bytes()) != json.loads(Path("runs", f).read_bytes()):
        raise SystemExit(f + " differs")
PY
```

After retrying interrupted downloads all 24 FITS hashes, exposure lists and derived records passed the [frozen procedure](../../protocols/HOLDOUT_V1.md). Both full JSON objects equaled their deposited counterparts, including all eight predictions and the separate Ca II K control. The [holdout](../../docs/HOLDOUT_RESULTS.md) yielded 65/173 hits, 19 unsearchable, 10/45 under the strict mask and 0/65 residual hits. The control gave 10/24 and 0/10 residuals. Reuse of the same survey model can remove genuine features.

The audit pairs all 192 primary and strict outcomes by observation ID and prediction G01–G08. Of the 65 hits, 10 remain hits and 55 become unsearchable. Of the 108 covered misses, 35 remain misses and 73 become unsearchable. All 19 previously unsearchable pairs remain unsearchable. The worked example for G03 in `sdss-6498-56565-0049` has a baseline score of 8.31, missing strict coverage and a covered miss after template subtraction. The JSON records include the three core OR flags. To verify the six additional flagged pixels, run the following after the archive replay above. The indices are zero-based.

```sh
python3 - <<'PY'
from hashlib import sha256
from pathlib import Path
import json
from astropy.io import fits

records = json.loads(Path("runs/holdout.json").read_bytes())["observations"]
row, = (r for r in records if r["observation_id"] == "sdss-6498-56565-0049")
measurement, = (m for m in row["measurements"] if m["id"] == "G03")
center = measurement["primary"]["nearest_pixel"]
source = Path("runs/holdout/raw/6498-56565-0049.fits")
if sha256(source.read_bytes()).hexdigest() != row["source_sha256"]:
    raise SystemExit("SDSS source hash differs")
with fits.open(source) as hdus:
    mask = hdus["COADD"].data["or_mask"]
    flagged = [i for i in range(center - 12, center + 13) if mask[i]]
if center != 4157 or flagged != [4146, 4147, 4164, 4165, 4168, 4169]:
    raise SystemExit("Unexpected G03 center or flags")
print("G03 center", center, "flagged pixels", flagged)
PY
```

## Broader software checks and limits

The historical checkout passed the offline pilot and 12-seed benchmark. The full Windows unittest invocation reported 340 tests, one failure and 11 errors. Eight errors involved unavailable POSIX locking (`fcntl`). Two temporary Git tests and the D-drive output test passed when rerun with a D-drive temporary directory. The repository test setup exhausted memory. A separate full verification run did not produce a final report here. These local checks do not establish an archive-wide pass. Use the exact-revision Linux workflows for that comparison. The optional all-investigation replay was not run.

## Publication review

Confirm author review of the exact upload, disclosure of AI tools and roles, survey credits, and the journal's current submission fields. The public source omits private correspondence and personal declarations. For long-term preservation, prefer a versioned code release with the pinned input identifiers and retrieval instructions. Check redistribution terms before including third-party data. A durable release DOI, external specialist review and journal submission are separate from this record.
