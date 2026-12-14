# TESS: necessary-condition gate and exact evidence accounting

This extension certifies a narrow mathematical part of the
[December 13, 2026 search](../results/exoplanet-search-20261213/EXOPLANET_SEARCH.md).
It does not certify an exoplanet discovery or the observational pipeline.
The default finite certificate freezes the **original three pages**, before any
later continuation: **416 exploration TICs**, **188 measured pairs**,
**228 discovery-only cases**, and **33 numerical triggers**.

## Checked statements

| Statement | Lean theorem or generated certificate | Meaning |
| --- | --- | --- |
| Necessary discovery conditions | `signalRequiresDiscovery` | Discovery score ≥7 and ≥3 supported discovery events follow from the original two-sector requirements: scores ≥7/≥5 and at least three supported events in each sector. |
| Acquisition gate preserves triggers | `qualifiedPairForcesFetch`, `skippedCannotQualify` | With the same recorded coverage conditions and measurements, every qualifying pair passes the discovery gate. If the gate fails, no possible validation measurement can make that pair qualify. This includes vetoed triggers, before catalog or shape review. |
| Control override | `namedControlAlwaysFetched` | A named control always passes the acquisition gate. |
| Missing validation stays unmeasured | `missingValidationUnmeasured`, `missingValidationAddsOnlyUnmeasured` | Missing validation contributes to neither measured passes nor measured failures. Numeric zero and absent measurement are different encoded values. |
| Exhaustive accounting | `measurementAccounting` | For any finite outcome list, total = measured passes + measured failures + unmeasured. Both raw trigger labels contribute to measured passes in this bookkeeping; neither means a validated planet. |
| Every encoded decision | `tessBatch*RowsCorrect` | Exact score comparisons, supported-event conditions, original raw dispositions, the gate decision, acquisition status, product identity/TIC/sector associations, and positive-denominator/valid-cadence bounds agree for every deposited row. |
| Counts and original IDs | `tessBatch*Counts`, `tessCampaignCounts`, `tessExplorationTicsUnique`, `tessRepeatedControl`, `tessOutcomeCounts` | The original lists contain 416 distinct exploratory TICs; the three appearances of WASP-18's control are explicit. The expected published totals come from a separately frozen claims file, rather than the adapter recomputing both sides of an equality. |
| Sound uniqueness checks | `distinctKeysSound` | A successful finite Boolean duplicate check implies `List.Nodup`; the certificate uses this kernel-checked reflection instead of constructing a quadratic tree of separate inequality proofs. |
| Product accounting | `tessProductIdentitiesUnique`, `tessProductTotals` | Lean deduplicates the 610 source occurrences itself, retaining 606 unique product receipts, 1,207,071,360 bytes, 8,568,886 valid native samples, and 11,880,609 total native samples. Deduplicated receipts have unique encoded SHA-256 values and TIC/sector pairs. |

The finite raw outcome counts are 227 below discovery threshold, one with
insufficient discovery coverage, 155 measured below the two-sector threshold,
22 unvetoed triggers, and 11 vetoed triggers. Acquisition and assessment availability
are modeled separately: a future row can acquire validation but have insufficient
coverage, producing no pair assessment. The general theorems do **not** assert that
two acquired products always produce a measurement.

## Run and inspect

Only the repository's pinned Lean **4.19.0**, its bundled library, and Python 3.10+
are required. No astronomy packages, downloaded FITS files, mathlib, or live catalog
access are needed.

```sh
bash formal/tess_check.sh
```

The checker compiles the model and freshly generated evidence certificate with
warnings as errors, audits all theorem axiom reports, and runs six negative controls.
The exact finite certificates must report **no axioms**. The general proofs may
use only Lean's standard `propext` and `Quot.sound`; there are no custom axioms,
unfinished proofs, `native_decide`, or compiler-evaluated proof shortcuts.

The negative controls alter only temporary encoded copies. Lean must reject each
false proposition: a trigger's discovery score just below 7; too few supported
events; a discovery-passing target marked skipped; missing validation relabeled
as a measured failure; a duplicated exploration TIC; and an altered frozen total.
The checker requires a false-proposition error, so a missing executable, import
failure, parser error, or adapter rejection cannot masquerade as a successful
negative control. Eight Python tests separately exercise exact decimals, absent
values, malformed input, acquisition versus measurement, and the frozen targets.

To retain a readable generated certificate for review:

```sh
python formal/tess_generate.py /tmp/TessEvidence.lean \
  --receipt /tmp/tess-input-receipts.json
```

Its comments and optional receipt record SHA-256 fingerprints of each selection,
pinned plan, and evidence JSON. The receipt also fingerprints the claims, adapter,
and generated certificate. The temporary certificate is regenerated during every
check; it is not a hand-maintained substitute for the deposited inputs.

## Trust boundary

The [adapter](tess_generate.py) is trusted to select and transcribe the intended
JSON fields. It rejects non-finite values, duplicate JSON keys, malformed natural
numbers, unknown dispositions, changed discovery thresholds, mismatched pinned
product receipts, and an evidence/plan hash mismatch. Original row order is
preserved. Exploration IDs and product occurrences are not deduplicated in Python
before the kernel checks them.

JSON decimal tokens become exact signed integer numerators and positive integer
denominators. Lean therefore checks the **serialized score values**, not the
floating-point calculation that produced them; it does not recompute scores from
rounded depth/error fields. Missing score tokens remain absent and cannot meet a
positive threshold. Supported-event counts are supplied measurements, not newly
derived event significance calculations.

The `enough` coverage decision is also a trusted input. Gated rows supply a recorded
coverage boolean. For older complete runs, successfully deposited assessment
statistics imply that the original Python coverage test ran. Their flattened
time spans are not present in the compact evidence; the adapter does not replace
them with raw FITS start/stop times or claim that the ≥8-day condition was proved.
If only discovery gate statistics survive an insufficient-validation result, the
covered-event count remains absent rather than being invented.

Neither SHA-256 arithmetic nor Lean's exact comparisons prove that the external
files are authentic observations, that the selected target list was unbiased,
that detrending or BLS was correct, that uncertainties are calibrated, or that an
astrophysical source is a planet. Review labels, novelty claims, literature,
pixel localization, and physical models are outside this certificate. In
particular, TIC 63884928's unresolved physical nature is not settled by these proofs.

## Adding a later frozen page

Keep [tess-claims.json](tess-claims.json) unchanged as the original three-page
certificate. A new independently reviewed claims JSON can list more batch names
and their expected totals using the same schema. Each batch must provide
`selection.json`, `plan.json`, and `evidence.json` in its `results/` directory.
No theorem or threshold change is needed:

```sh
bash formal/tess_check.sh /absolute/path/to/new-frozen-tess-claims.json
```

The original adapter tests remain tied to the original three pages, while the
supplied claims drive the additional finite certificate and negative controls.
The counts in a new claims file are review inputs; generating them does not itself
constitute a successful Lean check. Report separately which campaign scopes have
actually compiled. The workflow includes matching TESS evidence paths in both its
change triggers and sparse checkout.
