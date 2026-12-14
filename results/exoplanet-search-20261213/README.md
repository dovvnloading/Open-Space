# TESS search for a previously unreported planet candidate

**No new planet candidate was retained after reviewing 672 distinct exploration targets.**
The four fixed samples produced 54 threshold triggers, including known planets,
previously reported candidates, stellar variability and eclipse-like signals with
unresolved physical alternatives. This is a bounded search result, not a statement
that these stars have no planets.

The [original 416-target report](EXOPLANET_SEARCH.md) remains a historical record.
The [next 256-target page](../tess-s108-s109-r384-20261213/README.md) continues the
same ranked search without overlap. The pre-existing 152-target survey is outside
these 672 targets and outside the totals below.

## Coverage and result

| Fixed sample | Exploration targets | Measured sector pairs | Discovery only | No-veto triggers | Vetoed triggers |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Sectors 1–2, ranks 152–183](../tess-r152-20261213/README.md) | 32 | 32 | 0 | 2 | 1 |
| [Sectors 108–109, ranks 0–127](../tess-s108-s109-20261213/README.md) | 128 | 128 | 0 | 10 | 1 |
| [Sectors 108–109, ranks 128–383](../tess-s108-s109-r128-20261213/README.md) | 256 | 28 | 228 | 10 | 9 |
| [Sectors 108–109, ranks 384–639](../tess-s108-s109-r384-20261213/README.md) | 256 | 30 | 226 | 13 | 8 |
| **Total** | **672** | **218** | **454** | **35** | **19** |

The 454 discovery-only targets did not meet necessary discovery-stage conditions
for the unchanged two-sector detector. They remain in the denominator. No later
sector was measured for them. The search does not establish sensitivity to every
period, duration, additional planet, or form of variability.

There are **892 unique acquired light-curve FITS products**, counting the repeated
WASP-18 b control once. Two additional target-pixel products support follow-up of
TIC 231406987; they reuse the existing exposures and do not increase the target or
light-curve denominator. [Recomputed accounting and source hashes](campaign-summary.json)

## The strongest unfamiliar signal

TIC **231406987** shows a repeating primary eclipse near **1.8425 days** in both
sectors, with consistent SAP and PDCSAP detections. A smaller half-phase eclipse
also repeats in both reductions. The primary and secondary lost-light images peak
in the same region near the target. These descriptive pixel moments do not exclude
an unresolved close blend.

The secondary and the nominal stellar radius favor an eclipsing stellar companion
or blended stellar system. The mass, physical class and source ownership remain
unconfirmed. The original numerical veto did not flag the secondary because its
depth was below the fixed fraction-of-primary cut. That rule was preserved; the
additional evidence is recorded as review, not substituted into the original
selection. [Measurements, difference images and limits](../tess-s108-s109-r384-20261213/README.md)

## What Lean checks

The [Lean layer](../../formal/README.md) proves the necessary-gate logic and the
partition between measured outcomes and unavailable validation. It also checks an
exact finite certificate for the **original 416-target, three-page campaign**:
target uniqueness, coverage, raw dispositions and product accounting. The
continuation counts above are independently recomputed in Python; they are not
part of that frozen Lean certificate.

The Python adapter that reads JSON/CSV, the detector's numerical implementation,
catalog associations, image interpretation and physical models remain outside the
Lean kernel. No theorem establishes that a source is a planet, that the search is
complete, or that a missing catalog entry is novel.

## Reproduce the accounting and checks

From the repository root, the following recount is offline and uses only the
standard library. It writes the same cumulative summary from the deposited pages:

```sh
python results/exoplanet-search-20261213/campaign.py
```

The [original replay guide](REPLAY.md) gives the original aggregate, known control,
detector tests and optional source-byte verification. The [continuation report](../tess-s108-s109-r384-20261213/README.md)
gives the latest numerical and pixel replay. With the pinned Lean toolchain:

```sh
bash formal/check.sh
```

The next unexamined sectors 1–2 rank is **184**; the next sectors 108–109 rank is
**640**. Freeze the next target page before reading its flux, preserve failures and
coverage, and use the same control. [Survey continuation guide](../../docs/DISCOVERY.md)
