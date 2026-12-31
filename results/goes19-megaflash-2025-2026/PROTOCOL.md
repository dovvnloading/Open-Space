# Protocol: giant lightning flashes in the GOES-19 era

Frozen on 31 December 2026, before any GOES-19 or GOES-18 file from 2025 or 2026 was searched. One GOES-19 file (day 170 of 2026, 03:00 UTC) had been opened to read its variable names, and one hour of files was downloaded to time the transfer. No flash extent had been computed from either.

## Question

Does the Geostationary Lightning Mapper (GLM) on GOES-19 hold a single clustered lightning discharge longer than the 829 ± 8 km certified by the World Meteorological Organization (22 October 2017), or lasting longer than the certified 17.102 s (18 June 2020)? What are the longest flashes since GOES-19 began returning data, and does each survive tests designed to break it?

## Why the operational product cannot answer directly

The ground system closes a flash when it passes a complexity or duration limit, so one large discharge is published as dozens of separate flashes. The groups and events survive in the file. Rejoining them needs only the ground system's own rule: events within 330 ms and 16.5 km, combined in quadrature, belong to one flash.

## Data

- NOAA Open Data, `GLM-L2-LCFA`, native 20-second files.
- Primary: GOES-19, every hour from 15 January 2025 to 30 December 2026. GOES-19 became GOES-East on 7 April 2025; earlier days are reported separately as pre-operational.
- Independent instrument: GOES-18, 1 January 2025 to 30 December 2026.
- Context and ranking, second stage: GOES-16, 13 February 2018 to 7 April 2025, with identical code.
- Cloud-top temperature: `ABI-L2-CMIPF` band 13 from the same spacecraft.

## Definition of a flash and its size

1. Two published flashes are joined when any event of one and any event of the other satisfy (d / 16.5 km)² + (Δt / 330 ms)² ≤ 1, and at least one of the two was closed by a ground-system limit (quality flag 3 or 5). This is the *strict* size. The *loose* size drops the last condition and is reported beside it.
2. Extent is the largest great-circle distance between energy-weighted group centroids. Duration is the time between the first and last group.

These follow the certified-record papers. On development data the code returns 769.1 km from 14:32:39.018 UTC on 29 April 2020 (certified 768 ± 8 km from 14:32:39.016), 17.104 s from 06:48:58.821 on 18 June 2020 (certified 17.102 s from 06:48:58.822), and 16.730 s ending 08:09:54.94 on 4 March 2019 (certified 16.73 s ending 08:09:54).

## Screens and tests, with thresholds set from the certified flashes only

| Test | Pass |
| --- | --- |
| Duration sanity | at most 30 s |
| Cloud | at least 98% of 0.01° group cells lie over cloud colder than 235 K (three certified flashes: 100%; two solar artifacts from 4 March 2019: 0%) |
| Tighter link | the extent claimed is still reached with both link lengths multiplied by 0.7 |
| Chance attachment | the flash is moved 200 times by a random 20–600 s through its own storm; the gain by accidental attachment is recorded. A record claim needs fewer than 5% of placements to gain the length by which the flash exceeds the certified value |
| Continuous growth | no group first appears more than 75 km from territory the flash already occupied (largest among the three certified flashes: 62.2 km). If one does, everything reached only through it is cut and the shorter extent is used |
| Sunlight | Sun–nadir and glint angles are recorded. When the Sun is within 20° of nadir as seen from the spacecraft, the cloud test must be 100% |
| Second instrument | where GOES-18 has a view, its own groups are clustered separately and compared in time and place |

Deleting each published constituent flash in turn, and removing the dimmest 10, 25 and 50% of groups, are descriptive tests without a threshold.

## Decision rules

- Every component of at least 600 km, and every component of at least 14 s that passes the duration and cloud screens, gets the full set of tests.
- Every component of at least 400 km gets the duration and cloud screens before it enters the table (the longest 1,500 if there are more).
- *Longer than the certified record*: conservative extent above 829 km. *Clear of it*: above 840.3 km, the certified value plus both 8 km uncertainties in quadrature.
- If nothing passes, the answer to the first question is a null result with the hours searched and the files missing.
- Certification belongs to the World Meteorological Organization. Nothing here is a certified record.

## What would refute a surviving lead

A gap in cold cloud under the path; a second instrument with adequate sensitivity that shows two separate starts; an extent that depends on one marginal link; or a VHF mapping array that shows unconnected channels.

## Amendments

**1, 31 December 2026, 15:10 UTC, before any 2025–2026 result was available.** A development flash (31 October 2018) showed an impossible 13-second silence. The cause is a 16-bit overflow in early GOES-16 files: a flash that starts more than 5 s before its file has its first groups written 25 s late. The reader now detects the signature (the published flash ends before it starts) and removes the 25 s. The count of affected flashes is stored for every hour. The first scan was cancelled and restarted with this fix. No threshold changed.

**2, 31 December 2026, 15:12 UTC, still before any 2025–2026 result was read.** The cloud screen now runs inside the scan for every component of at least 400 km, and for those of at least 12 s and 100 km, when no longer than 30 s. This replaces the 1,500-row cap. Two partial scans were cancelled for engineering reasons (time repair, output size); their stored outputs were not opened. No threshold changed.
