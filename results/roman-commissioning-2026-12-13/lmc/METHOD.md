# Frozen LMC implementation before numerical execution

Implemented on 2026-12-14 without inspecting observational source photometry.
The existing selection and both configuration files remain unchanged. This note
records implementation choices needed to make the frozen test executable.

## Observing units and validation

Twenty original detector catalogs must match their independently saved product
identities, lengths and SHA-256 hashes. The twenty unique parent exposures are
ordered into four blocks of five. Within each selected block, positions 0, 2 and
4 are discovery exposures; positions 1 and 3 are held-out validation exposures.
These positions differ from the original archive indices recorded in selection.
Only the required columns are loaded, one catalog at a time. Fluxes must be in
nJy, FWHM and neighbor distances in arcseconds, and detector centroids in pixels.
Positions use degrees in the source ICRS convention.

The [bounded footer diagnostic](../diagnostics/lmc-schema-49298423389.json)
found absent coordinate units serialized as the literal string `None`. The
reader treats that representation as absent metadata and retains the degree
convention; explicit nondegree units remain invalid. This corrects serialization
without changing the photometric selection.
Each catalog's finite coordinate median must also be within one degree of its
frozen field center. This checks the coordinate convention without filtering or
transforming individual source rows; the offset is retained in the manifest.

Bright reciprocal associations first estimate a robust translation relative to
the first exposure. Final associations must be reciprocal within the frozen
registered radius. The configuration's finite-flux, uncertainty, SNR, flags,
neighbor, FWHM and detector-interior cuts are applied to each measurement.

## Calibration and the candidate test

Calibration uses spatial comparison stars under the configured SNR and neighbor
cuts. Stable comparison populations are selected using discovery measurements;
insufficient local populations have no global fallback. Iterative variable
rejection and cell sizes follow the configuration. Calibration uncertainty and
the block error floor remain in the comparison uncertainty rather than shrinking
as though they were independent errors for every exposure.

The largest absolute PSF block contrast is chosen using discovery exposures
alone. That exact block pair is then evaluated on held-out exposures and with
aperture photometry. Its sign, amplitude, score and PSF/aperture agreement must
satisfy the frozen thresholds. A candidate is a provisional variability lead,
with image and prior-report validation pending.

Noise diagnostics subtract each source's block level and run the configured
sixteen sign-flip replicates. PSF and aperture measurements share each sign to
preserve their covariance. These controls are conditional on the fitted
calibration; their counts are not a calibrated survey false-alarm probability.

The zero-jump sensitivity check applies the strict image_flags=0 subset. It uses
the same selected block pair and requires the primary contrast sign. Missing
coverage or comparison stars are inconclusive rather than a failed astrophysical
repeat. Partial calibration coverage leaves whole-sample candidate totals null.

## Saved evidence

Every reference source retains an outcome in the compressed ledger. Candidate
records contain source and parent-product identifiers, sky coordinates, selected
block pair, amplitudes, uncertainties and validation scores. Separate files
preserve registration, calibration, candidate exposure measurements, control
counts and the strict-flag sensitivity result. The run manifest pins inputs,
configuration, code and dependencies.

Synthetic cases verify constant sources, injected repeatable variability,
discovery-only excursions, reversed held-out changes, ambiguous matches, missing
coverage/calibrators and zero-jump limitations. They do not replace observational
known-variable recovery, artifact inspection or independent follow-up.
