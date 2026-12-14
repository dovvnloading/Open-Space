# Bounded LMC time-series sample

This selection was frozen before inspecting source photometry. The exact product list is in `selection.json`; the numerical screen is in `screen_config.json`.

The live MAST query for Roman program 1018, detector WFI01, returned 865 exposure datasets. Of these, 864 have field centers close to RA 80.499 degrees, Dec -69.500 degrees. One exposure at RA 138.270 degrees is unrelated to this field and is excluded. All selected exposures have F146, engineering quality `OK`, and `hga_move=F`. The archive reports `exposure_data_problem=?`; this is unknown rather than a clean data-quality assurance.

The field observations fall in four blocks of 216 exposures. The first is on November 17 and the remaining three span November 29–30, 2026. In each block the sample takes time-ordered indices 0, 54, 108, 162 and 215, giving 20 disjoint exposures. This sparse sampling is designed for repeatable photometric change, not secure period identification. Exact parent exposure and visit identifiers remain in the selection.

The public product inventory identifies 938,986,239 bytes of selected Parquet catalogs. Bulk input files stay in the ignored run cache; stable product names, retrieval receipts and hashes accompany the committed evidence. A failed input aborts the complete-sample analysis.

The [official curated description](https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets) reports 795 exposures. The live archive count differs. Its downloadable visit-list request returned HTTP 503, and the failed-response receipt is preserved. Consequently this is explicitly a bounded selection from live field metadata, not a claim that the 20 records exactly reproduce the curated 795-exposure list.

## Candidate test

Sources are matched after global astrometric registration, using reciprocal nearest neighbors within 0.15 arcsec. Photometry must have finite positive flux and uncertainty, signal-to-noise at least ten, clean catalog flags, sufficient separation from the nearest detected source, a reasonable FWHM, and an interior detector position. Exact cuts are frozen in the configuration. Every reference source retains an outcome.

The primary measurement is a PSF magnitude difference between two observing blocks after robust spatial ensemble calibration. The largest contrast is selected using exposures 0, 2 and 4 in each block; disjoint exposures 1 and 3 test its sign and size. Independent aperture extraction from the same pixels must support the contrast. This is a method check, not another telescope. A 0.015-mag block error floor and within-block scatter are carried in the ranking score.

Negative controls sign-flip within-block residuals after removing each source's block level. They diagnose sensitivity to measured noise and single-exposure excursions; their counts are not an empirical probability that a source is a new astrophysical object. Commissioning calibration, crowded-field blends, detector response and incomplete quality flags remain competing explanations. Pixels and external variable catalogs must be checked before any source receives a discovery disposition.

## Flag-semantics amendment before variability measurement

The initial configuration required all `image_flags` to equal zero. A schema and flag-frequency audit of the first catalog found bit 4 in most rows. [Roman data-quality documentation](https://roman-docs.stsci.edu/data-handbook/wfi-data-levels-and-products/data-quality-information) identifies this bit as `JUMP_DET`; a source-level flag is the OR over segment pixels. Corrected jumps need not invalidate the measurement. Before examining variability rankings, the operational configuration was amended to allow only image_flags 0 or 4, preserve the jump indicator, and run a separate zero-jump sensitivity analysis. The initial configuration remains in `screen_config.initial.json`. All other nonzero image_flags, nonzero secondary flags, warning flags and PSF-fit flags remain excluded. The conservative detector interior is 40 <= x,y < 4000 pixels.
