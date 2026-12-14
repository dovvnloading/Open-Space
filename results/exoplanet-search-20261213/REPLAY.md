# Replay and package guide

Start with [README.md](README.md) for the cumulative 672-target result and [EXOPLANET_SEARCH.md](EXOPLANET_SEARCH.md) for the original 416-target scientific record. This compact TESS research package includes the aggregate directory and four search-page directories, the pinned `open_space` Python source, installation metadata, the MIT license, and the relevant science protocols. It is a research snapshot, not the complete upstream repository. The Lean checks require the full repository and their documented inputs. Raw FITS files, ledgers, transient logs and full literature PDFs are excluded. The original acquired source identifiers, byte counts and SHA-256 hashes are in [source-products.csv](source-products.csv); each batch's pinned plan is the authoritative replay input. The new page's sources are recorded in its [evidence](../tess-s108-s109-r384-20261213/evidence.json).

The detector source comes from upstream commit **9738e0ee98e5619601d3c6c0c07b9c385a9acc2d**. New research scripts and outputs live in five dated `results/` directories. For the entire scientific source snapshot, including its tests and bundled pilot data, use [the pinned revision](https://github.com/dovvnloading/Open-Space/tree/9738e0ee98e5619601d3c6c0c07b9c385a9acc2d) and overlay these result directories. The subsequent repository contribution adds the separate formal checks and documentation.

## Inspect without running a search

After extracting the ZIP, change into its `Open-Space` directory. The summary generator requires only Python's standard library and reads the deposited measurements without network access:

```sh
python results/exoplanet-search-20261213/summarize.py
```

This reproduces the campaign counts, the 417-row table including one control, the 33-trigger review table, and the 606-source manifest. Human review labels remain explicitly separate from the original machine dispositions. It is not another planet search.

On a system with `sha256sum`, verify the distributed files before regenerating outputs:

```sh
sha256sum -c results/exoplanet-search-20261213/SHA256SUMS.txt
```

## Reproduce the measurements

The recorded scientific runtime used Python 3.12.16. Create an isolated environment, install the pinned numerical dependencies, then install the included source:

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.3.5 astropy==8.0.3 scipy==1.17.0 matplotlib==3.10.8
python -m pip install -e .
```

Complete, separate replay commands are in:

- [32-target Sector 1/2 report](../tess-r152-20261213/README.md)
- [128-target Sector 108/109 report](../tess-s108-s109-20261213/README.md)
- [256-target continuation report](../tess-s108-s109-r128-20261213/README.md)
- [Next 256 targets and target-pixel follow-up](../tess-s108-s109-r384-20261213/README.md)

Those commands fetch missing public MAST products and check them against the deposited plan. Use separate replay output paths so the original evidence and catalog epoch remain available for comparison. The repository HEAD metadata may differ in an extracted bundle or a later checkout; compare the recorded code hashes and measurements rather than treating that metadata difference as a physical discrepancy.

To reproduce the highlights figure with an existing shared FITS cache, inspect the script's supported options:

```sh
python results/exoplanet-search-20261213/plot.py --help
```

The plot uses frozen ephemerides, verifies its six source hashes, and does not query a live catalog. The generic follow-up script in the 128-target directory can use the third batch's explicit plan and evidence paths, as shown in that batch's report.

## Rebuild the compact package

Once all reports and verification receipts are finalized:

```sh
python results/exoplanet-search-20261213/package.py
```

This rebuilds [SHA256SUMS.txt](SHA256SUMS.txt) and the ZIP using an explicit list of campaign folders and source files. It excludes download caches and interpreter bytecode. The package script verifies ZIP CRC integrity after writing. It does not download data or publish to GitHub.
