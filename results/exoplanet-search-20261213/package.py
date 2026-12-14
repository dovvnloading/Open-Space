#!/usr/bin/env python3
"""Package the compact research evidence and pinned detector source, without caches."""
from __future__ import annotations

import hashlib
from pathlib import Path
import zipfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BATCHES = (
    "exoplanet-search-20261213",
    "tess-r152-20261213",
    "tess-s108-s109-20261213",
    "tess-s108-s109-r128-20261213",
    "tess-s108-s109-r384-20261213",
)
ARCHIVE = HERE / "open-space-exoplanet-search.zip"
MANIFEST = HERE / "SHA256SUMS.txt"


def main() -> None:
    files = []
    for name in BATCHES:
        folder = ROOT / "results" / name
        files.extend(
            path for path in folder.rglob("*")
            if path.is_file()
            and "__pycache__" not in path.parts
            and path.suffix != ".pyc"
            and path not in {ARCHIVE, MANIFEST}
        )
    files.extend(
        path for path in (ROOT / "open_space").rglob("*.py")
        if "__pycache__" not in path.parts
    )
    files.extend(ROOT / name for name in (
        "pyproject.toml", "LICENSE", "CONTRIBUTING.md", "AGENTS.md",
        "docs/TESS_PROTOCOL.md", "docs/SCIENCE.md",
    ))
    files = sorted(set(files))
    checksums = []
    for path in files:
        hasher = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                hasher.update(chunk)
        checksums.append(f"{hasher.hexdigest()}  {path.relative_to(ROOT).as_posix()}")
    MANIFEST.write_text("\n".join(checksums) + "\n")
    files.append(MANIFEST)

    with zipfile.ZipFile(ARCHIVE, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in files:
            relative = path.relative_to(ROOT).as_posix()
            info = zipfile.ZipInfo("Open-Space/" + relative, date_time=(2026, 12, 14, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, path.read_bytes(), compresslevel=9)
    with zipfile.ZipFile(ARCHIVE) as archive:
        assert archive.testzip() is None
        assert len(archive.infolist()) == len(files)
    print(f"{ARCHIVE}: {len(files)} files, {ARCHIVE.stat().st_size:,} bytes; ZIP integrity verified")


if __name__ == "__main__":
    main()
