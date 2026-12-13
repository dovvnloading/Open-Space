"""Project Pan-STARRS1 stack data onto Scott's Gaia chart. Offline cache unless --fetch."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, WCSCOMPARE_ANCILLARY
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates, shift

HERE = Path(__file__).resolve().parent
RA, DEC = 273.156167301803, 49.93468348341723
SIZE = 3000  # 12.5 arcminutes at 0.25 arcsec per sample
RECEIPT = HERE.parent / 'assets' / 'scott-field.json'


def stack(cache, tile, band, fetch):
    key = f"{tile}-{band}"
    path = cache / (key + ".fits")
    receipt = json.loads(RECEIPT.read_text())[key]
    url = receipt["url"]
    if fetch and not path.exists():
        with urlopen(url, timeout=120) as stream:
            path.write_bytes(stream.read())
    data, header = fits.getdata(path, header=True)
    digest = hashlib.sha256(data.tobytes()).hexdigest()
    if digest != receipt['pixels_sha256'] or header['EXPTIME'] != receipt['exposure_s']:
        raise ValueError(f"PS1 pixels changed for {key}")
    if header['FPA.ZP'] != 25 or not header['FPA.FILTER'].startswith(band + '.'):
        raise ValueError(f"Unexpected photometric scale in {key}")
    return data / header['EXPTIME'], WCS(header, naxis=2)


def projection():
    target = WCS(naxis=2)
    target.wcs.crpix = [(SIZE + 1) / 2] * 2
    target.wcs.crval = [RA, DEC]
    target.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    target.wcs.cdelt = [-1 / 14400, -1 / 14400]
    return target


def grid(source):
    """Convert north-up, east-left tangent-plane pixel centers to native pixel coordinates."""
    target = projection()
    coords = np.empty((2, SIZE, SIZE), np.float32)
    for y in range(0, SIZE, 100):
        rows, cols = np.mgrid[y:y+100, 0:SIZE]
        ra, dec = target.pixel_to_world_values(cols, rows)
        x0, y0 = source.world_to_pixel_values(ra, dec)
        coords[:, y:y+100] = y0, x0
    return coords


def mosaic(cache, fetch):
    planes = []
    coords = None
    # The skycells share a tangent plane with a 478-row overlap.
    blend = np.clip((np.arange(3200, dtype=np.float32)[:, None] - 1850) / 380, 0, 1)
    for band in 'irg':
        a, wcs = stack(cache, '049', band, fetch)
        b, north = stack(cache, '059', band, fetch)
        if coords is None:
            ref = wcs
            coords = grid(ref)
        for frame in (wcs, north):
            if not ref.wcs.compare(frame.wcs, cmp=WCSCOMPARE_ANCILLARY, tolerance=1e-10):
                raise ValueError("Native stacks are on different pixel grids")
        combined = np.where(~np.isfinite(b), a, np.where(~np.isfinite(a), b, a*(1-blend) + b*blend))
        valid = np.isfinite(combined)
        values = map_coordinates(np.where(valid, combined, 0), coords, order=1)
        weights = map_coordinates(valid.astype(np.float32), coords, order=1)
        # Smooth sub-pixel noise with a normalized kernel, leaving gaps unfilled.
        plane = gaussian_filter(values, .85) / np.maximum(gaussian_filter(weights, .85), 1e-5)
        plane[weights == 0] = 0
        print(band, 'masked samples', (weights == 0).sum())
        planes.append(plane)
    return np.stack(planes, axis=-1)


def composite(raw):
    """Color balance, compress the dynamic range and preserve hues outside the cores."""
    rgb = raw * np.array([0.83, 1, 1.50], dtype=np.float32)
    mean = rgb.mean(axis=2, keepdims=True)
    signal = np.maximum(mean - .024, 0)
    tone = np.arcsinh(signal / .14) / 5.6
    chroma = (rgb - mean) / (.18 + signal)
    rgb = tone * (1 + np.clip(chroma, -.57, .75) * np.clip(2.9 - tone * 2, 0, 1))
    return Image.fromarray(np.clip(rgb*241 + [6, 11, 21], 0, 255).astype(np.uint8))


def offsets(raw):
    """Check centroids in the r stack independently of the colors in the display."""
    import csv
    with (HERE.parents[1] / 'results/star-quasar-alignments/plate-reference.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    frame = projection()

    for row in rows:
        ra, dec = float(row['ra']), float(row['dec'])
        x, y = map(float, frame.world_to_pixel_values(ra, dec))
        yy, xx = np.mgrid[round(y)-6:round(y)+7, round(x)-6:round(x)+7]
        patch = raw[yy, xx, 1]
        light = np.maximum(patch - np.median(patch), 0)
        if light.sum() == 0:
            continue  # e.g. saturation mask
        offset = np.array([np.sum((yy-y)*light), np.sum((xx-x)*light)]) / light.sum()
        yield row['source_id'], float(row['phot_g_mean_mag']), offset


def register(raw):
    """Fit one translation on reference stars. Neither target participates."""
    pair = {'2124576942440058752', '2124576942438079872'}
    controls = [v for key, mag, v in offsets(raw) if 13 < mag < 18 and key not in pair]
    delta = np.median(controls, axis=0)
    print(len(controls), 'controls, median [row, column]', delta)
    if not np.linalg.norm(delta) < 2:
        raise ValueError('Check the native stack coordinates')
    aligned = shift(raw, (-delta[0], -delta[1], 0), order=1, mode='nearest')
    errors = {key: float(np.linalg.norm(v)) for key, _, v in offsets(aligned)}
    median = np.median(list(errors.values()))
    print(f'{len(errors)} measurable windows, median offset {median:.3f} px')
    for key in sorted(pair):
        print(key, f'{errors[key]:.3f} px from J2016.0')
    if not median < 1 or any(errors[key] >= 2 for key in pair):
        raise ValueError('Check field orientation and registration')
    return aligned


def render(raw):
    field = composite(register(raw))
    assets = HERE.parent / 'assets'
    field.save(assets / 'scott-field.jpg', quality=94, subsampling=0, optimize=True)
    # 16 arcseconds across, centered between the two objects.
    field.crop((1476, 1468, 1540, 1532)).save(assets / 'scott-pair.png')
    field.resize((1440, 1440), Image.Resampling.LANCZOS).save(assets / 'scott-sky.webp', quality=92)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--fetch', action='store_true', help='Retrieve missing files from STScI')
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    render(mosaic(args.cache, args.fetch))
