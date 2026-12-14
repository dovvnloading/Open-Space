#!/usr/bin/env python3
"""Compare the NICER ledger with the publisher's table and six HEASARC visits.

Run from the repository root with Python, NumPy and Astropy. Pass the cache
directory containing pubtable.txt, ni<obsid>.orb.gz and ni<obsid>_0mpu7_cl.evt.gz
as in catalog-clock/measure.py. --download fetches missing files (~19 MiB).
This recomputes window counts on already-cleaned events. It shares the original
astrometric assumptions and Astropy, and does not run HEASoft or JPL DE430.
"""
import argparse
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, get_body_barycentric, get_body_barycentric_posvel
from astropy.io import fits
from astropy.time import Time

REV = '38f8a49f3fb08262461101d014bac4594fb84db1'
ROOT = 'results/nicer-magnetar-microbursts'
NASA = 'https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs'
FLASH = {  # Chu et al., Fig. 3, TDB zero points
    '1020240141': '2018-11-22T11:58:14.425441',
    '5505010502': '2022-07-24T23:59:07.273212',
}
VISITS = (*FLASH, '3020560101', '5020560107', '5576010102', '3201810106')
C = 299792458.0


def pinned(name):
    return subprocess.check_output(['git', 'show', f'{REV}:{ROOT}/{name}']).decode('utf-8')


def table(name):
    return list(csv.DictReader(io.StringIO(pinned(name))))


def checked(args, name, url, sha):
    dest = args.cache / name
    if args.download and not dest.exists():
        with urlopen(url, timeout=90) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f'Unexpected bytes at {url}')
        with dest.open('xb') as handle:
            handle.write(data)
    if hashlib.sha256(dest.read_bytes()).hexdigest() != sha:
        raise ValueError(f'Input mismatch for {name}')
    return dest


def origin(h):
    if h['TIMESYS'].strip() != 'TT':
        raise ValueError('Expected TT')
    return Time(h['MJDREFI'], h['MJDREFF'], format='mjd', scale='tt')


def direction(ra, dec):
    return SkyCoord(ra, dec, unit='deg').cartesian.xyz.value


def flash_offset(t, ref, s, p, pointing, label):
    # First group of at least four in-band events in 10 us, found without using
    # the Figure 3 zero point. Use the source directions from data/pointing.csv.
    events = np.sort(t)
    indices = np.flatnonzero(events[3:] - events[:-3] < 1e-5)
    if not len(indices):
        raise ValueError('No four-event cluster within 10 microseconds')
    index = indices[0]
    first = events[index]
    if not s[0] <= first <= s[-1]:
        raise ValueError('Flash outside orbit coverage')
    n = direction(float(pointing['source_ra']), float(pointing['source_dec']))
    sat = np.array([np.interp(first, s, p[j]) for j in 'XYZ'])
    epoch = ref + first * u.s
    earth, speed = get_body_barycentric_posvel('earth', epoch)
    xyz = earth.xyz.to_value('m') + sat
    r = xyz - get_body_barycentric('sun', epoch).xyz.to_value('m')
    offset = (xyz @ n / C + speed.xyz.to_value('m/s') @ sat / C**2
              + 9.8509819e-6 * np.log1p(r @ n / np.linalg.norm(r)))
    return float(((epoch.tdb + offset * u.s) - Time(label, scale='tdb')).to_value('sec'))


def visit(args, obs, src, rows, ledger, pointing):
    url = f"{NASA}/{src['month']}/{obs}"
    evt = f'ni{obs}_0mpu7_cl.evt.gz'
    orb = f'ni{obs}.orb.gz'
    events = checked(args, evt, f'{url}/xti/event_cl/{evt}', src['events_sha256'])
    orbit = checked(args, orb, f'{url}/auxil/{orb}', src['orbit_sha256'])
    e, eh = fits.getdata(events, 'EVENTS', header=True)
    g, gh = fits.getdata(events, 'GTI', header=True)
    p, ph = fits.getdata(orbit, 1, header=True)
    ref = origin(eh)

    def met(h):
        return h.get('TIMEZERO', 0) + (origin(h) - ref).to_value('sec')

    t = e['TIME'][(e['PI'] >= 50) & (e['PI'] <= 800)] + met(eh)
    gt0, gt1 = g['START'] + met(gh), g['STOP'] + met(gh)
    s = p['TIME'] + met(ph)
    n = direction(eh['RA_OBJ'], eh['DEC_OBJ'])
    if obs == '5505010502':
        n = direction(float(pointing['source_ra']), float(pointing['source_dec']))
    sat_delay = sum(n[i] * p[axis] for i, axis in enumerate('XYZ')) / C
    target = Time([r[3] for r in rows], scale='tdb')
    start = (target.tt - ref).to_value('sec')
    for _ in range(5):
        earth = get_body_barycentric('earth', ref + start * u.s).xyz.to_value('m')
        dt = n @ earth / C + np.interp(start, s, sat_delay)
        # Convert to TT before subtracting the mission epoch.
        start = ((target - dt * u.s).tt - ref).to_value('sec')

    pairs = 0
    offsets = [('literal', 0), ('plus69', 69.184), ('minus69', -69.184), ('plus138', 138.368)]
    for row, center in zip(rows, start):
        lin = ledger[obs, row[1]]
        if not np.isfinite(center) or abs(center - float(lin['predicted_met_tt_s'])) > 1e-6:
            raise ValueError(f'Predicted TT differs by >1 us in {obs} #{row[1]}')
        for key, shift in offsets:
            for name, pad in [('narrow', 0.25), ('wide', 1.0)]:
                lo = center + shift - pad
                hi = center + shift + pad + float(row[4]) * 1e-3
                covered = s[0] <= lo and s[-1] >= hi and np.any((gt0 <= lo) & (gt1 >= hi))
                count = str(np.count_nonzero((t >= lo) & (t < hi))) if covered else ''
                field = f'{name}_{key}'
                if count != lin[field]:
                    raise ValueError(f'{obs} #{row[1]} {field}: {count!r} vs {lin[field]!r}')
        if lin['narrow_literal'] and lin['narrow_plus69']:
            pairs += 1
    print(f'{obs}  {len(rows)} rows, {pairs} pairs, {8 * len(rows)} cells match')
    if obs in FLASH:
        delta = flash_offset(t, ref, s, p, pointing, FLASH[obs])
        if not np.isfinite(delta) or round(delta, 3) != 69.184:
            raise ValueError(f'{obs} unexpected offset: {delta}')
        print(f'  first cluster minus Figure 3 zero point (TDB), {delta:+.8f} s')
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--download', action='store_true')
    args = parser.parse_args()
    if args.download:
        args.cache.mkdir(exist_ok=True, parents=True)
    info = json.loads(pinned('inputs.json'))['pubtable.txt']
    pub = checked(args, 'pubtable.txt', info['url'], info['sha256'])
    # Read all nonempty records following the fixed, hash-checked 40-line header.
    rows = [(x[:21].strip(), x[22:25].strip(), x[26:36], x[37:60], x[61:69].strip())
            for x in pub.read_text(encoding='ascii').splitlines()[40:] if x.strip()]
    ledger = table('catalog-clock/windows.csv')
    cols = ['source', 'number', 'obsid', 'start', 't90_ms']
    if sorted(rows) != sorted(tuple(r[k] for k in cols) for r in ledger):
        raise ValueError('Publisher table and ledger disagree')
    by_key = {(r['obsid'], r['number']): r for r in ledger}
    if len(by_key) != len(ledger):
        raise ValueError('Nonunique observation and burst key')
    print(f'All {len(rows)} publisher records agree on {cols}')
    src = {r['obsid']: r for r in table('catalog-clock/inputs.csv')}
    positions = {r['obsid']: r for r in table('data/pointing.csv')}
    total = pairs = 0
    for obs in VISITS:
        selected = [r for r in rows if r[2] == obs]
        total += len(selected)
        pairs += visit(args, obs, src[obs], selected, by_key, positions.get(obs))
    if (len(rows), total, pairs) != (1132, 712, 669):
        raise ValueError('Unexpected catalog or visit sample')
    print(f'Total {total} rows, {pairs} narrow pairs, {total * 8} matching cells')


if __name__ == '__main__':
    main()
