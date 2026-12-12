"""Rebuild the Gaia benchmark matches from frozen field and disposition ledgers.

Usage: python papers/methodology/check_gaia_matches.py [checkout]  # requires Astropy, NumPy, SciPy and Git.
The check does not refit images or reconstruct Gaia selection from raw measurements.
"""
import argparse
import csv
import gzip
import io
import subprocess
from collections import Counter, defaultdict

import astropy
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
import numpy as np
import scipy

REVISION = "38f8a49f3fb08262461101d014bac4594fb84db1"
BASE = "results/gaia-fpr-quasar-lenses/evidence/"
STAGES = ("in_eligible_parent", "passed_gaia", "passed_light_and_model", "passed_with_quasar_anchor")


def rows(repo, name):
    data = subprocess.check_output(["git", "-C", repo, "show", REVISION + ":" + BASE + name])
    if name.endswith(".gz"):
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode("utf-8")))


def sky(records):
    return SkyCoord(*(np.array([r[col] for r in records], dtype=float) for col in ("ra", "dec")), unit=u.deg)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def images(row):
    return tuple(sorted(row["dr3_images"].split()))


def main(repo):
    print("revision", REVISION, "astropy", astropy.__version__, "numpy", np.__version__, "scipy", scipy.__version__)
    lenses = [r for r in rows(repo, "known_lenses.csv") if r["benchmark"] == "True"]
    require(all(r["catalog"] == "GraL X" for r in lenses), "Unexpected benchmark catalog")
    names = {r["name"] for r in lenses}
    require(len(names) == len(lenses), "Duplicate benchmark name")
    science = [r for r in rows(repo, "system_dispositions.csv") if r["cohort"] == "science"]
    decisions = {r["system_id"]: r for r in science}
    require(len(decisions) == len(science), "Repeated disposition")
    selections = {k: set() for k in STAGES}
    parents, configs, passed = [], [], set()
    for arm in ("", "wide/"):
        fields = [r for r in rows(repo, arm + "gaia_fields.csv.gz") if r["cohort"] == "science"]
        positions = sky(fields)
        parents.append({r["field_id"] for r in fields})
        require(len(parents[-1]) == len(fields), "Repeated field ID")
        require(all(2 <= int(r["n_parent"]) <= 8 for r in fields), "Component count outside 2-8")
        require(np.all(abs(positions.galactic.b) >= 20*u.deg), "Latitude outside selection")
        ids = {r["system_id"] for r in fields if r["stage"] == "passed_gaia"}
        passed.update(ids)
        configs.append({images(decisions[k]) for k in ids})
        li, fi, _, _ = search_around_sky(sky(lenses), positions, 6*u.arcsec)
        print(arm or "primary", "fields", len(fields), "Gaia passes", len(ids),
              "distinct configurations", len(configs[-1]), "benchmark associations", len(li))
        for i, j in zip(li, fi):
            name, key = lenses[i]["name"], fields[j]["system_id"]
            selections["in_eligible_parent"].add(name)
            if key not in ids:
                continue
            selections["passed_gaia"].add(name)
            r = decisions[key]
            if r["full_morphology"] == "True":
                selections["passed_light_and_model"].add(name)
            if r["plausible_before_novelty"] == "True":
                selections["passed_with_quasar_anchor"].add(name)
    require(parents[0] == parents[1], "Different parent fields")
    require(passed == set(decisions), "Field / disposition discrepancy")
    expected = list(rows(repo, "secondary/known_recovery_either_aperture.csv"))
    require(len(expected) == len(names) and {r["name"] for r in expected} == names, "Benchmark names differ")
    for stage, got in selections.items():
        difference = got ^ {r["name"] for r in expected if r[stage] == "True"}
        require(not difference, f"{stage} disagrees for {sorted(difference)}")
    print("Benchmark", len(names), {k: len(v) for k, v in selections.items()})
    print("Recovered before publication veto", sorted(selections["passed_with_quasar_anchor"]))
    clusters = defaultdict(list)
    for r in decisions.values():
        clusters[images(r)].append(r)
    ledger = list(rows(repo, "secondary/unique_science_configurations.csv"))
    require(len(ledger) == len(clusters) and {images(r) for r in ledger} == set(clusters),
            "Configuration keys differ")
    outcomes, geometric, anchored, unlisted = Counter(), 0, 0, []
    for record in ledger:
        group = clusters[images(record)]
        require({r["system_id"] for r in group} == set(record["field_ids"].split()), "Field group differs")
        require({r["imaging_status"] for r in group} == {record["imaging_status"]}, "Imaging status differs")
        outcomes[record["imaging_status"]] += 1
        geom = [r for r in group if r["imaging_status"] == "extended_light" and r["geometry"] == "True"]
        anchor = [r for r in geom if r["qso_anchor"] == "True" and r["stellar_or_redshift_conflict"] == "False"]
        prior = any(r["prior"] == "True" for r in group)
        require((str(bool(geom)), str(bool(anchor)), str(prior)) ==
                (record["two_band_light_and_geometry"], record["anchored_light_and_geometry"], record["prior"]),
                "Stage flag differs for " + record["representative"])
        geometric += bool(geom)
        anchored += bool(anchor)
        if anchor and not prior:
            unlisted.append(record["representative"])
    print("Shared configurations", len(configs[0] & configs[1]), "unique", len(clusters), "imaging", dict(outcomes))
    require([len(names)] + [len(selections[k]) for k in STAGES] == [364, 235, 31, 2, 2],
            "Unexpected recovery totals")
    require((len(parents[0]), len(configs[0]), len(configs[1]), len(clusters), geometric, anchored,
             len(unlisted)) == (174737, 132, 608, 675, 7, 5, 1), "Unexpected configuration totals")
    print("Light + geometry", geometric, "anchored", anchored, "unlisted", unlisted)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", nargs="?", default=".")
    main(parser.parse_args().repo)
