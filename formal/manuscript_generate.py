"""Generate exact Lean certificates for the *historical* manuscript.
The trusted adapter validates schema, identifiers, joins, units and pinned Git
blob identities. It transcribes individual records, not just aggregate totals.
Proposed small-block summaries accelerate kernel checking. Final target
vectors are frozen below; they are never inferred from the input data.
"""
import argparse
import csv
import hashlib
import io
import json
import re
import statistics
import subprocess
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REV = "38f8a49f3fb08262461101d014bac4594fb84db1"
BLOBS = {
    "README.md": "14fa4dedf38c31fa78690101b96f74045a2a8e86",
    "results/nicer-magnetar-microbursts/catalog-clock/windows.csv": "0d4e703553eac3535400773c0a5a0c64a4443302",
    "results/smgps-image-astrometry/headers.csv": "5dc33be8f798a738cf52325165d9e168da04ab99",
    "results/smgps-image-astrometry/coordinates.csv": "de0dfe06bedf5717114c369e8d40013d279b16cf",
    "results/holdout.json": "4ecdc32b16d66fdcd0c3b3e51e63955f903cb798",
    "results/template-residuals.json": "8b34c075f22eb2d42323e8db91801437b6f04090",
    "results/gaia-fpr-quasar-lenses/evidence/secondary/known_recovery_either_aperture.csv": "dd3801b9776d004a12dc71723f8837357d0dd045",
    "results/gaia-fpr-quasar-lenses/evidence/secondary/unique_science_configurations.csv": "5931bff102fdf498ca886a234ccea8afdf081cd3",
}
PATHS = tuple(BLOBS)
IDS = tuple(f"G{i:02d}" for i in range(1, 9))
LABELS = ("Measured", "Candidate", "Prediction", "Correction", "Null result")
OUTCOME = {"unsearchable": 0, "miss": 1, "hit": 2}
IMAGE_STATUS = {"no_robust_extended_light": 0, "inconclusive": 1,
                "unavailable": 2, "extended_light": 3}
# Frozen published values and exact rounding-table details, in the documented
# column order of the Lean functions. A changed input cannot set these targets.
TARGETS = {
    "Catalog": [249, 107, 46, 20, 27, 49],
    "NICER": [1132, 159, 121, 120, 783, 111312, 110282, 252152, 102009],
    "MeerKAT": [693, 649, 673, 346, 1, 346, 0, 1, 0, 1, 0, 0],
    "SDSS": [192, 65, 108, 19, 0, 172, 20, 0, 175, 17, 10, 35, 147, 7, 65, 0, 65, 0, 65, 0],
    "GaiaBenchmark": [364, 235, 31, 2, 2, 0],
    "GaiaConfigurations": [675, 344, 242, 80, 9, 7, 5, 1, 0, 0],
}
HOLD_DETAILS = [[24, 24, 3, h, c, v] for h, c, v in [
    (12, 24, 3), (7, 24, 2), (10, 10, 3), (11, 22, 3),
    (11, 21, 3), (8, 24, 3), (4, 24, 2), (2, 24, 1),
]]

def require(test, message):
    if not test:
        raise ValueError(message)

def blob_hash(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode("ascii") + data).hexdigest()

def input_text(path):
    # Prefer the checked-out bytes only if identical to the frozen blob.
    # Otherwise use the historical Git object; never use changed HEAD evidence.
    local = ROOT / path
    data = local.read_bytes() if local.is_file() else b""
    expected = BLOBS[path]
    if blob_hash(data) != expected:
        data = subprocess.check_output(["git", "-C", str(ROOT), "cat-file", "blob", expected])
    require(blob_hash(data) == expected, f"Wrong pinned blob: {path}")
    return data.decode("utf-8")

def rows(i, fields):
    reader = csv.DictReader(io.StringIO(input_text(PATHS[i])), strict=True)
    columns = reader.fieldnames or []
    require(len(set(columns)) == len(columns) and set(fields) <= set(columns), "CSV columns")
    result = list(reader)
    require(all(None not in r and None not in r.values() for r in result), "Malformed CSV")
    return result

def unique_dict(items, key):
    result = {}
    for item in items:
        k = key(item)
        require(k not in result, f"Duplicate key: {k}")
        result[k] = item
    return result

def nat(s):
    require(re.fullmatch(r"[0-9]+", s) is not None, f"Invalid natural: {s!r}")
    return int(s)

def optional(s):
    return None if s == "" else nat(s)

def scaled(s, factor):
    value = Decimal(s) * factor
    require(value.is_finite() and value == value.to_integral_value(), f"Unrepresentable decimal: {s}")
    return int(value)

def boolean(s):
    require(s in ("True", "False"), f"Invalid boolean: {s!r}")
    return s == "True"

def sign(v):
    require(v.is_finite(), "Nonfinite residual contrast")
    return int(v > 0) - int(v < 0)

def atom(v):
    if v is None:
        return "none"
    if isinstance(v, bool):
        return str(v).lower()
    return f"({v})" if v < 0 else str(v)

def tuple_(*xs):
    return "⟨" + ", ".join(atom(x) for x in xs) + "⟩"

def list_(xs, encode=atom):
    return "[" + ", ".join(encode(x) for x in xs) + "]"

def option(x):
    return "none" if x is None else f"some {x}"

def window(w):
    return "⟨" + ", ".join(option(x) for x in w) + "⟩"

def split(xs, n=24):
    return [xs[i:i+n] for i in range(0, len(xs), n)]

def total(width, f, xs):
    result = [0] * width
    for x in xs:
        vals = f(x)
        require(len(vals) == width, "Summary width mismatch")
        result = [a + b for a, b in zip(result, vals)]
    return result

def emit_blocks(name, typ, blocks, encode, func, summarize):
    require(bool(blocks), f"No blocks for {name}")
    names = []
    lines = []
    for i, block in enumerate(blocks):
        b = f"{name.lower()}Block{i}"
        names.append(b)
        lines += [f"def {b} : {typ} := {encode(block)}",
                  f"theorem {b}_cert : {func} {b} = {list_(summarize(block))} := by decide", ""]
    expressions = [f"({func} {b})" for b in names]
    while len(expressions) > 1:
        expressions = [
            f"(addCounts {expressions[i]} {expressions[i+1]})" if i+1 < len(expressions)
            else expressions[i] for i in range(0, len(expressions), 2)]
    name_summary = f"manuscript{name}Summary"
    theorem = f"manuscript{name}Exact"
    lines += [f"def {name_summary} : List Nat := {expressions[0]}",
              f"theorem {theorem} : {name_summary} = {list_(TARGETS[name])} := by",
              f"  unfold {name_summary}",
              "  simp only [" + ",\n    ".join(b + "_cert" for b in names) + "] <;> decide",
              f"#print axioms {theorem}", ""]
    return lines, names

def catalog(negative):
    section = input_text(PATHS[0]).split("## All results by topic", 1)[1]
    labels = [LABELS.index(m.group(1)) for line in section.splitlines() if line.startswith("- ")
              if (m := re.search(r"\*(Measured|Candidate|Prediction|Correction|Null result)\*", line))]
    if negative:
        labels[0] = (labels[0] + 1) % 5
    return emit_blocks("Catalog", "List Nat", split(labels), list_, "catalogSummary",
                       lambda b: [len(b)] + [b.count(i) for i in range(5)])[0]

def nicer(negative):
    cols = ("narrow_minus69", "narrow_literal", "narrow_plus69", "narrow_plus138")
    entries = rows(1, ("obsid", "number", *cols))
    unique_dict(entries, lambda r: (r["obsid"], nat(r["number"])))
    by = defaultdict(list)
    for r in entries:
        require(re.fullmatch(r"[0-9]{10}", r["obsid"]) is not None and nat(r["number"]) > 0, "NICER identity")
        by[r["obsid"]].append(tuple(optional(r[k]) for k in cols))
    groups = list(by.values())
    if negative:
        for group in groups:
            for i, w in enumerate(group):
                if all(x is not None for x in w):
                    group[i] = (w[0]+1, *w[1:])
                    break
            else:
                continue
            break

    def group_summary(group):
        diffs = [c-b for a,b,c,d in group if b is not None and c is not None]
        all4 = [w for w in group if all(x is not None for x in w)]
        # Exact even-length sign test; Python computes the small-block proposal.
        s = sorted(diffs)
        n = len(s)
        positive = bool(n and s[(n-1)//2] + s[n//2] > 0)
        return [len(group), 1, int(bool(n)), int(positive), len(all4)] + [
            sum(w[i] for w in all4) for i in range(4)]

    return emit_blocks("NICER", "List (List FourWindow)", split(groups, 4),
                       lambda b: list_(b, lambda g: list_(g, window)),
                       "nicerSummary", lambda b: total(9, group_summary, b))[0]

def meerkat(negative):
    h = unique_dict(rows(2, ("filename", "nx", "ny", "NAXIS1", "NAXIS2")), lambda r: r["filename"])
    c = unique_dict(rows(3, ("filename", "listed_inside", "listed_x_fits", "listed_y_fits",
                             "offset_arcmin", "model_residual_arcsec")), lambda r: r["filename"])
    require(set(h) == set(c), "MeerKAT file roster mismatch")
    data = []
    for key, r in c.items():
        n, m = scaled(h[key]["nx"], 1), scaled(h[key]["ny"], 1)
        require(n > 0 and m > 0 and n == scaled(h[key]["NAXIS1"], 1)
                and m == scaled(h[key]["NAXIS2"], 1), "Invalid image size")
        require(r["listed_inside"] in ("0", "1"), "Invalid footprint flag")
        offset, model = scaled(r["offset_arcmin"], 100000), scaled(r["model_residual_arcsec"], 100000)
        require(offset >= 0 and model >= 0, "Negative angular separation")
        data.append((n, m, scaled(r["listed_x_fits"], 1000), scaled(r["listed_y_fits"], 1000),
                     r["listed_inside"] == "1", offset, model))
    if negative:
        n,m,x,y,inside,o,r = data[0]
        data[0] = (n,m,x,y,not inside,o,r)
    def counts(row):
        n,m,x,y,inside,o,r = row
        footprint = 500 <= x <= n*1000+500 and 500 <= y <= m*1000+500
        near = min(abs(x-500),abs(x-n*1000-500),abs(y-500),abs(y-m*1000-500)) <= 1
        return [1, not inside, o>500000, o<8877600, o==8877600, o>8877600,
                o>17997642, o==17997642, r>2545, r==2545, footprint!=inside, near]
    return emit_blocks("MeerKAT", "List ImageRow", split(data),
                       lambda b: list_(b, lambda r: tuple_(*r)), "imageSummary",
                       lambda b: total(12, counts, b))[0]

def sdss(negative):
    hold = json.loads(input_text(PATHS[4]))
    residual = json.loads(input_text(PATHS[5]), parse_float=Decimal)
    observations = unique_dict(hold["observations"], lambda r: r["observation_id"])
    # Every row in the frozen prediction grid is retained, including missing coverage.
    visits = sorted({o["visit"] for o in observations.values()})
    vi = {v:i for i,v in enumerate(visits)}
    grids = {k: [] for k in IDS}
    for pred in IDS:
        res = unique_dict(residual["measurements"][pred], lambda r: r["observation_id"])
        hitkeys = set()
        for idx,(oid,o) in enumerate(observations.items()):
            by = unique_dict(o["measurements"], lambda r: r["id"])
            require(set(IDS) <= set(by), "Incomplete holdout prediction grid")
            m = by[pred]
            a,b,c,d = (OUTCOME[m["primary"]["outcome"]], OUTCOME[m["shifted"]["-1200"]["outcome"]],
                       OUTCOME[m["shifted"]["1200"]["outcome"]], OUTCOME[m["strict_mask"]["outcome"]])
            if a == 2:
                hitkeys.add(oid)
            rr = res.get(oid)
            if rr is None:
                e,f,g = 3,0,0
            else:
                e = OUTCOME[rr["residual_search"]]
                f,g = sign(Decimal(rr["observed_core_contrast"])), sign(Decimal(rr["model_core_contrast"]))
            grids[pred].append((idx,vi[o["visit"]],a,b,c,d,e,f,g))
        require(set(res) == hitkeys, "Residual records must join exactly to primary hits")
    blocks = [grids[k] for k in IDS]
    if negative:
        w = list(blocks[0][0])
        w[3] = 2 if w[3] != 2 else 1
        blocks[0][0] = tuple(w)
    def summary(b):
        def outcomes(i):
            return [sum(r[i]==k for r in b) for k in (2,1,0)]
        hits = [r for r in b if r[2]==2]
        return [len(b)] + sum((outcomes(i) for i in (2,3,4,5)), []) + [
            int(len(hits)>=3 and len({r[1] for r in hits})>=2), sum(r[6]!=3 for r in b)
        ] + outcomes(6) + [sum(r[6]!=3 and r[7]*r[8]>0 for r in b),
                          sum((r[2]==2)!=(r[6]!=3) for r in b)]
    lines,names = emit_blocks("SDSS", "List HoldRow", blocks, lambda b: list_(b, lambda r: tuple_(*r)),
                              "holdSummary", summary)
    lines += ["theorem manuscriptSDSSPerPrediction :",
              "    [" + ", ".join(f"holdDetail {b}" for b in names) + "] =",
              "    " + str(HOLD_DETAILS) + " := by decide",
              "#print axioms manuscriptSDSSPerPrediction", ""]
    return lines

def benchmark(negative):
    stages = ("in_eligible_parent", "passed_gaia", "passed_light_and_model", "passed_with_quasar_anchor")
    by = unique_dict(rows(6, ("name", *stages)), lambda r: r["name"])
    data = [tuple(boolean(r[k]) for k in stages) for r in by.values()]
    if negative:
        data[0] = (not data[0][0], *data[0][1:])
    def counts(r):
        a,b,c,d = r
        return [1,a,b,c,d,(d and not c) or (c and not b) or (b and not a)]
    return emit_blocks("GaiaBenchmark", "List BenchmarkRow", split(data),
                       lambda b: list_(b, lambda r: tuple_(*r)), "benchmarkSummary",
                       lambda b: total(6, counts, b))[0]

def configurations(negative):
    cols = ("passed_gaia", "two_band_light_and_geometry", "anchored_light_and_geometry",
            "prior", "qso_anchor", "stellar_or_redshift_conflict")
    by = unique_dict(rows(7, ("dr3_images", "imaging_status", *cols)), lambda r: r["dr3_images"])
    data = [(IMAGE_STATUS[r["imaging_status"]], *(boolean(r[k]) for k in cols)) for r in by.values()]
    if negative:
        data[0] = ((data[0][0]+1)%4, *data[0][1:])
    def counts(r):
        s,g,l,a,p,q,c = r
        return [1,s==0,s==1,s==2,s==3,l,a,a and not p,not g,a and (not l or not q or c)]
    return emit_blocks("GaiaConfigurations", "List ConfigRow", split(data),
                       lambda b: list_(b, lambda r: tuple_(*r)), "configSummary",
                       lambda b: total(10, counts, b))[0]

BUILDERS = {"Catalog": catalog, "NICER": nicer, "MeerKAT": meerkat,
            "SDSS": sdss, "GaiaBenchmark": benchmark, "GaiaConfigurations": configurations}

def generate(output, case=None, negative=False):
    require(not negative or case is not None, "A negative control must select one case")
    lines = ["import OpenSpace.Manuscript", "set_option maxRecDepth 8192",
             "set_option maxHeartbeats 8000000", "namespace OpenSpace.Manuscript", ""]
    for key,builder in BUILDERS.items():
        if case is None or key == case:
            lines += builder(negative)
    output.write_text("\n".join(lines + ["end OpenSpace.Manuscript", ""]), encoding="utf-8")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", choices=BUILDERS)
    parser.add_argument("--negative", action="store_true")
    args = parser.parse_args()
    generate(args.output, args.case, args.negative)
