#!/usr/bin/env python3
"""Trusted JSON-to-Lean adapter for frozen TESS screening evidence.

No photometry, catalog queries, or floating-point computations are performed.
JSON decimal tokens become exact integer numerator/positive denominator pairs.
The independently frozen claims file supplies expected totals; they are never
recomputed by this adapter and then used as their own verification target.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DEFAULT_CLAIMS = HERE / "tess-claims.json"
COUNT_FIELDS = (
    "exploration", "acquiredPairs", "measuredPairs", "discoveryOnly",
    "belowDiscovery", "insufficientDiscovery", "insufficientCoverage",
    "belowTwoSector", "unvetoed", "vetoed",
)
RAW = {
    "below_discovery_threshold": "belowDiscovery",
    "insufficient_discovery_coverage": "insufficientDiscovery",
    "insufficient_coverage": "insufficientCoverage",
    "below_two_sector_threshold": "belowTwoSector",
    "two_sector_periodic_dip": "unvetoed",
    "periodic_dip_with_veto": "vetoed",
}


def read_json(path: Path):
    def reject_constant(value):
        raise ValueError(f"Non-finite JSON token {value} in {path}")

    def unique_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate JSON key {key!r} in {path}")
            result[key] = value
        return result

    return json.loads(path.read_text(), parse_float=Decimal,
                      parse_constant=reject_constant, object_pairs_hook=unique_keys)


def natural(value, label="natural") -> int:
    if type(value) is not int or value < 0:
        raise ValueError(f"{label} must be a nonnegative integer")
    return value


def boolean(value, label="boolean") -> bool:
    if type(value) is not bool:
        raise ValueError(f"{label} must be a JSON boolean")
    return value


def exact_score(value) -> tuple[int, int] | None:
    if value is None:
        return None
    if type(value) not in (int, Decimal):
        raise ValueError("Score must be an exact JSON integer/decimal or null")
    if isinstance(value, Decimal) and not value.is_finite():
        raise ValueError("Non-finite score")
    result = Fraction(value)
    return result.numerator, result.denominator


@dataclass(frozen=True)
class Measurement:
    snr: tuple[int, int] | None
    supported: int
    covered: int | None


@dataclass(frozen=True)
class Product:
    tic: int
    sector: int
    sha256: int
    bytes: int
    valid_cadences: int
    total_cadences: int


@dataclass(frozen=True)
class Row:
    tic: int
    planned_tic: int
    control: bool
    discovery_sector: int
    validation_sector: int
    discovery_coverage: bool
    discovery: Measurement | None
    validation: Measurement | None
    validation_acquired: bool
    gate_used: bool
    recorded_gate: bool | None
    veto: bool
    raw: str
    sources: tuple[Product, ...]


@dataclass(frozen=True)
class Campaign:
    claims: dict
    batches: tuple[tuple[Row, ...], ...]
    input_receipts: tuple[dict, ...]


def measurement(record) -> Measurement | None:
    if record is None:
        return None
    return Measurement(exact_score(record["snr"]),
                       natural(record["supported_events"], "supported_events"),
                       natural(record["covered_events"], "covered_events"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def product(record) -> Product:
    fingerprint = record["sha256"]
    if not isinstance(fingerprint, str) or not re.fullmatch(r"[0-9a-f]{64}", fingerprint):
        raise ValueError("Malformed product SHA-256")
    return Product(natural(record["tic_id"]), natural(record["sector"]),
                   int(fingerprint, 16), natural(record["bytes"]),
                   natural(record["valid_cadences"]), natural(record["total_cadences"]))


def row_from_records(target: dict, selected: dict, pinned: dict) -> Row:
    role = target["role"]
    if role not in {"exploration", "known_control"} or selected["role"] != role:
        raise ValueError("Unrecognized or changed target role")
    if target["disposition"] not in RAW:
        raise ValueError("Incomplete/error/unknown target cannot be certified")
    expected = selected["products"]
    frozen = pinned["products"]
    if len(expected) != 2 or len(frozen) != 2:
        raise ValueError("A frozen plan must contain exactly two intended products")
    for a, b in zip(expected, frozen):
        for field in ("sector", "filename", "uri"):
            if a[field] != b[field]:
                raise ValueError(f"Selection/plan product mismatch: {field}")
    sources = target["sources"]
    if len(sources) not in (1, 2):
        raise ValueError("Only completed one-product or two-product rows are supported")
    for source, pin in zip(sources, frozen):
        for field in ("sector", "filename", "uri", "sha256", "bytes"):
            if source[field] != pin[field]:
                raise ValueError(f"Source/plan mismatch: {field}")
    acquired = len(sources) == 2
    d = measurement(target.get("discovery"))
    v = measurement(target.get("validation"))
    gate = target.get("discovery_gate")
    if gate is not None:
        if gate["minimum_discovery_snr"] != 7 or gate["minimum_supported_events"] != 3:
            raise ValueError("Discovery thresholds changed")
        coverage = boolean(gate["coverage_sufficient"], "coverage_sufficient")
        if boolean(gate["control_forces_full_pair"]) != (role == "known_control"):
            raise ValueError("Control override inconsistent with selected role")
        recorded_gate = boolean(gate["validation_needed"], "validation_needed")
        if d is not None:
            if (exact_score(gate["discovery_snr"]) != d.snr or
                    natural(gate["supported_events"]) != d.supported):
                raise ValueError("Gate/assessment discovery measurements disagree")
        elif "discovery_snr" in gate:
            # A later sector can be acquired but fail coverage. Preserve the
            # already assessed discovery gate without inventing validation data.
            supported = natural(gate["supported_events"])
            d = Measurement(exact_score(gate["discovery_snr"]), supported, None)
        if "full_two_sector_measurement" in target:
            if boolean(target["full_two_sector_measurement"]) != acquired:
                raise ValueError("Acquisition status disagrees with source receipts")
    else:
        recorded_gate = None
        # Successful original assessment implies enough() was passed. Its
        # flattened time span is not present and is not reconstructed here.
        coverage = d is not None
    flags = target.get("flags", [])
    if not isinstance(flags, list) or any(not isinstance(f, str) for f in flags):
        raise ValueError("Malformed flags")
    return Row(
        natural(target["tic_id"]), natural(selected["tic_id"]), role == "known_control",
        natural(expected[0]["sector"]), natural(expected[1]["sector"]), coverage,
        d, v, acquired, gate is not None, recorded_gate, bool(flags),
        RAW[target["disposition"]], tuple(product(source) for source in sources),
    )


def load_campaign(claims_path: Path = DEFAULT_CLAIMS, root: Path = ROOT) -> Campaign:
    claims = read_json(claims_path)
    if claims.get("schema_version") != 1:
        raise ValueError("Unsupported claims schema")
    batches = []
    receipts = []
    names = []
    for declared in claims["batches"]:
        name = declared["name"]
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
            raise ValueError("Unsafe batch name")
        if name in names:
            raise ValueError("Repeated batch in claims")
        names.append(name)
        folder = root / "results" / name
        paths = [folder / filename for filename in ("selection.json", "plan.json", "evidence.json")]
        selection, plan, evidence = [read_json(path) for path in paths]
        if sha256(paths[1]) != evidence["plan_sha256"]:
            raise ValueError("Evidence does not reference the supplied pinned plan")
        if evidence["algorithm"] != "spoc-two-sector-bls-v1":
            raise ValueError("Different detector is outside this certificate")
        selected, pinned, targets = (item["targets"] for item in (selection, plan, evidence))
        if not len(selected) == len(pinned) == len(targets):
            raise ValueError("Selection/plan/evidence target counts disagree")
        for rows in (selected, pinned, targets):
            ids = [natural(row["tic_id"]) for row in rows]
            if len(ids) != len(set(ids)):
                raise ValueError("Duplicate TIC inside a deposited batch")
        # Preserve original order and original IDs; no Python deduplication of
        # exploration rows or product receipts precedes Lean's checks.
        encoded = tuple(row_from_records(t, s, p) for t, s, p in zip(targets, selected, pinned))
        batches.append(encoded)
        receipts.extend({"path": str(path.relative_to(root)), "sha256": sha256(path)} for path in paths)
        counts_literal(declared["counts"])
    counts_literal(claims["totals"])
    for field in ("control_tic", "control_occurrences", "unique_products", "acquired_bytes",
                  "valid_native_cadences", "total_native_cadences"):
        natural(claims[field], field)
    return Campaign(claims, tuple(batches), tuple(receipts))


def bool_literal(value: bool) -> str:
    return "true" if value else "false"


def measurement_literal(value: Measurement | None) -> str:
    if value is None:
        return "none"
    score = "none" if value.snr is None else f"(some ⟨({value.snr[0]}), {value.snr[1]}⟩)"
    covered = "none" if value.covered is None else f"(some {value.covered})"
    return f"(some ⟨{score}, {value.supported}, {covered}⟩)"


def product_literal(p: Product) -> str:
    return f"⟨{p.tic}, {p.sector}, {p.sha256}, {p.bytes}, {p.valid_cadences}, {p.total_cadences}⟩"


def row_literal(r: Row) -> str:
    gate = "none" if r.recorded_gate is None else f"(some {bool_literal(r.recorded_gate)})"
    sources = "[" + ", ".join(product_literal(p) for p in r.sources) + "]"
    return (f"⟨{r.tic}, {r.planned_tic}, {bool_literal(r.control)}, "
            f"{r.discovery_sector}, {r.validation_sector}, {bool_literal(r.discovery_coverage)}, "
            f"{measurement_literal(r.discovery)}, {measurement_literal(r.validation)}, "
            f"{bool_literal(r.validation_acquired)}, {bool_literal(r.gate_used)}, {gate}, "
            f"{bool_literal(r.veto)}, .{r.raw}, {sources}⟩")


def counts_literal(counts: dict) -> str:
    if set(counts) != set(COUNT_FIELDS):
        raise ValueError("Missing or unknown count field")
    return "⟨" + ", ".join(str(natural(counts[key], key)) for key in COUNT_FIELDS) + "⟩"


def preamble() -> list[str]:
    return ["import OpenSpace.Tess", "set_option maxRecDepth 100000",
            "set_option maxHeartbeats 8000000", "namespace OpenSpace.Tess", ""]


def generate(campaign: Campaign) -> str:
    lines = preamble()
    for receipt in campaign.input_receipts:
        lines.append(f"-- {receipt['path']} SHA-256 {receipt['sha256']}")
    reports = []
    for index, rows in enumerate(campaign.batches):
        lines += [f"def tessBatch{index} : List Row := [",
                  ",\n".join("  " + row_literal(row) for row in rows), "]", ""]
        name = f"tessBatch{index}RowsCorrect"
        lines += [f"theorem {name} : tessBatch{index}.all (fun r => decide (rowCorrect r)) = true := by decide"]
        reports.append(name)
        name = f"tessBatch{index}Counts"
        expected = counts_literal(campaign.claims["batches"][index]["counts"])
        lines += [f"theorem {name} : summarize tessBatch{index} = {expected} := by decide", ""]
        reports.append(name)
    chain = " ++ ".join(f"tessBatch{i}" for i in range(len(campaign.batches))) or "[]"
    lines += [f"def tessCampaign : List Row := {chain}", ""]
    claims = campaign.claims
    assertions = {
        "tessCampaignCounts": f"summarize tessCampaign = {counts_literal(claims['totals'])}",
        "tessExplorationTicsUnique": "distinctKeys ((explorationRows tessCampaign).map Row.tic) = true",
        "tessRepeatedControl": "(tessCampaign.filter Row.control).length = "
            f"{claims['control_occurrences']} ∧ "
            "((tessCampaign.filter Row.control).map Row.tic).eraseDups = "
            f"[{claims['control_tic']}]",
        "tessOutcomeCounts": f"passes (outcomes tessCampaign) = {claims['totals']['unvetoed'] + claims['totals']['vetoed']} ∧ "
            f"failures (outcomes tessCampaign) = {claims['totals']['belowTwoSector']} ∧ "
            f"unmeasured (outcomes tessCampaign) = {claims['totals']['discoveryOnly'] + claims['totals']['insufficientCoverage']}",
        "tessProductIdentitiesUnique": "distinctKeys ((uniqueProducts tessCampaign).map Product.sha256) = true ∧ "
            "distinctKeys ((uniqueProducts tessCampaign).map (fun p => (p.tic, p.sector))) = true",
        "tessProductTotals": f"(uniqueProducts tessCampaign).length = {claims['unique_products']} ∧ "
            f"((uniqueProducts tessCampaign).map Product.bytes).sum = {claims['acquired_bytes']} ∧ "
            f"((uniqueProducts tessCampaign).map Product.validCadences).sum = {claims['valid_native_cadences']} ∧ "
            f"((uniqueProducts tessCampaign).map Product.totalCadences).sum = {claims['total_native_cadences']}",
    }
    for name, assertion in assertions.items():
        lines += [f"theorem {name} : {assertion} := by decide", ""]
        reports.append(name)
    lines += [f"#print axioms {name}" for name in reports]
    lines += ["", "end OpenSpace.Tess", ""]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--claims", type=Path, default=DEFAULT_CLAIMS)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    campaign = load_campaign(args.claims, args.root)
    content = generate(campaign)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(content)
    if args.receipt:
        args.receipt.write_text(json.dumps({
            "claims_path": str(args.claims), "claims_sha256": sha256(args.claims),
            "adapter_sha256": sha256(Path(__file__)),
            "certificate_sha256": hashlib.sha256(content.encode()).hexdigest(),
            "inputs": campaign.input_receipts,
            "scope": "Exact encoded decisions, finite counts and uniqueness; not astrophysical validation.",
        }, indent=2) + "\n")
    print(f"Generated TESS certificate for {len(campaign.batches)} frozen batches.")


if __name__ == "__main__":
    main()
