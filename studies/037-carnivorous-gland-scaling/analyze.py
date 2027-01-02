"""Audit printed anatomical scaling factors; no raw specimen data or biological intervention."""
from __future__ import annotations
import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
SOURCE_SHA = "fa117bba9a80a1c8171bb7de586d5a45fced8b078a84b5c592d6616c7ed6d7dd"
LABELS = [
    "Drosophyllum lusitanicum | sessile",
    "Drosophyllum lusitanicum | stalked",
    "Drosera capensis | stalked",
    "Drosera roseana | stalked",
    "Dionaea muscipula | sessile",
    "Nepenthes × ventrata | sessile",
]
METRICS = ("volume mean", "volume SD", "marker mass mean", "marker mass SD")
STAGES = ("cell_to_gland", "gland_to_zone")
TABLE_IDS = ("plants-12-00341-t001", "plants-12-00341-t002")
Interval = tuple[Q, Q]


def intersect(*args: Interval) -> Interval:
    return max(x[0] for x in args), min(x[1] for x in args)


def feasible(i: Interval) -> bool:
    return i[0] <= i[1]


def rounded(s: str) -> Interval:
    s = s.strip().replace(",", "")
    value = Q(s)
    decimals = len(s.split(".")[1]) if "." in s else 0
    half = Q(1, 2 * 10 ** decimals)
    if value - half <= 0:
        raise ValueError("This audit requires strictly positive rounded quantities")
    return value - half, value + half


def ratio(n: Interval, d: Interval) -> Interval:
    if not feasible(n) or not feasible(d) or d[0] <= 0:
        raise ValueError("Invalid positive interval ratio")
    return n[0] / d[1], n[1] / d[0]


def product(a: Interval, b: Interval) -> Interval:
    if not feasible(a) or not feasible(b) or min(a[0], b[0]) <= 0:
        raise ValueError("Invalid positive interval product")
    return a[0] * b[0], a[1] * b[1]


def midpoint(i: Interval) -> Q:
    if not feasible(i):
        raise ValueError("No feasible midpoint")
    return sum(i) / 2


def num(i: Interval) -> list[float]:
    return [round(float(x), 9) for x in i]


def pair(cell: str) -> tuple[str, str]:
    a = cell.split("±")
    if len(a) != 2:
        raise ValueError(f"Expected printed mean and SD: {cell}")
    return a[0].strip(), a[1].strip()


def read_source(path: Path) -> dict:
    b = path.read_bytes()
    if hashlib.sha256(b).hexdigest() != SOURCE_SHA:
        raise ValueError("Source byte hash mismatch; review source revision before analyzing")
    root = ET.fromstring(b)

    def table(table_id: str) -> tuple[list[str], dict]:
        w = root.find(f".//table-wrap[@id='{table_id}']")
        if w is None:
            raise ValueError("Missing source table")
        rows = w.findall(".//tr")
        # Species header has one two-column span; footnotes are siblings
        # of italicized names. Use their exact XML labels, not a flattened
        # search snippet whose spanned columns might shift.
        species = []
        for c in list(rows[0])[1:]:
            it = c.find("italic")
            name = "".join(it.itertext()).strip() if it is not None else "".join(c.itertext()).strip()
            # Nepenthes may contain inline italic + nonitalic hybrid sign.
            text = "".join(c.itertext()).strip().replace("\n", " ")
            if "Nepenthes" in text:
                name = "Nepenthes × ventrata"
            species.extend([name] * int(c.attrib.get("colspan", "1")))
        kinds = ["".join(c.itertext()).strip() for c in list(rows[1])[1:]]
        labels = [f"{s} | {k}" for s, k in zip(species, kinds, strict=True)]
        if labels != LABELS:
            raise ValueError(f"Unexpected source column identity: {labels}")
        data = {}
        for tr in rows[2:]:
            cells = ["".join(c.itertext()).strip() for c in tr]
            data[cells[0]] = cells[1:]
        return labels, data

    labels, t1 = table(TABLE_IDS[0])
    labels2, t2 = table(TABLE_IDS[1])
    assert labels == labels2

    def find(tab, starts):
        found = [v for k, v in tab.items() if k.startswith(starts)]
        if len(found) != 1 or len(found[0]) != 6:
            raise ValueError(f"Ambiguous/shifted row: {starts}")
        return found[0]

    # Only printed anatomical counts and observable volume/mass summaries.
    # Do not ingest or calculate nutrient uptake, growth or efficacy.
    return {
        "labels": labels,
        "anatomy": {
            "cells_per_gland": [pair(x)[0] for x in find(t1, "Cells per Gland")],
            "glands_per_zone": [pair(x)[0] for x in find(t1, "Glands/DZ")],
            "cells_per_zone": [pair(x)[0] for x in find(t1, "Cells/DZ")],
            "gland_area": [pair(x)[0] if x else None for x in find(t1, "Gland Area")],
            "cell_area": [pair(x)[0] if x else None for x in find(t1, "Cell Area")],
        },
        "scaling": {
            metric: [find(t2, f"{prefix} {level}")[i].split("±")[k].strip()
                     for level in ("Cell", "Gland", "DZ") for i in range(6)]
            for prefix, k, metric in [
                ("Volume per", 0, METRICS[0]), ("Volume per", 1, METRICS[1]),
                ("FITC-BSA per", 0, METRICS[2]), ("FITC-BSA per", 1, METRICS[3])]
        },
    }


def units(data, i):
    """Each metric has printed value intervals for cell, gland, zone."""
    return [tuple(rounded(data["scaling"][m][j * 6 + i]) for j in range(3)) for m in METRICS]


def constraints(data, i):
    u = units(data, i)
    stage = [[ratio(x[j + 1], x[j]) for x in u] for j in range(2)]
    return stage, [ratio(x[2], x[0]) for x in u]


def mapping(i, swap):
    return 1 - i if swap and i < 2 else i


def witness(a, b, total, u):
    """Exact joint witness, respecting one shared middle value per metric."""
    if not feasible(a) or not feasible(b):
        return None
    possible = intersect(product(a, b), total)
    if not feasible(possible):
        return None
    t = midpoint(possible)
    g = midpoint(intersect(a, (t / b[1], t / b[0])))
    h = t / g
    assert a[0] <= g <= a[1] and b[0] <= h <= b[1]
    for cell, gland, zone in u:
        y = intersect(gland, (cell[0] * g, cell[1] * g),
                      (zone[0] / h, zone[1] / h))
        assert feasible(y), "Pairwise interval intersection should imply joint feasibility"
        middle = midpoint(y)
        assert cell[0] <= middle / g <= cell[1]
        assert zone[0] <= middle * h <= zone[1]
    return g, h


def analyze(data):
    a = data["anatomy"]
    rows = []
    for i, label in enumerate(data["labels"]):
        stage, totals = constraints(data, i)
        common = [intersect(*r) for r in stage]
        rows.append({
            "label": label,
            "combined_intervals": dict(zip(STAGES, map(num, common))),
            "metric_intervals": {s: dict(zip(METRICS, map(num, r))) for s, r in zip(STAGES, stage)},
            "declared_count_means": [int(a[k][i].replace(",", "")) for k in ("cells_per_gland", "glands_per_zone")],
            "total_interval": num(intersect(*totals)),
        })
    summaries = []
    for swap_cell, swap_gland in ((False, False), (True, False), (False, True), (True, True)):
        metric_matches = 0
        stage_matches = 0
        joint = 0
        joint_with_zone = 0
        row_results = []
        for i, label in enumerate(data["labels"]):
            stage, totals = constraints(data, i)
            c = rounded(a["cells_per_gland"][mapping(i, swap_cell)])
            g = rounded(a["glands_per_zone"][mapping(i, swap_gland)])
            raw = (c, g)
            common = [intersect(*r, s) for r, s in zip(stage, raw)]
            match_counts = [sum(feasible(intersect(q, s)) for q in r) for r, s in zip(stage, raw)]
            metric_matches += sum(match_counts)
            stage_matches += sum(map(feasible, common))
            w = witness(*common, intersect(*totals), units(data, i))
            joint += w is not None
            # The published combined anatomy count belongs to the same
            # source column only for identity or simultaneous transposition.
            same_column = mapping(i, swap_cell) == mapping(i, swap_gland)
            w_zone = None
            if same_column:
                zone = rounded(a["cells_per_zone"][mapping(i, swap_cell)])
                w_zone = witness(*common, intersect(*totals, zone), units(data, i))
                joint_with_zone += w_zone is not None
            row_results.append({
                "label": label,
                "metric_matches_by_stage": match_counts,
                "common_stage_matches": list(map(feasible, common)),
                "joint_exact_witness": [str(x) for x in w] if w else None,
                "joint_with_anatomical_zone_witness": [str(x) for x in w_zone] if w_zone else None,
                "anatomical_zone_comparable": same_column,
            })
        summaries.append({
            "swap_cell_counts": swap_cell, "swap_gland_counts": swap_gland,
            "metric_matches_of_48": metric_matches, "stages_of_12": stage_matches,
            "joint_rows_of_6": joint,
            "joint_with_zone_rows": joint_with_zone,
            "zone_comparable_rows": sum(r["anatomical_zone_comparable"] for r in row_results),
            "rows": row_results,
        })
    area_consistency = []
    for i in range(6):
        if a["gland_area"][i] is not None:
            r = ratio(rounded(a["gland_area"][i]), rounded(a["cell_area"][i]))
            area_consistency.append({"label": data["labels"][i], "area_ratio_interval": num(r),
                                     "matches_declared_cell_count": feasible(intersect(r, rounded(a["cells_per_gland"][i])))})
    return {"title":"Printed constant-multiplier consistency audit", "source_sha256": SOURCE_SHA,
            "columns":rows, "four_mapping_sensitivities":summaries, "anatomical_area_ratio_check":area_consistency,
            "not_specimen_level":True, "raw_data_not_available":True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    out = analyze(read_source(args.source))
    args.output.write_text(json.dumps(out, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    for m in out["four_mapping_sensitivities"]:
        print({k:v for k,v in m.items() if k!="rows"})


if __name__ == "__main__":
    main()
