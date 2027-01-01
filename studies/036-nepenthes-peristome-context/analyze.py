"""Descriptive audit of Lessware et al. Fig. 4 supplementary worksheet.

No donor identifiers are provided. ANOVA/Tukey values are reproduced solely
as arithmetic checks against the source, not as new biological inference.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from scipy.stats import f_oneway, tukey_hsd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent
SHA256 = "f2b004aa747e89113e3d7c6d8a621acb1f7dbb86648b5661737d1638fc5a1f88"
STAGES = ("proto peristome", "radial alignment", "papillate cells",
          "sharks' teeth", "early elongation", "late elongation",
          "fully formed (mature)")
MEASURES = ("length", "width", "thickness")
PUBLISHED_F = dict(length=306.9, width=350.9, thickness=51.89)
PUBLISHED_DF = dict(length=444, width=444, thickness=129)
# Source Table 2, adjacent-stage thickness comparisons; final bound is reported <.001.
PUBLISHED_TUKEY = (0.997, 0.169, 0.364, 0.384, 0.988, None)

def read(path: Path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("unexpected supplementary archive SHA-256")
    book = load_workbook(path, read_only=True, data_only=True)
    ws = book["Raw data Fig 4"]
    rows = list(ws.values)
    book.close()
    if rows[0] != ("bud developmental stage", "peristome developmental stage",
                   "cell length (μm)", "cell width (μm)", "cell thickness (μm)"):
        raise ValueError("unexpected worksheet columns")
    out = []
    for i, (bud, stage, *values) in enumerate(rows[1:], 2):
        if stage not in STAGES:
            raise ValueError(f"unexpected stage at Excel row {i}")
        vals = {}
        for k, v in zip(MEASURES, values):
            if v == "NA":
                continue
            if not isinstance(v, (float, int)) or not math.isfinite(v) or v <= 0:
                raise ValueError(f"nonpositive/nonfinite measurement at {i}, {k}")
            vals[k] = float(v)
        out.append((i, bud, stage, vals))
    return out

def groups(rows, metric, variant="literal"):
    if metric not in MEASURES or variant not in {"literal", "relabel", "omit", "reconstructed"}:
        raise ValueError("unknown analysis")
    if metric != "thickness" and variant != "literal":
        raise ValueError("alternative applies only to thickness")
    result = {s: [] for s in STAGES}
    for i, _, stage, values in rows:
        if metric not in values:
            continue
        # Post-hoc candidate, not correction of original archive. The blocks
        # are contiguous, the second starts with a separate change in scale.
        if variant in {"omit", "reconstructed"} and 279 <= i <= 290:
            continue
        if variant in {"relabel", "reconstructed"} and 70 <= i <= 90:
            stage = STAGES[0]
        result[stage].append(values[metric])
    return result

def summarize(g):
    out = {}
    for stage, vals in g.items():
        a = np.asarray(vals, dtype=float)
        if len(a):
            out[stage] = {"n": len(a), "mean": float(a.mean()),
                          "se": float(a.std(ddof=1) / np.sqrt(len(a))) if len(a)>1 else None,
                          "median": float(np.median(a)), "min": float(a.min()), "max": float(a.max())}
        else:
            out[stage] = {"n": 0, "mean": None, "se": None, "median": None, "min": None, "max": None}
    return out

def statistics(g):
    stages = [s for s in STAGES if len(g[s])]
    arrays = [g[s] for s in stages]
    n = sum(map(len, arrays))
    f = float(f_oneway(*arrays).statistic)
    tukey = tukey_hsd(*arrays).pvalue
    return {"n": n, "groups": len(stages), "residual_df": n-len(stages), "f": f,
            "adjacent_tukey": [{ "from": a, "to": b, "p": float(tukey[i,i+1])}
                               for i, (a,b) in enumerate(zip(stages, stages[1:]))],
            "stage_summary": summarize(g)}

def run(rows):
    all_variants = {metric: statistics(groups(rows, metric)) for metric in MEASURES}
    alternatives = {v: statistics(groups(rows, "thickness", v))
                    for v in ("relabel","omit","reconstructed")}
    paired = {}
    for stage in STAGES:
        r = [(a["length"], a["width"]) for _,_,s,a in rows
             if s == stage and "length" in a and "width" in a]
        x = np.asarray(r, dtype=float)
        ratio = x[:,0] / x[:,1]
        paired[stage] = {"n": len(x), "radial_longer_count": int((ratio>1).sum()),
                         "equal_count": int((ratio==1).sum()),
                         "mean_row_ratio": float(ratio.mean()),
                         "median_row_ratio": float(np.median(ratio)),
                         "ratio_of_means": float(x[:,0].mean()/x[:,1].mean()),
                         "mean_row_product": float(np.prod(x,axis=1).mean()),
                         "product_of_means": float(np.prod(x.mean(axis=0))),
                         "row_correlation": float(np.corrcoef(x.T)[0,1])}
    # The row product is a rectangle proxy; no observed cell areas are implied.
    return {"archive_sha256":SHA256, "worksheet_rows":len(rows),
            "literal":all_variants, "alternatives":alternatives, "row_pairs":paired,
            "source_table_2":{"F":PUBLISHED_F,"residual_df":PUBLISHED_DF,
                              "adjacent_thickness_tukey":list(PUBLISHED_TUKEY)}}

def main():
    p = argparse.ArgumentParser()
    p.add_argument("workbook", type=Path)
    p.add_argument("--out", type=Path, default=ROOT/"results.json")
    a = p.parse_args()
    result = run(read(a.workbook))
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for metric, r in result["literal"].items():
        print(f"{metric}: literal n={r['n']}, df={r['residual_df']}, F={r['f']:.6f}")
    for v,r in result["alternatives"].items():
        print(f"thickness {v}: n={r['n']}, df={r['residual_df']}, F={r['f']:.6f}")

if __name__ == "__main__":
    main()
