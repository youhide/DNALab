"""Within-species expression-distance validation across deposited platforms.
No feature-level biological targets, lineage, or intervention inference.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.stats import rankdata

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74387/matrix/GSE74387_series_matrix.txt.gz"
SHA = "fddb2ea279e3850d3a9ce98a1ad42f3bcf6a6f26de00a6478f20709b10e675a9"
ROOT = Path(__file__).resolve().parent
DAYS = [0, 7, 14]
SPECIES = {"Aco": "Acomys cahirinus", "Mus": "Mus musculus"}
METRICS = ["RMS", "MAE", "Pearson distance", "Spearman distance", "Baseline scaled RMS"]


def load(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("Source checksum mismatch")
    raw = gzip.decompress(raw).decode("utf-8")
    def fields(name):
        lines = [x for x in raw.splitlines() if x.startswith(name + "\t")]
        if len(lines) != 1:
            raise ValueError(f"Missing or ambiguous metadata: {name}")
        return next(csv.reader([lines[0]], delimiter="\t"))[1:]
    title = fields("!Sample_title")
    ids = fields("!Sample_geo_accession")
    organism = fields("!Sample_organism_ch1")
    platform = fields("!Sample_platform_id")
    proc = fields("!Sample_data_processing")
    if len(ids) != 33 or len(set(ids)) != 33 or set(platform) != {"GPL16570"} or not all("RMA" in s for s in proc):
        raise ValueError("Unexpected sample data")
    matrix = raw.split("!series_matrix_table_begin\n", 1)[1].split("!series_matrix_table_end", 1)[0]
    df = pd.read_csv(io.StringIO(matrix), sep="\t", index_col=0)
    if df.columns.tolist() != ids or not df.index.is_unique or df.shape != (41345, 33):
        raise ValueError("Unexpected feature or sample alignment")
    x = df.to_numpy(dtype=float).T
    if not np.isfinite(x).all() or x.min() < 0 or x.max() > 20:
        raise ValueError("Unexpected deposited RMA scale")
    groups = {s: {d: [] for d in DAYS} for s in SPECIES}
    for i, (t, org) in enumerate(zip(title, organism, strict=True)):
        m = re.fullmatch(r"(Aco|Mus) - Day (0|7|14) r([1-6])", t)
        if not m or SPECIES[m[1]] != org:
            raise ValueError("Invalid source label")
        groups[m[1]][int(m[2])].append(i)
    if any(len(groups[s][d]) != n for s, n in [("Aco",5),("Mus",6)] for d in DAYS):
        raise ValueError("Unexpected groups")
    return x, groups


def corr_distance(x, ref):
    a, b = x - x.mean(), ref - ref.mean()
    denom = np.linalg.norm(a)*np.linalg.norm(b)
    if denom == 0:
        raise ValueError("Undefined correlation")
    return float(np.clip(1 - a @ b / denom, 0, 2))


def distance(x, baseline, metric):
    ref = baseline.mean(axis=0)
    diff = x - ref
    if metric == "RMS":
        return float(np.sqrt(np.mean(diff**2)))
    if metric == "MAE":
        return float(np.mean(np.abs(diff)))
    if metric == "Pearson distance":
        return corr_distance(x, ref)
    if metric == "Spearman distance":
        return corr_distance(rankdata(x), rankdata(ref))
    if metric == "Baseline scaled RMS":
        scale = np.maximum(baseline.std(axis=0, ddof=1), .25)
        return float(np.sqrt(np.mean((diff/scale)**2)))
    raise ValueError(metric)


def decompose(samples, baseline):
    center = samples.mean(axis=0)
    ref = baseline.mean(axis=0)
    total = np.mean((samples-ref)**2)
    centroid = np.mean((center-ref)**2)
    dispersion = np.mean((samples-center)**2)
    if not np.isclose(total, centroid + dispersion, rtol=1e-12, atol=1e-12):
        raise AssertionError("Decomposition did not close")
    return {"mean_square": float(total), "centroid_square": float(centroid), "dispersion": float(dispersion)}


def audit(x, groups):
    # Fix high-signal subset ONLY from unwounded arrays in both species,
    # using each species' own median cutoff; intersection avoids outcome selection.
    high = np.ones(x.shape[1], dtype=bool)
    for s in SPECIES:
        base = x[groups[s][0]].mean(axis=0)
        high &= base >= np.median(base)
    out = {"features": int(x.shape[1]), "common_baseline_upper_half": int(high.sum()), "rows": [], "decomposition": []}
    for subset, selected in [("all", np.ones(x.shape[1], dtype=bool)), ("baseline-high", high)]:
        y = x[:, selected]
        for species in SPECIES:
            groups_s = groups[species]
            b = y[groups_s[0]]
            d7,d14 = y[groups_s[7]], y[groups_s[14]]
            for metric in METRICS:
                a = np.array([distance(v,b,metric) for v in d7])
                c = np.array([distance(v,b,metric) for v in d14])
                baseline_dist = [distance(v,np.delete(b,i,axis=0),metric) for i,v in enumerate(b)]
                shifts = []
                for i in range(len(b)):
                    sub = np.delete(b,i,axis=0)
                    shifts.append(np.mean([distance(v,sub,metric) for v in d14])-np.mean([distance(v,sub,metric) for v in d7]))
                out["rows"].append({"subset":subset,"species":species,"metric":metric,
                    "n0":len(b),"n7":len(a),"n14":len(c),
                    "baseline_loo_mean":float(np.mean(baseline_dist)),
                    "day7_mean":float(a.mean()),"day14_mean":float(c.mean()),"delta":float(c.mean()-a.mean()),
                    "fractional_reduction":float(1-c.mean()/a.mean()),
                    "day7_min":float(a.min()),"day7_max":float(a.max()),
                    "day14_min":float(c.min()),"day14_max":float(c.max()),
                    "pairs_closer":int((c[:,None]<a).sum()),"pair_count":int(len(a)*len(c)),
                    "loo_min_delta":float(min(shifts)),"loo_max_delta":float(max(shifts))})
            a,c=decompose(d7,b),decompose(d14,b)
            out["decomposition"].append({"subset":subset,"species":species,"day7":a,"day14":c,
                "change":{k:c[k]-a[k] for k in a}})
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("matrix",type=Path)
    p.add_argument("--output",type=Path,default=ROOT/"results.json")
    args=p.parse_args()
    x,g=load(args.matrix)
    result=audit(x,g)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
