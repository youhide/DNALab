"""Descriptive reanalysis of published Table S10, not a marker design assay."""
import argparse
import hashlib
import json
from pathlib import Path
from collections import Counter
import pandas as pd

SHA = "9987f67fc1c136d33a2e14f4b30ff738b66e6ff5f1d08e85d42f50c6269c970a"
TAXA = ["gracilis", "pervillei", "rafflesiana_s.l."]

def load_tables(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != SHA:
        raise ValueError("Unexpected workbook SHA-256")
    return pd.read_excel(path, sheet_name=["ddRAD-tags", "direct_to_transcriptome"])

def summarize(df, key):
    if df[key].isna().any() or df[key].duplicated().any():
        raise ValueError("Missing or duplicate record ID")
    labels = df[TAXA].fillna("")
    if not labels.isin(["", "male-specific", "sex-associated"]).all().all():
        raise ValueError("Unknown source label")
    specific = labels.eq("male-specific")
    counts = specific.sum(axis=1)
    return {
        "rows": len(df),
        "male_specific_union": int((counts > 0).sum()),
        "by_taxon": {c: int(specific[c].sum()) for c in TAXA},
        "shared_exactly_two": int((counts == 2).sum()),
        "shared_all_three": int((counts == 3).sum()),
        "single_taxon": int((counts == 1).sum()),
        "sex_associated_only": int((counts == 0).sum()),
        "pair_intersections": {
            f"{a}__{b}": int((specific[a] & specific[b]).sum())
            for i, a in enumerate(TAXA) for b in TAXA[i+1:]
        },
    }

def analyze(tables):
    tags, tx = tables["ddRAD-tags"], tables["direct_to_transcriptome"]
    a = summarize(tags, "ddRAD-tag")
    b = summarize(tx, "transcript")
    matched = tags.transcript_hit.dropna()
    component = tx.transcript.str.split("|", regex=False).str[0]
    # Trinity prefix grouping is descriptive, not a validated single gene.
    groups = {}
    for k, group in tx.groupby(component, sort=True):
        groups[k] = {"records": len(group), "taxa": [c for c in TAXA if group[c].eq("male-specific").any()]}
    return {
        "source_sha256": SHA, "ddRAD_tags": a, "direct_transcripts": b,
        "tag_to_transcript": {"matched_tag_rows": len(matched),
                              "distinct_transcript_ids": matched.nunique()},
        "transcript_prefix_groups": groups,
        "shared_prefixes": sum(len(v["taxa"]) > 1 for v in groups.values()),
        "short_tag_shared_fraction": a["shared_exactly_two"]/a["male_specific_union"],
        "transcript_shared_fraction": b["shared_exactly_two"]/b["male_specific_union"],
    }

def figure(result):
    a, b = result["ddRAD_tags"], result["direct_transcripts"]
    series = [("Short RAD tags", a["male_specific_union"], a["shared_exactly_two"]),
              ("Direct transcript records", b["male_specific_union"], b["shared_exactly_two"]),
              ("Transcript prefix groups", len(result["transcript_prefix_groups"]), result["shared_prefixes"])]
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="350" viewBox="0 0 900 350">',
             '<rect width="900" height="350" fill="#171c29" rx="14"/>',
             '<g fill="#edf2fa" font-family="sans-serif">',
             '<text x="36" y="40" font-size="23">Nepenthes: shared male-specific records</text>',
             '<text x="36" y="66" font-size="13" fill="#adb9d1">Published Table S10 • selected candidates, not genome-wide sensitivity</text>']
    for i,(name,n,shared) in enumerate(series):
        y=104+i*68
        lines.extend([f'<text x="36" y="{y+18}" font-size="15">{name}</text>',
                      f'<rect x="290" y="{y}" width="470" height="24" rx="5" fill="#35435a"/>',
                      f'<rect x="290" y="{y}" width="{470*shared/n:.3f}" height="24" rx="5" fill="#6ee7bc"/>',
                      f'<text x="775" y="{y+18}" font-size="15">{shared}/{n}</text>'])
    lines += ['<text x="36" y="321" font-size="13" fill="#adb9d1">Different record types and candidate selection; percentages are not comparable assay performance.</text>','</g></svg>']
    return "\n".join(lines)+"\n"

if __name__ == "__main__":
    p=argparse.ArgumentParser();p.add_argument("workbook");p.add_argument("--out",type=Path,default=Path(__file__).parent)
    a=p.parse_args(); r=analyze(load_tables(a.workbook));a.out.mkdir(parents=True,exist_ok=True);(a.out/"figures").mkdir(exist_ok=True)
    (a.out/"results.json").write_text(json.dumps(r,indent=2,sort_keys=True)+"\n")
    (a.out/"figures"/"overlap.svg").write_text(figure(r))
