"""Fixed-apical-edge comparison across cumulative deposited contact layers."""
import argparse
import csv
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent

def import_sibling(study, module):
    path=ROOT.parent/study/"analyze.py"
    spec=importlib.util.spec_from_file_location(module,path)
    value=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value

WING=import_sibling("024-wing-disc-context","wing024")
CORE=import_sibling("023-annotated-embryo-context","core023")

def decode_ids(matrix, geometry):
    _, compact = WING.decode(matrix,geometry)
    g=geometry.sort_values("label")
    present=(g.area.to_numpy(float)>0)&np.isfinite(g[["centroid_x","centroid_y"]].to_numpy(float)).all(axis=1)
    ids=g.label.to_numpy(int)[present]
    return set(map(tuple,ids[compact])), set(map(int,ids))

def edge_array(edges):
    return np.array(sorted(edges),dtype=int).reshape(-1,2)

def compare(apical, cumulative, apical_cells, labels):
    if not apical <= cumulative:
        raise ValueError("cumulative edges must contain every apical edge")
    if any(a>=b or a<0 or b>=labels for a,b in cumulative):
        raise ValueError("invalid undirected edge")
    if any(a not in apical_cells or b not in apical_cells for a,b in apical):
        raise ValueError("apical endpoints missing")
    e0=edge_array(apical)
    full=edge_array(cumulative)
    d0=CORE.degrees(e0,labels)
    dc=CORE.degrees(full,labels)
    endpoints=set(e0.ravel())
    added=cumulative-apical
    incident={e for e in added if endpoints.intersection(e)}
    inside={e for e in added if e[0] in apical_cells and e[1] in apical_cells}
    cross={e for e in added if (e[0] in apical_cells)!=(e[1] in apical_cells)}
    outside=added-inside-cross
    # Recover exactly the degree context on the fixed endpoints by including
    # every previously missing contact incident to an endpoint of an apical edge.
    # Unlike a spatial one-hop halo, this must include new contacts BETWEEN
    # retained apical labels too, not just contacts to new labels.
    d_incident=CORE.degrees(edge_array(apical|incident),labels)
    if not np.array_equal(dc[list(endpoints)],d_incident[list(endpoints)]):
        raise AssertionError("incident-depth recovery failed")
    r0=CORE.correlation(e0,d0); rf=CORE.correlation(e0,dc); ri=CORE.correlation(e0,d_incident)
    # Exploratory counterfactual after initial run: adding only outside-label
    # contacts cannot see new contacts between already present labels.
    d_cross=CORE.degrees(edge_array(apical|cross),labels)
    rcross=CORE.correlation(e0,d_cross)
    mismatched_cross_endpoints=int(np.count_nonzero(d_cross[list(endpoints)]!=dc[list(endpoints)]))
    if not np.isfinite([r0,rf,ri]).all():raise ValueError("undefined fixed-edge correlation")
    return dict(apical_cells=len(apical_cells),apical_edges=len(apical),cumulative_edges=len(cumulative),
                extra_edges=len(added),extra_both_apical=len(inside),extra_cross_apical=len(cross),extra_neither_apical=len(outside),
                extra_incident_fixed_endpoints=len(incident),
                mean_apical_degree=float(np.mean(d0[list(apical_cells)])),
                mean_cumulative_degree=float(np.mean(dc[list(apical_cells)])),
                apical_r=r0,cumulative_r_on_apical_edges=rf,incident_recovery_r=ri,
                delta_depth_minus_apical=rf-r0,sign_flip=int(r0*rf<0),
                outside_only_r=rcross,outside_only_endpoint_mismatches=mismatched_cross_endpoints,
                cumulative_r_all_edges=CORE.correlation(full,dc))

def run(cache,out,offline=False):
    meta=pd.read_csv(WING.checked(cache,"wing_region_metadata.csv",offline)).set_index("wing_region")
    series=[]; checkpoints=[]
    for s in WING.SAMPLES:
        g=pd.read_csv(WING.checked(cache,f"cell_geometry_{s}.csv",offline))
        n=int(meta.loc[s,"n_layers"]); gap=float(meta.loc[s,"gap"])
        groups={k:[depth for depth in WING.DEPTHS if WING.choose_layer(depth,gap,n)==k] for k in range(n)}
        groups[n-1].append("full")
        accumulated=set(); apical=None; apical_cells=None; labels=None
        with pd.ExcelFile(WING.checked(cache,f"adjacency_matrices_{s}.xlsx",offline)) as book:
            expected=[str(i) if s.endswith("_mbs") else f"frame_{i}" for i in range(n)]
            if book.sheet_names!=expected: raise ValueError("unexpected sheet sequence")
            for k in range(n):
                geometry=g[g.frame==k]
                matrix=pd.read_excel(book,sheet_name=k,header=None).to_numpy()
                edges,cells=decode_ids(matrix,geometry)
                if k==0: apical=edges; apical_cells=cells; labels=len(geometry)
                if len(geometry)!=labels:raise ValueError("label universe changed across layers")
                accumulated |= edges
                result=dict(sample=s,group="Mbs-RNAi" if s.endswith("_mbs") else "canonical",
                            layer=k,actual_depth_um=round(k*gap,5),**compare(apical,accumulated,apical_cells,labels))
                series.append(result)
                for target in groups[k]:
                    checkpoints.append(dict(target_depth=target,primary=int(target==20 and not s.endswith("_mbs")),**result))
        print(s,n,flush=True)
    out.mkdir(parents=True,exist_ok=True)
    for name,rows in [("series.csv",series),("checkpoints.csv",checkpoints)]:
        with (out/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return series,checkpoints

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=ROOT/"cache")
    p.add_argument("--output",type=Path,default=ROOT/"results")
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    run(a.cache,a.output,a.offline)
