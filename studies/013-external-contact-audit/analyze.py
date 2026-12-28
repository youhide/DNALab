#!/usr/bin/env python3
"""External mouse hind-paw segmentation audit with frozen same-edge metrics."""
from pathlib import Path
import argparse,hashlib,importlib.util,json,os,subprocess,tempfile
import numpy as np,pandas as pd
from scipy import ndimage as ndi
HERE=Path(__file__).resolve().parent
def module(name,folder):
    s=importlib.util.spec_from_file_location(name,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def fetch(cache,offline):
    cache.mkdir(parents=True,exist_ok=True)
    files={}
    for name,s in json.loads((HERE/"inputs.json").read_text()).items():
        p=cache/name
        if not p.exists():
            if offline:raise ValueError("missing input")
            with tempfile.NamedTemporaryFile(dir=cache,delete=False) as f:tmp=Path(f.name)
            try:
                subprocess.run(["curl","--fail","--silent","--show-error","--location","--max-time","90","--output",str(tmp),s["url"]],check=True)
                if hashlib.sha256(tmp.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum")
                tmp.replace(p)
            finally:tmp.unlink(missing_ok=True)
        if hashlib.sha256(p.read_bytes()).hexdigest()!=s["sha256"]:raise ValueError("checksum")
        a=np.load(p,allow_pickle=False)
        if a.shape!=(15,460,460) or a.dtype!=np.uint16:raise ValueError("wrong shape or data type")
        files[name.split("-segmentation")[0]]=a
    return files
def face_contacts(lab,ignore_zero=True):
    pairs=[]
    for x,y in ((lab[1:,:],lab[:-1,:]),(lab[:,1:],lab[:,:-1])):
        m=x!=y
        if ignore_zero:m&=(x!=0)&(y!=0)
        pairs.append(np.sort(np.column_stack([x[m],y[m]]),axis=1))
    e,c=np.unique(np.vstack(pairs),axis=0,return_counts=True)
    return {(int(u),int(v)):int(q) for (u,v),q in zip(e,c,strict=True)}
def convert(lab):
    # Archived labels have zero membrane pixels. Preserve existing label IDs
    # and use exactly 009's nearest-label face-count proxy for those gaps.
    ids=set(map(int,np.unique(lab)))-{0}
    if not ids or not (lab==0).any():raise ValueError("unexpected mask")
    direct=face_contacts(lab)
    iz=ndi.distance_transform_edt(lab==0,return_distances=False,return_indices=True)
    filled=lab[tuple(iz)]
    if set(map(int,np.unique(filled)))!=ids:raise ValueError("label mismatch")
    c=face_contacts(filled)
    bad=set(map(int,np.unique(np.concatenate([lab[0],lab[-1],lab[:,0],lab[:,-1],filled[0],filled[-1],filled[:,0],filled[:,-1]]))))-{0}
    marked=np.bincount(lab.ravel())
    tiny={i for i in ids if marked[i]<10};bad|=tiny
    # Check disconnected labelled regions; treat those fragmented labels as
    # incomplete rather than merge their separate territories without caveat.
    slices=ndi.find_objects(lab)
    fragmented={i for i in ids if ndi.label(lab[slices[i-1]]==i)[1]!=1}
    bad|=fragmented
    return ids,direct,c,filled,bad,tiny,fragmented
def graph(ids,c,threshold):
    g={i:set() for i in ids}
    for (u,v),length in c.items():
        if length>=threshold:g[u].add(v);g[v].add(u)
    return g
def centers(lab,ids):
    return dict(zip(sorted(ids),ndi.center_of_mass(np.ones(lab.shape),lab,index=sorted(ids)),strict=True))
def run(out,offline):
    d=module("context","011-degree-context-audit");p=module("planar","012-planar-crop-control");n=module("null","010-degree-preserving-baseline");a=module("animal","009-animal-epithelial-adjacency")
    data=fetch(HERE/".cache",offline);rows=[];qc=[];maps={}
    for region,movie in sorted(data.items()):
        for frame in (0,7,14): # first frame primary; fixed midpoint/last sensitivity
            lab=movie[frame];ids,direct,c,filled,bad,tiny,frag=convert(lab);g1=graph(ids,c,1)
            interior=a.retained(g1,bad,1)
            xy=centers(lab,ids)
            central={i for i in interior if all(115<=q<345 for q in xy[i])}
            qc.append((region,frame,len(ids),float((lab==0).mean()),len(direct),len(c),len(bad),len(tiny),len(frag)))
            for threshold in (1,2,3):
                g=graph(ids,c,threshold)
                for scope,roi in (("source_interior",interior),("central_half",central)):
                    co=n.components(n.induced(g,roi));keep=co[0] if co else set()
                    q=d.compare(g,keep)
                    halo=keep|{v for u in keep for v in g[u]}
                    halo_r=p.edge_corr(g,keep,halo)
                    guard=p.guarded_nodes(g,keep);guard_r=p.edge_corr(g,guard,keep);guard_ref=p.edge_corr(g,guard)
                    if not np.isclose(halo_r,q[2],atol=1e-10,equal_nan=True):raise ValueError("halo correction")
                    if not np.isclose(guard_r,guard_ref,atol=1e-10,equal_nan=True):raise ValueError("guard correction")
                    rows.append((region,frame,threshold,scope,len(roi),len(guard),sum(len(g[u]&guard) for u in guard)//2,*q,halo_r,guard_ref,guard_r,abs(guard_r-q[2])))
                    if frame==0 and threshold==2 and scope=="central_half":maps[region]=(xy,g,keep,guard)
    res=out/"results";res.mkdir(exist_ok=True,parents=True)
    fields=["region","frame","contact_threshold","roi","precomponent_nodes","guard_nodes","guard_edges","retained_nodes","retained_edges","original_r","induced_r","difference","mean_loss","original_covariance","loss_covariance","cross_covariance_sum","induced_covariance","residual","loss_endpoint_fraction","halo_r","guard_reference_r","guard_r","guard_vs_roi_abs_error"]
    r=pd.DataFrame(rows,columns=fields);r.to_csv(res/"audit.csv",index=False,float_format="%.10g")
    qs=pd.DataFrame(qc,columns=["region","frame","label_ids","zero_fraction","direct_face_pairs","filled_face_pairs","excluded_labels","tiny_labels","fragmented_labels"])
    qs.to_csv(res/"label-qc.csv",index=False,float_format="%.10g")
    render(out,r,maps);print(r.query("contact_threshold==2")[["region","frame","roi","retained_nodes","retained_edges","original_r","induced_r","difference","halo_r","guard_nodes","guard_r"]].to_string(index=False));print(qs.to_string(index=False));print("positive",sum(r.difference>0),"flips",sum((r.original_r<0)&(r.induced_r>0)),"n",len(r))
def render(out,r,maps):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-013","axes.spines.top":False,"axes.spines.right":False})
    dest=out/"figures";dest.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(dest/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(10.8,4.6),layout="constrained")
    primary=r.query("contact_threshold==2")
    for ax,(roi,title) in zip(axs,[("source_interior","Source interior"),("central_half","Central half crop")]):
        q=primary[primary.roi==roi]
        for i,region in enumerate(sorted(q.region.unique())):
            z=q[q.region==region];color=["#127C7B","#C45B32"][i]
            x=np.arange(3)
            ax.plot(x,z.original_r,"o-",color=color,label=f"{region} original / halo")
            ax.plot(x,z.induced_r,"x--",color=color,label=f"{region} induced")
        ax.axhline(0,color="#667085",lw=.8);ax.set_xticks(range(3),["0 (primary)","7","14"]);ax.set_xlabel("Recorded frame (repeated snapshots)");ax.set_ylabel("Endpoint degree correlation");ax.set_ylim(-.45,.55);ax.set_title(title,loc="left",weight="bold");ax.legend(frameon=False,fontsize=8);ax.grid(axis="y",alpha=.2)
    fig.suptitle("Independent published mouse-paw segmentation · same-edge metric transfer\nTwo regions of the same mouse, not independent animals",weight="bold",fontsize=13)
    save(fig,"external-audit")
    fig,axs=plt.subplots(1,2,figsize=(9.5,4.8),layout="constrained")
    for ax,(region,(xy,g,keep,guard)) in zip(axs,maps.items()):
        p=np.array(list(xy.values()));ax.scatter(p[:,1],p[:,0],color="#D3D9E2",s=8,label="other labels",linewidth=0)
        for u in sorted(keep):
            for v in sorted(g[u]&keep):
                if u<v:ax.plot([xy[u][1],xy[v][1]],[xy[u][0],xy[v][0]],color="#95BEBB",lw=.65,alpha=.6)
        for nodes,color,label in [(keep-guard,"#C45B32","ROI edge layer"),(guard,"#127C7B","guard retained")]:
            if nodes:
                pos=np.array([xy[k] for k in sorted(nodes)]);ax.scatter(pos[:,1],pos[:,0],s=18,color=color,label=label)
        ax.add_patch(Rectangle((115,115),230,230,fill=False,color="#667085",lw=1.2,ls="--"));ax.set_xlim(0,460);ax.set_ylim(460,0);ax.set_aspect("equal");ax.set_title(region+" · frame 0",loc="left",weight="bold");ax.set_xlabel("x (pixels)");ax.set_ylabel("y (pixels)");ax.legend(frameon=False,fontsize=8)
    fig.suptitle("Measured-label centroid maps · fixed central ROI and graph guard\nNumerical points and inferred contacts, not microscope photographs",weight="bold",fontsize=13)
    save(fig,"external-crop-maps")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
