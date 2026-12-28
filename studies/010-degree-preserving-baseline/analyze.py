#!/usr/bin/env python3
"""Degree-preserving graph baselines; no tissue dynamics are simulated."""
from pathlib import Path
import argparse,hashlib,importlib.util,math,os,random
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent
def module(name,folder):
    s=importlib.util.spec_from_file_location(name,HERE.parent/folder/"analyze.py");m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def induced(g,nodes):
    return {n:g[n]&nodes for n in nodes}
def components(g):
    remaining=set(g);groups=[]
    while remaining:
        start=min(remaining);seen={start};front=[start]
        while front:
            u=front.pop()
            for v in g[u]-seen:
                seen.add(v);front.append(v)
        remaining-=seen;groups.append(seen)
    return sorted(groups,key=lambda s:(-len(s),min(s)))
def edge_set(g):
    e={(u,v) if u<v else (v,u) for u,ns in g.items() for v in ns}
    if any(u==v or v not in g or u not in g[v] for u,ns in g.items() for v in ns):raise ValueError("invalid simple undirected graph")
    return e
def graph_metrics(g):
    e=edge_set(g);degrees={u:len(v) for u,v in g.items()}
    wedges=sum(d*(d-1)//2 for d in degrees.values())
    triangles=sum(len(g[u]&g[v]) for u,v in e)//3
    trans=3*triangles/wedges if wedges else math.nan
    if e:
        x=np.array([(degrees[u],degrees[v]) for u,v in sorted(e)],dtype=float)
        m=x.mean();den=(x*x).mean()-m*m
        assort=(np.prod(x,axis=1).mean()-m*m)/den if den>0 else math.nan
    else:assort=math.nan
    return {"triangles":triangles,"wedges":wedges,"transitivity":trans,"assortativity":assort,"connected_components":len(components(g))}
def randomize(g,seed,sweeps):
    # Double-edge swap proposals on two uniformly selected distinct edges.
    # Reject shared endpoints or any proposed self-loop/duplicate. No rewiring
    # objective; every accepted move preserves all original node degrees.
    rng=random.Random(seed);original=edge_set(g);current=set(original);edges=sorted(current);n=len(edges)
    out={u:set(v) for u,v in g.items()};accepted=0
    if n<2:return out,0,1.
    for _ in range(sweeps*n):
        i=rng.randrange(n);j=rng.randrange(n-1);j+=j>=i
        a,b=edges[i];c,d=edges[j]
        if a in (c,d) or b in (c,d):continue
        if rng.getrandbits(1):c,d=d,c
        x=(min(a,c),max(a,c));y=(min(b,d),max(b,d))
        if x in current or y in current:continue
        oldi,oldj=edges[i],edges[j];current.remove(oldi);current.remove(oldj)
        current.add(x);current.add(y);edges[i]=x;edges[j]=y
        out[a].remove(b);out[b].remove(a);out[c].remove(d);out[d].remove(c)
        out[a].add(c);out[c].add(a);out[b].add(d);out[d].add(b)
        accepted+=1
    if edge_set(out)!=current or {u:len(ns) for u,ns in out.items()}!={u:len(ns) for u,ns in g.items()}:
        raise ValueError("degree-preservation failure")
    return out,accepted/(sweeps*n),len(original&current)/n
def graphs(offline):
    a=module("animal","009-animal-epithelial-adjacency")
    p=a.fetch(a.HERE/".cache",offline)
    for stage,i,binary,_ in a.masks(p):
        lab,_,contact,bad,_,_=a.infer(binary);n=int(lab.max())
        g1=a.graph_from_contacts(contact,n,1);g=a.graph_from_contacts(contact,n,3)
        for depth in (1,2) if i==1 else (1,):
            keep=a.retained(g1,bad,depth);yield stage,f"{stage}{i}",depth,induced(g,keep)
    p=module("plant","008-pavement-cell-adjacency");manifest,files=p.fetch(p.HERE/".cache",offline)
    for name,s in manifest.items():
        if s["kind"]!="adjacency" or s["stage"]!="last":continue
        _,raw=p.read_graph(files[name]);g={u:ns-{0} for u,ns in raw.items() if u}
        for depth in (1,2) if s["leaf"]=="3002_PA" else (1,):
            keep=p.interior(raw,depth);yield "Arabidopsis",s["leaf"]+"-"+s["frame"],depth,induced(g,keep)
def seed_for(*values):
    return int.from_bytes(hashlib.sha256("|".join(map(str,values)).encode()).digest()[:8],"big")
def run(out,offline):
    res=out/"results";res.mkdir(parents=True,exist_ok=True)
    obs=[];null=[];draws=32
    for group,name,depth,full in graphs(offline):
        comps=components(full)
        if not comps:raise ValueError("empty retained graph")
        # Compare the largest connected component only; the denominator and
        # all removed nodes are explicitly reported.
        g=induced(full,comps[0]);v=graph_metrics(g);e=len(edge_set(g))
        if len(g)<20 or e<20:raise ValueError("unexpected tiny primary component")
        obs.append({"group":group,"image":name,"border_depth":depth,"retained_nodes":len(full),"component_nodes":len(g),"component_edges":e,"retained_components":len(comps),**v})
        sweeps_options=(8,16) if depth==1 and name in ("dWL1","dWP1","3002_PA-T09") else (8,)
        for sweeps in sweeps_options:
            for i in range(draws):
                h,accepted,overlap=randomize(g,seed_for(group,name,depth,sweeps,i),sweeps)
                null.append({"group":group,"image":name,"border_depth":depth,"sweeps":sweeps,"draw":i,"acceptance":accepted,"original_edge_overlap":overlap,**graph_metrics(h)})
        print(group,name,depth,len(g),e,v,flush=True)
    o=pd.DataFrame(obs);n=pd.DataFrame(null)
    o.to_csv(res/"observed.csv",index=False,float_format="%.10g");n.to_csv(res/"null-draws.csv",index=False,float_format="%.10g")
    sums=n.groupby(["group","image","border_depth","sweeps"]).agg(randomized_graphs=("draw","size"),
      null_transitivity_mean=("transitivity","mean"),null_transitivity_max=("transitivity","max"),
      null_assortativity_mean=("assortativity","mean"),null_assortativity_sd=("assortativity","std"),
      median_edge_overlap=("original_edge_overlap","median"),mean_acceptance=("acceptance","mean"),
      max_components=("connected_components","max")).reset_index().merge(o[["group","image","border_depth","transitivity","assortativity"]],on=["group","image","border_depth"],validate="many_to_one")
    sums.to_csv(res/"comparison.csv",index=False,float_format="%.10g")
    render(out,sums,n);print(sums.groupby(["group","border_depth","sweeps"]).agg(n=("image","size"),observed=("transitivity","mean"),null_mean=("null_transitivity_mean","mean"),null_max=("null_transitivity_max","max"),overlap=("median_edge_overlap","mean"),acceptance=("mean_acceptance","mean"),max_components=("max_components","max")).to_string(),flush=True)
def render(out,sums,draws):
    os.environ.setdefault("MPLCONFIGDIR",str(out/".cache"/"mpl"));os.environ.setdefault("XDG_CACHE_HOME",str(out/".cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","svg.hashsalt":"dnalab-study-010","axes.spines.top":False,"axes.spines.right":False})
    dest=out/"figures";dest.mkdir(exist_ok=True)
    def save(fig,name):
        fig.savefig(dest/(name+".svg"),bbox_inches="tight",metadata={"Date":None});fig.savefig(dest/(name+".png"),dpi=160,bbox_inches="tight");plt.close(fig)
    r=sums.query("border_depth==1 and sweeps==8")
    fig,axs=plt.subplots(1,2,figsize=(11.5,4.6),layout="constrained")
    for i,(group,name,color) in enumerate([("dWL","Larval wing","#127C7B"),("dWP","Prepupal wing","#BA642F"),("Arabidopsis","Arabidopsis","#6374AA")]):
        q=r[r.group==group]
        x=i+np.linspace(-.12,.12,len(q))
        axs[0].scatter(x-.17,q.transitivity,color=color,s=30,label="observed" if i==0 else None)
        axs[0].scatter(x+.17,q.null_transitivity_mean,color="#8F99A8",s=23,marker="x",label="mean randomized" if i==0 else None)
        for xx,a,b in zip(x,q.transitivity,q.null_transitivity_mean):axs[0].plot([xx-.17,xx+.17],[a,b],color=color,alpha=.16,lw=.7)
        axs[1].scatter(x-.17,q.assortativity,color=color,s=30)
        axs[1].scatter(x+.17,q.null_assortativity_mean,color="#8F99A8",s=23,marker="x")
    for ax in axs:ax.set_xticks(range(3),["Larval\nwing","Prepupal\nwing","Arabidopsis"]);ax.grid(axis="y",alpha=.2)
    axs[0].set_ylabel("Closed wedges / all wedges");axs[0].set_title("Triangle closure (transitivity)",loc="left",weight="bold");axs[0].legend(frameon=False)
    axs[1].set_ylabel("Degree correlation across edges");axs[1].set_title("Degree assortativity",loc="left",weight="bold");axs[1].axhline(0,color="#667085",lw=1)
    fig.suptitle("Observed contact graphs versus degree-preserving nonspatial rewiring\nOne dot per image or leaf; randomized graphs are computational references",weight="bold",fontsize=13)
    save(fig,"observed-vs-null")
    fig,axs=plt.subplots(1,3,figsize=(12.2,4.2),layout="constrained")
    for ax,name in zip(axs,("dWL1","dWP1","3002_PA-T09")):
        q=draws[(draws.image==name)&(draws.border_depth==1)]
        obs=r.loc[r.image==name,"transitivity"].iloc[0]
        for i,s in enumerate((8,16)):
            v=q[q.sweeps==s].transitivity;ax.scatter(i+np.linspace(-.13,.13,len(v)),v,color=("#127C7B","#C45B32")[i],s=20,alpha=.6)
        ax.set_xticks((0,1),["8 proposals\nper edge","16 proposals\nper edge"])
        ax.set_title(name,loc="left",weight="bold");ax.set_ylabel("Randomized triangle closure");ax.set_ylim(0,.022);ax.grid(axis="y",alpha=.2)
        ax.text(.03,.96,f"Observed = {obs:.3f}\n(outside plotted null range)",ha="left",va="top",transform=ax.transAxes,fontsize=9)
    fig.suptitle("Randomization-length sensitivity · three illustrative source graphs",weight="bold",fontsize=13)
    save(fig,"rewiring-sensitivity")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--offline",action="store_true");p.add_argument("--output",type=Path,default=HERE);a=p.parse_args();run(a.output,a.offline)
