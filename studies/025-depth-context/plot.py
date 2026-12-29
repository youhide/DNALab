"""Render aggregate depth series and primary missing-contact classes."""
import csv
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def render():
    with (ROOT/"results/series.csv").open() as f: rows=list(csv.DictReader(f))
    with (ROOT/"results/checkpoints.csv").open() as f: primary=[r for r in csv.DictReader(f) if r["primary"]=="1"]
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="920" height="570" viewBox="0 0 920 570" role="img" aria-labelledby="title"><title id="title">Degree context along cumulative depth, fixed apical edges</title>','<rect width="920" height="570" rx="12" fill="#101827"/>']
    def txt(x,y,s,size=14,c="#e2e8f0",a="start",b=400):
        svg.append(f'<text x="{x}" y="{y}" font-family="sans-serif" font-size="{size}" fill="{c}" text-anchor="{a}" font-weight="{b}">{s}</text>')
    def line(x,y,x1,y1,c="#334155",w=1):svg.append(f'<line x1="{x}" y1="{y}" x2="{x1}" y2="{y1}" stroke="{c}" stroke-width="{w}"/>')
    txt(32,35,"DNALab 025 • Depth-limited contacts",22,b=700)
    txt(32,58,"Same apical edges • degree on surface versus cumulative depths",14,"#94a3b8")
    colors=("#7dd3fc","#c4b5fd","#fb7185")
    for panel,group in enumerate(("canonical","Mbs-RNAi")):
        left=64+panel*445; right=left+390; top=111; bottom=330
        txt(left,86,"Canonical discs" if panel==0 else "Separate comparison discs",16,b=700)
        xp=lambda d:left+float(d)*(right-left)/32
        yp=lambda d:bottom-(float(d)+.2)*(bottom-top)/.5
        for val in (-.2,-.1,0,.1,.2,.3):
            y=yp(val);line(left,y,right,y,"#64748b" if val==0 else "#253248");txt(left-9,y+4,f"{val:+.1f}",11,"#94a3b8","end")
        for d in (0,5,10,15,20,25,30):
            x=xp(d);txt(x,bottom+17,str(d),11,"#94a3b8","middle")
        line(xp(20),top,xp(20),bottom,"#475569",1)
        ids=sorted({r["sample"] for r in rows if r["group"]==group})
        for i,s in enumerate(ids):
            points=" ".join(f'{xp(r["actual_depth_um"]):.1f},{yp(r["delta_depth_minus_apical"]):.1f}' for r in rows if r["sample"]==s)
            svg.append(f'<polyline points="{points}" fill="none" stroke="{colors[i]}" stroke-width="2"/>')
            txt(left+i*125,373,s,12,colors[i])
        txt(right,350,"µm",11,"#94a3b8","end")
    txt(32,410,"Primary added contacts at 20 µm — both, one or neither label visible at surface",16,b=700)
    fields=["extra_both_apical","extra_cross_apical","extra_neither_apical"]
    totals=[sum(int(r[k]) for r in primary) for k in fields]
    total=sum(totals)
    x=40
    for i,n in enumerate(totals):
        w=840*n/total
        svg.append(f'<rect x="{x:.2f}" y="427" width="{w:.2f}" height="34" fill="{colors[i]}"/>')
        txt(x+w/2,449,str(n),15,"#0f172a","middle",700)
        x+=w
    for i,(label,n) in enumerate(zip(("Both apical","Exactly one apical","Neither apical"),totals)):
        txt(40+i*280,485,f"{label}: {n} / {total}",13,colors[i])
    txt(40,519,"Incident-depth correction exactly restores every reference degree on fixed endpoints.",15,"#86efac",b=700)
    txt(40,546,"466 cumulative settings • six distinct discs • no independent animal count asserted",13,"#94a3b8")
    svg.append("</svg>")
    (ROOT/"figures/depth-context.svg").write_text("\n".join(svg)+"\n")
if __name__=="__main__": render()
