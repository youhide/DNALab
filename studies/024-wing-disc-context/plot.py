"""Render aggregate result SVG; no source cell geometry redistributed."""
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parent
def render():
    rows=list(csv.DictReader((ROOT/"results/audit.csv").open()))
    fixed=[r for r in rows if r["nominal_depth_um"]=="0" and r["axis"]=="x" and r["width"]=="0.5"]
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="450" viewBox="0 0 900 450" role="img" aria-labelledby="title"><title id="title">Depth-resolved wing disc boundary context audit</title>','<rect width="900" height="450" rx="12" fill="#101827"/>']
    def txt(x,y,s,size=14,c="#e2e8f0",a="start",bold=400):
        svg.append(f'<text x="{x}" y="{y}" font-family="sans-serif" font-size="{size}" fill="{c}" text-anchor="{a}" font-weight="{bold}">{s}</text>')
    def line(x,y,x1,y1,c="#334155",w=1):
        svg.append(f'<line x1="{x}" y1="{y}" x2="{x1}" y2="{y1}" stroke="{c}" stroke-width="{w}"/>')
    txt(32,34,"DNALab 024 • Depth-resolved wing-disc contacts",21,bold=700)
    txt(32,57,"Six distinct discs • three canonical, three separate comparison specimens",14,"#94a3b8")
    txt(34,88,"Apical central-half x (fixed primary in canonical discs)",15,bold=700)
    txt(664,88,"24 cuts per disc",15,bold=700)
    px=lambda v:282+(float(v)+.2)*350/.4
    for v in (-.2,-.1,0,.1,.2):
        x=px(v);line(x,100,x,335,"#64748b" if v==0 else "#263449");txt(x,354,f"{v:+.1f}",12,"#94a3b8","middle")
    for i,r in enumerate(fixed):
        y=120+i*40
        txt(36,y+5,r["sample"],15,bold=700)
        a,b=px(r["source_r"]),px(r["cropped_r"])
        line(a,y,b,y,"#94a3b8",2)
        for x,c in [(a,"#7dd3fc"),(b,"#fb7185")]:svg.append(f'<circle cx="{x}" cy="{y}" r="6" fill="{c}"/>')
        s=[v for v in rows if v["sample"]==r["sample"]]
        up=sum(float(v["delta"])>0 for v in s); down=sum(float(v["delta"])<0 for v in s); flip=sum(int(v["sign_flip"]) for v in s)
        txt(664,y+5,f"{up} up | {down} down | {flip} flip",13)
    line(34,375,866,375)
    txt(34,399,"● Reference / one-hop halo",14,"#7dd3fc");txt(300,399,"● Induced degree",14,"#fb7185");txt(866,399,"144/144 halo exact",14,"#86efac","end",700)
    txt(34,427,"64 sign flips, but only 23 when both magnitudes are ≥ 0.05. Donor IDs not supplied.",13,"#94a3b8")
    svg.append("</svg>")
    (ROOT/"figures/context-audit.svg").write_text("\n".join(svg)+"\n")
if __name__=="__main__":render()
