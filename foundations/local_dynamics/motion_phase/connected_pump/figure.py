"""Plot only the dated finite-time packets, with both alternative depths visible."""
import json
from pathlib import Path
from xml.etree import ElementTree
from rip_queue.science import evidence, verdict


def draw():
    raw=json.loads(Path(__file__).with_name("refined.json").read_text())
    rows={key:{item["row"]["setting"][0]:item["row"] for item in packets}
          for key,packets in raw.items()}
    for key,panel in rows.items():
        assert len(panel)==7
        assert all(panel[t]["fit"]>0.9 for t in ("pass20","pass30","forward"))
        assert panel["backward"]["fit"]<-.9 and abs(panel["turn20"]["fit"])<.01
        assert all(panel[t]["norm_error"]<2.e-8 for t in panel)
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="530" viewBox="0 0 1060 530">',
           '<title>Atomic transport under two cycles with matched energy spectra</title>',
           '<rect width="1060" height="530" rx="18" fill="#f8fafc"/>',
           '<g font-family="DejaVu Sans, sans-serif" fill="#122d42">']
    def label(x,y,t,size=16,align="start",col="#122d42",weight=400):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" fill="{col}" font-weight="{weight}">{t}</text>')
    def line(x,y,X,Y,color,width=1):
        parts.append(f'<path d="M{x} {y}L{X} {Y}" stroke="{color}" stroke-width="{width}"/>')
    label(44,45,"One closed cycle, two ways to connect the wells",29,weight=700)
    label(45,76,"Simulated cloud displacement in lattice cells   •   100 ms per cycle   •   532 nm per cell",17)
    teal="#006e70"
    red="#ac4417"
    for origin,depth in ((76,20),(588,30)):
        label(origin,121,f"Short lattice depth of {depth} recoil energies",17,weight=700)
        x=lambda j:origin+80*j
        y=lambda v:387-44*v
        for n in range(-1,6):
            line(x(0),y(n),x(5),y(n),"#c9d6df" if n else "#6e8192")
            label(origin-13,y(n)+5,str(n),14,"end")
        for j in range(6):
            label(x(j),455,str(j),14,"middle")
        for tag,color in (("pass",teal),("turn",red)):
            for mode in ("slices","centred"):
                curve=[0.]+rows[mode][tag+str(depth)]["position"]
                for j,v in enumerate(curve):
                    if mode=="slices":
                        if j:
                            line(x(j-1),y(curve[j-1]),x(j),y(v),color,2.7)
                        parts.append(f'<circle cx="{x(j)}" cy="{y(v)}" r="5.4" fill="white" stroke="{color}" stroke-width="2.5"/>')
                    else:
                        parts.append(f'<rect x="{x(j)-2.7}" y="{y(v)-2.7}" width="5.4" height="5.4" fill="{color}"/>')
        label(origin+200,480,"Completed cycles",15,"middle")
    label(46,512,"● Continue",16,col=teal,weight=700)
    label(180,512,"● Turn back",16,col=red,weight=700)
    label(357,512,"Circles show constant time slices. Squares show the midpoint solver.",16)
    parts.append("</g></svg>")
    svg="\n".join(parts)
    ElementTree.fromstring(svg)
    return svg


if __name__=="__main__":
    evidence("chart",dict(svg=draw()))
    verdict("diagnostic")
