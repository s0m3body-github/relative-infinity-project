"""Plot measured signed phase ratios and compare rescaled histories on identical stages."""
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import scheduled,scale_replay as fast

RING = "recurring-cosmos-joint-stretch"
DETECTOR = "recurring-cosmos-scale-replay"
PARENT = {"ring":"cc5e771d808d45778dd2b35e7249dce6","detector":"89b5f4a0d7c8448b92d768c54817637d"}
OLD = "52a46cb3f9e96d3d165f172a53b952f3bf4a1fd7"


def svg(data,title,subtitle,power):
    colors = ("#006e6d","#c15022","#4a51be","#963672","#263846")
    n = len(next(iter(data.values())))
    assert all(len(v)==n and np.isfinite(v).all() for v in data.values())
    top = max(max(abs(np.array(y))) for y in data.values()) or 1.
    def X(i):
        return 110+i*802/(n-1)
    def Y(q):
        return 267-141*q/top
    b = ['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="482" viewBox="0 0 960 482">',
        f'<title>{title}</title><desc>{subtitle}</desc>',
        '<rect width="960" height="482" fill="#fbfcfe"/>',
        '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#193143" font-size="14">',
        f'<text x="34" y="36" font-size="22" font-weight="bold">{title}</text>',
        f'<text x="34" y="62">{subtitle}</text>']
    for i in (-2,-1,0,1,2):
        v = top*i/2
        y = Y(v)
        color = "#8195a5" if not i else "#d7e1e9"
        b.append(f'<path d="M110 {y} H912" stroke="{color}"/><text x="96" y="{y+5}" text-anchor="end">{v:.4g}</text>')
    for i in range(0,n,max(1,n//10)):
        b.append(f'<text x="{X(i)}" y="433" text-anchor="middle">{i}</text>')
    b.append(f'<text x="511" y="464" text-anchor="middle">Emission interval from the reference history  ·  vertical axis in ppm × s{power}</text>')
    for j,(s,y) in enumerate(data.items()):
        co = colors[j]
        points = " ".join(f"{X(i):.2f},{Y(z):.4f}" for i,z in enumerate(y))
        b.append(f'<polyline points="{points}" stroke="{co}" stroke-width="2.1" fill="none"/>')
        for i,z in enumerate(y):
            b.append(f'<circle cx="{X(i):.2f}" cy="{Y(z):.4f}" r="2.9" fill="{co}"><title>{s}×, interval {i}, {z:+.7g}</title></circle>')
        x = 132+145*j
        b.append(f'<path d="M{x} 91 h28" stroke="{co}" stroke-width="3"/><text x="{x+36}" y="96">{s}×</text>')
    fig = "".join(b)+"</g></svg>"
    ET.fromstring(fig)
    return fig


def summarize(series,power,steps):
    data = {}
    out = {}
    for s,y in sorted(series.items()):
        a = np.array(y)
        r = lambda x: float(np.sqrt(np.mean(np.square(x))))
        z = a*s**power
        row = dict(rms=r(a),scaled_rms=r(z),control_rms=r(steps[s]),signed=a.tolist(),scaled=z.tolist())
        if s//2 in data:
            prev = data[s//2]
            row.update(change=fast.compare(z,prev),relative_change=r(z-prev)/r(prev),
                       cosine=float(z@prev/np.linalg.norm(z)/np.linalg.norm(prev)),
                       suppression=out[s//2]["rms"]/r(a))
        out[s],data[s] = row,z
    return data,out


def run(scope):
    recipe = DETECTOR if scope=="detector" else RING
    interim = scope=="interim"
    packets,ids = parents(recipe+("-run" if interim else "-score"))
    flags = []
    panels,figures = {},{}
    if interim:
        if any(json.loads(p.read_bytes())["run"]["revision"]!=OLD for p in Path("/parents").glob("*.json")):
            raise ValueError("wrong replay")
        rows = {p["part"]:v["reading.json"]["row"] for p,v in packets}
        if set(rows)!={f"{s}_{s}_{n}" for s in (4,8,16) for n in (24,48,96)}:
            raise ValueError("unexpected grid")
    else:
        if set(ids)!={PARENT[scope]}:
            raise ValueError("wrong score")
        summary = packets[0][1]["summary.json"]
        flags = list(summary["flags"])
        rows = summary["rows"]
    if scope=="detector":
        for letter,power in (("B",2),("C",4)):
            series,steps = {},{}
            for s in fast.SCALES:
                group = summary["series"].get(letter,{}).get(str(s),{})
                if not all(name in group for name in ("fine","base","long","source")):
                    flags.append(str(s)+letter+" missing control")
                    continue
                series[s] = group["base"]["ppm"]
                choices = [np.asarray(group[name]["ppm"])-series[s] for name in ("fine","long","source")]
                steps[s] = max(choices,key=np.linalg.norm)
            if series:
                data,panels[letter] = summarize(series,power,steps)
                title = "Ordinary clocks" if letter=="B" else "Matched clocks"
                figures[letter] = svg(data,title+" in a finite detector region",
                    "Central phase ratios after the common initial calibration. 24 detector cells per unit. Check the region and mesh controls.", "²" if power==2 else "⁴")
    else:
        series,steps = {},{}
        for s in ((4,8,16) if interim else (4,8,16,32)):
            x,y,z = [np.asarray(rows[f"{s}_{s}_{n}"]["mapped"]) for n in (24,48,96)]
            series[s] = (4*z-y)/3
            steps[s] = series[s]-(4*y-x)/3
        data,panels["B"] = summarize(series,2,steps)
        figures["B"] = svg(data,"Ordinary clocks on the full ring",
            "B relative to A on common emission windows. Both scales grow by s. Signed intervals use second-order mesh extrapolation.","²")
    evidence("summary",dict(scope=scope,inputs=ids,flags=flags,series=panels,svg=figures,code=sha(Path(__file__))))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    run(sys.argv[1])
