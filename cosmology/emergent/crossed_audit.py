"""Trace the first changed echo and compare the selected windows without refitting."""
import csv
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import scheduled, moment_link as m


def hosts(name):
    with (scheduled.AREA/(name+"_assignments.csv")).open() as f:
        return {json.loads(v["parameters"])["part"]:v["host"] for v in csv.DictReader(f)
                if v["stage"]=="trials"}


def audit(old,new):
    a,b = hosts("span_guard"),hosts("crossed_echo")
    changes = {}
    selected = {}
    replay = []
    for key,v in new["rows"].items():
        if "lost" in v:
            continue
        for det in ("marks","charge"):
            prior = old["rows"][key][det]
            copy = v[det]["reference"]
            for field in ("gap","long","local"):
                x,y = np.array(prior[field]),np.array(copy[field])
                if len(x)!=len(y):
                    raise ArithmeticError("length mismatch")
                if not len(x):
                    continue
                diff = y-x
                failed = np.flatnonzero(abs(diff)>1.e-7)
                i = int(np.argmax(abs(diff)))
                details = dict(hosts=[a[key],b[key]],field=field,detector=det,
                    first=int(failed[0])*16 if len(failed) else None,
                    max_at=i*16,change=float(diff[i]),before=float(x[i]),after=float(y[i]),
                    early=float(max(abs(diff[:37]))))
                if len(failed):
                    changes[key+"_"+det+"_"+field]=details
                if key.startswith("AB_20_mid_light_"):
                    selected[key+"_"+det+"_"+field]=details
                if field!="gap":
                    replay.append((abs(diff[i]),key,det,field))
    return dict(changes=changes,selected=selected,worst=max(replay),
        original_576=max(d["early"] for d in selected.values() if d["field"]!="gap"),
        original_all=max(abs(d["change"]) for d in selected.values() if d["field"]!="gap"))


def figure():
    x = np.linspace(.4,1.35,360)
    a = [.60,.85,1.29877495384]
    data = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="420" viewBox="0 0 900 420">',
        '<title>Two clocks agree on K and disagree on B</title>',
        '<desc>B decreases strictly. K has the same value at 0.60 and 1.298775 radians.</desc>',
        '<rect width="900" height="420" fill="#fafbfa"/><g font-family="DejaVu Sans,Arial,sans-serif">']
    def label(u,v,s,size=14,anchor="middle",color="#203447"):
        data.append(f'<text x="{u}" y="{v}" font-size="{size}" fill="{color}" text-anchor="{anchor}">{s}</text>')
    label(26,34,"Equal clock response can hide unequal mechanical response",23,"start")
    label(26,60,"Bare solitary waves at the same mass scale. Dots mark the three clock angles.",15,"start")
    for j,title,lo,hi in [(0,"Mechanical coefficient B",0.,3.),(1,"Clock coefficient K",-3.,0.)]:
        left = 64+437*j
        X = lambda z:left+365*(z-.4)/.95
        Y = lambda z:337-222*(z-lo)/(hi-lo)
        label(left,97,title,17,"start")
        for t in range(int(lo),int(hi)+1):
            data.append(f'<path d="M{left} {Y(t)} h365" stroke="#cfdae2"/>')
            label(left-11,Y(t)+5,str(t),13,"end")
        if j==1:
            data.append(f'<path d="M{X(a[0])} {Y(m.bare(a[0])[1])} H{X(a[-1])}" stroke="#aa4933" stroke-dasharray="4 4"/>')
        line = " ".join(f"{X(k):.2f},{Y(y):.2f}" for k,y in zip(x,m.bare(x)[j]))
        data.append(f'<polyline points="{line}" fill="none" stroke="#185c72" stroke-width="2.7"/>')
        for k in a:
            y = m.bare(k)[j]
            color = "#aa4933" if k!=.85 else "#185c72"
            data.append(f'<circle cx="{X(k)}" cy="{Y(y)}" r="5" fill="{color}"/>')
            label(X(k),Y(y)+(-14 if k==.85 or j==0 else 24),f"{y:.3f}",14,"middle",color)
            label(X(k),361,f"{k:.2f}" if k<1 else "1.299")
        label(left+184,394,"Spectral angle in radians")
    return "".join(data)+"</g></svg>"


if __name__=="__main__":
    def load(name):
        return json.loads((scheduled.AREA/(name+"_results.json")).read_bytes())
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("moment_tangent","rolling_window","crossed_echo",
          "ring_escape","passage","signal_order","return_span","span_guard","binding_order","second_scale")])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if result.wasSuccessful() else ["tests"]
    hashes = {k:sha(scheduled.AREA/k) for k in ("crossed_audit.py","crossed_echo_results.json",
        "span_guard_results.json","crossed_echo_assignments.csv","span_guard_assignments.csv",
        "ring_escape.py","test_ring_escape.py","moment_link.py","moment_tangent_results.json")}
    data = audit(load("span_guard"),load("crossed_echo"))
    if data["changes"]:
        flags.append("original echo")
    evidence("summary",dict(sources=hashes,flags=flags,tests=result.testsRun,
          svg=figure(),**data))
    verdict("gap" if flags else "diagnostic")
