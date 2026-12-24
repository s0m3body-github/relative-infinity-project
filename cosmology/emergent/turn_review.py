"""A separate inverse from time to distance, analytic preparation controls and a review plot."""
import json
import unittest
import numpy as np
from math import asin,pi,sin
from scipy.interpolate import PchipInterpolator
from scipy.integrate import quad
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import scheduled, charge_shift as c


def inverse(times,v):
    # The Abel inverse after the substitution p=v^2 sin^2(theta).
    if v>times[-1][0]:
        return None
    curve = PchipInterpolator(*zip(*times))
    knots = [asin(x/v) for x,t in times if 0<x<v]
    y = quad(lambda x:float(curve(v*sin(x)))*sin(x),0,pi/2,
             epsabs=1.e-10,epsrel=1.e-11,points=knots)[0]
    return 20.+4*v*y/pi


def read(name):
    return json.loads((scheduled.AREA/(name+"_results.json")).read_bytes())


def slopes():
    D = c.D
    with c.d.context(68):
        a,b = c.angles(D(0))
        values = []
        for x in (a,b):
            h = D("1e-18")
            values.append((c.d.K(x+h/4)-c.d.K(x-h/4))/(2*h))
        return dict(measured=list(map(str,values)),delta=str(values[1]-values[0]),
            differences=list(map(float,[values[0]-D(".8856089953"),values[1]+D("1.1608662569"),
                                        values[1]-values[0]+D("2.0464752521")])),
            analytic_error=float(max(abs(u-c.slope(x)) for u,x in zip(values,(a,b)))))


def comparisons(data):
    out = {}
    for key,panel in data["panels"].items():
        prefix,n = key.rsplit("_",1)
        if "charge" not in panel:
            continue
        def row(v):
            return data["rows"][prefix+"_"+str(round(v*10000))+"_"+n]["charge"]
        times = [(0.,0.)]+[(v,row(v)["turn"][0]) for v,R in panel["charge"]["training"] if v]
        vout = []
        for x in panel["charge"]["tests"]:
            if "skip" in x:
                continue
            v = x["speed"]
            T,R = x["actual"]
            r = row(v)
            h = r["levels"].get("50")
            vout.append(dict(v=v,T=T,R=R,reverse=inverse(times,v)-R,dt=x["pchip"]["dt"],
                dr=x["pchip"]["dr"],linear=x["linear"]["dt"],frac=x["pchip"]["fraction"],
                symmetric=r.get("asymmetry"),half=h["normalized"] if h else None))
        def summary(seq):
            if not seq:
                return None
            return dict(number=len(seq),max_dr=max(abs(a["dr"]) for a in seq),
                max_dt=max(abs(a["dt"]) for a in seq),early=sum(a["dt"]<0 for a in seq),
                linear_early=sum(a["linear"]<0 for a in seq),
                larger=sum(a["reverse"]>0 for a in seq),
                fractional=[min(a["frac"] for a in seq),max(a["frac"] for a in seq)],
                reverse=[min(a["reverse"] for a in seq),max(a["reverse"] for a in seq)])
        out[key]=dict(points=vout,small=summary([x for x in vout if x["v"]<.03]),
                      large=summary([x for x in vout if x["v"]>.03]))
    return out


def chart(rows):
    x = lambda v:80+v*15300
    y = lambda e:385-290*e/100
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="930" height="510" viewBox="0 0 930 510">',
        '<title>Observed turning times minus predictions on unseen launches</title>',
        '<desc>On the 192 unit ring both interpolation choices predict turns too early for all ten larger launch speeds.</desc>',
        '<rect width="930" height="510" fill="#fbfcfa"/><g font-family="DejaVu Sans,Arial,sans-serif">']
    def label(a,b,text,size=14,anchor="start",col="#193549"):
        lines.append(f'<text x="{a}" y="{b}" font-size="{size}" text-anchor="{anchor}" fill="{col}">{text}</text>')
    label(32,40,"Ten consecutive turns happened later than predicted",24)
    label(32,68,"AB pair with feedback, 192-unit ring, 32 cells per unit. Each point is a withheld launch.",15)
    for t in range(0,81,20):
        color = "#7b93a1" if t==0 else "#d7e1e3"
        lines.append(f'<path d="M80 {y(t)} H875" stroke="{color}" stroke-width="1.5"/>')
        label(68,y(t)+5,str(t),14,"end")
    label(80,126,"Measured time minus predicted time",15)
    for i in range(6):
        label(x(i*.01),431,f"{i*.01:.2f}",14,"middle")
    label(460,468,"Outward speed of each body",16,"middle")
    for color,key,title,off in [("#b34b21","linear","Linear",665),("#006e72","dt","Monotone cubic",735)]:
        pts = " ".join(f'{x(a["v"]):.1f},{y(-a[key]):.1f}' for a in rows)
        lines.append(f'<polyline points="{pts}" stroke="{color}" stroke-width="2" fill="none"/>')
        for a in rows:
            lines.append(f'<circle cx="{x(a["v"])}" cy="{y(-a[key])}" r="4" fill="{color}"/>')
        label(off,126,title,14,"start",color)
    return "".join(lines)+"</g></svg>"


if __name__=="__main__":
    names = ("turn_review","charge_shift","turn_pairs","epoch_pair","reference_array",
             "crossed_echo","ring_escape","excursion_limit","field_fall","scale_release")
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in names])
    status = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if status.wasSuccessful() else ["tests"]
    data = read("turn_pairs")
    comparison = comparisons(data)
    checks = slopes()
    if checks["analytic_error"]>1.e-25:
        flags.append("derivative")
    v = chart(comparison["AB_light_192_32"]["points"])
    files = ("turn_review.py","turn_pairs_results.json","turn_archive_results.json",
             "charge_shift_results.json","charge_shift_first.txt","charge_shift.py","clock_digits.py",
             "epoch_pair_results.json","turning_forecast.md","reference_array.py")
    hashes = {k:sha(scheduled.AREA/k) for k in files+tuple("test_"+n+".py" for n in names)}
    evidence("summary",dict(sources=hashes,tests=status.testsRun,flags=flags,slopes=checks,panels=comparison,
        inherited=data["flags"],svg=v))
    verdict("gap" if flags else "diagnostic")
