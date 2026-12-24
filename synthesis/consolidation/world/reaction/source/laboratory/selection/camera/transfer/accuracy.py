"""Audit the original low resolution doublet and the 12-class amplitudes with DOP853."""
from itertools import product
from math import erf, exp, log, pi, sqrt
from pathlib import Path
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import ladder as l
from ... import pulse

HERE = Path(__file__).parent
OLD = json.loads((HERE/"ladder_results.json").read_bytes())
assert OLD["sources"]==l.SOURCES|{"test_ladder.py":"0baf426220441932303296ceda31f657a71a66bb0b2d9ba055d5569b287c8a33"}
SOURCES = l.SOURCES | {k:sha(HERE/k) for k in ("accuracy.py","ladder_results.json")}
GROUPS = [(m,w) for m in ("area","maximum","short","long") for w in ("half","full","select","wait")]
GROUPS = [(m,w) for m,w in GROUPS if w!="wait" or m!="area"]
GROUPS.extend([("doublet","half"),("doublet","full"),("linked","half")])
GRID = dict(part=["tests",*(f"{mode}_{kind}_{v}" for (mode,kind),v in
                        product(GROUPS,(0,.08,1)))])


def direct(v,j,area,fwhm,m):
    # Independent integration of the continuous pulse in units of Gaussian sigma.
    t = np.arange(-m,m+2)
    sigma = 1.e-6*fwhm/sqrt(8*log(2))
    E = sigma*l.K*t*(.001*v+l.RECOIL*(t-1-2*j))
    peak = area/(2*sqrt(2*pi)*erf(6/sqrt(2)))
    def rhs(x,y):
        z = E*y
        g = peak*exp(-.5*x*x)
        z[:-1] += g*y[1:]
        z[1:] += g*y[:-1]
        return -1j*z
    initial = np.zeros(len(t),dtype=complex)
    initial[m] = 1.
    s = solve_ivp(rhs,(-6.,6.),initial,method="DOP853",rtol=3.e-11,atol=3.e-13,t_eval=(6.,))
    assert s.success and abs(np.linalg.norm(s.y[:,0])-1)<1.e-9
    return s.y[:,0]


def run(k):
    if k=="tests":
        return l.run(k)
    mode,kind,v = k.split("_")
    v = float(v)
    m = 0 if mode=="doublet" else 5
    scale,u,h,q = l.setpoint(mode if m else "area",OLD["calibration"])
    j = 1 if kind=="wait" else 0
    width,factor = {"select":(300,u),"half":(30,h),"full":(60,q),"wait":(60,q)}[kind]
    angle,fwhm = factor*pi,width*scale
    true = direct(v,j,angle,fwhm,m)
    out = {}
    for steps in (512,1024,2048,4096):
        z = l.kick([v],j,angle,fwhm,m,steps,0)[0]
        entry = dict(amplitude=float(max(abs(z-true))),
                     probability=float(max(abs(abs(z)**2-abs(true)**2))))
        if m==0:
            a,b = pulse.pulse(np.array([v*.001]),angle,fwhm,steps)
            entry.update(original=float(abs(abs(b[0])**2-abs(true[1])**2)),
                         difference=float(abs(abs(b[0])**2-abs(z[1])**2)))
        out[str(steps)] = entry
    return dict(errors=out,resonant_port=float(abs(true[m+1-j])**2))


def score():
    data,digests = collect("world-ladder-accuracy-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    summary = {}
    for level in ("512","1024","2048","4096"):
        summary[level] = {}
        for key in ("amplitude","probability","original","difference"):
            error,k = max((x["errors"][level][key],k) for k,x in rows.items() if key in x["errors"][level])
            summary[level][key] = dict(error=error,setting=k)
    if summary["512"]["difference"]["error"]<4.e-6:
        flags.append("original failure lost")
    for key in ("probability","difference"):
        if summary["2048"][key]["error"]>4.e-6:
            flags.append(key)
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,history=OLD["flags"],
                summary=summary,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        row = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=row))
        verdict("diagnostic" if row.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
