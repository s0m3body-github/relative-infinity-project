"""Integrate the relative recoil, including the last step across the exit."""
from math import asin, cos, fsum, pi, sin, sqrt
from numba import njit
import numpy as np
from . import custody, lanes, program as p, courier as c, queries
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = custody.FILES+[HERE/f for f in ("custody.py","test_retention.py",
    "retention-protocol.md","retention-push.json","observer-readiness.json")]
PARTS = ["tests"]+[f"group-{i}" for i in range(96)]


@njit
def force(x,h):
    return pi*h*sin(pi*x) if abs(x)<1. else 0.


@njit
def encounter(height,size):
    if height==.25:
        raise ValueError("critical orbit")
    r,v,peak,h = 1.,-1.,0.,1./size
    for i in range(16*size):
        a = force(r,height)
        v2 = v+h*a/2
        b = force(r+h*v/2,height)
        v3 = v+h*b/2
        d = force(r+h*v2/2,height)
        v4 = v+h*d
        e = force(r+h*v3,height)
        r += h*(v+2*v2+2*v3+v4)/6
        v += h*(a+2*b+2*d+e)/6
        potential = height*cos(pi*r/2)**2 if abs(r)<1 else 0.
        peak = max(peak,abs(v*v/4+potential-.25))
        if abs(r)>=1 and r*v>0:
            r += v*(16-(i+1)*h)
            return (15+r)/2,(1+v)/2,peak
    raise ArithmeticError("no exit")


def margin(r):
    # Integer distances in degrees from the adopted angular threshold.
    z = queries.ordered(1024)[r]
    a,b = z.numerator,z.denominator
    m = min(abs(100000*abs((360*n*a+176*b)%(360*b)-180*b)-1041074*b)
            for n in range(p.H+1))
    return m,100000*b


def track(r,sign,states,size):
    s = c.sample(r,sign)
    probes = np.zeros((lanes.N,6),dtype=complex)
    errors,positions,speeds = [],[],[]
    alpha = asin(sqrt(3/8))
    for i,(_,_,sense,_) in enumerate(lanes.LAYOUT):
        installed = alpha-pi*float(c.G[i])/6
        load = pi*float(s)/6
        y = cos(load)*sin(installed)+sin(load)*cos(installed)
        x,v,peak = encounter(2*y*y/3,size)
        probes[i,0],probes[i,1],probes[i,4+int(sense<0)] = x,v,1.5
        errors.append(peak)
        # Separation solution is used for diagnostics only.
        delay = c.delay(s,c.G[i])
        positions.append(abs(x-(16-delay/2 if i<r else -1+delay/2)))
        speeds.append(abs(v-int(i<r)))
    f = lanes.deliver(probes)
    info = custody.challenge(r,custody.differences(f["pairs"]),states)
    if f["hits"]!=r or max(positions+speeds)>=1.e-5 or fsum(errors)>=2.e-5:
        info["flags"].append("stations")
    return dict(level=size,position=max(positions),speed=max(speeds),
                peak=max(errors),bound=fsum(errors),**info)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_retention")
    states = p.advance(p.H)
    data = []
    for r in range(int(part.split("-")[1]),p.N,96):
        m,d = margin(r)
        for sign in (-1,0,1):
            history = []
            for size in (2048,4096,8192):
                info = track(r,sign,states,size)
                history.append(info)
                if not info["flags"]:
                    break
            data.append(dict(r=r,s=sign,margin=[m,d],history=history))
    return dict(data=data,flags=[[a["r"],a["s"]] for a in data
        if a["history"][-1]["flags"] or a["margin"][0]*1000<=a["margin"][1]])


def review(rows):
    a = [z for r in rows.values() for z in r.get("data",[])]
    v = [z["history"][-1] for z in a]
    ids = sorted((z["r"],z["s"]) for z in a)
    return dict(tracks=len(a),stops=sum(z["stops"] for z in v),
        missed=sum(len(z["wrong"]) for z in v),
        maximum={k:max(z[k] for z in v) for k in ("position","speed","peak","bound","drift")},
        margin=min(z["signed_margin"] for z in v),
        rejected=sum(len(z["history"])-1 for z in a),
        flags=[] if ids==[(r,s) for r in range(p.N) for s in (-1,0,1)] else ["coverage"])


if __name__=="__main__":
    run("observer-retention",PARTS,FILES,evaluate,review)
