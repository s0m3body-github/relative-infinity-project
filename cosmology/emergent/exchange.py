"""Momentum in the sourced scalar and the matter at a common incident gradient."""
import json
from math import sin,cos
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import universal as u,carrier as c

NAME = "recurring-cosmos-exchange-run"
RECIPE = u.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**u.SOURCES, "exchange_grid":sha(RECIPE),
           **{k:sha(u.HERE/k) for k in ("exchange.md","exchange.py","test_exchange.py","force_results.json")}}
OLD = json.loads((u.HERE/"force_results.json").read_bytes())


def trace(a,slope,eta,load,n):
    s = u.prepare(a,slope,eta,n,"live")
    s.kappa = c.OMEGA**2*load
    empty = u.prepare(a,slope,eta,n,"passive")
    empty.z.fill(0.)
    start = u.moments(s)
    vals = []
    def grad(arr):
        return c.motion.derivative(arr,1./n)
    for i in range(97):
        if i:
            for case in (s,empty):
                c.advance(case,n//4)
        src,target = s.z[0]
        source = 2*(src.conj()*target).real-eta*abs(src*target)**2
        diff = s.phi-empty.phi
        inc = -(source*grad(empty.phi)).sum()/n
        reaction = -(source*grad(diff)).sum()/n
        model = u.frozen(a,float(s.phi[len(diff)//2]),eta)
        quasi = -slope*cos(c.OMEGA*i/4)*model["mass"]*model["weight"]
        vals.append([inc,reaction,quasi])
    end = u.moments(s)
    scalar = -((s.pi-empty.pi)*grad(diff)).sum()/(s.kappa*n)
    all_scalar = -(s.pi*grad(s.phi)).sum()/(s.kappa*n)
    impulse,reaction,frozen = [u.integral(k,.25) for k in zip(*vals)]
    change = end["P"]-start["P"]
    return dict(matter=change,incident=impulse,self=reaction,scalar=float(scalar),
                total_momentum=float(change+all_scalar),frozen=frozen,
                closure=float(change+scalar-impulse),work=end["E"]-start["E"],
                dx=end["X"]-start["X"],amount=end["amount"]-start["amount"],
                energy=start["E"],charge_error=abs(end["Q"]-start["Q"]))


def trial(key):
    shape,law,level,label,res = key.split("_")
    slope = u.SLOPES[label]
    plus,minus = [trace(u.ANGLES[shape],i*slope,u.ETAS[law],float(level),int(res)) for i in (1,-1)]
    scale = 2*slope*plus["energy"]*sin(24*c.OMEGA)/c.OMEGA
    normalized = {k:(minus[k]-plus[k])/scale for k in (
        "matter","incident","scalar","self","frozen","closure","total_momentum")}
    normalized["combined"] = normalized["matter"]+normalized["scalar"]
    replay = None
    if level=="0.5":
        earlier = OLD["rows"]["_".join((shape,law,"live",label,res))]
        replay = abs(earlier["normalized"]["momentum"]-normalized["matter"])
    return dict(positive=plus,negative=minus,response=normalized,replay=replay)


def summary():
    if OLD["sources"]!=u.SOURCES:
        raise ValueError("control changed")
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    contrast,flags = {},[]
    for key,row in data.items():
        if ((row["replay"] or 0.)>1.e-9 or max(row[s]["charge_error"] for s in ("positive","negative"))>1.e-9):
            flags.append(key)
        if key.startswith("first_") and key.endswith("_96"):
            tag = key[6:-3]
            def diff(n):
                x,y = (data[f"{a}_{tag}_{n}"]["response"] for a in ("first","second"))
                return {k:x[k]-y[k] for k in x}
            a,b,d = (diff(n) for n in c.MESH)
            contrast[tag] = dict(fine=d,mid=b,coarse=a,delta={k:abs(d[k]-b[k]) for k in d})
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_exchange"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
                contrasts=contrast,max_replay=max(row["replay"] or 0. for row in data.values()))


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
