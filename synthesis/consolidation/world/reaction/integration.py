"""Forward variations and independent central differences with feedback enabled."""
from math import tau,pi
import json
import sys
import unittest

from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from . import evolve, study as s

FILES = ("integration.py","evolve.py","test_evolve.py","periodic.json")
SOURCES = {**s.SOURCES,**{f:sha(s.HERE/f) for f in FILES}}
KINDS = ("direct","inertial","stored")
CELLS = (2,4,8)
TRIALS = ("tangent","large","small")
GRID = dict(part=["tests",*(f"{n}-{k}-{c}-{t}" for n in s.NAMES for k in KINDS
             for c in CELLS for t in TRIALS)])
ELEMENTS = ("energy","angular","ex","ey")


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_evolve")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    name,kind,steps,trial = part.split("-")
    obj,eps,freq,lag = s.preparation(name)
    e = obj["eccentricity"]
    args = (e,lag,kind,int(steps))
    W,J,_ = s.law.reference(e)
    if trial=="tangent":
        samples = []
        z = evolve.advance(*args,trace=samples)
        return dict(variation=z,history=samples)
    # Choose the test strength by fractional orbital energy, independent of data.
    h = (1.e-4 if trial=="large" else 5.e-5)/(tau*W)
    minus,plus = [evolve.advance(*args,strength=a) for a in (-h,h)]
    return dict(step=h,minus=minus,plus=plus,
                variation={k:(plus[k]-minus[k])/(2*h) for k in ELEMENTS})


def compare(name,kind,rec,table):
    obj,eps,freq,lag = s.preparation(name)
    W,J,_ = s.law.reference(obj["eccentricity"])
    ref = table[name]["predictions"][kind]
    target = dict(energy=-tau*W*ref["work_ratio"],angular=-tau*J*ref["torque_ratio"],
                  ex=tau*ref["de_vector"],ey=tau*ref["de_y"])
    def error(a,b):
        return max(abs(a[k]-b[k])/max(1.,abs(target[k])) for k in ELEMENTS)
    def at(c,t):
        return rec[f"{name}-{kind}-{c}-{t}"]["variation"]
    fine = at(CELLS[-1],"tangent")
    big = at(CELLS[-1],"large")
    small = at(CELLS[-1],"small")
    extrapolated = {k:(4*small[k]-big[k])/3 for k in ELEMENTS}
    pdot = 3*eps*fine["energy"]
    motion = pdot*obj["units"]+obj["external_correction"]
    return dict(variation=fine,integrated_rate=motion,
                residual=motion-table[name]["observation"],difference=motion-ref["forecast"],
                intrinsic_edot=eps*freq*fine["ex"]/tau,exact_periodic_target=target,
                mesh_errors=[error(at(n,"tangent"),target) for n in CELLS],
                final_change=error(fine,at(CELLS[-2],"tangent")),
                signed_errors=[error(big,fine),error(small,fine),error(extrapolated,fine)],
                orbit_error=max(fine["position_error"],fine["velocity_error"]))


def score():
    data,ids = s.collect("world-evolve-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    table = json.loads((s.HERE/"periodic.json").read_bytes())["results"]
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    results = {n:{k:compare(n,k,rows,table) for k in KINDS} for n in s.NAMES}
    for name,row in results.items():
        for k,r in row.items():
            if (r["mesh_errors"][-1]>1.e-7 or r["signed_errors"][-1]>2.e-5
                or r["orbit_error"]>1.e-8 or abs(r["difference"])>2.e-5):
                flags.append(name+" "+k)
    return dict(sources=SOURCES,inputs=ids,flags=flags,tests=tests,results=results,grid=rows,
                max_tangent=max(r["mesh_errors"][-1] for z in results.values() for r in z.values()),
                max_rate_difference=max(abs(r["difference"]) for z in results.values() for r in z.values()),
                max_signed=max(r["signed_errors"][-1] for z in results.values() for r in z.values()))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
