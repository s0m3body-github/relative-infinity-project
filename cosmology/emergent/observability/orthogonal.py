"""Isolate the source of the oscillator response at a known +pi/2."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor, rotor_score


def sources():
    files = ("orthogonal-forecast.md","public_orthogonal_push.json","rotor_results.json",
             "orthogonal.py","test_orthogonal.py")
    return {**rotor.sources(),**{k:sha(rotor.AREA/k) for k in files}}


def trial(part):
    b,lam,j,method = part.split("_")
    code,n,sub,L = rotor.METHODS[method].split("_")
    n,sub,L = int(n),int(sub),int(L)
    x = np.arange(-L*n,L*n)/n
    model = rotor.Model(n,len(x),int(b),1/3 if lam=="on" else 0.,code=="fd")
    phi = np.pi/2
    data,_ = rotor.shot(model,x,int(j),(np.full_like(x,phi),np.zeros_like(x)),phi,sub)
    return dict(row=data,part=part,sources=sources(),invalid=bool(data["blocked"]))


def evaluate(rows):
    flags = [k for k,v in rows.items() if k.endswith("_fine") and v["blocked"]]
    result = {}
    for case in ("0_off","1_off","0_on","1_on"):
        values = np.array([[rows[f"{case}_{j}_{m}"]["samples"]
                            for j in (4,12)] for m in rotor.METHODS])
        same = np.max(abs(values[:,0,:,:4]-values[:,1,:,:4]),axis=(1,2))
        e = 4*abs(values[1:,:,:,:2]-values[0,:,:,:2]).max(axis=(0,2,3))+1e-10
        a,b = [(values[0,i,:,:2],float(e[i])) for i in (0,1)]
        separation = rotor_score.compare([a],[b])
        if case.endswith("off") and same.max()>1e-8:
            flags.append(case+" symmetry")
        if case.endswith("on") and separation["first"] is None:
            flags.append(case+" separation")
        result[case] = dict(differences=dict(zip(rotor.METHODS,same.tolist())),
                            allowance=e.tolist(),decision=separation)
    return dict(flags=flags,results=result,invalid_clocks=[k for k,v in rows.items() if v["dark"]])


def reduce():
    packets,inputs = parents("observability-orthogonal-run")
    archive = json.loads((rotor.AREA/"rotor_results.json").read_bytes())
    spec = sources()
    check = archive["sources"]==rotor.sources()
    if not check or len(packets)!=26:
        raise ValueError("Incomplete controls or altered model")
    rows = {f"1_on_{j}_{m}":archive["rows"][f"angle_128_{j}_{m}"]["first"]
            for j in (4,12) for m in rotor.aperture.METHODS}
    lost = {}
    for param,files in packets:
        key = param["part"]
        obj = files["reading.json"]
        if "lost" in obj:
            lost[key] = obj["lost"]
            continue
        if key!=obj["part"] or obj["sources"]!=spec or key in rows:
            raise ValueError(key)
        rows[key] = obj["row"]
    result = evaluate(rows) if not lost else dict(flags=list(lost))
    tests = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+m for m in ("orthogonal","rotor","reference","selective","local")]))
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,sources=spec,inputs=inputs,rows=rows,lost=lost,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        rotor.aperture.run_trial(trial)
    else:
        reduce()
