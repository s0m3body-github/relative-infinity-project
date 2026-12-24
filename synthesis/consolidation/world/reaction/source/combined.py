"""End-to-end check with the unique positive fourth-moment solution."""
from itertools import product
import json
from math import sqrt
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import neighbours
from . import directions, instrument, links, release, response, study, tensor, verify_tensor

HERE = Path(__file__).parent
FILES = ("links.py","directions.py","instrument.py","release.py","response.py",
         "study.py","tensor.py","verify_tensor.py","combined.py","combined.md",
         "../lattice.py","../neighbours.py","link_results.json","instrument_results.json",
         "release_results.json",*sorted(k.name for k in HERE.glob("test_*.py")))
SOURCES = {k:sha(HERE/k) for k in FILES}
CHOICE, = [v for v in directions.roots() if v["admissible"]]
ALPHA = CHOICE["alpha"]
SIGMA = sqrt(40*(ALPHA+1/24)/3)
TIMES = {"half":2,"quarter":4,"clock":1/SIGMA}
GRID = dict(part=["tests",*(f"wave-{n}-{b}-{a}" for n,b,a in
            product(study.RES,(4,5,7,8,"step","pulse"),study.STEPS)),
            *(f"direct-{s}-{n}-{w}-{a}" for s,(n,w),a in
              product(release.SECTORS,verify_tensor.CASES,study.STEPS) if n!=16 or a=="half"),
            *(f"free-{s}-{n}-{w}-{a}-{j}" for s,n,w,a,j in
              product(release.SECTORS,response.RES,(0,16,32),TIMES,(0,1)) if n!=32 or w!=32)])


def run(part):
    if part=="tests":
        names = [__package__+"."+k[:-3] for k in FILES if k.startswith("test_")]
        z = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
        return dict(ok=z.wasSuccessful(),tests=z.testsRun,choice=CHOICE,sigma=SIGMA,
                    checks=[instrument.crosscheck(i,ALPHA) for i in range(3)])
    kind,*p = part.split("-")
    if kind=="wave":
        n,b,t = p
        n,sigma = int(n),1/TIMES[t]
        if b in ("step","pulse"):
            return study.station(n,sigma,b,instrument.gradient,ALPHA)["moment"]
        return links.radiate("common",n,int(b),sigma,ALPHA)
    if kind=="direct":
        s,n,w,t = p
        return tensor.run_tensor(int(n),int(w),s,TIMES[t],ALPHA)
    s,n,w,t,j = p
    return response.trial(s,int(n),int(w),TIMES[t],int(j),ALPHA)


def score():
    data,ids = collect("world-combined-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    pulse,read,free = [json.loads((HERE/(q+"_results.json")).read_bytes()) for q in
                       ("link","instrument","release")]
    waves,instruments,excluded,discrepancies = {},{},{},{}
    maxima = {}
    smallest = {}
    def check(label,value,limit):
        maxima[label] = max(maxima.get(label,0.),abs(value))
        if abs(value)>limit:
            flags.append([key,label])
    for key,v in rows.items():
        kind,*p = key.split("-")
        if kind=="wave":
            n,b,a = p
            if b in ("step","pulse"):
                old = read["summary"]["read-"+"-".join(p)]["moment"]
                new = neighbours.inspect(v)
                instruments[key] = dict(prior=old,current=new,
                                        larger=[j for j in new if new[j]>old[j]])
            else:
                for j in ("trace","max_mode_difference","max_difference","undefined"):
                    check(j,v[j],1.e-11)
                prior = pulse["energy"]["common-"+"-".join(p)]
                error = max(map(abs,v["error"]))
                waves[key] = dict(prior=prior,current=error,larger=error>prior)
            continue
        if kind=="direct":
            for j in ("constraint","path_error","calibration"):
                check(j,v[j],1.e-10)
            for j,x in v["adverse"].items():
                smallest[j] = min(smallest.get(j,1.e20),abs(x))
                if abs(x)<1.e-9:
                    flags.append([key,j])
            continue
        s,n,w,a,j = p
        if v["status"]!="ok":
            excluded[key] = v["status"]
            if w!="0" or j!="0":
                flags.append(key)
            continue
        check("drift",v["drift"],1.e-10)
        check("angular_error",v["angular_error"],1.e-11)
        previous = None
        if a!="clock":
            prior = free["grid"][f"{s}-{n}-{w}-{TIMES[a]}-{j}"]
            if prior["status"]=="ok":
                previous = prior["relative"][-1]
        discrepancies[key] = dict(current=v["relative"][-1],prior=previous,
                                   larger=previous is not None and abs(v["relative"][-1])>abs(previous))
    finest = {k:v for k,v in discrepancies.items() if "-384-" in k}
    return dict(inputs=ids,sources=SOURCES,grid=rows,flags=flags,tests=tests,maximum=maxima,
                smallest_defect=smallest,excluded=excluded,finest=finest,waves=waves,
                instruments=instruments,discrepancies=discrepancies)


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
