"""Share each static response and travelling kernel across the volume comparisons."""
from itertools import product
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import boundary as b,study

HERE = Path(__file__).parent
SOURCES = {**study.SOURCES, **{k:sha(HERE/k) for k in ("boundary.md","boundary.py","test_boundary.py",
                                                      "boxes.py","pairing_results.json")}}


def trials():
    yield "tests"
    for n,w in product((32,64,96,128,192,256),(16,32)):
        if n<2*w:
            continue
        steps = ("clock","half") if n in (64,128) else ("clock",)
        for args in product(("sphere","product"),("four","pair"),steps,(1,2,3,4,8)):
            if n*args[-1]<=512:
                yield f"{n}-{w}-"+"-".join(map(str,args))


GRID = dict(part=list(trials()))


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_boundary")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    n,w,shape,place,step,side = key.split("-")
    z = b.volume(int(n),int(w),shape,place,int(side),step)
    err = max(b.native(z,m,*b.history(z,z["B"],z["D"],m)) for m in b.r.MASSES)
    return dict(error=err,dt=z["dt"],**{k:z[k].tolist() for k in ("B","D","P")})


def score():
    data,ids = collect("world-turn-boxes-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,remainder = {},{},[]
    def volume(key):
        z = data[key,]["row"]
        return dict(dt=z["dt"],**{k:np.array(z[k]) for k in ("B","D","P")})
    for (name,), packet in data.items():
        if name=="tests":
            continue
        err = packet["row"]["error"]
        maximum["native"] = max(maximum.get("native",0.),err)
        if err>1.e-10:
            flags.append([name,"native"])
        base,side = name.rsplit("-",1)
        if side=="1":
            continue
        small,large = volume(base+"-1"),volume(name)
        for i,mass in enumerate(b.r.MASSES):
            key = name+f"-{i}"
            z = rows[key] = b.compare(small,large,mass)
            for item in ("raw","B","D","both","reverse","kernel"):
                val = z[item] if item=="kernel" else max(z[item])
                maximum[item] = max(maximum.get(item,0.),val)
                if item in ("both","reverse") and val>1.e-10:
                    remainder.append([key,item,val])
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,
                maximum=maximum,remainder=remainder,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
