"""Equal-frequency and cubic-orbit readings of the same exchange."""
from itertools import product
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pairing as p, study

HERE = Path(__file__).parent
SOURCES = {**study.SOURCES, **{k:sha(HERE/k) for k in ("pairing.md","pairing.py","test_pairing.py",
                                                      "count.py","results.json")}}


def trials():
    yield "tests"
    for box,cut,n in product(("space","fine","1","2","3","4","6","8"),
                             (32,64,96,128,192,256,384),(512,1024,2048)):
        if (box.isdigit() and int(box)*cut>512) or cut>n//4:
            continue
        yield f"{box}-{cut}-{n}-clock"
        if n==1024 and cut in (64,128,256):
            yield f"{box}-{cut}-{n}-half"


GRID = dict(part=list(trials()))


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_pairing")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun,
                    angular=[p.angular(n).tolist() for n in (32,64)])
    box,cut,n,step = key.split("-")
    spec = p.spectrum(box,int(cut))
    return {str(w):p.compare(spec,w,int(n),step) for w in (16,32)}


def score():
    data,ids = collect("world-turn-pairing-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows = {},{}
    for (name,), packet in data.items():
        if name=="tests":
            continue
        for width,z in packet["row"].items():
            for i,v in enumerate(z):
                key = f"{name}-{width}-{i}"
                rows[key] = v
                if v["status"]!="ok":
                    flags.append([key,v["status"]])
                    continue
                for label,error in v["errors"].items():
                    maximum[label] = max(maximum.get(label,0.),error)
                    if error>1.e-10:
                        flags.append([key,label])
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,rows=rows)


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
