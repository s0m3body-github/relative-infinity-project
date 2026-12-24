"""Paired grid, material and time refinements of the release experiment."""
from itertools import product
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import release as r

HERE = Path(__file__).parent
FILES = ("release.md","release.py","test_release.py","response.py","links.py","../lattice.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
RES = (32,64,96,128,192,256,384)
GRID = dict(part=["tests",*(f"{s}-{n}-{w}-{a}-{j}" for s,n,w,a,j in
                  product(r.SECTORS,RES,(0,16,32),(2,4),(0,1)) if n!=32 or w!=32)])


def checks():
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_release")
    z = unittest.TextTestRunner().run(suite)
    spatial = {f"{s}-{n}-{w}":r.compare(n,w,s) for s in r.SECTORS for n,w in
               ((16,0),(32,0),(32,16))}
    return dict(ok=z.wasSuccessful(),tests=z.testsRun,spatial=spatial,
                kernel={s:r.kernel_error(s) for s in r.SECTORS})


def run(part):
    if part=="tests":
        return checks()
    s,n,w,a,j = part.split("-")
    n,w,a,j = map(int,(n,w,a,j))
    return trial(s,n,w,a,j)


def trial(s,n,w,a,j,alpha=r.links.PREVIOUS):
    m = r.MASSES[j]
    z = r.evolve(r.bath(n,w,s,alpha),n,a,m)
    fac = r.factor(s,w)
    ref = r.OMEGA**4/(5*m)
    z.update(angular=fac,angular_error=abs(fac-r.factor(s,w,32)),point=ref,target=ref*fac)
    if z["status"]=="ok":
        z.update(relative=[v/(ref*fac)-1 for v in z["rates"]],
                 vs_point=z["rates"][-1]/ref-1)
    return z


def score():
    data,ids = collect("world-release-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    excluded,series = {},{}
    for k,v in tests["spatial"].items():
        if v["trajectory"]>1.e-10 or v["drift"]>1.e-10 or v["open_drift"]<1.e-6:
            flags.append(k)
    for k,z in rows.items():
        s,n,w,a,j = k.split("-")
        group = series.setdefault(f"{s}-{w}-{a}-{j}",{})
        if z["status"]!="ok":
            excluded[k] = z["status"]
            group[n] = None
            if w!="0" or j!="0":
                flags.append(k)
        else:
            group[n] = z["relative"][-1]
            if z["drift"]>1.e-10 or z["angular_error"]>1.e-11:
                flags.append(k)
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,grid=rows,
                excluded=excluded,series=series,
                max_energy_error=max(v["drift"] for v in rows.values() if v["status"]=="ok"),
                max_angular_error=max(v["angular_error"] for v in rows.values()),
                max_trajectory_error=max(q["trajectory"] for q in tests["spatial"].values()),
                min_open_drift=min(q["open_drift"] for q in tests["spatial"].values()))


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
