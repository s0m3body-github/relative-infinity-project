"""Cross-check the moving cost by solving for contact points in physical distance."""
import sys
import json
import math
import shutil
import subprocess
from pathlib import Path
from scipy.optimize import brentq
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts")
src = base/"hidden-phase-review"
dest = work()/"scratch"/"hidden_phase"
(dest/"review/data").mkdir(parents=True,exist_ok=True)
files = ["speed.py","edges.py","band.py","visibility.py","dilation.py","curvature.py",
         "dilation_probe.py","data/speed.json","data/matched.json","data/outgoing.json",
         "data/dilation.json","data/dilation-probes.json"]
for name in files:
    shutil.copyfile(src/name,dest/"review"/name)
shutil.copyfile(base/"hidden-phase"/"verify.py",dest/"verify.py")
sys.path.insert(0,str(dest/"review"))
from curvature import constants, ensure

sources = {name:sha(src/name) for name in files}
sources.update(verify=sha(dest/"verify.py"),driver=sha(Path(__file__)))
archive = json.loads((src/"data/dilation.json").read_text())
rows = [r for r in json.loads((src/"data/outgoing.json").read_text())["rows"] if 13<r["j"]<15]
original = json.loads((src/"data/dilation-probes.json").read_text())["rows"]
grid = dict(part=list(map(str,range(11))))


def contacts(a,h,z):
    from math import sin, cos, cosh, sinh, tan, tanh, atan, log
    k = sin(a)*cosh(h)
    def f(x):
        return atan(tan(a/2)*tanh(k*x))
    def W(x):
        return 5/3*(f(x+12)-f(x-12))
    def F(x):
        return k*sin(a)/(cosh(2*k*x)+cos(a))
    def g(x):
        return 5/3*(F(x-12)-F(x+12))
    def K(x):
        def term(y):
            return sinh(2*k*y)/(cosh(2*k*y)+cos(a))
        return 2*k*(1/tanh(2*k*x)-term(x-12)-term(x+12))
    def right(r):
        return brentq(lambda p:W(r)-W(p)-.02,r,36,xtol=1e-13)
    def test(r):
        p = right(r)
        return (r-z)*g(r)-(p-z)*g(p)
    r = brentq(test,11,16,xtol=1e-13)
    p = right(r)
    x,y = r-z,p-z
    q = y/x
    length = log(q)
    curvature = ((1/x-1/y)/length)**2*(2/length-(q+1)/(q-1)+1/(x*(K(r)-q*K(p))))
    return 1/length,curvature,r,p


def probe(row,ref):
    ensure(row["j"]==ref["j"],"grid")
    def at(z):
        return contacts(row["a"],row["h"],z)
    s = row["shift"]
    rates = [at(z)[0] for z in (-s,0.,s)]
    error = max(abs(x-ref[name]) for x,name in zip(rates,("slower","aligned","faster")))
    trials = []
    for z in (-6.9,-s,-2.,0.,2.,s,6.9):
        A,C,r,p = at(z)
        def approx(d):
            return (at(z-d)[0]+at(z+d)[0]-2*A)/d**2
        coarse,fine = approx(.08),approx(.04)
        trials.append(dict(z=z,curvature=C,coarse=coarse,fine=fine,r=r,p=p,
                           disagreement=abs((4*fine-coarse)/3-C)))
    return dict(j=row["j"],error=error,ratio=(rates[0]+rates[2])/rates[1],trials=trials)


def replay(name):
    result = subprocess.run([sys.executable,str(dest/"review"/name)],capture_output=True,
                            text=True,check=True)
    return json.loads(result.stdout)


if __name__=="__main__":
    checks = constants(archive)
    if len(sys.argv)>1:
        part = sys.argv[1]
        records = [probe(rows[i],original[i]) for i in range(int(part),len(rows),11)]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,rows=records))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-curvature-run",grid,lambda r:r["sources"]==sources)
        found = sorted([c for packet in parents.values() for c in packet["rows"]],key=lambda c:c["j"])
        ensure([r["j"] for r in found]==[r["j"] for r in rows],"coverage")
        trials = [t for r in found for t in r["trials"]]
        bounds = {k:[min(t[k] for t in trials),max(t[k] for t in trials)] for k in trials[0]}
        errors = max(r["error"] for r in found)
        ensure(replay("curvature.py")==checks,"constant audit")
        stored = replay("dilation.py")
        ensure(all(archive[k]==stored[k] for k in stored),"table replay")
        probes = replay("dilation_probe.py")["rows"]
        deviation = max(abs(r[k]-s[k]) for r,s in zip(probes,original,strict=True) for k in r)
        good = (errors<1e-7 and bounds["curvature"][0]>1/(6*23*25**2)
                and bounds["disagreement"][1]<1e-6 and deviation<1e-6)
        evidence("summary",dict(sources=sources,inputs=inputs,constants=checks,examples=len(found),
                 comparisons=len(trials),bounds=bounds,rate_error=errors,replay_error=deviation,
                 min_ratio=min(r["ratio"] for r in found),passed=good))
        evidence("contacts",dict(rows=found))
        verdict("pass" if good else "gap")
