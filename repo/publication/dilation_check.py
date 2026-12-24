"""Rational dilation checks plus an independent numerical profile study."""
from pathlib import Path
import json
import shutil
import sys
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts")
src = base/"hidden-phase-review"
dest = work()/"scratch"/"hidden_phase"
(dest/"review/data").mkdir(parents=True,exist_ok=True)
files = ["speed.py","edges.py","band.py","visibility.py","dilation.py",
         "data/speed.json","data/matched.json","data/outgoing.json"]
for name in files:
    shutil.copyfile(src/name,dest/"review"/name)
shutil.copyfile(base/"hidden-phase"/"verify.py",dest/"verify.py")
sys.path.insert(0,str(dest/"review"))
import dilation as calc

sources = {name:sha(src/name) for name in files}
sources.update(verify=sha(dest/"verify.py"),driver=sha(Path(__file__)))
panels,cells = calc.inputs()
forecasts = json.loads((src/"data/outgoing.json").read_text())["rows"]
grid = dict(part=list(map(str,range(22))))


def probe(row):
    # Independent floating estimate. Search over positions on the exiting
    # side, then challenge the pair of orientations using arbitrary ratios.
    from scipy.optimize import brentq, minimize_scalar
    import numpy as np
    a,h,s = row["a"],row["h"],row["shift"]
    c,k = np.tan(a/2),np.sin(a)*np.cosh(h)
    def W(x):
        return 5/3*(np.arctan(c*np.tanh(k*(x+12)))-np.arctan(c*np.tanh(k*(x-12))))
    def rate(t):
        def error(l):
            def objective(r):
                return W(t+np.exp(l)*(r-t))-W(r)
            return -minimize_scalar(objective,bounds=(max(t,0.),36.),method="bounded",
                                    options={"xatol":1e-10}).fun-.02
        return float(1/brentq(error,1e-6,.5))
    plus,minus,aligned = (rate(t) for t in (s,-s,0.))
    x = np.linspace(0,23,4097)
    def contrast(l):
        return float(np.max(abs(W(s+x)-W(s-np.exp(l)*x))))
    fit = minimize_scalar(contrast,bounds=(-2.,3.),method="bounded")
    return dict(j=row["j"],slower=minus,faster=plus,aligned=aligned,
                origin=plus+minus,ratio=(plus+minus)/aligned,cross=fit.fun,
                minimizing_ratio=float(np.exp(fit.x)))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        chunk = slice(int(part),None,22)
        cert = [calc.bound(r,c) for r,c in zip(panels[chunk],cells[chunk],strict=True)]
        trials = [probe(r) for r in forecasts[chunk] if 13<r["j"]<15]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,cells=cert,trials=trials))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-dilation-run",grid,lambda r:r["sources"]==sources)
        found = sorted([c for packet in parents.values() for c in packet["cells"]],
                       key=lambda c:(c["i"],c["n"]))
        matched = calc.visibility.audit(panels,cells)
        result = calc.summary(found)
        trials = sorted([t for packet in parents.values() for t in packet["trials"]],key=lambda t:t["j"])
        if [t["j"] for t in trials]!=[r["j"] for r in forecasts if 13<r["j"]<15]:
            raise ArithmeticError("phase grid")
        bounds = {k:[min(t[k] for t in trials),max(t[k] for t in trials)] for k in trials[0] if k!="j"}
        evidence("summary",dict(sources=sources,inputs=inputs,verified=matched["passed"],
                    cells=found,examples=[t for t in trials if t["j"] in (13.5,14.,14.5)],
                    sampled=bounds,**result))
        evidence("probes",dict(rows=trials))
        verdict("pass" if matched["passed"] and not result["flags"] else "gap")
