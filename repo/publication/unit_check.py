"""Look for near and far aperture comparisons. Only the rational replay is evidentiary."""
import json
from pathlib import Path
import sys
import shutil
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts")
src = base/"hidden-phase-review"
dest = work()/"scratch"/"hidden_phase"
(dest/"review/data").mkdir(parents=True,exist_ok=True)
files = ["speed.py","edges.py","band.py","strip.py","offsets.py","one_unit.py","data/speed.json"]
for name in files:
    shutil.copyfile(src/name,dest/"review"/name)
shutil.copyfile(base/"hidden-phase"/"verify.py",dest/"verify.py")
sys.path.insert(0,str(dest/"review"))
import one_unit as m
import offsets

sources = {name:sha(src/name) for name in files}
sources.update(verify=sha(dest/"verify.py"),driver=sha(Path(__file__)))
panels = json.loads((src/"data/speed.json").read_text())
grid = dict(part=list(map(str,range(11))))


def witness(panel):
    a,b,u,v,c,k,C,K = m.parameters(panel)
    p = offsets.Profile(float((a+b)/2),float((u+v)/2),.02)
    points = []
    for side in (-1,1):
        centre = p.least(side,-side)[1]
        r = round(10000*centre)
        lo,hi = r,r+16000
        while hi-lo>1:
            mid = (lo+hi)//2
            if m.drop(m.Q(r,10000),m.Q(mid,10000),c,k,C,K)>m.ETA:
                hi = mid
            else:
                lo = mid
        points.extend([r,hi])
    return m.verify(panel,dict(i=panel["i"],n=panel["n"],distances=points))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        cells = [witness(p) for p in panels[int(part)::11]]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,cells=cells))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-one-unit-run",grid,lambda r:r["sources"]==sources)
        found = sorted([c for packet in parents.values() for c in packet["cells"]],
                       key=lambda c:(c["i"],c["n"]))
        result = m.collect(panels,found)
        evidence("summary",dict(sources=sources,inputs=inputs,cells=found,**result))
        verdict("pass" if result["passed"] else "gap")
