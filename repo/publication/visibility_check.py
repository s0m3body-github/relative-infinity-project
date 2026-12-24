"""Recheck both transfer calculations before applying the ellipse bound."""
import json
from pathlib import Path
import shutil
import sys
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from synthesis.consolidation.returns.pattern.compact import contours as other

root = Path("repo/publication/drafts")
extra = root/"hidden-phase-review"
dest = work()/"scratch"/"hidden_phase"
(dest/"review/data").mkdir(parents=True,exist_ok=True)
files = ["visibility.py","speed.py","edges.py","data/speed.json"]
for name in files:
    shutil.copyfile(extra/name,dest/"review"/name)
shutil.copyfile(root/"hidden-phase"/"verify.py",dest/"verify.py")
sys.path.insert(0,str(dest/"review"))
import visibility as calc

sources = [sha(extra/name) for name in files]+[sha(dest/"verify.py"),sha(Path(other.__file__))]
rows = json.loads(calc.DATA.read_text())
grid = dict(part=list(map(str,range(22))))


def alternate(n,a,h):
    if n!=other.N:
        other.samples.cache_clear()
        other.N=n
    z = -h*other.S//(2*10**15),a*other.S//(2*10**15)
    p,q = other.exp_small(z),other.exp_small((-z[0],-z[1]))
    c = other.div(other.add(p,q),2)
    s = (p[1]-q[1])//2,(q[0]-p[0])//2
    return other.packet(other.mul((-2*s[0],-2*s[1]),c),(c[1],-c[0]),1)[1]


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        cells = [calc.bound(r,alternate) for r in rows[int(part)::22]]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,cells=cells))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-matched-run",grid,lambda r:r["sources"]==sources)
        found = sorted([c for packet in parents.values() for c in packet["cells"]],
                       key=lambda c:(c["i"],c["n"]))
        result = calc.audit(rows,found)
        evidence("summary",dict(sources=sources,inputs=inputs,cells=found,**result))
        verdict("pass" if result["passed"] else "gap")
