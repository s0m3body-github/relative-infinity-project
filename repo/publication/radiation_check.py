"""Freeze the three-packet amplitudes from the initial scattering data alone."""
import sys
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import radiation as m

sources = {name:sha(base/name) for name in ("radiation.py","norming.py","data/branch.json")}
grid = dict(part=list(map(str,range(m.PARTS))),level=list(map(str,range(len(m.LEVELS)))))


if __name__=="__main__":
    if len(sys.argv)>1:
        part,level = sys.argv[1:]
        values = m.part(int(part),int(level))
        evidence("reading",dict(parameters=dict(part=part,level=level),source=sources,rows=values))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-radiation-run",grid,lambda r:r["source"]==sources)
        levels = [sorted((row for part in grid["part"] for row in parents[part,l]["rows"]),
                         key=lambda r:r["j"]) for l in grid["level"]]
        result = m.score(*levels)
        evidence("summary",dict(sources=sources,inputs=inputs,**result))
        evidence("predictions",dict(sources=sources,levels=m.LEVELS,rows=levels[-1]))
        verdict("gap" if result["flags"] else "pass")
