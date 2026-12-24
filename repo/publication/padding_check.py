"""Schedule the independent expansion controls, retaining previous flags."""
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import padding as study

sources = {name:sha(base/name) for name in ("padding.py","compact_field.py","data/outgoing.json")}
sources["driver"] = sha(Path(__file__))
grid = dict(part=list(map(str,range(len(study.CASES)))))

if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,row=study.run(int(part))))
        verdict("diagnostic")
    else:
        packets,ids = collect("recurring-padding-run",grid,lambda r:r["sources"]==sources)
        result = study.score([packets[(i,)]["row"] for i in grid["part"]])
        evidence("summary",dict(sources=sources,inputs=ids,**result))
        verdict("gap" if result["flags"] or not result["compatible"] else "diagnostic")
