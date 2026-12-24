"""One solver per input and mesh with an automatic signed comparison."""
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import transient as study

sources = {name:sha(base/name) for name in ("padding.py","compact_field.py","offset_field.py",
    "chromatic.py","transient.py","transient.md","data/outgoing.json","data/launch-forecast.json",
    "data/launch-readings.json.gz")}
sources["driver"] = sha(Path(__file__))
grid = dict(part=list(map(str,range(len(study.CASES)))))

if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="controls":
        evidence("control",dict(sources=sources,**study.controls()))
        verdict("pass")
    elif len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,row=study.run(int(part))))
        verdict("diagnostic")
    else:
        packets,ids = collect("recurring-transient-run",grid,lambda r:r["sources"]==sources)
        result = study.compare([packets[(i,)]["row"] for i in grid["part"]])
        evidence("summary",dict(sources=sources,inputs=ids,**result))
        verdict("gap" if result["flags"] else "diagnostic")
