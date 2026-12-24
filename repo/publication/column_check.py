"""Run a portable comparison of the explicit Jost column with direct propagation."""
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import column

sources = {p:sha(base/p) for p in ("norming.py","column.py","data/norming.json")}
grid = dict(case=list(map(str,range(len(column.norming.CASES)))))
if __name__=="__main__":
    if len(sys.argv)>1:
        case = sys.argv[1]
        evidence("reading",dict(parameters=dict(case=case),source=sources,row=column.run(int(case))))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-column-run",grid,lambda r:r["source"]==sources)
        rows = [parents[i,]["row"] for i in grid["case"]]
        result = column.compare(rows)
        evidence("summary",dict(inputs=inputs,sources=sources,rows=rows,**result))
        verdict("pass" if result["passed"] else "gap")
