"""Short analytic and full-field controls before the long forecast comparison."""
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import compact_field as m

sources = {name:sha(base/name) for name in ("compact_field.py","data/outgoing.json")}
grid = dict(case=["0","1","2"],level=["0","1","2","3"])


if __name__=="__main__":
    if len(sys.argv)>1:
        case,level = sys.argv[1:]
        values = m.calibrate(int(case),int(level))
        quick = m.history((8,16,24)[int(case)],int(level),times=(100,200))
        evidence("reading",dict(parameters=dict(case=case,level=level),source=sources,
                                calibration=values,quick=quick))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-phase-control-run",grid,lambda r:r["source"]==sources)
        rows = [r["calibration"] for r in parents.values()]
        result = m.validate(rows)
        controls = [r["quick"] for r in parents.values()]
        evidence("summary",dict(sources=sources,inputs=inputs,rows=rows,controls=controls,**result))
        verdict("pass" if result["passed"] else "gap")
