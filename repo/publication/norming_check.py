"""Versioned direct Jost experiment and reduction, independent of long-time runs."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

path = Path("repo/publication/drafts/hidden-phase-review/norming.py")
spec = spec_from_file_location("norming", path)
m = module_from_spec(spec)
spec.loader.exec_module(m)
source = sha(path)
grid = dict(case=list(map(str,range(len(m.CASES)))),level=list(map(str,range(len(m.LEVELS)))))


if __name__=="__main__":
    if len(sys.argv)>1:
        case,level = sys.argv[1:]
        data = m.run(int(case),int(level))
        evidence("reading",dict(parameters=dict(case=case,level=level),source=source,row=data))
        verdict("diagnostic")
    else:
        parents,inputs = collect("recurring-norming-run",grid,lambda r:r["source"]==source)
        rows = [parents[i,j]["row"] for i in grid["case"] for j in grid["level"]]
        result = m.score(rows)
        maxima = {}
        for method in ("rk4","dop853"):
            for level in range(len(m.LEVELS)):
                group = [(r[method],m.CASES[r["case"]][2]) for r in rows if r["level"]==level]
                maxima[f"{method}-{level}"] = dict(
                    centre=max(abs(d["corrected"]-x) for d,x in group),
                    old=max(abs(d["old"]-x) for d,x in group),
                    **{k:max(d[k] for d,x in group) for k in (
                        "root_residual","lower_residue_error","corrected_field_error","old_field_error")})
        evidence("norming",rows)
        evidence("summary",dict(inputs=inputs,source=source,maxima=maxima,**result))
        verdict("pass" if result["passed"] else "gap")
