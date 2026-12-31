"""Repeat the growth of decided content with module count on fresh networks and up to 32 modules."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import linked as modules

HERE = Path(__file__).parent
NAME = "agency-index-linked-check-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked_check.py":sha(HERE/"linked_check.py"),"linked.py":sha(HERE/"linked.py")}
SEEDS,COUNTS,CASES = (1,2,3),(4,8,16,32),("0:shuffled","0.1:shuffled","0.3:shuffled","0.1:same")
# Stated before the run: with shuffled links of 0.1 or 0.3 the exponent over 4 to 32 modules exceeds 0.5 in the pooled data,
# and without links it stays below 0.3.


def run(part):
    seed,count,case = part.split(":",2)
    modules.SEED = 20270200+int(seed)
    modules.TRIALS = 96 if int(count)<32 else 64
    return modules.run(f"awake:{count}:{case}")


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for case in CASES:
        per = {str(c):[rows[f"{s}:{c}:{case}"]["modules_decided_late"] for s in SEEDS] for c in COUNTS}
        mean = {c:float(np.mean(v)) for c,v in per.items()}
        slope = float(np.polyfit(np.log(COUNTS),np.log([max(mean[str(c)],1e-4) for c in COUNTS]),1)[0])
        out[case] = dict(per_seed=per,mean=mean,exponent=slope,
                         other_module_share={str(c):float(np.mean([rows[f"{s}:{c}:{case}"]["other_module_decided_late"] for s in SEEDS])) for c in COUNTS},
                         time_near_a_pattern={str(c):float(np.mean([rows[f"{s}:{c}:{case}"]["time_near_a_pattern"] for s in SEEDS])) for c in COUNTS})
    forecast = bool(out["0.1:shuffled"]["exponent"]>.5 and out["0.3:shuffled"]["exponent"]>.5 and out["0:shuffled"]["exponent"]<.3)
    return dict(sources=SOURCES,inputs=ids,key="link between modules : pairing of patterns",result=out,forecast_met=forecast,
                forecast="Exponent above 0.5 for shuffled links of 0.1 and 0.3 and below 0.3 without links, over 4 to 32 modules.",
                scope="Awake only. Three seeds of two networks each, 96 paired trials per network (64 at 32 modules).")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
