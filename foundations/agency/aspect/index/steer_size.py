"""Does the share of trials in which one open outcome decides the content held change with the size of the network?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import steer

HERE = Path(__file__).parent
NAME = "agency-index-steer-size-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"steer_size.py":sha(HERE/"steer_size.py"),"steer.py":sha(HERE/"steer.py")}
SIZES,POINTS = (128,256,512,1024,2048),("0.5:0.3:1","1:0.3:1","1:0.2:0.5")


def run(part):
    n,mode,point = part.split(":",2)
    n = int(n)
    steer.N,steer.STORED,steer.CUE = n,(8 if mode=="fixed" else n//64),5*n//8
    steer.TRIALS = 300 if n<=512 else 120
    row = steer.run("awake:"+point)
    row.update(units=float(n),stored_patterns=float(steer.STORED))
    return row


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    keys = ("late_return_count","index_decided","index_decided_late","kept_at_32","switches","time_near_a_pattern","patterns_visited")
    out = {mode:{point:{str(n):{k:rows[f"{n}:{mode}:{point}"][k] for k in keys} for n in SIZES} for point in POINTS} for mode in ("fixed","grow")}
    return dict(sources=SOURCES,inputs=ids,modes=dict(fixed="eight stored patterns at every size",grow="one stored pattern per 64 units"),
                key="fatigue : stored share : noise",result=out,
                scope="Awake state only, at three points chosen after the 512-unit map. The boundary may move with size.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
