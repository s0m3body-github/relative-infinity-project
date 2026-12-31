"""How far one open outcome reaches: more modules, modules cut off, and an outside input that is present or removed."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import linked

HERE = Path(__file__).parent
NAME = "agency-index-linked-reach-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked_reach.py":sha(HERE/"linked_reach.py"),"linked.py":sha(HERE/"linked.py")}
SEEDS = (1,2,3)
# modules, density of links, share cut off after tuning (negative: the cut includes the origin), (share fed, strength), input removed
CASES = {"count_16":(16,.25,0.,(0.,0.),False),"count_32":(32,.25,0.,(0.,0.),False),"count_64":(64,.25,0.,(0.,0.),False),
         "count_128":(128,.25,0.,(0.,0.),False),
         "whole_32":(32,1.,0.,(0.,0.),False),"apart_0.25":(32,1.,.25,(0.,0.),False),"apart_0.5":(32,1.,.5,(0.,0.),False),
         "apart_0.75":(32,1.,.75,(0.,0.),False),"origin_apart_0.5":(32,1.,-.5,(0.,0.),False),
         "fed_0.1":(16,1.,0.,(.25,.1),False),"fed_0.3":(16,1.,0.,(.25,.3),False),"fed_1":(16,1.,0.,(.25,1.),False),
         "dream_0.3":(16,1.,0.,(.25,.3),True),"dream_1":(16,1.,0.,(.25,1.),True),"dream_1_apart_0.5":(16,1.,.5,(.25,1.),True)}
# Written before the run. (1) Growth with the number of modules continues to 64 with exponent above 0.7. (2) Cutting a share f of
# the modules leaves about (1-f) of the whole reading, within a factor 1.5; with the origin among the cut modules the reading is
# below 0.15. (3) No forecast for the outside input: the earlier single networks were pinned by a full-strength input.
FORECAST = dict(exponent_min=.7,apart_factor=1.5,origin_apart_max=.15)


def run(part):
    seed,case = part.split(":")
    count,linked.DENSITY,linked.APART,linked.INPUT,linked.DREAM = CASES[case]
    linked.SEED = 20270500+int(seed)
    if count==128:
        linked.TRIALS,linked.NETWORKS,linked.TUNERS = 48,1,16
    return linked.run(f"awake:{count}:0.3:shuffled")


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    have = lambda case:[s for s in SEEDS if f"{s}:{case}" in rows]
    out = {case:dict(modules=c[0],density=c[1],apart=c[2],input=list(c[3]),input_removed=c[4],seeds=len(have(case)),
                     **{k:float(np.mean([rows[f"{s}:{case}"][k] for s in have(case)])) for k in rows[f"{have(case)[0]}:{case}"]},
                     per_seed=[rows[f"{s}:{case}"]["modules_decided_late"] for s in have(case)]) for case,c in CASES.items() if have(case)}
    m = lambda case:out[case]["modules_decided_late"]
    counts = [c for c in ("count_16","count_32","count_64","count_128") if c in out]
    slope = lambda cs:float(np.polyfit(np.log([out[c]["modules"] for c in cs]),np.log([max(m(c),1e-4) for c in cs]),1)[0])
    checks = dict(exponent_16_to_64=slope(counts[:3]),exponent_all=slope(counts),
                  apart_relative_to_whole={c:m(c)/m("whole_32") for c in ("apart_0.25","apart_0.5","apart_0.75","origin_apart_0.5")})
    checks["forecast_growth_met"] = checks["exponent_16_to_64"]>FORECAST["exponent_min"]
    checks["forecast_apart_met"] = all(1/FORECAST["apart_factor"]<checks["apart_relative_to_whole"][f"apart_{f}"]/(1-f)<FORECAST["apart_factor"]
                                       for f in (.25,.5,.75))
    checks["forecast_origin_apart_met"] = m("origin_apart_0.5")<FORECAST["origin_apart_max"]
    return dict(sources=SOURCES,inputs=ids,result=out,forecast=FORECAST,checks=checks,
                scope="Modules of 256 units and eight patterns, link strength 0.3 with shuffled pairing, noise 1, self-tuned awake. "
                      "Cut modules lose every link to and from other modules after tuning. Fed modules are the last quarter; each is "
                      "shown one of its own patterns, redrawn every 128 steps and identical in both copies, during tuning and reading. "
                      "Dream cases are tuned with the input and read without it. At 128 modules one network of 48 trials per seed.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
