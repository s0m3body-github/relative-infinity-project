"""Module size with the stored patterns in proportion to it: does each module then decide more content?"""
import json
from math import log2
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import linked

HERE = Path(__file__).parent
NAME = "agency-index-linked-load-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked_load.py":sha(HERE/"linked_load.py"),"linked.py":sha(HERE/"linked.py")}
SEEDS = (1,2,3)
# units per module, stored patterns, density of links
CASES = {"units_64":(64,2,1.),"units_128":(128,4,1.),"units_256":(256,8,1.),"units_512":(512,16,1.),"units_1024":(1024,32,1.),
         "sparse_1024":(1024,32,.25)}
# Written before the run: at one pattern per 32 units the modules stay near a pattern more than 70% of the time at every size and
# the modules decided stay within a factor 2 of the 256-unit value, so the bits decided grow with the logarithm of module size.
FORECAST = dict(near_min=.7,factor=2.)


def run(part):
    seed,case = part.split(":")
    linked.UNITS,linked.STORED,linked.DENSITY = CASES[case]
    linked.SEED,linked.TRIALS = 20270600+int(seed),(96 if linked.UNITS<512 else 64 if linked.UNITS<1024 else 48)
    row = linked.run("awake:16:0.3:shuffled")
    row["bits_decided_late"] = row["modules_decided_late"]*log2(linked.STORED)
    return row


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    keys = ("modules_decided_late","bits_decided_late","origin_decided_late","other_module_decided_late","time_near_a_pattern",
            "switches","late_return_count","mean_gain")
    out = {case:dict(units=u,patterns=p,density=d,**{k:float(np.mean([rows[f"{s}:{case}"][k] for s in SEEDS])) for k in keys},
                     per_seed=[rows[f"{s}:{case}"]["modules_decided_late"] for s in SEEDS]) for case,(u,p,d) in CASES.items()}
    base = out["units_256"]["modules_decided_late"]
    checks = dict(near_met=all(v["time_near_a_pattern"]>FORECAST["near_min"] for v in out.values()),
                  factor_met=all(1/FORECAST["factor"]<v["modules_decided_late"]/base<FORECAST["factor"] for v in out.values()))
    return dict(sources=SOURCES,inputs=ids,result=out,forecast=FORECAST,checks=checks,
                scope="Sixteen modules, link strength 0.3 with shuffled pairing, awake, three seeds of two networks. Bits decided "
                      "multiplies the modules decided by the logarithm of the number of stored patterns. One pattern is stored per 32 units "
                      "at every module size; the tuning target and starting share are unchanged.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
