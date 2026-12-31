"""Module size, number of stored patterns and density of links on sixteen linked self-tuned modules."""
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
NAME = "agency-index-linked-shape-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked_shape.py":sha(HERE/"linked_shape.py"),"linked.py":sha(HERE/"linked.py")}
SEEDS = (1,2,3)
# units per module, stored patterns, density of links
CASES = {"base":(256,8,1.),"units_64":(64,8,1.),"units_128":(128,8,1.),"units_512":(512,8,1.),"patterns_2":(256,2,1.),
         "patterns_4":(256,4,1.),"patterns_16":(256,16,1.),"patterns_32":(256,32,1.),"density_0.5":(256,8,.5),
         "density_0.25":(256,8,.25),"density_0.1":(256,8,.1)}


def run(part):
    seed,case = part.split(":")
    linked.UNITS,linked.STORED,linked.DENSITY = CASES[case]
    linked.SEED,linked.TRIALS = 20270400+int(seed),(96 if linked.UNITS<512 else 64)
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
    return dict(sources=SOURCES,inputs=ids,result=out,
                scope="Sixteen modules, link strength 0.3 with shuffled pairing, awake, three seeds of two networks. Bits decided "
                      "multiplies the modules decided by the logarithm of the number of stored patterns. The tuning target and the "
                      "starting share were chosen at 256 units and eight patterns and are not re-chosen here.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
