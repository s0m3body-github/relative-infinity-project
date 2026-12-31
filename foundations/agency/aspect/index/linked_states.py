"""Graded coupling, cut links, noise level and drive on linked self-tuned modules."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import linked

HERE = Path(__file__).parent
NAME = "agency-index-linked-states-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked_states.py":sha(HERE/"linked_states.py"),"linked.py":sha(HERE/"linked.py")}
# name: coupling factor, noise kept, common drive, links between modules kept
STATES = {"awake":(1.,1.,0.,1.),"coupling_0.9":(.9,1.,0.,1.),"coupling_0.8":(.8,1.,0.,1.),"coupling_0.7":(.7,1.,0.,1.),
          "coupling_0.6":(.6,1.,0.,1.),"coupling_0.5":(.5,1.,0.,1.),"coupling_0.25":(.25,1.,0.,1.),"links_half":(1.,1.,0.,.5),
          "links_cut":(1.,1.,0.,0.),"noiseless":(1.,0.,0.,1.),"drive_1":(1.,1.,1.,1.),"drive_3":(1.,1.,3.,1.)}
COUNTS,LINKS,LEVELS = (4,16),("0.1","0.3"),("0.25","0.5","1")


def run(part):
    state,count,link,level = part.split(":")
    factor,keep,drive,between = STATES[state]
    linked.STATES = {"state":(factor,keep,drive)}
    linked.BETWEEN,linked.LEVEL,linked.SEED,linked.NETWORKS = between,float(level),20270300,3
    return linked.run(f"state:{count}:{link}:shuffled")


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for count in COUNTS:
        for link in LINKS:
            for level in LEVELS:
                key = f"{count}:{link}:{level}"
                awake = rows[f"awake:{key}"]["modules_decided_late"]
                out[key] = dict(awake=awake,awake_near=rows[f"awake:{key}"]["time_near_a_pattern"],
                                relative={s:(rows[f"{s}:{key}"]["modules_decided_late"]/awake if awake else None) for s in STATES},
                                near={s:rows[f"{s}:{key}"]["time_near_a_pattern"] for s in STATES},
                                returns={s:rows[f"{s}:{key}"]["late_return_count"] for s in STATES})
    graded = ("coupling_0.9","coupling_0.8","coupling_0.7","coupling_0.6","coupling_0.5","coupling_0.25")
    monotone = {k:bool(z["awake"]>0 and all(z["relative"][s] is not None and z["relative"][s]<1 for s in graded)) for k,z in out.items()}
    return dict(sources=SOURCES,inputs=ids,key="modules : link strength : noise level",by_setting=out,
                every_reduced_coupling_below_awake=monotone,raw=rows,
                scope="Gains are tuned awake at the stated noise level and then frozen. Reduced coupling scales every recurrent input "
                      "and the fatigue. Cut and halved links act only between modules. Three networks of 96 paired trials per point.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
