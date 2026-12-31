"""Is there a core gain where a dream with a self exceeds half of waking and stays above sedation?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import graded as g

HERE = Path(__file__).parent
NAME = "agency-index-window-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"window.py":sha(HERE/"window.py"),"graded.py":sha(HERE/"graded.py")}
STATES = ("awake","dream","dream_frontal","sedated")
PER_BATCH = 3


def run(part):
    state,gain,batch = part.split(":")
    out = []
    for i in range(int(batch)*PER_BATCH,(int(batch)+1)*PER_BATCH):
        z = g.network(g.STATES[state],float(gain),1.,1.,np.random.default_rng([g.SEED,100+i]),
                      np.random.default_rng([g.SEED,100+i,sum(map(ord,state+gain))]),False)
        out.append(dict(network=i,duration=z["duration"],won=z["won"]))
    return dict(networks=out)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cell = {}
    for (p,),r in data.items():
        state,gain,_ = p.split(":")
        for z in r["row"]["networks"]:
            cell.setdefault(gain,{}).setdefault(state,{})[z["network"]] = z["duration"]
    out = {}
    for gain,t in sorted(cell.items(),key=lambda kv:float(kv[0])):
        nets = sorted(t["awake"])
        ratio = {s:np.array([t[s][i]/t["awake"][i] for i in nets]) for s in STATES[1:]}
        stat = lambda v:dict(mean=float(v.mean()),standard_error=float(v.std(ddof=1)/np.sqrt(len(v))))
        margin = ratio["dream"]-ratio["sedated"]
        above = ratio["dream"]-.5
        out[gain] = dict(networks=len(nets),dream=stat(ratio["dream"]),dream_frontal=stat(ratio["dream_frontal"]),
                         sedated=stat(ratio["sedated"]),dream_minus_sedated=stat(margin),dream_minus_half=stat(above),
                         frontal_dream_minus_sedated=stat(ratio["dream_frontal"]-ratio["sedated"]),
                         passes_at_two_errors=bool(above.mean()-2*above.std(ddof=1)/np.sqrt(len(nets))>0
                                                   and margin.mean()-2*margin.std(ddof=1)/np.sqrt(len(nets))>0),
                         fails_at_two_errors=bool(above.mean()+2*above.std(ddof=1)/np.sqrt(len(nets))<0
                                                  or margin.mean()+2*margin.std(ddof=1)/np.sqrt(len(nets))<0))
    return dict(sources=SOURCES,inputs=ids,fit="fit-3",by_core_gain=out,
                any_gain_passes=any(z["passes_at_two_errors"] for z in out.values()),
                every_gain_fails=all(z["fails_at_two_errors"] for z in out.values()),
                scope="The graded-state model with nine new networks per gain, paired by network. Sedation is half coupling, "
                      "which is our choice of dose. The ordering of sedation below a dream is our tier and no anchor.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
