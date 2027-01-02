"""The worm diagram with its links in the published direction, after the catalogue copy proved to be transposed."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import wired

HERE = Path(__file__).parent
NAME = "agency-index-turned-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("turned.py","wired.py","engine.py","wiring/worm_turned.csv")}
wired.DIAGRAMS = wired.DIAGRAMS+("worm_turned",)
# In wiring/worm.csv, as downloaded, body-wall muscles send 956 links and receive none, so every link points from the
# postsynaptic to the presynaptic cell. wired_results.json used that file and its worm rows describe the reversed animal.
# worm_turned.csv exchanges source and target. The run is wired.py unchanged.
# Written before the run. (0) An event entering at a muscle or another end organ leaves nothing: they drive nothing.
# (1) Reversing every link leaves the set of cells on a closed path unchanged, so the cells held after an event at an
# interneuron are within a fifth of the reversed animal's 124. (2) Events entering at sensory neurons leave at least half as
# much as events entering at interneurons. (3) The measured diagram keeps less than its shuffled version at both strengths.
FORECAST = dict(reversed_interneuron_held=124.19,within=.2,sensory_over_inter=.5)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        name,kind,total,seed = p.split(":")
        c = cells.setdefault(f"{kind}:{total}",dict(trials=[],closed=[],links=[]))
        c["trials"] += r["row"]["trials"]
        c["closed"].append(r["row"]["on_closed_path"])
        c["links"].append(r["row"]["links"])
    mean = lambda v:float(np.mean(v)) if len(v) else None
    table = {}
    for k,c in cells.items():
        t = c["trials"]
        table[k] = dict(entries=len(t),links=mean(c["links"]),nodes_on_a_closed_path=mean(c["closed"]),predicted=mean([x["predicted"] for x in t]),
                        held_before_reset=mean([x["held_before"] for x in t]),held=mean([x["held"] for x in t]),
                        held_standard_error=float(np.std([x["held"] for x in t])/np.sqrt(len(t))),ceiling=mean([x["ceiling"] for x in t]),
                        largest_unreachable=max(x["units_unreachable"] for x in t),
                        held_when_entry_drives_nothing=mean([x["held"] for x in t if x["drives"]==0]),
                        held_by_kind={q:dict(entries=sum(x["kind"]==q for x in t),held=mean([x["held"] for x in t if x["kind"]==q]),
                                             predicted=mean([x["predicted"] for x in t if x["kind"]==q]))
                                      for q in sorted({x["kind"] for x in t})})
    kinds = table["real:0.3"]["held_by_kind"]
    f = FORECAST
    checks = dict(held_from_muscles=kinds["BODYWALL MUSCLES"]["held"],held_from_end_organs=kinds["OTHER END ORGANS"]["held"],
                  held_from_interneurons=kinds["INTERNEURONS"]["held"],held_from_sensory=kinds["SENSORY NEURONS"]["held"],
                  real_over_shuffled={t:table[f"real:{t}"]["held"]/max(table[f"shuffled:{t}"]["held"],1e-9) for t in ("0.3","1.0")},
                  forward_over_real={t:table[f"forward:{t}"]["held"]/max(table[f"real:{t}"]["held"],1e-9) for t in ("0.3","1.0")},
                  held_over_ceiling=table["real:0.3"]["held"]/table["real:0.3"]["ceiling"])
    checks["forecast_met"] = dict(
        sinks=checks["held_from_muscles"]==0 and checks["held_from_end_organs"]==0,
        same_core=abs(checks["held_from_interneurons"]/f["reversed_interneuron_held"]-1)<=f["within"],
        sensory=checks["held_from_sensory"]/max(checks["held_from_interneurons"],1e-9)>=f["sensory_over_inter"],
        below_shuffled=all(v<1 for v in checks["real_over_shuffled"].values()))
    return dict(sources=SOURCES,inputs=ids,key="variant : total strength of the links a node receives",table=table,checks=checks,forecast=FORECAST,
                scope="Worm (Cook 2019, hermaphrodite chemical synapses, 453 cells) with links from presynaptic to postsynaptic cell. "
                      "Every cell is one self-tuned module of 128 units, as in wired.py. Four networks of 48 entries per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=wired.run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
