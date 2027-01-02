"""Held content decided by one chance difference, in the states of depth.py: weakened links, weakened gains, no loops."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired,tenure

HERE = Path(__file__).parent
NAME = "agency-index-keep-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("keep.py","tenure.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in tenure.DIAGRAMS})
TOTAL = "0.6"
STATES = ("links:1.0","links:0.7","links:0.5","links:0.3","gain:0.7","gain:0.5","gain:0.3","forward:1.0")
# depth.py: with gains tuned awake and frozen, what an 8-step event decides falls to 0.37 to 0.40 with halved links and to
# 0.002 to 0.025 without closed paths between nodes, but rises to 1.3 to 1.6 times awake when the gains are scaled to 0.7,
# where patterns change two and a half times as often. The measure of tenure.py counts a decided node only while the changed
# copy keeps the pattern it held 64 steps after the difference. States as in depth.py, at total strength 0.6.
# Written before the run, for the 8-step event. (1) Awake has more tenure than every state with weakened links and than the
# network without closed paths. (2) Awake has more tenure than gains scaled to 0.3, in every diagram: the noisy state
# decides more and holds less. (3) Without closed paths the tenure is at most 0.1 of awake. (4) With gains at 0.7 the tenure
# is below awake as well. This last one may fail: there the measure of depth.py was 1.3 to 1.6 times awake.
FORECAST = dict(forward=.1)


def run(part):
    name,state,factor,seed = part.split(":")
    factor = float(factor)
    tune,diagram = engine.Net.tune,wired.diagram
    def tuned(self,*a,**k):
        tune(self,*a,**k)
        if state=="links":
            self.strength = (self.strength*factor).astype(np.float32)
        if state=="gain":
            self.gain = (self.gain*factor).astype(np.float32)
    def forward(which):
        count,links,kinds = diagram(which)
        rank = np.random.default_rng([20276400,int(seed),tenure.DIAGRAMS.index(name)]).permutation(count)
        return count,[(t,s,w) for t,s,w in links if rank[s]<rank[t]],kinds
    engine.Net.tune = tuned
    if state=="forward":
        wired.diagram = forward
    try:
        return tenure.run(f"{name}:{TOTAL}:{seed}")
    finally:
        engine.Net.tune,wired.diagram = tune,diagram


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,**{q:float(np.mean([x[q] for x in v])) for q in ("time_near_a_pattern","changes_of_pattern_per_node_and_step")})
        for size in tenure.SIZES:
            get = lambda q:np.concatenate([np.array(x[q][size]) for x in v]).astype(float)
            d,ten,end = get("decided_after_64"),get("node_steps_held"),get("decided_after_1024")
            some = d>0
            row[size] = dict(differences=int(len(d)),deciding_by_step_64=int(some.sum()),share_deciding_by_step_64=float(some.mean()),
                             nodes_decided_at_64_when_any=float(d[some].mean()) if some.any() else None,
                             steps_a_decided_node_stays_held=float(ten[some].sum()/d[some].sum()) if some.any() else None,
                             tenure_node_steps=float(ten.mean()),tenure_per_node=float(ten.mean()/count),
                             share_decided_after_1024=float(end.mean()/count))
        table[k] = row
    f = FORECAST
    t = lambda n,s,size="128x8":table[f"{n}:{s}"][size]["tenure_per_node"] if f"{n}:{s}" in table else None
    rel = {n:{s:(t(n,s)/max(t(n,"links:1.0"),1e-9) if t(n,s) is not None and t(n,"links:1.0") else None) for s in STATES} for n in tenure.DIAGRAMS}
    one = {n:{s:t(n,s,"1x1") for s in STATES} for n in tenure.DIAGRAMS}
    below = lambda names:all(rel[n][s] is not None and rel[n][s]<1 for n in rel for s in names)
    checks = dict(tenure_over_awake=rel,one_unit_tenure_per_node=one)
    checks["forecast_met"] = dict(awake_above_weak_links_and_no_loops=below(("links:0.7","links:0.5","links:0.3","forward:1.0")),
                                  awake_above_gain_0_3=below(("gain:0.3",)),
                                  no_loops_under_a_tenth=all(rel[n]["forward:1.0"] is not None and rel[n]["forward:1.0"]<=f["forward"] for n in rel),
                                  awake_above_gain_0_7=below(("gain:0.7",)))
    return dict(sources=SOURCES,inputs=ids,key="diagram : what is scaled : factor",table=table,checks=checks,forecast=FORECAST,
                scope="As tenure.py at total strength 0.6, with gains tuned awake and frozen and the states of depth.py applied "
                      "afterwards. Tenure per node: node-steps of held decided content up to step 1,024, over all differences, "
                      "divided by the number of nodes. Four networks per cell. The states are parameter changes and no model of a drug.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
