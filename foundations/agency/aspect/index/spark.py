"""How often does the noise of one unit at one step decide a measured network, as the link strength grows?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import ignite

HERE = Path(__file__).parent
NAME = "agency-index-spark-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("spark.py","ignite.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in ignite.DIAGRAMS})
EVENTS,MARK,TRIALS = tuple(64*j for j in range(1,25)),512,48
# ignite.py: at strengths 0.5 and above a decision is all or nothing (at most 0.026 of 8-step events ended between one node
# and half the ceiling), but with 384 events per cell the one-unit one-step difference decided anything in 0 to 6 of them,
# too few to say how its chance grows with strength. Here 6,912 such differences per cell, read 512 steps later.
# Written before the run. (1) In each diagram the share of one-unit one-step differences deciding anything is at least three
# times larger at strength 0.6 than at 0.3. (2) At 0.6 it lies between 0.005 and 0.02. (3) At 0.6 and 0.9 the mean over the
# differences that decided anything is at least 0.8 of what unrelated histories reach.
FORECAST = dict(growth=3.,low=.005,high=.02,reach=.8)


def run(part):
    ignite.EVENTS,ignite.MARKS,ignite.READ,ignite.TRIALS = EVENTS,(MARK,),MARK,TRIALS
    ignite.SIZES = {"1x1":(1,1),"all":None}
    return ignite.run(part)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        get = lambda size:np.concatenate([np.array(x["decided"][size][str(MARK)]) for x in v])/count
        d,top = get("1x1"),float(get("all").mean())
        some = d>0
        n,hits = int(len(d)),int(some.sum())
        table[k] = dict(networks=len(v),nodes=count,differences=n,deciding_anything=hits,share=hits/n,
                        one_standard_error=float(np.sqrt(max(hits,1))/n),unrelated_histories=top,
                        decided_when_anything=float(d[some].mean()) if hits else None,
                        histogram_over_the_ceiling=np.histogram(d/max(top,1e-9),bins=[0,1e-9,.25,.5,.75,1.,1.25,99])[0].tolist(),
                        time_near_a_pattern=float(np.mean([x["time_near_a_pattern"] for x in v])))
    f = FORECAST
    at = lambda name,s:table.get(f"{name}:{s}")
    growth = {n:at(n,"0.6")["share"]/max(at(n,"0.3")["share"],1/at(n,"0.3")["differences"]) for n in ignite.DIAGRAMS if at(n,"0.6") and at(n,"0.3")}
    share = {n:at(n,"0.6")["share"] for n in ignite.DIAGRAMS if at(n,"0.6")}
    reach = {k:v["decided_when_anything"]/v["unrelated_histories"] for k,v in table.items()
             if k.split(":")[1] in ("0.6","0.9") and v["deciding_anything"]>=5}
    checks = dict(share_at_0_6_over_0_3=growth,share_at_0_6=share,decided_over_unrelated=reach)
    checks["forecast_met"] = dict(grows_with_strength=bool(growth) and all(v>=f["growth"] for v in growth.values()),
                                  about_one_in_a_hundred=bool(share) and all(f["low"]<=v<=f["high"] for v in share.values()),
                                  complete_when_it_happens=bool(reach) and all(v>=f["reach"] for v in reach.values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : incoming strength per node",table=table,checks=checks,forecast=FORECAST,
                scope="As ignite.py; the noise of one unit of the entry node replaced at one step, 24 times per entry, 48 entries, six "
                      "networks per cell; shares of all nodes holding another pattern 512 steps later, and the same for all noise "
                      "unrelated from that step on. A ratio with no success at strength 0.3 uses one success as the bound.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
