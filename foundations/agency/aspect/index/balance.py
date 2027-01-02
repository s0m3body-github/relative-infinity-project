"""Is restoration tied to the link between the sides equalling the ring link, whatever the ring link is?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import consistent

HERE = Path(__file__).parent
NAME = "agency-index-balance-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("balance.py","consistent.py","engine.py")}
RINGS = (.15,.3,.6)
RATIOS = (.33,.5,1.,2.,3.)
MARGINS = (4.,8.)
# consistent.py: with ring links of 0.3, a silenced side was restored (0.83 to 0.93) when the link between counterparts was
# 0.3, and not at 0.1 (the content is not carried back) or 1.0 (the free side is lost). Three strengths do not show whether
# the condition is equality with the ring link or the value 0.3. Here the ring link is 0.15, 0.3 or 0.6 and the link between
# counterparts is 0.33, 0.5, 1, 2 or 3 times it. Aligned rings, gains tuned with the counterparts apart, no fatigue.
# Written before the run. (1) At ratio 1 the silenced side is restored to at least 0.8 and at most 0.25 remains after
# silencing both, at every ring link and both margins. (2) At ratios 0.33 and 3 less than 0.6 is restored. (3) For every
# ring link the ratio that restores most is 1. If the best link between counterparts stays near 0.3 instead of following the
# ring link, equality is not the condition.
FORECAST = dict(restored=.8,both_sides=.25,off=.6)


def run(part):
    ring,ratio,margin,seed = part.split(":")
    consistent.LINK = float(ring)
    return consistent.run(f"aligned:{float(ring)*float(ratio):.4f}:{margin}:{seed}")


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {k:dict(networks=len(v),**{q:float(np.mean([x[q] for x in v])) for q in v[0]}) for k,v in cells.items()}
    f = FORECAST
    cell = lambda r,q,m:table[f"{r}:{q}:{m}"]
    best = {f"{r}:{m}":max(RATIOS,key=lambda q:cell(r,q,m)["silenced_side_restored"]) for r in RINGS for m in MARGINS}
    checks = dict(ratio_that_restores_most=best,
                  restored={f"{r}:{m}":[cell(r,q,m)["silenced_side_restored"] for q in RATIOS] for r in RINGS for m in MARGINS},
                  free_side_kept={f"{r}:{m}":[cell(r,q,m)["free_side_at_last_silent_step"] for q in RATIOS] for r in RINGS for m in MARGINS})
    checks["forecast_met"] = dict(
        equal_restores=all(cell(r,1.,m)["silenced_side_restored"]>=f["restored"] and cell(r,1.,m)["after_silencing_both"]<=f["both_sides"] for r in RINGS for m in MARGINS),
        unequal_does_not=all(cell(r,q,m)["silenced_side_restored"]<f["off"] for r in RINGS for q in (.33,3.) for m in MARGINS),
        best_is_equal=all(v==1. for v in best.values()))
    return dict(sources=SOURCES,inputs=ids,key="ring link : link between counterparts as a multiple of it : margin on every tuned gain",
                ratios=list(RATIOS),table=table,checks=checks,forecast=FORECAST,
                scope="Two aligned rings of eight self-tuned modules of 256 units and eight patterns, noise 1, no fatigue, counterparts "
                      "linked like with like, gains tuned with the counterparts apart. Neutral silence of 64 steps; readings 256 steps "
                      "after it against the copy that was never silenced. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
