"""Why does a neutrally silenced side not come back from its counterpart? Follow both sides, with gains tuned together or apart."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-restore-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("restore.py","engine.py")}
RING,UNITS,STORED,LINK,CROSS,BURN,TRIALS,SILENT,EVENT = 8,256,8,.3,1.,1024,48,64,8
LAGS = (1,16,64,256)
MARGINS = (1.,2.,4.,8.)
TUNINGS = ("together","apart")
# moment.py, second run: with the silenced units given a fresh random state at every step, a silenced side agreed with its
# undisturbed continuation in 0.12 to 0.23 of cases at every margin, which is the level of a random pattern, although the
# counterparts are linked like with like at strength 1 and hold the same pattern when undisturbed. That run did not record
# the second side. Here both sides are followed. In 'apart' the gains are tuned with the links between counterparts absent,
# so each side holds a pattern on its own, and the links are added afterwards. No fatigue.
# Written before the run. (1) Tuned together, the second side has lost the pattern at the last silent step (agreement below
# 0.5) at margins 1 and 2. (2) Tuned apart, at margins 2 and more, the second side keeps it (at least 0.9), the first side is
# restored to at least 0.8 after 256 steps, and after silencing both at most 0.25 remains. (3) In every cell where the second
# side keeps the pattern in at least 0.9 of cases, the first side agrees with the second, in the silenced copy itself, in at
# least 0.8 of cases after 256 steps. (4) In the cells of (2) an event in the settled network decides fewer than 0.1 modules.
FORECAST = dict(lost=.5,held=.9,restored=.8,both_sides=.25,follows=.8,decided=.1)
SCRAMBLE = np.random.default_rng(20273600)


def hold_off(x,a,sides):
    x[:,sides] = SCRAMBLE.choice((-1.,1.),size=x[:,sides].shape).astype(np.float32)
    a[:,sides] = 0.
    return x,a


def run(part):
    tuning,margin,seed = part.split(":")
    engine.FATIGUE = 0.
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    pairs = [(a,RING+a,CROSS) for a in range(RING)]+[(RING+a,a,CROSS) for a in range(RING)]
    rng = np.random.default_rng([20273700+int(seed)])                        # the same networks in every cell
    noise = np.random.default_rng([20273800+int(seed),TUNINGS.index(tuning)])
    net = engine.Net(2*RING,ring+pairs,rng,UNITS,STORED)
    cross = np.abs(net.target-net.source)==RING
    net.order[cross] = np.arange(STORED)
    if tuning=="apart":
        net.strength[cross] = 0.
        net.tune(noise,24)
        net.strength[cross] = CROSS
    else:
        net.tune(noise,24)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    A,B,every = slice(0,RING),slice(RING,2*RING),list(range(2*RING))
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    i0,n0 = net.held(x)
    tests = {k:[x.copy(),a.copy()] for k in ("never","one","both","event")}
    out = {k:dict(first=[],second=[],first_with_second=[]) for k in ("one","both")}
    def share(hit,near):
        return float(hit.sum()/max(near.sum(),1))
    for t in range(SILENT+LAGS[-1]):
        z = net.draw(noise,TRIALS)
        other = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        for k,c in tests.items():
            zk = z
            if k=="event" and t<EVENT:
                zk = z.copy()
                zk[:,0] = other
            c[0],c[1] = net.step(c[0],c[1],zk)
            if t<SILENT and k in ("one","both"):
                hold_off(c[0],c[1],list(range(RING)) if k=="one" else every)
        if t==SILENT-1 or t-SILENT+1 in LAGS[1:]:
            ia,na = net.held(tests["never"][0])
            for k in out:
                ib,nb = net.held(tests[k][0])
                same = na&nb&(ia==ib)
                out[k]["first"].append(share(same[:,A],na[:,A]))
                out[k]["second"].append(share(same[:,B],na[:,B]))
                out[k]["first_with_second"].append(share((nb[:,A]&nb[:,B]&(ib[:,A]==ib[:,B])),nb[:,B]))
    ia,na = net.held(tests["never"][0])
    return dict(silencing=out,counterparts_same=share(na[:,A]&na[:,B]&(ia[:,A]==ia[:,B]),na[:,A]&na[:,B]),
                undisturbed_still_the_same_pattern=share(na&n0&(ia==i0),n0),time_near_a_pattern=float(na.mean()),
                decided_by_an_event=float(net.differ(tests["never"][0],tests["event"][0]).sum(axis=1).mean()),
                flip_rate=float((net.step(x,a,net.draw(noise,TRIALS))[0]!=x).mean()),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        s = lambda w,q:np.mean([x["silencing"][w][q] for x in v],axis=0).tolist()
        table[k] = dict(networks=len(v),readings=["last silent step"]+[f"{l} steps after" for l in LAGS[1:]],
                        first_side=s("one","first"),second_side=s("one","second"),first_agrees_with_second=s("one","first_with_second"),
                        first_side_after_silencing_both=s("both","first"),
                        **{q:float(np.mean([x[q] for x in v])) for q in ("counterparts_same","undisturbed_still_the_same_pattern",
                           "time_near_a_pattern","decided_by_an_event","flip_rate","mean_gain")})
    f = FORECAST
    cell = lambda t,m:table[f"{t}:{m}"]
    wide = [str(m) for m in MARGINS if m>=2]
    holding = [k for k,v in table.items() if v["second_side"][0]>=f["held"]]
    checks = dict(summary={k:dict(second_side_at_last_silent_step=v["second_side"][0],first_side_restored=v["first_side"][-1],
                                  first_agrees_with_second=v["first_agrees_with_second"][-1],after_both=v["first_side_after_silencing_both"][-1],
                                  decided_by_an_event=v["decided_by_an_event"]) for k,v in table.items()},
                  cells_where_the_second_side_holds=holding)
    checks["forecast_met"] = dict(
        lost_together=all(cell("together",m)["second_side"][0]<f["lost"] for m in ("1.0","2.0")),
        restored_apart=all(cell("apart",m)["second_side"][0]>=f["held"] and cell("apart",m)["first_side"][-1]>=f["restored"]
                           and cell("apart",m)["first_side_after_silencing_both"][-1]<=f["both_sides"] for m in wide),
        follows=bool(holding) and all(table[k]["first_agrees_with_second"][-1]>=f["follows"] for k in holding),
        settled_decides_nothing=all(cell("apart",m)["decided_by_an_event"]<f["decided"] for m in wide))
    return dict(sources=SOURCES,inputs=ids,key="gains tuned with the counterparts linked or apart : margin on every tuned gain",
                table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, no fatigue, ring links 0.3, "
                      "counterparts linked like with like at strength 1. Silenced units get a fresh random state at every one of 64 "
                      "steps. Agreement is with the copy under the same noise that was never silenced, except 'first agrees with "
                      "second', which compares the two sides inside the silenced copy. The same four networks in every cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
