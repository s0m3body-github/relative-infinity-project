"""On published wiring diagrams, how much content stays decided after the entry point of a chance event is reset?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index.engine import Net,on_closed_path,predicted

HERE = Path(__file__).parent
NAME = "agency-index-wired-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm","ciona","fly_larva","macaque47","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,BURN,EVENT,ERASE,AFTER,TUNERS = 128,8,1024,64,512,3584,16
TRIALS = {"fly_larva":12}
VARIANTS = ("real","shuffled","forward")
TOTALS = (.3,1.)
# Every node of the diagram is one self-tuned module of 128 units holding eight patterns. That is a caricature: a worm neuron
# does not hold eight patterns and a cortical area holds far more. The links a node receives share a fixed total strength in
# proportion to the published weights (synapse counts, synapse depth, or presence). shuffled: the targets of the links are
# exchanged at random, which keeps the number and weights of the links every node sends and the number it receives. forward:
# the nodes are ordered by the share of their weight that they send, and every link pointing backward is removed.
# Each trial has its own entry node. For 64 steps it alone receives unrelated noise; 512 steps after the start it is reset to
# the undisturbed copy; the reading is 3,584 steps later.
# Written before the run. (0) Nodes the entry cannot reach differ in no unit, and an entry that drives nothing leaves nothing:
# a check of the code. (1) On the measured diagrams the share of differing units in the set predicted from the diagram is at
# least five times that in the reachable nodes outside it. (2) With backward links removed, the nodes held are below 0.05 of
# those on the measured diagram, in every diagram. (3) At total strength 0.3 the share of the ceiling that is held orders the
# measured diagrams macaque (47 areas) > larval fly > worm > sea-squirt tadpole. (4) The measured diagram holds less than 0.8
# of its shuffled version in the worm and the tadpole, and between 0.8 and 1.25 of it in both macaque maps. (5) In the worm
# an event entering at a sensory neuron leaves at least half as many nodes held as one entering at an interneuron.
FORECAST = dict(inside_over_outside=5.,forward_share=.05,order=["macaque47","fly_larva","worm","ciona"],
                layered_below=.8,cortex_between=[.8,1.25],sensory_over_inter=.5)


def diagram(name):
    rows = [l.split(",") for l in (HERE/f"wiring/{name}.csv").read_text().splitlines()[1:]]
    kinds = [l.split(",",1)[1] for l in (HERE/f"wiring/{name}_nodes.csv").read_text().splitlines()[1:]]
    return len(kinds),[(int(t),int(s),float(w)) for s,t,w in rows],kinds   # (target, source, weight)


def variant(count,links,kind,rng):
    if kind=="shuffled":
        links = [list(l) for l in links]
        have = {(t,s) for t,s,w in links}
        for _ in range(10*len(links)):
            i,j = rng.integers(len(links),size=2)
            (t1,s1,_),(t2,s2,_) = links[i],links[j]
            if t1==s2 or t2==s1 or (t2,s1) in have or (t1,s2) in have:
                continue
            have -= {(t1,s1),(t2,s2)}
            have |= {(t2,s1),(t1,s2)}
            links[i][0],links[j][0] = t2,t1
        links = [tuple(l) for l in links]
    if kind=="forward":
        sent,got = np.zeros(count),np.zeros(count)
        for t,s,w in links:
            sent[s] += w
            got[t] += w
        rank = np.empty(count,int)
        rank[np.argsort(-(sent-got)/np.maximum(sent+got,1e-12),kind="stable")] = np.arange(count)
        links = [(t,s,w) for t,s,w in links if rank[s]<rank[t]]
    return links


def run(part):
    name,kind,total,seed = part.split(":")
    count,links,kinds = diagram(name)
    rng = np.random.default_rng([20271500+int(seed),DIAGRAMS.index(name),VARIANTS.index(kind)])
    noise = np.random.default_rng([20271600+int(seed),DIAGRAMS.index(name),VARIANTS.index(kind),int(10*float(total))])
    links = variant(count,links,kind,rng)
    got = np.zeros(count)
    for t,s,w in links:
        got[t] += w
    net = Net(count,[(t,s,float(total)*w/got[t]) for t,s,w in links],rng,UNITS,STORED)
    net.tune(noise,TUNERS)
    trials = TRIALS.get(name,48)
    entry,rows = rng.integers(count,size=trials),np.arange(trials)
    xa,aa = net.start(noise,trials)
    for t in range(BURN):
        xa,aa = net.step(xa,aa,net.draw(noise,trials))
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    near = 0.
    for t in range(ERASE+AFTER):
        if t==ERASE:
            before = net.differ(xa,xb)
            xb[rows,entry],ab[rows,entry] = xa[rows,entry],aa[rows,entry]
        za = net.draw(noise,trials)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[rows,entry] = noise.standard_normal((trials,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za)
        xb,ab = net.step(xb,ab,zb)
        xc,ac = net.step(xc,ac,net.draw(noise,trials))
        if t%64==0:
            near += float(net.held(xa)[1].mean())/((ERASE+AFTER)//64)
    after,free,units = net.differ(xa,xb),net.differ(xa,xc),(xa!=xb).mean(axis=2)
    drives,closed = on_closed_path(count,[(t,s) for t,s,w in links])
    out = []
    for i,e in enumerate(entry):
        reach,loop = predicted(drives,closed,int(e))
        inside = sorted(loop)
        outside = sorted(reach-loop-{int(e)})
        apart = sorted(set(range(count))-reach-{int(e)})
        out.append(dict(entry=int(e),kind=kinds[e],drives=len(drives[e]),reachable=len(reach),predicted=len(loop),
                        held_before=int(before[i].sum()),held=int(after[i].sum()),ceiling=int(free[i].sum()),
                        entry_units=float(units[i,e]),units_inside=float(units[i,inside].mean()) if inside else None,
                        units_outside=float(units[i,outside].mean()) if outside else None,
                        units_unreachable=float(units[i,apart].max()) if apart else 0.))
    return dict(nodes=count,links=len(links),on_closed_path=int(closed.sum()),time_near_a_pattern=near,
                mean_gain=float(net.gain.mean()),trials=out,held_by_node=after.mean(axis=0).round(4).tolist())


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        name,kind,total,seed = p.split(":")
        c = cells.setdefault(f"{name}:{kind}:{total}",dict(trials=[],nodes=r["row"]["nodes"],links=[],closed=[],near=[],by_node=[]))
        c["trials"] += r["row"]["trials"]
        c["links"].append(r["row"]["links"])
        c["closed"].append(r["row"]["on_closed_path"])
        c["near"].append(r["row"]["time_near_a_pattern"])
        c["by_node"].append(r["row"]["held_by_node"])
    mean = lambda v:float(np.mean(v)) if len(v) else None
    table = {}
    for key,c in cells.items():
        t = c["trials"]
        pick = lambda k:[x[k] for x in t if x[k] is not None]
        table[key] = dict(nodes=c["nodes"],links=mean(c["links"]),nodes_on_a_closed_path=mean(c["closed"]),entries=len(t),
                          time_near_a_pattern=mean(c["near"]),predicted=mean(pick("predicted")),held_before_reset=mean(pick("held_before")),
                          held=mean(pick("held")),held_standard_error=float(np.std(pick("held"))/np.sqrt(len(t))),ceiling=mean(pick("ceiling")),
                          held_over_ceiling=mean(pick("held"))/max(mean(pick("ceiling")),1e-9),
                          entry_units_after_reset=mean(pick("entry_units")),units_inside=mean(pick("units_inside")),
                          units_outside=mean(pick("units_outside")),largest_unreachable=float(max(pick("units_unreachable"))),
                          held_when_entry_drives_nothing=mean([x["held"] for x in t if x["drives"]==0]),
                          held_by_kind={k:dict(entries=sum(x["kind"]==k for x in t),held=mean([x["held"] for x in t if x["kind"]==k]))
                                        for k in sorted({x["kind"] for x in t}) if k})
    real = lambda d,total=.3:table[f"{d}:real:{total}"]
    ratio = lambda d,kind,total:table[f"{d}:real:{total}"]["held"]/max(table[f"{d}:{kind}:{total}"]["held"],1e-9)
    inside = [x["units_inside"] for k,c in cells.items() if ":real:" in k for x in c["trials"] if x["units_inside"] is not None]
    outside = [x["units_outside"] for k,c in cells.items() if ":real:" in k for x in c["trials"] if x["units_outside"] is not None]
    share = {d:real(d)["held_over_ceiling"] for d in DIAGRAMS}
    worm = real("worm")["held_by_kind"]
    checks = dict(largest_unreachable=max(v["largest_unreachable"] for v in table.values()),
                  held_when_entry_drives_nothing=max([v["held_when_entry_drives_nothing"] or 0. for v in table.values()]),
                  inside_over_outside=mean(inside)/max(mean(outside) or 0.,1e-9),entries_with_an_outside_set=len(outside),
                  forward_over_real={f"{d}:{t}":1/max(ratio(d,"forward",t),1e-9) for d in DIAGRAMS for t in TOTALS},
                  real_over_shuffled={f"{d}:{t}":ratio(d,"shuffled",t) for d in DIAGRAMS for t in TOTALS},
                  held_over_ceiling=share,order=sorted(FORECAST["order"],key=lambda d:-share[d]),
                  sensory_over_inter=worm["SENSORY NEURONS"]["held"]/max(worm["INTERNEURONS"]["held"],1e-9))
    lo,hi = FORECAST["cortex_between"]
    checks["forecast_met"] = dict(
        zero=checks["largest_unreachable"]==0 and checks["held_when_entry_drives_nothing"]==0,
        inside=checks["inside_over_outside"]>=FORECAST["inside_over_outside"],
        forward=all(v<FORECAST["forward_share"] for v in checks["forward_over_real"].values()),
        order=checks["order"]==FORECAST["order"],
        layered=all(checks["real_over_shuffled"][f"{d}:0.3"]<FORECAST["layered_below"] for d in ("worm","ciona")),
        cortex=all(lo<=checks["real_over_shuffled"][f"{d}:0.3"]<=hi for d in ("macaque47","macaque71")),
        sensory=checks["sensory_over_inter"]>=FORECAST["sensory_over_inter"])
    # Which nodes keep events: the twenty most often held on each measured diagram at total strength 0.3
    top = {}
    for d in DIAGRAMS:
        v = np.mean(cells[f"{d}:real:0.3"]["by_node"],axis=0)
        kinds = diagram(d)[2]
        top[d] = [dict(node=int(i),kind=kinds[i],held=float(v[i])) for i in np.argsort(-v)[:20]]
    return dict(sources=SOURCES,inputs=ids,key="diagram : variant : total strength of the links a node receives",table=table,
                checks=checks,forecast=FORECAST,most_often_held=top,
                scope="Every node of a published wiring diagram is one self-tuned module of 128 units and eight patterns, noise 1. "
                      "Worm: Cook 2019 hermaphrodite chemical synapses, 453 cells including muscles. Tadpole: Ciona intestinalis larva, "
                      "Ryan 2016, 205 cells. Larval fly: Winding 2023, 2,956 neurons. Macaque: 47 and 71 cortical areas (CoCoMac, "
                      "Young 1993), unweighted. Held: nodes holding a different pattern 3,584 steps after the entry node was reset. "
                      "Ceiling: nodes differing under unrelated noise everywhere. The reading is a property of the wiring under one "
                      "fixed node model; it does not use what a neuron or an area actually computes.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
