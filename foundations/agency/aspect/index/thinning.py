"""What share of the synapses of a measured nervous system must survive for its closed paths to survive?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index.wired import diagram,variant

HERE = Path(__file__).parent
NAME = "agency-index-thinning-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","fly_larva","macaque47","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("thinning.py","wired.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
SURVIVE = (1.,.5,.3,.2,.1,.05,.03,.02,.01,.005)
DRAWS,ENTRIES,HOPS = 20,40,8
# The random wiring study found that the modules keeping an event are those on a closed path reachable from the entry, or
# downstream of one (correlation 0.94 to 0.97 with the set read from the diagram). This study is a calculation on diagrams
# only. Each synapse survives independently with probability p, and a link of weight w survives with probability
# 1-(1-p)^w. Weights are section counts in the worm, synapse counts in the larval fly, contact depth in the tadpole and 1 in
# the macaque maps, so p is comparable between worm and fly only. shuffled: targets exchanged at fixed degrees and weights.
# Readings: the share of nodes on a closed path, the largest set of nodes that all reach each other, the set predicted to
# keep an event from a random entry, and the shortest closed path through every node of the complete diagram.
# Written before the run. (1) The survival at which the largest mutually reaching set falls to half of its complete size is
# lower in the larval fly than in the worm. (2) In worm and fly the measured diagram needs less survival than its shuffled
# version. (3) The shortest closed path is shorter on the measured diagram than on its shuffled version in every diagram
# (mean over nodes that have one), and half or more of the macaque areas lie on a closed path of two links.
FORECAST = dict(order=["fly_larva","worm_turned"],macaque_pairs=.5)


def components(count,drives):
    """Label of the set of mutually reaching nodes each node belongs to. drives[b] lists the nodes b drives."""
    index,low,on,stack,label,n,groups = [-1]*count,[0]*count,[False]*count,[],[-1]*count,0,0
    for root in range(count):
        if index[root]>=0:
            continue
        work = [(root,0)]
        while work:
            v,i = work.pop()
            if i==0:
                index[v] = low[v] = n
                n += 1
                stack.append(v)
                on[v] = True
            for j in range(i,len(drives[v])):
                w = drives[v][j]
                if index[w]<0:
                    work.append((v,j+1))
                    work.append((w,0))
                    break
                if on[w]:
                    low[v] = min(low[v],index[w])
            else:
                if low[v]==index[v]:
                    while True:
                        w = stack.pop()
                        on[w] = False
                        label[w] = groups
                        if w==v:
                            break
                    groups += 1
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]],low[v])
    return np.array(label)


def read(count,links,rng):
    drives = [[] for _ in range(count)]
    for t,s in links:
        drives[s].append(t)
    label = components(count,drives)
    size = np.bincount(label)
    closed = size[label]>1
    kept = []
    for e in rng.integers(count,size=ENTRIES):
        seen,todo,hit = set(),[int(e)],bool(closed[e])
        while todo:                                   # nodes the entry reaches
            for m in drives[todo.pop()]:
                if m not in seen:
                    seen.add(m)
                    todo.append(m)
        loop = [m for m in seen|{int(e)} if closed[m]]
        down,todo = set(loop),list(loop)
        while todo:
            for m in drives[todo.pop()]:
                if m not in down:
                    down.add(m)
                    todo.append(m)
        kept.append(len(down)/count)
    return float(closed.mean()),float(size.max()/count) if size.max()>1 else 0.,float(np.mean(kept))


def shortest_closed_path(count,links):
    A = np.zeros((count,count),np.float32)
    for t,s in links:
        A[t,s] = 1
    M,out = A.copy(),np.zeros(count,int)
    for k in range(2,HOPS+1):
        M = np.minimum(M@A,1)
        d = np.diagonal(M)>0
        out[(out==0)&d] = k
    return out


def run(part):
    name,kind,seed = part.split(":")
    count,links,kinds = diagram(name)
    rng = np.random.default_rng([20272300+int(seed),DIAGRAMS.index(name),("real","shuffled").index(kind)])
    links = variant(count,links,kind,rng)
    t,s,w = (np.array(x) for x in zip(*links))
    curve = {}
    for p in SURVIVE:
        rows = []
        for d in range(DRAWS if p<1 else 1):
            keep = rng.random(len(w))<1-(1-p)**w
            rows.append(read(count,list(zip(t[keep].tolist(),s[keep].tolist())),rng))
        curve[str(p)] = dict(zip(("on_closed_path","largest_set","kept_from_random_entry"),np.mean(rows,axis=0).tolist()),
                             links_surviving=float(np.mean((1-(1-p)**w))))
    path = shortest_closed_path(count,list(zip(t.tolist(),s.tolist())))
    return dict(nodes=count,links=len(links),synapses=float(w.sum()),curve=curve,
                shortest_closed_path=dict(mean=float(path[path>0].mean()) if (path>0).any() else None,
                                          share_of_nodes={str(k):float((path==k).mean()) for k in range(2,HOPS+1)},
                                          none_within_eight=float((path==0).mean())))


def half(curve,key="largest_set"):
    """Survival at which the reading falls to half of its complete value, interpolated in log survival."""
    full = curve["1.0"][key]
    ps = sorted(SURVIVE,reverse=True)
    for a,b in zip(ps,ps[1:]):
        ya,yb = curve[str(a)][key],curve[str(b)][key]
        if ya>=full/2>yb:
            return float(np.exp(np.log(a)+(np.log(b)-np.log(a))*(ya-full/2)/(ya-yb)))
    return None


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        curve = {p:{q:float(np.mean([x["curve"][p][q] for x in v])) for q in v[0]["curve"][p]} for p in v[0]["curve"]}
        paths = [x["shortest_closed_path"] for x in v]
        table[k] = dict(nodes=v[0]["nodes"],links=v[0]["links"],synapses=v[0]["synapses"],curve=curve,
                        half_survival={q:half(curve,q) for q in ("largest_set","on_closed_path","kept_from_random_entry")},
                        shortest_closed_path=dict(mean=float(np.mean([x["mean"] for x in paths])),
                                                  on_a_path_of_two=float(np.mean([x["share_of_nodes"]["2"] for x in paths])),
                                                  none_within_eight=float(np.mean([x["none_within_eight"] for x in paths]))))
    h = lambda d,k:table[f"{d}:{k}"]["half_survival"]["largest_set"]
    sp = lambda d,k:table[f"{d}:{k}"]["shortest_closed_path"]
    checks = dict(half_survival={d:dict(real=h(d,"real"),shuffled=h(d,"shuffled")) for d in DIAGRAMS},
                  shortest_closed_path={d:dict(real=sp(d,"real")["mean"],shuffled=sp(d,"shuffled")["mean"],
                                               on_a_path_of_two=sp(d,"real")["on_a_path_of_two"],
                                               shuffled_on_a_path_of_two=sp(d,"shuffled")["on_a_path_of_two"]) for d in DIAGRAMS})
    known = lambda *v:all(x is not None for x in v)
    checks["forecast_met"] = dict(
        order=known(h("fly_larva","real"),h("worm_turned","real")) and h("fly_larva","real")<h("worm_turned","real"),
        measured_sturdier=all(known(h(d,"real"),h(d,"shuffled")) and h(d,"real")<h(d,"shuffled") for d in ("worm_turned","fly_larva")),
        shorter=all(sp(d,"real")["mean"]<sp(d,"shuffled")["mean"] for d in DIAGRAMS),
        macaque_pairs=all(sp(d,"real")["on_a_path_of_two"]>=FORECAST["macaque_pairs"] for d in ("macaque47","macaque71")))
    return dict(sources=SOURCES,inputs=ids,key="diagram : variant",table=table,checks=checks,forecast=FORECAST,
                scope="A calculation on published wiring diagrams without dynamics. Worm: Cook 2019 with links from presynaptic to "
                      "postsynaptic cell. Each synapse survives with probability p; twenty draws per value and network, four "
                      "networks per cell. Half survival: the p at which a reading falls to half of its value on the complete diagram. "
                      "Shortest closed path: links on the shortest directed cycle through a node, searched to eight.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
