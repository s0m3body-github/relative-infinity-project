"""Locate the mesh-sensitive edge. Use all 99 original uniform-grid records."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
import json
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import chromatic as c
import offset_figure as fig

FIELD = "102260de8f0c39a2d1a815fe9a2c3284fbfed104"
TIMES = [400,800,1600,3200,6400]
N = 33
cut = Q(1,50)


def inputs():
    rows,ids = parents("recurring-apertures-run")
    for path in Path("/parents").glob("*.json"):
        run = json.loads(path.read_bytes())["run"]
        c.check(run["revision"]==FIELD and not run.get("after"),"wrong sources")
    records = {}
    for p,packet in rows:
        i,k = map(int,p["trial"].split("-"))
        table = packet["reading.json"]
        row = table["row"]
        c.check(p==table["parameters"] and row["j"]==13+i/16 and
                (row["n"],row["m"])==[(4,8),(6,12),(8,16)][k],"parameter")
        c.check([r["time"] for r in row["records"]]==TIMES,"order")
        records[i,k] = [Q(r["thirring"]["moving"]) for r in row["records"]]
    c.check(len(records)==3*N,"grid")
    return [[[records[i,k][h] for h in range(5)] for i in range(N)] for k in range(3)],ids


def audit(rows):
    a,b,y = rows
    step = [[abs(g-f) for g,f in zip(m,r)] for m,r in zip(b,y)]
    delta,i0,t0 = max((val,i,t) for i,row in enumerate(step) for t,val in enumerate(row))
    def solve(large,multiple,sign):
        graph = [set() for _ in range(N)]
        for i,j in combinations(range(N),2):
            def width(t):
                return multiple*(2*delta if large else step[i][t]+step[j][t])
            if any(abs(u-v)>cut+sign*width(t) for t,(u,v) in enumerate(zip(y[i],y[j]))):
                graph[i].add(j)
                graph[j].add(i)
        return c.solve(graph)
    flips = []
    for i,j in combinations(range(N),2):
        peak,t = max((abs(u-v),t) for t,(u,v) in enumerate(zip(y[i],y[j])))
        if abs(peak-cut)<=2*delta:
            changes = [max(abs(u-v) for u,v in zip(r[i],r[j])) for r in rows]
            flips.append(dict(i=i,j=j,indices=[13+i/16,13+j/16],t=TIMES[t],peaks=list(map(float,changes)),
                  margin=float(peak-cut),local_reserve=float(step[i][t]+step[j][t]),
                  signed=[[float(r[i][t]),float(r[j][t])] for r in rows]))
    groups = {name:[solve(global_scale,m,s) for s in (1,-1)] for name,global_scale,m in
              [("published_scale",True,1),("local",False,1),("twice",False,2),("four",False,4)]}
    ordinary = [c.score(r,2) for r in rows]
    c.check(all(s["count"]==28 for s in ordinary) and
            [s["count"] for s in groups["published_scale"]]==[28,29],"old comparison")
    return dict(global_change=float(delta),where=[13+i0/16,TIMES[t0]],uncertain=flips,
                counts={name:[s["count"] for s in sols] for name,sols in groups.items()},
                witnesses=groups,ordinary=ordinary)


if __name__=="__main__":
    c.controls()
    rows,ids = inputs()
    result = audit(rows)
    evidence("summary",dict(sources={name:sha(base/name) for name in ("chromatic.py","offset_figure.py")},
                            inputs=ids,times=TIMES,**result))
    evidence("moving",dict(grid=[13+i/16 for i in range(N)],times=TIMES,
                            meshes=[[[float(v) for v in obs] for obs in g] for g in rows]))
    svg,data = fig.draw()
    evidence("figure",dict(svg=svg,curve=data))
    verdict("diagnostic")
