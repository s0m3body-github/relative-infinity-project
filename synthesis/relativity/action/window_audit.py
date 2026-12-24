"""Audit the Galactic windows and compare reductions without merging branches."""
from pathlib import Path
import json
import sys

import numpy as np
from rip_queue.parallel_reductions import verified_steps
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import drift_transfer as dt, distance_drift as old

DIST = "3b86dfd326ce4aaaad102badc7fe3298"
TRANSFER = "7a824b8230ba4aa3a53dc581dbcaf1eb"
SOURCES = {DIST:("action-distance-drift-score","4d9ddc010d7060c712b63adc74bf90edb75c2467"),
           TRANSFER:("action-drift-transfer-score","ea5a1713cc7f4035ae43a81b43909ffb4c1c4b1a")}


def windows(x):
    runs = []
    for value in x:
        if not runs or value-runs[-1][1] > .050001:
            runs.append([value,value])
        else:
            runs[-1][1] = value
    return runs


def summary(data, cols):
    result = {}
    markers = {}
    for solution, counts in data["counts"].items():
        z = np.asarray(counts)
        for j,name in enumerate(data["laws"]):
            for k,cal in enumerate(data["calibration"]):
                for gal in (0,3,4):
                    label = f"{name}/{solution}/{cal}/{gal}"
                    rows = [(i,d) for i,(d,g) in enumerate(data["axis"]) if gal==g]
                    for i,d in rows:
                        if isinstance(d,str) and z[i,j,k,0]:
                            markers.setdefault(d,{})[label] = z[i,j,k].tolist()
                    item = {}
                    for col in cols:
                        index = data["order"].index(col)
                        points = [(d,int(z[i,j,k,index])) for i,d in rows
                                  if not isinstance(d,str) and z[i,j,k,index]]
                        if points:
                            item[col] = dict(ranges=windows([q[0] for q in points]),
                                             peak=max(points,key=lambda x:x[1]))
                    if item: result[label] = item
    return dict(present=result,eligible_markers=markers)


def read(key):
    path = Path("/parents")/(key+".json")
    a = json.loads(path.read_bytes())
    r = a["run"]
    if (r["id"]!=key or (r["recipe"],r["revision"])!=SOURCES[key] or
            r["status"]!="completed" or not verified_steps(r,a["receipts"])):
        raise ValueError("unexpected source")
    d = a["files"]["readings.json"]["data"]
    if (d["axis"]!=[list(x) for x in old.AXIS] or len(d["inputs"])!=432 or
        d["steps"]!=dt.STEPS or d["laws"]!=list(old.e.e.MODELS) or
        d["calibration"]!=list(old.m.BRANCHES) or set(d["counts"])!={"1","2","3","4"}):
        raise ValueError("grid")
    return d,sha(path)


def audit(cross):
    assert windows([8.25,8.3,8.4,14.05])==[[8.25,8.3],[8.4,8.4],[14.05,14.05]]
    d,h = read(DIST)
    assert d["order"]==list(old.ORDER)
    primary = {int(k):np.asarray(a)[...,[0,3,6,7,8,9]] for k,a in d["counts"].items()}
    controls = json.loads(dt.CONTROLS.read_bytes())["models"]
    verified = 0
    for k,values in d["counts"].items():
        for j,name in enumerate(d["laws"]):
            for i,dist in enumerate(d["axis"]):
                if dist not in ([8.5,0],[13.85,0]): continue
                for m,cal in enumerate(d["calibration"]):
                    r = controls[f"{name}/{k}"][str(dist[0])][cal]
                    expected = [r["eligible"],*(r["common"][t] for t in (0,4,7,10)),
                                r["stable"],*r["counts"][7]]
                    if values[i][j][m]!=expected: raise ValueError("anchor")
                    verified += 1
    assert verified==80
    out = dict(anchors=verified,inputs={DIST:h})
    if cross:
        other,h2 = read(TRANSFER)
        assert other["order"]==list(dt.ORDER)
        out["inputs"][TRANSFER] = h2
        for k,v in other["counts"].items():
            np.testing.assert_array_equal(np.asarray(v)[...,[0,1,10,11,12,13]],primary[int(k)])
        out["identical_linear_cells"] = sum(z[...,0].size for z in primary.values())
        out["transfer"] = summary(other,("joint","learned_all","all","all_and_gain"))
    else:
        out["distance"] = summary(d,("eligible","constant","linear","stable"))
    return out


if __name__=="__main__":
    evidence("audit",audit(sys.argv[1]=="cross"))
    verdict("diagnostic")
