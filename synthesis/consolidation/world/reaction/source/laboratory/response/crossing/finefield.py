"""Refine the shared probe matrices without re-running finished trajectories."""
from functools import lru_cache
import json
from itertools import product
import sys

import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import common as c, guardfield as g, cobias as x, jointfield as j

KICKS = (20,30,40,60,90,120,150,200,250)
NAMES = [f"{b}_{k}" for b,k in product(range(680,1081,20),KICKS)]
PARTS = [f"{name}_{mesh}" for name,mesh in product(NAMES,x.t.MESH)]
FILES = (*x.FILES,"cobias.py","finefield.py","finefield.md","cobias_results.json")


@lru_cache(None)
def probes():
    return np.array([g.tensor(np.array([r,0.,z])) for r,z in
                     ((.058,0.),(.088,0.),(.073,.025),(.073,-.025))])


@lru_cache(None)
def sensors(gate,step):
    # Compare phase quadratures at the two original resolutions. For the probe
    # submatrix alone advance from the old fine mesh to the independent panels.
    if gate in ("centre","axis"):
        return x.monitors(gate,step)
    v = x.monitors("probes","fine") if step=="low" else probes()
    return v if gate=="probes" else np.concatenate((x.monitors("axis",step),v))


def model(row,instruments):
    return x.build(*(np.array(row[k]) for k in ("phase","linear","square")),instruments)


def difference(lo,hi):
    old,a = lo
    new,b = hi
    m = np.linalg.solve(a,b)
    e = abs(new[0]-old[0])+np.linalg.norm(new[1]-old[1]@m,axis=1)
    e += np.linalg.norm(new[2]-m.T@old[2]@m,ord=2,axis=(1,2))
    return float(max(e[:22])),float(max(e[22:]))


def compare(rows,keys,gates):
    flags,changes,summary = [],[],{}
    for kind,gate in product(x.t.MODES,gates):
        groups = {}
        for name in keys:
            low,high = [rows[name+"_"+m][kind] for m in x.t.MESH]
            raw = difference(model(low,x.monitors(gate,"low")),model(high,x.monitors(gate,"fine")))
            a = model(low,sensors(gate,"low"))
            b = model(high,sensors(gate,"fine"))
            phase,field = difference(a,b)
            changes.append((*raw,phase,field))
            if gate in ("centre","axis"):
                left,right = [u["readings"][gate] for u in (low,high)]
            else:
                left,right = [j.cover(o[0],limit=60000) for o in (a,b)]
            state = right["verdict"]
            groups.setdefault(state,[]).append(name)
            if (state=="open" or left["verdict"]!=state or phase>1.e-4 or field>1.e-4
                    or high["readings"][gate]["verdict"]!=state):
                flags.append([kind,gate,name,left["verdict"],state,phase,field])
        examples = groups.get("example",[])
        record = dict(groups=groups,largest=None)
        if examples:
            name = max(examples,key=lambda k:int(k.split("_")[1]))
            row = rows[name+"_fine"][kind]
            if gate in ("axis","centre"):
                case = row["readings"][gate]
                moment = np.array(case["moment"])
            else:
                o,m = model(row,sensors(gate,"fine"))
                moment = m@np.array(j.cover(o,limit=60000)["point"])
            u,v = np.array(row["linear"]),np.array(row["square"])
            shift = (u@moment+moment@v@moment).reshape(6,3)
            score = c.score(np.array(row["phase"])+c.SCALE*shift)
            assert not score["lost"] and max(np.linalg.norm(sensors(gate,"fine")@moment,axis=1))<=1.000001
            record["largest"] = dict(key=name,dist=row["dist"],score=score,
                peak=float(max(abs(shift[:,0]))),moment=moment.tolist(),
                probes=np.linalg.norm(probes()@moment,axis=1).tolist(),
                axis=float(max(np.linalg.norm(x.monitors("axis","fine")@moment,axis=1))*.1))
        summary[kind+"/"+gate] = record
    return dict(flags=flags,summary=summary,
                change=dict(zip(("old_phase","old_monitor","phase","monitor"),
                                np.max(changes,axis=0).tolist())))


def review():
    old = json.loads((c.HERE/"cobias_results.json").read_bytes())
    clients,ids = parents("world-flight-field-run")
    assert old["inputs"]==ids and old["tests"]["ok"]
    assert old["sources"]["cobias.py"]==sha(c.HERE/"cobias.py")
    rows = {}
    for pars,packet in clients:
        q = packet["reading.json"]
        assert q["parameters"]==pars and q["sources"]==old["sources"]
        rows[pars["part"]] = q["row"]
    assert set(rows)==set(x.PARTS)
    result = compare(rows,x.t.PARTS[2:],("probes","both"))
    evidence("summary",dict(inputs=ids,original=sha(c.HERE/"cobias_results.json"),
           sources={k:sha(c.HERE/k) for k in FILES},**result))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    if sys.argv[1:]==["audit"]:
        review()
    else:
        c.dispatch("world-short-kicks",PARTS,FILES,x.trial,
                   lambda rows:compare(rows,NAMES,x.GATES))
