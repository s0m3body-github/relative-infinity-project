"""Fresh third detector after two unknown waits. No earlier readings enter choose()."""
from collections import Counter
import itertools
import json
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import sequence as q, replica, replication, restore as r, rotor, aperture

METHODS = (*rotor.METHODS,"separate")
FILES = ("memory.py","test_memory.py","memory-forecast.md","public_memory_push.json",
         "replication_start96.json","readout_results.json")


def sources():
    return {**q.sources(),**replication.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def paths():
    return ["".join(z) for z in itertools.product("pn",repeat=3)]


def reset_groups():
    return {s:dict(Counter(q.products(w) for w in paths() if w[-1]==s)) for s in "pn"}


def gap(d):
    assert d in ("i","d")
    return 72.25+(.125 if d=="i" else -.125)


def invert(last,products):
    return q.restore(last,products[::-1])[::-1]


def choose(bank,velocity):
    distance = {k:min(abs(velocity-x) for x in v) for k,v in bank.items()}
    keys = sorted(distance,key=distance.get)
    return dict(choice=keys[0],advantage=distance[keys[1]]-distance[keys[0]],distance=distance)


def load(file):
    return json.loads((rotor.AREA/file).read_bytes())


def gear(pair):
    phi,ell = pair
    z = np.zeros_like(ell)
    return phi,ell,z,z,z,z


def drift(pair,wait,model):
    after = rotor.coast(*pair,1.,wait)
    pre,post = (r.ledger(gear(a),model) for a in (pair,after))
    return after,{k:post[k]-pre[k] for k in ("H","P","joint")}


def trial(part):
    a,d,s,m = part.split("_")
    angle = np.pi/2 if a=="a" else -np.pi/2
    separate = m=="separate"
    if separate:
        cal = load("replication_start96.json")
        assert cal["part"]=="96" and cal["sources"]==replication.sources()
        pair = np.array(cal["phi"])+angle,np.array(cal["ell"])
        first = (pair[0]+66.375*pair[1],pair[1])
        outgoing = None
    else:
        model,x,sub = r.solver(m)
        cal = load("restore_starts.json")[m]["state"]
        assert cal["sources"]==r.sources()
        phi,ell = map(np.array,cal["state"])
        pair = (phi+angle,ell)
        first,_ = drift(pair,66.375,model)
        outgoing = r.installed(cal["row"]["last"],r.ledger(gear(pair),model))
    records = {}
    def run(label,sign,start,wait,exhaust):
        if separate:
            trace,phi,ell = replica.shot(96,1 if sign=="p" else -1,start[0]+wait*start[1],start[1])
            records[label] = dict(samples=trace.tolist(),blocked=[],dark=False)
            return (phi,ell),None
        ready,balance = drift(start,wait,model)
        wave,end = rotor.shot(model,x,4 if sign=="p" else 12,ready,0.,sub)
        removed = r.close_shot(gear(ready),gear(end),wave,model,exhaust)
        wave["coast"] = balance
        wave["blocked"].extend("coast_"+k for k,v in balance.items() if abs(v)>=1e-6)
        if len(label)>2:
            replacement = r.ledger(gear(first),model)
            used = r.ledger(gear(ready),model)
            wave["reset_flux"] = {k:replacement[k]-used[k] for k in ("H","P","joint")}
        records[label] = wave
        return end,removed
    end,removed = run(s,s,pair,66.375,outgoing)
    for t in "pn":
        two,after = run(s+t,t,end,gap(d),removed)
        for h,u in itertools.product("id","pn"):
            run(h+"_"+s+t+u,u,two,gap(h),after)
    return dict(part=part,sources=sources(),records=records,
                invalid=any(z["blocked"] for z in records.values()) or bool(cal.get("invalid")),
                tap=any(z["dark"] for z in records.values()))


def signal(record):
    return np.asarray(record["samples"])[:,:2]


def compare(table):
    previous = load("restore_results.json")["records"]
    bank = {k:[] for k in ("pp","pn","np","nn")}
    for a,path in itertools.product("ab",paths()):
        v = q.old.signals(previous[f"free_{a}_{path[0]}_fine"]["rows"][path])
        bank[q.products(path)].append(float(v[-1,1]))
    details,flags,blocked,replica_misses,wrong,unclear = {},[],[],[],[],[]
    symmetric = {m:0. for m in METHODS}
    first = 0.
    for a,d,h,path in itertools.product("ab","id","id",paths()):
        s = path[0]
        label = f"{a}_{d}_{h}_{path}"
        b = "b" if a=="a" else "a"
        src = [table[f"{a}_{d}_{s}_{m}"]["records"] for m in METHODS]
        for m,run in zip(METHODS,src):
            twin = table[f"{b}_{d}_{q.flip(s)}_{m}"]["records"]
            for key,other in [(s,q.flip(s)),(path[:2],q.flip(path[:2])),
                              (h+"_"+path,h+"_"+q.flip(path))]:
                symmetric[m] = max(symmetric[m],float(abs(signal(run[key])-signal(twin[other])).max()))
        primary = src[0]
        first = max(first,float(abs(signal(primary[s])-q.old.signals(
            previous[f"free_{a}_{s}_fine"]["rows"][s])).max()))
        tag = h+"_"+path
        if any(primary[k]["blocked"] for k in (s,path[:2],tag)):
            blocked.append(label)
        traces = np.array([signal(z[tag]) for z in src])
        radius = 1e-6+1e-10+4*float(abs(traces[1:-1]-traces[0]).max())
        scalar = float(traces[0,-1,1])
        decision = choose(bank,scalar)
        aux = choose(bank,float(traces[-1,-1,1]))
        diff = float(abs(traces[-1]-traces[0]).max())
        if diff>=1e-6 or aux["choice"]!=decision["choice"]:
            replica_misses.append(label)
        margin = decision["advantage"]-2*radius
        recovered = invert(path[-1],decision["choice"])
        if margin<=0:
            unclear.append(label)
        elif recovered!=path:
            wrong.append(label)
        details[label] = dict(**decision,radius=radius,scalar=scalar,clearance=margin,actual=q.products(path),
                              recovered=recovered,separate=aux["choice"],discrepancy=diff,
                              reset_flux=primary[tag]["reset_flux"],
                              after_reset=float(signal(previous[f"free_{a}_{path[-1]}_fine"]["rows"][
                                  path[-1]]["wave"])[-1,1]))
    def contrasts():
        for (x,l),(y,u) in itertools.combinations(details.items(),2):
            if l["actual"]!=u["actual"]:
                delta = l["scalar"]-u["scalar"]
                yield dict(pair=[x,y],signed=delta,margin=abs(delta)-l["radius"]-u["radius"])
    worst = min(contrasts(),key=lambda z:z["margin"])
    if first>1e-8 or max(symmetric.values())>1e-8:
        flags.append("symmetry or first-shot reproduction")
    if wrong or unclear or blocked or worst["margin"]<=0:
        flags.append("primary")
    if replica_misses:
        flags.append("separate")
    for m in rotor.METHODS:
        if m=="fine" and load("restore_starts.json")[m]["state"]["row"]["blocked"]:
            flags.append("calibration")
    return dict(details=details,flags=flags,wrong=wrong,unclear=unclear,blocked=blocked,
                correct=sum(z["recovered"]==k.split("_")[-1] and z["clearance"]>0
                            and k not in blocked for k,z in details.items()),
                bank=bank,worst=worst,weakest=min(details,key=lambda k:details[k]["clearance"]),
                reset_groups=reset_groups(),first=first,symmetric=symmetric,replica_misses=replica_misses,
                discrepancy=max(z["discrepancy"] for z in details.values()),
                reset_ranges={k:[min(z["reset_flux"][k] for z in details.values()),
                                 max(z["reset_flux"][k] for z in details.values())] for k in ("H","P","joint")})


def reduce_trials():
    packets,ids = parents("observability-memory-run")
    inputs = sources()
    table,lost = {},{}
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        table[key] = row
    assert set(lost)|set(table)=={"_".join(v) for v in itertools.product("ab","id","pn",METHODS)}
    out = compare(table) if not lost else dict(flags=list(lost))
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("memory","sequence","readout","replication","restore")]))
    if not tests.wasSuccessful():
        out["flags"].append("tests")
    evidence("summary",dict(**out,records=table,inputs=ids,sources=inputs,lost=lost,
                             tests=tests.testsRun,failures=[str(z[0]) for z in tests.errors+tests.failures],
                             dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if out["flags"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
