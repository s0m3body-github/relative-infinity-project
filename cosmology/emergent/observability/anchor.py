"""Unknown pilot angle on a fixed set of three-use histories."""
import itertools
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import aperture, deadline, rotor, restore_score as old, service, transfer

ANGLES = (8,-8,2,-2,0,1,-1,4,-4)
FILES = ("anchor.py","test_anchor.py","anchor-forecast.md","public_anchor_push.json")


def keys(width):
    return [-8,8] if width=="pair" else sorted(k for k in ANGLES if abs(k)<=width)


def grid():
    for m in rotor.METHODS:
        for k,a,s in itertools.product(ANGLES,"ab","pn"):
            yield f"{k}_{a}_{s}_{m}"


def sources():
    return {**transfer.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def trial(part):
    angle,a,s,m = part.split("_")
    obj = deadline.trial(f"32_{a}_{s}_{m}",pilot_angle=int(angle)*np.pi/16)
    obj.update(part=part,sources=sources())
    return obj


def count(rows,metric="score"):
    return service.fraction([z.get(metric,[0,1]) for z in rows if not z.get("missing")],len(rows))


def paths(i):
    return ("".join(z) for z in itertools.product("pn",repeat=i))


def evaluate(table):
    training = transfer.bank()
    flags,information,results,signals = [],{},{},{}
    for i in range(1,4):
        for k,a,s in itertools.product(ANGLES,"ab",paths(i)):
            key = f"{k}_{a}_{s}"
            packets = [table[f"{k}_{a}_{s[0]}_{m}"] for m in rotor.METHODS]
            readings = [p["rows"].get(s) for p in packets]
            if not any(readings):
                information[key] = dict(missing=True)
                continue
            if (not all(readings) or packets[0]["calibration"]["blocked"]
                    or (i>1 and key[:-1] not in signals) or
                    readings[0]["wave"]["blocked"] or readings[0]["stage"]["blocked"]):
                information[key] = dict(blocked=True)
                continue
            traces = np.array([old.signals(z) for z in readings])
            e = 4*float(abs(traces[1:]-traces[0]).max())+1.e-10
            signals[key] = traces[0],e
            obs = readings[0]["stage"]
            order = transfer.decode(training[i],traces[0,16:])
            pred = transfer.grade(order,s[-1],1.e-6+e)
            information[key] = dict(**pred,threshold=old.decision(traces[0,44,1],s[-1],"moving",1.e-6+e),
                                    held=obs["relative"]["fraction"],source=obs["source"]["fraction"],
                                    gross=obs["gross"],work=obs["work"],slack=obs["clearance"])

        for w in (0,1,2,4,8,"pair"):
            subset = [f"{k}_{a}_{s}" for k,a,s in itertools.product(keys(w),"ab",paths(i))]
            rows = [information[name] for name in subset]
            usable = [name for name in subset if name in signals]
            def separation(prior):
                labels = [[v for v in usable if v.endswith(side)] for side in "pn"]
                if not all(labels):
                    return None
                def get(name):
                    if not prior:
                        return signals[name]
                    return service.with_prior([signals[name[:len(name)-i+z]] for z in range(1,i+1)])
                proof = service.rs.compare(*[[get(z) for z in group] for group in labels])
                a = proof["weakest"]
                return dict(first=proof["first"],pair=[labels[0][a["i"]],labels[1][a["j"]]],
                            weakest=a,overlap=len(proof["overlap"]),unresolved=len(proof["uncertain"]),
                            complete=len(usable)==len(rows))
            worst = min(usable,key=lambda v:information[v]["clearance"]) if usable else None
            line = dict(N=len(rows),usable=len(usable),score=count(rows),threshold=count(rows,"threshold"),
                        worst=worst,minimum=information[worst]["clearance"] if worst else None,
                        current=separation(False),history=separation(True),
                        failed=[v for v in subset if information[v].get("score",[0])[0]!=1],
                        missing=[v for v in subset if information[v].get("missing")],
                        blocked=[v for v in subset if information[v].get("blocked")])
            results[f"{w}_{i}"] = line
            if w==2 and i==1 and line["score"][0]!=1.:
                flags.append("primary unresolved or failed")
            if w==8 and (line["missing"] or line["blocked"]):
                flags.append(f"incomplete {i}")

    symmetry = []
    for i in (1,2,3):
        maxima = dict(record=0.,work=0.,angle=0.)
        mismatch = []
        for m,a,s in itertools.product(rotor.METHODS,"ab",paths(i)):
            b,path = service.other(a,s)
            t = service.get(table,"8",a,s,m)
            z = service.get(table,"-8",b,path,m)
            if t is None or z is None:
                if t is not z:
                    mismatch.append([m,a,s])
                continue
            maxima["record"] = max(maxima["record"],float(abs(old.signals(t)-old.signals(z)).max()))
            maxima["work"] = max(maxima["work"],abs(t["stage"]["work"]-z["stage"]["work"]))
            maxima["angle"] = max(maxima["angle"],abs(t["stage"]["relative"]["max_lift"]-
                                                      z["stage"]["relative"]["max_lift"]))
        if mismatch or max(maxima.values())>1.e-8:
            flags.append(f"endpoint {i}")
        symmetry.append(dict(**maxima,availability=mismatch))
    return dict(flags=flags,details=information,grids=results,symmetry=symmetry)


def reduce_trials():
    packets,ids = parents("observability-anchor-run")
    inputs = sources()
    table,lost = {},{}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        table[key] = row
    assert sorted(list(table)+list(lost))==sorted(grid())
    result = evaluate(table) if not lost else dict(flags=list(lost))
    tests = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("anchor","transfer","service","restore","pilot","hold")]))
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    diagnostics = {k:dict(missing=v["missing"],events=v["events"],
                   blocked={s:[row["stage"]["blocked"],row["wave"]["blocked"]]
                            for s,row in v["rows"].items() if row["stage"]["blocked"] or row["wave"]["blocked"]})
                   for k,v in table.items() if k.endswith("_fine") or v["invalid"]}
    evidence("summary",dict(**result,inputs=ids,sources=inputs,diagnostics=diagnostics,lost=lost,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures],
                             dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
