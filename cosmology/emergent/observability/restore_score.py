"""Score with the predeclared oscillator threshold. Hidden angles are diagnostic only."""
import itertools
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor, rotor_score as rs, restore as r

THRESHOLD = (-.1297798918185109-.11484913115140041)/2


def decision(value,sign,mode,error):
    plus = (sign=="p")!=(mode=="opposite")
    distance = (THRESHOLD-value)*(1 if plus else -1)
    return [int(distance>error),int(distance>=-error)]


def signals(row):
    return np.array(row["wave"]["samples"])[:,:2]


def score(table):
    flags,unavailable,clocks,metrics = [],{},{},{}
    for key,obj in table.items():
        if "lost" in obj or obj.get("missing"):
            unavailable[key] = obj.get("lost",obj.get("missing"))
            continue
        if obj["tap"]:
            clocks[key] = True
        if obj["invalid"] and key.endswith("_fine"):
            flags.append(key+" balance")
    if unavailable:
        return dict(flags=flags+list(unavailable),lost=unavailable,invalid_clocks=clocks)
    def get(mode,old,s,m):
        return table[f"{mode}_{old}_{s[0]}_{m}"]["rows"][s]
    complement = str.maketrans("pn","np")
    symmetries,accuracy = {},{}
    for mode in r.MODES:
        metrics[mode] = []
        for i in range(1,4):
            scores,readings,mechanics,blocked = [],{"p":[],"n":[]},[],[]
            for old in ("a","b"):
                for chars in itertools.product("pn",repeat=i):
                    s = "".join(chars)
                    fine = get(mode,old,s,"fine")
                    name = f"{mode}_{old}_{s}"
                    arr = np.array([signals(get(mode,old,s,m)) for m in rotor.METHODS])
                    err = 4*float(abs(arr[1:]-arr[0]).max())+1.e-10
                    bad = bool(table[f"{mode}_{old}_{s[0]}_fine"]["calibration"]["blocked"])
                    for t in range(1,len(s)+1):
                        z = get(mode,old,s[:t],"fine")
                        bad |= bool(z["stage"]["blocked"] or z["wave"]["blocked"])
                    if bad:
                        blocked.append(name)
                    score = decision(arr[0,44,1],s[-1],mode,rs.EPS+err)
                    scores.append([0,1] if bad else score)
                    readings[s[-1]].append((arr[0],err))
                    a,b = fine["stage"],fine["wave"]
                    mechanics.append([a["relative"]["fraction"],a["source"]["fraction"],a["gross"],
                                      a["recovered"],a["work"],a["post"]["controller"],b["flux"]["H"],
                                      a["relative"]["max_lift"],a["source"]["max_lift"]])
                    accuracy[name] = dict(sample=float(arr[0,44,1]),allowance=err,score=score,blocked=bad)
                    if mode in ("free","moving"):
                        alt = "opposite" if mode=="moving" else "free"
                        pair = [get(alt,"b" if old=="a" else "a",s.translate(complement),m)
                                for m in rotor.METHODS]
                        sym = float(abs(arr-np.array([signals(z) for z in pair])).max())
                        work = max(abs(z["stage"]["work"]-get(mode,old,s,m)["stage"]["work"])
                                   for m,z in zip(rotor.METHODS,pair))
                        angle = max(abs(z["stage"]["relative"]["max_lift"]-
                                        get(mode,old,s,m)["stage"]["relative"]["max_lift"])
                                    for m,z in zip(rotor.METHODS,pair))
                        symmetries[name] = dict(signal=sym,work=work,relative=angle)
                        if max(sym,work,angle)>1.e-8:
                            flags.append(name+" symmetry")
            labels = ("held","source_held","gross","recovered","work","controller","wave_replacement",
                      "max_relative","max_source")
            mean = dict(zip(labels,np.mean(mechanics,axis=0).tolist()))
            bounds = np.mean(scores,axis=0).tolist()
            comp = rs.compare(readings["p"],readings["n"])
            if i==1 and mode!="free" and (bounds[0]<1 or comp["first"] is None):
                flags.append(mode+" first")
            if mode=="free" and i==1 and bounds[1]>=1:
                flags.append("untreated comparison unresolved")
            entry = dict(performance=bounds,paths=len(scores),blocked=blocked,diagnostic_mean=mean,
                         first=comp["first"],weakest=comp["weakest"],overlap=len(comp["overlap"]),
                         uncertain=len(comp["uncertain"]))
            if mode=="moving":
                entry["hidden_tenth_fixed_rule"] = [.9*bounds[0]+.1*(1-bounds[1]),
                                                      .9*bounds[1]+.1*(1-bounds[0])]
            metrics[mode].append(entry)
    return dict(flags=flags,invalid_clocks=clocks,metrics=metrics,accuracy=accuracy,symmetry=symmetries,
                symmetry_peaks={k:max(z[k] for z in symmetries.values()) for k in ("signal","work","relative")})


def reduce_trials():
    packets,ids = parents("observability-restore-run")
    inputs,table = r.sources(),{}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" not in row:
            if key!=row["part"] or row.pop("sources")!=inputs:
                raise ValueError(key)
        table[key] = row
    assert sorted(table)==sorted(r.grid())
    result = score(table)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("restore","pilot","hold","exchange","weak","rotor","local")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    # Keep every signed fine history and receipt. Other traces stay with their raw jobs.
    keep = {k:v for k,v in table.items() if k.endswith("_fine") or v.get("invalid") or "lost" in v}
    evidence("summary",dict(**result,inputs=ids,sources=inputs,records=keep,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")
