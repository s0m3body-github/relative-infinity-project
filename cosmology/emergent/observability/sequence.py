"""A common unobserved rotation during a sequence of three measurements."""
import sys
import itertools
from collections import Counter
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import rotor, deadline, aperture, transfer, restore_score as old

FILES = ("sequence.py","test_sequence.py","sequence-forecast.md","public_sequence_push.json")


def sources():
    return {**transfer.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def grid():
    for a,d,f,s,m in itertools.product("ab","id","01","pn",rotor.METHODS):
        yield "_".join((a,d,f,s,m))


def flip(s):
    return s.translate(str.maketrans("pn","np"))


def products(s):
    return "".join("p" if x==y else "n" for x,y in zip(s,s[1:]))


def restore(first,relations):
    path = first
    for z in relations:
        path += path[-1] if z=="p" else flip(path[-1])
    return path


def gap(a,b):
    # Boxes touch at equality. Retain the signed coordinate and limiting pair.
    diff = a[0]-b[0]
    margin = abs(diff)-(np.asarray(a[1])+b[1])[:,None,None]
    i,j,k = np.unravel_index(margin.argmax(),margin.shape)
    return dict(margin=float(margin[i,j,k]),shot=int(i)+1,t=2+int(j)/8,channel=int(k),
                signed=float(diff[i,j,k]))


def separate(signals):
    worst,unresolved,total = None,[],0
    for x,y in itertools.combinations(signals,2):
        if products(x.split("_")[-1])==products(y.split("_")[-1]):
            continue
        total += 1
        g = gap(signals[x],signals[y])
        if worst is None or g["margin"]<worst["margin"]:
            worst = dict(pair=[x,y],**g)
        if g["margin"]<=0:
            unresolved.append([x,y])
    return dict(pairs=total,worst=worst,unresolved=unresolved)


def trial(part):
    a,d,f,s,m = part.split("_")
    angle = int(f)*np.pi
    data = deadline.trial(f"24_{a}_{s}_{m}",angle+(1 if d=="i" else -1)*np.pi/192,angle)
    data.update(sources=sources(),part=part)
    return data


def decode_path(training,trace,radii):
    # No true sign, angle, or wave index other than the use number enters.
    calls = [transfer.decode(training[i+1],values) for i,values in enumerate(trace)]
    path = "".join(z["choice"] for z in calls)
    clear = [abs(z["distance"]["p"]-z["distance"]["n"])-2*r
             for z,r in zip(calls,radii)]
    return dict(apparent=path,products=products(path),clearance=clear,minimum=min(clear))


def summarize(cases,training):
    answers,signals,blocked,missed = {},{},[],[]
    for key,rows in cases.items():
        path = key.split("_")[-1]
        if not all(rows):
            missed.append(key)
            continue
        if any(z["stage"]["blocked"] or z["wave"]["blocked"] for z in rows[0]):
            blocked.append(key)
            continue
        full = np.array([[old.signals(z) for z in run] for run in rows])
        radii = (1.e-6+1.e-10+4*abs(full[1:]-full[0]).max(axis=(0,2,3))).tolist()
        values = full[0,:,16:]
        readings = decode_path(training,values,radii)
        regenerated = restore(path[0],readings["products"])
        answers[key] = dict(**readings,radii=radii,correct=readings["products"]==products(path),
                            reconstructed=regenerated,with_label=regenerated==path,
                            absolute=readings["apparent"]==path)
        signals[key] = values,radii
    ok = [k for k,z in answers.items() if z["minimum"]>0 and z["correct"]]
    return dict(cases=len(cases),usable=len(answers),blocked=blocked,missed=missed,
                robust=len(ok),groups=dict(Counter(products(k.split("_")[-1]) for k in ok)),
                with_label=sum(answers[k]["with_label"] for k in ok),
                absolute=sum(z["absolute"] for z in answers.values()),
                weakest=min(answers,key=lambda k:answers[k]["minimum"],default=None),
                comparison=separate(signals),details=answers)


def history(obj,path):
    if obj["calibration"]["blocked"]:
        return []
    return [obj["rows"][path[:i]] for i in range(1,len(path)+1)] if path in obj["rows"] else []


def score(table):
    training = transfer.bank()
    flags,uses,paired = [],{},{}
    for size in (1,2,3):
        paths = ["".join(z) for z in itertools.product("pn",repeat=size)]
        cases = {}
        for a,d,f,s in itertools.product("ab","id","01",paths):
            key = f"{a}_{d}_{f}_{s}"
            cases[key] = [history(table[f"{a}_{d}_{f}_{s[0]}_{m}"],s) for m in rotor.METHODS]
        for a,d,s in itertools.product("ab","id",paths):
            left,right = [cases[f"{a}_{d}_{f}_{p}"] for f,p in (("0",s),("1",flip(s)))]
            metrics = {"trace":0.,"angle":0.,"work":0.,"time":0.}
            for first,second in zip(left,right):
                if not first or not second:
                    flags.append(f"missing {a} {d} {s}")
                    continue
                x,y = first[-1],second[-1]
                metrics["trace"] = max(metrics["trace"],float(abs(old.signals(x)-old.signals(y)).max()))
                for field,label in (("work","work"),("clearance","time")):
                    metrics[label] = max(metrics[label],abs(x["stage"][field]-y["stage"][field]))
                metrics["angle"] = max(metrics["angle"],abs(x["stage"]["relative"]["max_lift"]-
                                                           y["stage"]["relative"]["max_lift"]))
            paired[f"{a}_{d}_{s}"] = metrics
            if max(metrics.values())>1.e-8:
                flags.append(f"symmetry {a} {d} {s}")
        report = summarize(cases,training)
        report["anchored"] = sum(z["minimum"]>0 and z["absolute"]
                                 for k,z in report["details"].items() if k.split("_")[2]=="0")
        report["individual"] = [sum(k.split("_")[-1][i]==z["apparent"][i]
                                    for k,z in report["details"].items()) for i in range(size)]
        uses[size] = report
        if report["robust"]!=len(cases) or report["comparison"]["unresolved"]:
            flags.append("incomplete or conflicting "+str(size))
        if report["anchored"]!=len(cases)//2:
            flags.append("anchored "+str(size))
    return dict(flags=flags,uses=uses,symmetry_max={k:max(z[k] for z in paired.values())
                                                  for k in ("trace","angle","work","time")})


def reduce_trials():
    packets,ids = parents("observability-sequence-run")
    inputs,table,lost = sources(),{},{}
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and inputs==row.pop("sources")
        table[key] = row
    assert sorted(list(table)+list(lost))==sorted(grid())
    result = score(table) if not lost else dict(flags=list(lost))
    tests = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("sequence","transfer","service","restore","anchor")]))
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    keep = {k:v for k,v in table.items() if k.endswith("_fine") or v["invalid"]}
    evidence("summary",dict(**result,sources=inputs,records=keep,inputs=ids,lost=lost,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures],
                             dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
