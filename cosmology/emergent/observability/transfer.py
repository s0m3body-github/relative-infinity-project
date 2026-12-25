"""Use only timed training traces. Grading occurs after the decoder returns."""
import json
import itertools
import unittest
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import deadline, rotor, restore_score as old, service, aperture

TASKS = ["a_inc_p_fine","a_inc_n_fine","a_dec_p_fine","a_dec_n_fine","b_inc_p_fine","b_inc_n_fine","b_dec_p_fine","b_dec_n_fine","a_inc_p_time","a_inc_n_time","a_dec_p_time","a_dec_n_time","b_inc_p_time","b_inc_n_time","b_dec_p_time","b_dec_n_time","a_inc_p_fd","a_inc_n_fd","a_dec_p_fd","a_dec_n_fd","b_inc_p_fd","b_inc_n_fd","b_dec_p_fd","b_dec_n_fd","a_inc_p_space","a_inc_n_space","a_dec_p_space","a_dec_n_space","b_inc_p_space","b_inc_n_space","b_dec_p_space","b_dec_n_space"]
FILES = ("transfer.py","test_transfer.py","transfer-forecast.md","public_transfer_push.json")


def sources():
    return {**deadline.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def bank():
    data = json.loads((rotor.AREA/"restore_results.json").read_bytes())["records"]
    ref = {i:{"p":[],"n":[]} for i in range(1,4)}
    for a,s in itertools.product("ab","pn"):
        rows = data[f"timed_{a}_{s}_fine"]["rows"]
        for path,row in sorted(rows.items()):
            assert not row["wave"]["blocked"] and not row["stage"]["blocked"]
            ref[len(path)][path[-1]].append(old.signals(row)[16:])
    return {i:{s:np.array(z) for s,z in v.items()} for i,v in ref.items()}


def decode(templates,trace):
    assert trace.shape==(33,2)
    d = {s:float(abs(trace-z).max(axis=(1,2)).min()) for s,z in templates.items()}
    return dict(distance=d,choice="p" if d["p"]<=d["n"] else "n")


def grade(d,actual,radius):
    margin = (d["distance"]["n"]-d["distance"]["p"])*(1 if actual=="p" else -1)
    return dict(**d,margin=margin,clearance=margin-2*radius,radius=radius,
                score=[int(margin>2*radius),int(margin>=-2*radius)])


def trial(part):
    a,d,s,m = part.split("_")
    shift = np.pi/128 if d=="inc" else -np.pi/128
    z = deadline.trial(f"32_{a}_{s}_{m}",shift)
    z.update(sources=sources(),part=part)
    return z


def assess(table):
    training = bank()
    flags,uses,details = [],[],{}
    for i in range(1,4):
        N = 4*2**i
        scores,threshold,missing,blocked,means,clearance = [],[],[],[],[],{}
        for a,d,bits in itertools.product("ab",("inc","dec"),itertools.product("pn",repeat=i)):
            s = "".join(bits)
            label = f"{a}_{d}_{s}"
            packets = [table[f"{a}_{d}_{s[0]}_{m}"] for m in rotor.METHODS]
            records = [p["rows"].get(s) for p in packets]
            if not any(records):
                missing.append(label)
                continue
            if (not all(records) or packets[0]["calibration"]["blocked"] or
                    any(packets[0]["rows"][s[:j]][kind]["blocked"]
                        for j in range(1,i+1) for kind in ("stage","wave"))):
                scores.append([0,1])
                threshold.append([0,1])
                blocked.append(label)
                continue
            trace = np.array([old.signals(z) for z in records])
            radius = 1.e-6+1.e-10+4*float(abs(trace[1:]-trace[0]).max())
            out = decode(training[i],trace[0,16:])
            g = grade(out,s[-1],radius)
            alt = old.decision(trace[0,44,1],s[-1],"moving",radius)
            a0 = records[0]["stage"]
            means.append([a0["gross"],a0["work"],a0["relative"]["fraction"],a0["clearance"],
                          a0["post"]["controller"],a0["source"]["fraction"]])
            scores.append(g["score"])
            threshold.append(alt)
            clearance[label] = g["clearance"]
            details[label] = dict(**g,threshold=alt)
        hit,alt = service.fraction(scores,N),service.fraction(threshold,N)
        weak = min(clearance,key=clearance.get) if clearance else None
        stats = {k:[float(min(v)),float(np.mean(v)),float(max(v))]
                 for k,v in zip(("gross","work","held","slack","controller","source"),zip(*means))}
        uses.append(dict(N=N,robust=hit,threshold=alt,weakest=weak,missing=missing,blocked=blocked,
                         weakest_margin=clearance.get(weak),usable_stats=stats))
        if i<=2 and hit[0]!=1.:
            flags.append("transfer "+str(i))
        if i==2 and hit[0]<=alt[1]:
            flags.append("no improvement")
        if missing or blocked:
            flags.append("incomplete "+str(i))
    return dict(uses=uses,flags=flags,details=details)


def reduce_trials():
    packets,ids = parents("observability-transfer-run")
    inputs = sources()
    table,lost = {},{}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        table[key] = row
    assert sorted(list(table)+list(lost))==sorted(TASKS)
    result = assess(table) if not lost else dict(flags=list(lost))
    tests = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("service","transfer","restore","pilot","hold")]))
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    keep = {k:v for k,v in table.items() if k.endswith("_fine") or v["invalid"]}
    evidence("summary",dict(**result,inputs=ids,sources=inputs,records=keep,lost=lost,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures],
                             dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
