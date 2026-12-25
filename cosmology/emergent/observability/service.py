"""Rescore immutable oscillator records, retaining unsuccessful appointments in every denominator."""
import itertools
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from . import restore as r, restore_score as old, rotor, rotor_score as rs


def fraction(scores,N):
    return (np.sum(np.array(scores).reshape(-1,2),axis=0)/N).tolist()


def with_prior(data):
    q,e = data[-1]
    for item in data[:-1]:
        q,e = rs.prior(item,(q,e))
    return q,e


def other(a,s):
    return ("b" if a=="a" else "a",s.translate(str.maketrans("pn","np")))


def get(table,mode,a,s,m):
    return table[f"{mode}_{a}_{s[0]}_{m}"]["rows"].get(s)


def panel(table,mode):
    traces,details,metrics = {},{},[]
    flags = []
    for i in range(1,4):
        N = 2**(i+1)
        scores,missing,blocked,means,direct,history = [],[],[],[],[[],[]],[[],[]]
        for a in ("a","b"):
            for binary in itertools.product("pn",repeat=i):
                s = "".join(binary)
                key = a+"_"+s
                group = [get(table,mode,a,s,m) for m in rotor.METHODS]
                if not any(group):
                    missing.append(key)
                    continue
                if not all(group) or (i>1 and key[:-1] not in traces):
                    scores.append([0,1])
                    blocked.append(key)
                    continue
                t = np.array([old.signals(row) for row in group])
                err = float(4*abs(t[1:]-t[0]).max()+1.e-10)
                stage,wave = group[0]["stage"],group[0]["wave"]
                invalid = (stage["blocked"] or wave["blocked"] or
                           table[f"{mode}_{a}_{s[0]}_fine"]["calibration"]["blocked"])
                decision = old.decision(t[0,44,1],s[-1],mode,rs.EPS+err)
                details[key] = dict(sample=float(t[0,44,1]),error=err,score=decision,blocked=invalid,
                                    margin=float(abs(t[0,44,1]-old.THRESHOLD)-err-rs.EPS))
                if invalid:
                    scores.append([0,1])
                    blocked.append(key)
                    continue
                scores.append(decision)
                traces[key] = t[0],err
                j = int(s[-1]=="n")
                direct[j].append(traces[key])
                history[j].append(with_prior([traces[key[:z]] for z in range(3,len(key)+1)]))
                means.append([stage["relative"]["fraction"],stage["source"]["fraction"],stage["gross"],
                              stage["recovered"],stage["work"],stage["post"]["controller"],wave["flux"]["H"],
                              stage["clearance"],stage["relative"]["max_lift"],stage["source"]["max_lift"],
                              abs(stage["residual"]["P"]),abs(wave["full_error"]["P"]),
                              max(abs(z) for z in stage["residual"].values()),
                              max(abs(z) for z in wave["full_error"].values())])
        def comparison(pair):
            if not all(pair):
                return None
            t = rs.compare(*pair)
            return dict(first=t["first"],weakest=t["weakest"],overlap=len(t["overlap"]),
                        uncertain=len(t["uncertain"]))
        names = ("held","source_held","gross","recovered","work","controller","wave_replacement",
                 "clearance","relative","source","prep_P","wave_P","prep_balance","wave_balance")
        stats = {k:[float(min(v)),float(np.mean(v)),float(max(v))] for k,v in zip(names,zip(*means))}
        hit = fraction(scores,N)
        if blocked:
            flags.append(mode+" blocked "+str(i))
        if missing:
            flags.append(mode+" missed "+str(i))
        if i==1 and mode!="free" and hit[0]!=1.:
            flags.append(mode+" initial")
        metrics.append(dict(paths=N,missing=missing,blocked=blocked,usable=len(means),correct=hit,
                            usable_stats=stats,current=comparison(direct),history=comparison(history)))
    return dict(uses=metrics,details=details,flags=flags)


def symmetry(table,mode):
    result = []
    for i in (1,2,3):
        work,angle,signal,count = 0.,0.,0.,0
        mismatch = []
        for m,a,s in itertools.product(rotor.METHODS,"ab",itertools.product("pn",repeat=i)):
            s = "".join(s)
            b,rpath = other(a,s)
            t = get(table,mode,a,s,m)
            z = get(table,"free" if mode=="free" else "opposite",b,rpath,m)
            if t is None or z is None:
                if t is not z:
                    mismatch.append([m,a,s])
                continue
            count += 1
            work = max(work,abs(t["stage"]["work"]-z["stage"]["work"]))
            angle = max(angle,abs(t["stage"]["relative"]["max_lift"]-z["stage"]["relative"]["max_lift"]))
            signal = max(signal,float(abs(old.signals(t)-old.signals(z)).max()))
        result.append(dict(compared=count,work=work,relative=angle,record=signal,mismatch=mismatch))
    return result


def failed_symmetry(k,row):
    # The free arm changes the old apparatus orientation with pilot unchanged.
    # Only the moving/opposite pairing also shifts the pilot by a half turn.
    fields = ("work","record","relative") if k=="moving" else ("work","record")
    return bool(row["mismatch"]) or max(row[z] for z in fields)>1.e-8


def trials():
    return unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("service","restore","pilot","hold","rotor")]))


def main():
    packets,ids = parents("observability-restore-run")
    inputs = r.sources()
    table = {}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        assert row["part"]==key and row["sources"]==inputs
        table[key] = row
    assert sorted(table)==sorted(r.grid())
    panels = {m:panel(table,m) for m in r.MODES}
    flags = [z for s in panels.values() for z in s["flags"]]
    sym = {m:symmetry(table,m) for m in ("free","moving")}
    for k,data in sym.items():
        for row in data:
            if failed_symmetry(k,row):
                flags.append(k+" symmetry")
    for a,b in zip(panels["moving"]["uses"],panels["opposite"]["uses"]):
        # Withhold the half-turn. The opposite-pilot control used reversed
        # labels, so invert its successful calls among delivered records.
        delivered = 1.-len(b["missing"])/b["paths"]
        a["hidden_tenth"] = [.9*a["correct"][i]+.1*(delivered-b["correct"][1-i]) for i in (0,1)]
    if panels["free"]["uses"][0]["correct"][1]>=panels["moving"]["uses"][0]["correct"][0]:
        flags.append("initial advantage")
    tests = trials()
    if not tests.wasSuccessful():
        flags.append("tests")
    inputs.update({f:sha(rotor.AREA/f) for f in ("service.py","test_service.py")})
    evidence("summary",dict(flags=flags,panels=panels,symmetries=sym,inputs=ids,sources=inputs,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures],
                             dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
