"""Third-shot adverse histories. All original exclusions remain in force."""
import sys
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import aperture, anchor, rotor, restore as r, rotor_balance as rb, reference_spectrum as rs

LEVELS = (128,192,256)


def sources():
    return {**anchor.sources(),**{k:sha(rotor.AREA/k) for k in (
        "anchor_results.json","mesh.py","test_mesh.py","reference_spectrum.py",
        "rotor_balance.py","sequence-forecast.md","public_sequence_push.json")}}


def exclusions():
    old = json.loads((rotor.AREA/"anchor_results.json").read_bytes())
    assert old["sources"]==anchor.sources()
    return set(old["grids"]["8_3"]["blocked"])


def keys():
    return {s[:-2]+a+b for s in exclusions() for a in "pn" for b in "pn"}


def worst(signed):
    if not signed:
        return None
    k = max(signed,key=lambda x:abs(signed[x]))
    return [k,signed[k]]


def trial(part):
    head = part.split("_")
    n = int(head[0])
    x = np.arange(-24*n,24*n)/n
    model = rotor.Model(n,len(x),1.,1/3,False)
    r.E0 = 32.
    if len(head)==1:
        if n==128:
            cal = json.loads((rotor.AREA/"restore_starts.json").read_bytes())["fine"]["state"]
            assert cal["sources"]==r.sources()
            return dict(part=part,sources=sources(),row=cal["row"],state=cal["state"],
                        invalid=bool(cal["row"]["blocked"]),tap=cal["row"]["dark"])
        row,state = rotor.shot(model,x,4,(x*0,x*0),0.,2)
        return dict(part=part,sources=sources(),row=row,state=[a.tolist() for a in state],
                    invalid=bool(row["blocked"]),tap=row["dark"])
    packets,ids = parents("observability-mesh-start")
    saved = {p["part"]:f["reading.json"] for p,f in packets}
    cal = saved[str(n)]
    if "lost" in cal or cal["sources"]!=sources():
        raise ValueError("calibration missing")
    _,k,a,prefix = head
    base = r.attach(*map(np.array,cal["state"]),a,"moving")
    state = (*base[:2],base[2]+int(k)*np.pi/16,*base[3:])
    outgoing = r.installed(cal["row"]["last"],r.ledger(state,model))
    history,accounts,spectra = {},{},{}
    for i in range(3):
        if i==2:
            spectra["after_second"] = rs.coast(n,1,*state[:2],0)
        prepared,stage = r.station(state,model,"moving",i)
        if i==2:
            spectra["before_third"] = rs.coast(n,1,*prepared[:2],0)
        for sign in ("pn" if i==2 else prefix[i]):
            label = prefix[:i]+sign
            solver = rb.Audit(n,1.) if i==2 else model
            row,reference = rotor.shot(solver,x,4 if sign=="p" else 12,prepared[:2],0.,2)
            new = r.after(prepared,reference)
            removed = r.close_shot(prepared,new,row,model,outgoing)
            history[label] = dict(stage=stage,wave=row)
            if i==2:
                accounts[label] = solver.report()
                spectra[label] = rs.coast(n,1,*reference,0)
            else:
                state,outgoing = new,removed
    return dict(part=part,inputs=ids,sources=sources(),rows=history,accounts=accounts,
                spectra=spectra,calibration=cal["row"],
                invalid=cal["invalid"] or any(z["stage"]["blocked"] or z["wave"]["blocked"]
                                                for z in history.values()),
                tap=cal["tap"] or any(z["wave"]["dark"] for z in history.values()))


def reduce_trials():
    packets,ids = parents("observability-mesh-run")
    inputs = sources()
    table,lost,levels,flags = {},{},{},[]
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        table[key] = row
    assert set(table)|set(lost)=={str(n)+"_"+s[:-1] for n in LEVELS for s in keys()}
    old = exclusions()
    previous = {}
    for n in LEVELS:
        items,records = {},{}
        for key in sorted(keys()):
            root = str(n)+"_"+key[:-1]
            if root in lost:
                continue
            z = table[root]
            s = key.split("_")[-1]
            run = [z["rows"][s[:j]] for j in (1,2,3)]
            blocked = list(z["calibration"]["blocked"])
            for i,v in enumerate(run,1):
                for name in ("stage","wave"):
                    blocked.extend(str(i)+"_"+name+"_"+err for err in v[name]["blocked"])
            v = run[-1]["wave"]
            q = z["accounts"][s]
            records[key] = np.asarray(v["samples"])[:,:2]
            diff = float(abs(records[key]-previous[key]).max()) if key in previous else None
            before = z["spectra"]["before_third"]
            items[key] = dict(blocked=blocked,original=key in old,change=diff,peak=v["peak"]["P"],
                              full=v["full_error"]["P"],impulse=v["peak"]["matter_impulse"],
                              account=q["at_peak"],unexplained=q["unexplained"],first=q["first"],
                              tail=before["upper_third"],gradient=before["gradient_peak"])
        previous = records
        blocked = [k for k,z in items.items() if z["blocked"]]
        levels[n] = dict(count=len(items),blocked=blocked,old_valid_now_blocked=sorted(set(blocked)-old),
                         worst={k:worst({s:z[k] for s,z in items.items() if z[k] is not None})
                                for k in ("change","full","gradient","tail","unexplained")},
                         peak=worst({s:z["peak"][1] for s,z in items.items()}),
                         impulse=worst({s:z["impulse"][1] for s,z in items.items()}),items=items)
        if n==128 and set(blocked)!=old:
            flags.append("original mismatch")
        if n>128 and blocked:
            flags.append("unresolved at "+str(n))
    if lost:
        flags.append("lost")
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("mesh","anchor","rotor_balance","reference_spectrum")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,levels=levels,lost=lost,records=table,inputs=ids,
                             dark=[k for k,z in table.items() if z["tap"]],sources=inputs,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
