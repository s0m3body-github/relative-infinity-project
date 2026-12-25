"""Retrospective audit of work for rejected appointments and prediction margins."""
import sys
import json
from statistics import mean
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import restore as r, rotor, pilot, aperture

TASKS = ["late_a_moving_fine","late_a_opposite_fine","late_a_moving_space","late_a_opposite_space","audit_a_inc_p","audit_a_inc_n","audit_a_dec_p","audit_a_dec_n","late_b_moving_fine","late_b_opposite_fine","late_b_moving_space","late_b_opposite_space","audit_b_inc_p","audit_b_inc_n","audit_b_dec_p","audit_b_dec_n"]
FILES = ("restore_results.json","restore_starts.json","transfer_results.json","expense.py")


def sources():
    return {**r.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def read(k):
    return json.loads((rotor.AREA/(k+".json")).read_bytes())


def late(a,mode,method):
    model,x,sub = r.solver(method)
    sign = "p" if mode=="moving" else "n"
    old = read("restore_results")["records"][f"{mode}_{a}_{sign}_{method}"]
    start = read("restore_starts")[method]["state"]
    state = r.attach(*map(np.array,start["state"]),a,mode)
    diff = 0.
    for i in range(2):
        frame,_ = r.station(state,model,mode,i)
        saved = old["rows"][sign*(i+1)]["wave"]["samples"]
        row,new = rotor.shot(model,x,4 if sign=="p" else 12,frame[:2],0.,sub)
        diff = max(diff,float(abs(np.array(row["samples"])-np.array(saved)).max()))
        state = r.after(frame,new)
    # Continue with no wave. Compare the total state at the scheduled start,
    # even where exit was too late for 24 full units of uninterrupted free hold.
    phi,l,psi,m,y,J = state
    wait = (2*r.PERIOD-y)*np.sqrt(r.E0/J)
    v = l-m
    u = phi-psi+wait*v
    z = pilot.cross(u,v,J,r.E0,32)
    time = r.PERIOD-6.
    coast = time-wait-z["time"]
    if coast.min()<0:
        raise ArithmeticError("still in gate at appointment")
    q = z["x"]+coast*z["v"]
    centre = (phi+psi+time*(l+m))/2
    P = (l+m+z["v"])/2
    R = (l+m-z["v"])/2
    Y = 2*r.PERIOD+42.25+coast*np.sqrt(z["J"]/r.E0)
    final = (centre+q/2,P,centre-q/2,R,Y,z["J"])
    pre,post = r.ledger(state,model),r.ledger(final,model)
    gross,recovered = [float(.5*z[k].sum()/model.n) for k in ("in","out")]
    defects = {k:post[k]-pre[k] for k in ("H","P","joint")}
    defects["supply"] = gross-recovered+post["controller"]-pre["controller"]
    return dict(blocked=old["missing"],min_coast=float(coast.min()),late=int((coast<24).sum()),
                gross=gross,recovered=recovered,work=gross-recovered,replay=diff,defects=defects,
                controller=post["controller"])


def audit(a,d,sign):
    old = read("restore_results")["records"]
    new = read("transfer_results")
    current = new["records"][f"{a}_{d}_{sign}_fine"]["rows"]
    check = {}
    def trace(rec):
        return [v for sample in rec["wave"]["samples"][16:] for v in sample[:2]]
    for s,obj in current.items():
        record = trace(obj)
        def distance(z):
            return max(abs(u-v) for u,v in zip(trace(z),record))
        candidates = {"p":[],"n":[]}
        for side in "ab":
            for j in "pn":
                refs = old[f"timed_{side}_{j}_fine"]["rows"]
                for key,ref in refs.items():
                    if len(key)==len(s):
                        candidates[key[-1]].append(distance(ref))
        margin = min(candidates["n"])-min(candidates["p"])
        if s[-1]=="n":
            margin = -margin
        u = new["details"][f"{a}_{d}_{s}"]
        budget = {}
        # Telescope the complete mechanical state and all installed-minus-
        # removed fluxes back to the original post-calibration state.
        initial = current[sign]
        for k in ("H","P","joint","charge"):
            added = sum(current[s[:j]]["wave"]["flux"][k] for j in range(1,len(s)+1))
            old_wave = initial["wave"]["incoming"][k]-initial["wave"]["flux"][k]
            total0 = initial["stage"]["pre"][k]+old_wave
            total1 = obj["wave"]["outgoing"][k]+obj["wave"]["gear"][k]
            budget[k] = total1-total0-added
        check[s] = dict(margin=margin,change=margin-u["margin"],clearance=margin-2*u["radius"],
                        cumulative=budget,actuator=obj["wave"]["first"]["actuator"],
                        incoming=obj["wave"]["incoming"]["H"])
    return check


def trial(part):
    kind,a,b,c = part.split("_")
    return dict(part=part,sources=sources(),row=(late if kind=="late" else audit)(a,b,c))


def reduce_trials():
    packets,ids = parents("observability-expense-run")
    inputs = sources()
    flags,rows = [],{}
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" in row:
            rows[key] = row
            flags.append(key)
            continue
        assert key==row["part"] and row["sources"]==inputs
        rows[key] = obj = row["row"]
        if key.startswith("late"):
            if (obj["min_coast"]>=24 or not obj["blocked"] or obj["replay"]>1e-8 or
                    max(map(abs,obj["defects"].values()))>=1e-6):
                flags.append(key)
        elif any(abs(z["change"])>1.e-12 or z["clearance"]<=0 or
                 max(map(abs,z["cumulative"].values()))>=1.e-6 for z in obj.values()):
            flags.append(key)
    assert sorted(rows)==sorted(TASKS)
    result = {}
    if not flags:
        saved = read("restore_results")["records"]
        for mode in ("moving","opposite","timed","free"):
            for i in (1,2,3):
                events = []
                for a in "ab":
                    for s in "pn":
                        data = saved[f"{mode}_{a}_{s}_fine"]
                        events.extend(v["stage"] for label,v in data["rows"].items() if len(label)==i)
                    if i==3 and mode in ("moving","opposite"):
                        events.extend([rows[f"late_{a}_{mode}_fine"]]*2)
                assert len(events)==2**(i+1)
                result[f"{mode}_{i}"] = {k:mean(t[k] for t in events) for k in ("gross","recovered","work")}
        samples = [v for k,obj in rows.items() if k.startswith("audit") for v in obj.values()]
        result.update(margins=len(samples),largest_difference=max(abs(z["change"]) for z in samples),
                      worst_balance={k:max(abs(z["cumulative"][k]) for z in samples)
                                     for k in ("H","P","charge","joint")})
    evidence("summary",dict(flags=flags,records=rows,results=result,sources=inputs,inputs=ids))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
