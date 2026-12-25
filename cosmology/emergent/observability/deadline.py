"""Frozen increase in the longitudinal mass, with a record of the limiting site."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import restore as r, rotor, pilot, aperture, service

TASKS = ["64_a_p_fine","64_a_n_fine","16_a_p_fine","16_a_n_fine","4_a_p_fine","64_b_p_fine","64_b_n_fine","16_b_p_fine","16_b_n_fine","4_b_p_fine","64_a_p_time","64_a_n_time","16_a_p_time","16_a_n_time","4_a_p_time","64_b_p_time","64_b_n_time","16_b_p_time","16_b_n_time","4_b_p_time","64_a_p_fd","64_a_n_fd","16_a_p_fd","16_a_n_fd","4_a_p_fd","64_b_p_fd","64_b_n_fd","16_b_p_fd","16_b_n_fd","4_b_p_fd","64_a_p_space","64_a_n_space","16_a_p_space","16_a_n_space","4_a_p_space","64_b_p_space","64_b_n_space","16_b_p_space","16_b_n_space","4_b_p_space"]
FILES = ("restore_starts.json","restore_results.json","service.py","test_service.py","deadline.py",
         "deadline-forecast.md","public_deadline_push.json")


def sources():
    return {**r.sources(),**{k:sha(rotor.AREA/k) for k in FILES}}


def clock(state,i,x):
    phi,ell,psi,m,y,J = state
    wait = (i*r.PERIOD-y)*np.sqrt(r.E0/J)
    v = ell-m
    start = phi-psi+wait*v
    z = pilot.cross(start,v,J,r.E0,32)
    nominal = 0. if i==0 else r.PERIOD-6-r.READ
    margin = pilot.DEADLINE-z["time"]-(wait-nominal)
    j = int(margin.argmin())
    return dict(site=float(x[j]),min_slack=float(margin[j]),late_sites=int((margin<0).sum()),
                previous_delay=float(wait[j]-nominal),crossing_delay=float(z["time"][j]-42.25),
                gross=float(r.MU*z["in"].sum()*48/x.size),
                recovered=float(r.MU*z["out"].sum()*48/x.size),
                entering_energy=float(r.MU*J[j]),entry_v=float(v[j]),entry_angle=float(start[j]),
                exit_energy=float(r.MU*z["J"][j]))


def trial(part,registration_error=0.,pilot_angle=0.):
    energy,a,first,method = part.split("_")
    start = json.loads((rotor.AREA/"restore_starts.json").read_bytes())[method]
    cal = start["state"]
    assert cal["part"]==method and cal["sources"]==r.sources()
    # Each worker process handles a single energy, with no change to wave parameters.
    r.E0 = float(energy)
    model,x,sub = r.solver(method)
    base = r.attach(*map(np.array,cal["state"]),a,"moving")
    if registration_error:
        base = (base[0]+registration_error,*base[1:])
    if pilot_angle:
        base = (*base[:2],base[2]+pilot_angle,*base[3:])
    outgoing = r.installed(cal["row"]["last"],r.ledger(base,model))
    history,lost,events = {},{},{}
    def follow(state,path,outgoing):
        events[path or "start"] = clock(state,len(path),x)
        try:
            prepared,stage = r.station(state,model,"moving",len(path))
        except ArithmeticError as err:
            lost[path+"*"] = str(err)
            return
        if energy=="4" and len(path)==2:
            return
        for sign in ("p" if energy=="4" else first if not path else "pn"):
            label = path+sign
            try:
                row,reference = rotor.shot(model,x,4 if sign=="p" else 12,prepared[:2],0.,sub)
                new = r.after(prepared,reference)
                removed = r.close_shot(prepared,new,row,model,outgoing)
                history[label] = dict(stage=stage,wave=row)
                if len(label)<3:
                    follow(new,label,removed)
            except (ArithmeticError,ValueError) as err:
                lost[label] = str(err)
    follow(base,"",outgoing)
    return dict(part=part,sources=sources(),calibration=cal["row"],events=events,rows=history,missing=lost,
                invalid=bool(lost or any(z["stage"]["blocked"] or z["wave"]["blocked"]
                                         for z in history.values())),
                tap=any(z["wave"]["dark"] for z in history.values()))


def reduce_trials():
    packets,ids = parents("observability-deadline-run")
    inputs = sources()
    table,flags,failed,diagnosis,panels = {},[],{},{},{}
    original = json.loads((rotor.AREA/"restore_results.json").read_bytes())["records"]
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" in row:
            failed[key] = row["lost"]
            flags.append(key)
            continue
        assert key==row["part"] and row.pop("sources")==inputs
        if key.startswith("4_"):
            ref = original["moving_"+key[2:]]
            d = max(float(abs(service.old.signals(ref["rows"][s])-service.old.signals(row["rows"][s])).max())
                    for s in ("p","pp"))
            diagnosis[key] = dict(events=row["events"],replay=d,missing=row["missing"])
            if d>1.e-10 or row["missing"]!=ref["missing"]:
                flags.append("replay "+key)
        if key.startswith("64_") and (row["missing"] or min(z["min_slack"] for z in row["events"].values())<0):
            flags.append("deadline "+key)
        table[key] = row
    assert sorted(list(table)+list(failed))==sorted(TASKS)
    if not failed:
        for energy in ("16","64"):
            data = service.panel(table,energy)
            panels[energy] = data
            flags += data["flags"]
            for i,b in enumerate(data["uses"]):
                events = [z for key,obj in table.items() if key.startswith(energy+"_")
                          for s,z in obj["events"].items() if (0 if s=="start" else len(s))==i]
                b["worst_time"] = min(events,key=lambda z:z["min_slack"]) if events else None
    tests = service.trials()
    if not tests.wasSuccessful():
        flags.append("tests")
    keep = {k:v for k,v in table.items() if k.endswith("_fine") or v["invalid"]}
    evidence("summary",dict(flags=flags,records=keep,failed=failed,panels=panels,diagnosis=diagnosis,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures],
                             inputs=ids,sources=inputs,dark=[k for k,z in table.items() if z["tap"]]))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    if len(sys.argv)>1:
        aperture.run_trial(trial)
    else:
        reduce_trials()
