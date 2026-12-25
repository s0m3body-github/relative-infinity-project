"""Common denominator across retries, including blocked and censored attempts."""
from collections import defaultdict
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import hold as h


def inverse(k):
    s = np.linspace(-1.,1.,1025)
    a = np.ones_like(s)
    x = h.w*np.concatenate((s,s,a,-a))
    y = h.w*np.concatenate((a,-a,s,s))
    v = (y-x)/h.T
    def back(x,v):
        return h.timed(x,v,"rk",32,True,k)[:2]
    q,u = back(x,v)
    x2,v2,_,_ = h.timed(q,u,"rk",32,schedule=k)
    def derivative(dx,dv):
        e = 1.e-6
        return [(p-m)/(2*e) for p,m in zip(back(x+dx*e,v+dv*e),back(x-dx*e,v-dv*e))]
    A,C = derivative(1.,0.)
    B,F = derivative(0.,1.)
    # Independent four-variable kick ledger with simultaneous opposite torques.
    phi,psi,ell,m = q.copy(),q*0,u.copy(),-u
    defect = 0.
    for i,c in enumerate(h.HEIGHTS[k]):
        if i:
            phi,psi = phi+21*ell,psi+21*m
        for _ in range(128):
            phi,psi = phi+ell/4096,psi+m/4096
            impulse = c*np.sin(psi-phi)/1024
            ell,m = ell+impulse,m-impulse
            phi,psi = phi+ell/4096,psi+m/4096
            defect = max(defect,float(abs(ell+m).max()))
    return dict(boundary_points=len(x),max_angle=float(abs(q).max()),max_speed=float(abs(u).max()),
                angular_defect=defect,full_angle_defect=float(abs(phi-psi-x).max()),
                full_speed_defect=float(abs((ell-m)/2-v).max()),area_error=float(abs(A*F-B*C-1).max()),
                return_error=float(max(abs(x2-x).max(),abs(v2-v).max())))


def aggregate(parts):
    size = sum(p["size"] for p in parts)
    cases = {}
    for case in parts[0]["rows"]:
        rec = [p["rows"][case] for p in parts]
        cases[case] = []
        for i in range(max(map(len,rec))):
            active = [r[i] for r in rec if i<len(r)]
            out = {}
            for field in active[0]:
                op = min if field.startswith("min_") else max if field.startswith(("max_","peak")) else sum
                out[field] = op(r[field] for r in active)
            assert out["tried"]==sum(out[f] for f in (
                "first","second","censor_first","censor_second","active","short"))
            out["fraction"] = out["held"]/size
            out["net_per_initial"] = (out["sum_supplied"]-out["sum_recovered"])/size
            out["gross_per_initial"] = out["sum_supplied"]/size
            if out["active"]:
                out["mean_duration_completed"] = out["sum_cross_time"]/out["active"]
            if out["held"]:
                out["mean_success_v2"] = out["sum_squares"]/out["held"]
            cases[case].append(out)
    return dict(immediate=sum(p["immediate"] for p in parts)/size,size=size,rows=cases)


def assess(records):
    flags,proof,random,first = [],{},{},{}
    targets = h.targets()
    for k in h.HEIGHTS:
        def entry(n,m="rk",s=24):
            return records[f"{k}_{n}_{m}_{s}"]
        def fractions(r):
            return {"immediate":r["immediate"],"coast":r["rows"]["free"][0]["fraction"],
                    "optimum":r["rows"]["timed"][0]["fraction"]}
        proof[k] = z = inverse(k)
        if (z["max_angle"]>=h.D or z["max_speed"]>=h.V or z["area_error"]>1e-7
                or z["return_error"]>1.e-8 or z["angular_defect"]>1.e-7):
            flags.append(k+" inverse")
        r = entry(0)
        random[k] = {}
        for case,value in fractions(r).items():
            p = targets[case]
            se = np.sqrt(p*(1-p)/r["size"])
            random[k][case] = dict(fraction=value,se=float(se),sigma=float((value-p)/se))
            if abs(value-p)>5*se:
                flags.append(k+" sample "+case)
        best = entry(1024)
        ref = fractions(best)
        first[k] = ref
        for method,levels in h.METHODS.items():
            n = levels[-1]
            a,b = entry(1024,method,n),entry(512,method,n)
            for case,p in fractions(a).items():
                if max(abs(p-targets[case]),abs(p-fractions(b)[case]),abs(p-ref[case]))>=.002:
                    flags.append(k+" "+method+" "+case)
            if a["rows"]["timed"][0]["net_per_initial"]<=targets["cylinder_floor"]:
                flags.append(k+" "+method+" floor")
            for case,t in a["rows"].items():
                if t[0]["max_error"]>=1.e-7:
                    flags.append(k+" "+method+" "+case+" energy")
        if abs(best["rows"]["high"][0]["fraction"]-ref["optimum"])>.01:
            flags.append(k+" heavy")
        if best["rows"]["low"][0]["first"]==0:
            flags.append(k+" barrier")
    return dict(targets=targets,inverse=proof,random=random,first=first,flags=flags)


def reduce_trials():
    packets,ids = parents("observability-hold-run")
    inputs,lost,parts = h.sources(),{},defaultdict(list)
    assert sorted(p["part"] for p,f in packets)==sorted(h.grid())
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        if key!=row["part"] or row["sources"]!=inputs:
            raise ValueError(key)
        parts[key.rsplit("_",1)[0]].append(row)
    data = {k:aggregate(v) for k,v in sorted(parts.items())}
    result = assess(data) if not lost else dict(flags=list(lost))
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_hold")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,inputs=ids,sources=inputs,lost=lost,records=data,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")
