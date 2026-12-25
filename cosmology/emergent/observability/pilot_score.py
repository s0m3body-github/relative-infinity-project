"""Check the small projected area correction against inverse transport, steps and counts."""
import json
import unittest
from rip_queue.data import sha
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import pilot as p, hold as h


def combine(table):
    N = sum(t["N"] for t in table)
    row = {}
    for key in table[0]:
        op = min if key.startswith("min") else max if key.startswith("max") else sum
        if key not in ("sums","pairs"):
            row[key] = op(t[key] for t in table)
    for k in ("free","held","crossed","incoming","recovered","work"):
        row[k+"_per_initial"] = row[k]/N
    labels = ["y_minus_deadline","P_minus_initial","theta","v","theta2","v2","theta_v","final_theta2",
              "final_v2","held"]
    avg = np.sum([t["sums"] for t in table],axis=0)/N
    cov = np.sum([t["pairs"] for t in table],axis=0)/N-np.outer(avg,avg)
    sd = np.sqrt(np.maximum(cov.diagonal(),0.))
    scale = np.outer(sd,sd)
    cor = np.divide(cov,scale,out=np.zeros_like(cov),where=scale>0)
    return dict(**row,labels=labels,mean=avg.tolist(),covariance=cov.tolist(),std=sd.tolist(),
                correlations=[dict(zip(labels,cor[i].tolist())) if sd[i]>0 else None for i in range(2)])


def assess(table):
    flags,details = [],{}
    for k in p.ENERGY:
        counts = {n:combine([table[f"{k}_count_{n}_{j}"] for j in range(total)])
                  for n,total in p.DIRECT.items()}
        inv = {key:row for key,row in table.items() if key.startswith(k+"_inv_")}
        fine = inv[f"{k}_inv_48_32"]
        s = fine["probability"]
        allowance = 4*max(abs(s-r["probability"]) for r in inv.values())+1.e-10
        signed = s-2/3
        issues = []
        if min(z["min_det"] for z in inv.values())<=0:
            issues.append("fold")
        if any(z["max_angle"]>=h.D or z["max_speed"]>=h.V or z["defect"]>=1.e-8
               or z["latest"]>p.DEADLINE for z in inv.values()):
            issues.append("coverage")
        if fine["full_defect"]>=1.e-7:
            issues.append("symplectic")
        for r in counts.values():
            if abs(r["held_per_initial"]-s)>.002 or r["late"]:
                issues.append("direct")
            if max(r["max_impulse"],r["max_energy"])>=1.e-7:
                issues.append("ledger")
        if k=="timed":
            if abs(signed)>allowance:
                issues.append("timed")
        elif signed<=allowance:
            issues.append("sign")
        details[k] = dict(probability=s,excess=signed,allowance=allowance,counts=counts,
                          inverse=inv,issues=issues)
        flags.extend(k+" "+z for z in issues)
    return dict(details=details,flags=flags)


def reduce_trials(resume=False):
    packets,ids = parents("observability-pilot-recovery-run" if resume else "observability-pilot-run")
    inputs,lost,table = p.sources(),{},{}
    expected = set(p.grid())
    if resume:
        first = p.local.AREA/"pilot_first.json"
        previous = json.loads(first.read_bytes())
        assert all(previous["sources"][k]==v for k,v in h.sources().items())
        table = previous["retained"]
        assert set(table)==expected-set(previous["lost"])
        assert all(k.startswith("timed_count_") for k in previous["lost"])
        expected = set(previous["lost"])
    assert sorted(x["part"] for x,f in packets)==sorted(expected)
    for params,f in packets:
        key,row = params["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        if key!=row["part"] or row["sources"]!=inputs:
            raise ValueError(key)
        table[key] = row["row"]
    result = assess(table) if not lost else dict(flags=list(lost),retained=table)
    if resume:
        inputs["pilot_first.json"] = sha(first)
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("pilot","hold")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,inputs=ids,sources=inputs,lost=lost,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")
