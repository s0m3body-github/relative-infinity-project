"""Finite conditional arrival-time costs from archived intervention records."""
import json
from itertools import product
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import energy as e

AREA=e.AREA
FIELDS={"matter":(),"momentum":("P",),"mean":("bt",),"both":("P","bt")}
WIDTH=1.e-6


def read():
    old=json.loads((AREA/"energy_results.json").read_bytes())
    rows={n:{k:old["rows"][f"saved_{k}_{n}"]["branches"][k] for k in e.ALL} for n in (8,16,32)}
    for n in rows:
        assert old["arrival"][str(n)]["valid"]
    for n in (48,64):
        v=json.loads((AREA/f"arrival_{n}.json").read_bytes())
        assert v["parameters"]["part"]==f"new_all_{n}"
        for name,value in v["sources"].items():
            if name=="recipe":
                path=AREA.parents[2]/"rip_queue/recipes/observability-resolution-run.json"
            else:
                path=AREA.parent/name
            assert sha(path)==value,name
        assert v["row"]["source"]["drift"]<=.01
        rows[n]=v["row"]["branches"]
    return rows


def labels(values,tol):
    count=0
    right=-float("inf")
    for x in sorted(values):
        if x>right:
            count+=1
            right=x+2*tol
    return count


def groups(rows,fields):
    result=set()
    axes=[[v["start"][k]-WIDTH for v in rows.values()] for k in fields]
    for corner in product(*axes):
        keep=tuple(name for name,v in rows.items()
            if all(v["start"][k]-WIDTH<=x<=v["start"][k]+WIDTH for k,x in zip(fields,corner)))
        if keep:
            result.add(keep)
    return sorted(g for g in result if not any(set(g)<set(h) for h in result))


def summary(rows,tags,fields,cadence):
    candidates=groups({k:rows[k] for k in tags},fields)
    readings=[{k:rows[k][cadence][0] for k in g} for g in candidates]
    worst=max((e.span(u) for u in readings),key=lambda d:d["radius"])
    counts={}
    for tol in (.1,1.,5.,10.,20.,30.,31.):
        required=max(labels(u.values(),tol) for u in readings)
        counts[str(tol)]=dict(labels=required,bits=(required-1).bit_length())
    return dict(**worst,groups=candidates,cost=counts)


def compare():
    panels,flags={},[]
    for n,rows in read().items():
        bad=[k for k,v in rows.items() if v["stop"]!="return" or not v["arrival"]
             or not v["old_cadence"] or v["loss"]>1e-7 or v["drift"]>.01 or abs(v["E"])>1e-10
             or (k in e.EQUAL and abs(v["P"])>1e-10) or (k!="B" and not v["same"])]
        if bad:
            flags.append([n,bad])
            continue
        panels[n]={case:{cadence:{name:summary(rows,tags,fields,cadence)
            for name,fields in FIELDS.items()} for cadence in ("arrival","old_cadence")}
            for case,tags in (("original",e.TAGS),("equal_EP",e.EQUAL))}
    sensitivity={}
    if not flags:
        for case in ("original","equal_EP"):
            radius={n:g[case]["arrival"]["matter"]["radius"] for n,g in panels.items()}
            changes=[]
            for n,m in ((32,48),(48,64)):
                delta=radius[m]-radius[n]
                changes.append(dict(n=n,m=m,change=delta,order_two=radius[m]+delta/((m/n)**2-1)))
            sensitivity[case]=dict(radii=radius,mesh=changes)
    return flags,panels,sensitivity


if __name__=="__main__":
    sources={k:sha(AREA/k) for k in ("arrival.py","arrival.md","test_arrival.py",
        "arrival_48.json","arrival_64.json","energy_results.json","energy.py")}
    flags,panels,sensitivity=compare()
    tests=unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_arrival"))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,tests=tests.testsRun,flags=flags,panels=panels,
        failures=[str(v[0]) for v in tests.failures+tests.errors],sensitivity=sensitivity))
    verdict("gap" if flags else "diagnostic")
