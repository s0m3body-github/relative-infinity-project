"""Audit the archived comparisons and resolve the shared clock response at small load."""
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import binding as b, carrier as c

HERE = b.u.HERE
READINGS = ("weight","independent","colocated")


def first_field(source,n):
    k = 2*np.pi*np.fft.fftfreq(len(source),d=1/n)
    f = -np.fft.fft(source)/(1+(c.SPEED*k/c.OMEGA)**2)
    return np.fft.ifft(f).real,np.fft.ifft(1j*k*f).real


def bare(x,a):
    u,v = c.profile(x,a,1.,1.)
    return 2*(u.conj()*v).real


def weak(length,n,step,common=False):
    """Terms linear in load at eta=0. Only frozen profiles are used."""
    x = np.arange(-length*n//2,length*n//2)/n
    angles = np.array(b.d.SHAPES["both"])
    fixed = bare(x,angles[0])/np.sin(angles[0])

    def coefficient(q):
        src = sum(fixed*np.sin(a) if common else bare(x,a) for a in q/4)
        h,p = first_field(src,n)
        gradient = (c.SPEED/c.OMEGA)**2*np.sum(p*p)/n
        edge = length*h[0]**2/2
        return float(gradient+edge)

    def slopes(q):
        values = []
        for v,a in zip(np.eye(len(q)),q/4):
            def diff(dq):
                return (coefficient(q+dq*v)-coefficient(q-dq*v))/(2*dq)
            values.append(float((4*diff(step/2)-diff(step))/(3*np.cos(a))))
        return values

    q = 4*angles
    energies = [coefficient(v)/(4*np.sin(v[0]/4)) for v in (q[:1],q[1:])]
    separate = [slopes(v)[0] for v in (q[:1],q[1:])]
    joint = slopes(q)
    return dict(weight=float(energies[0]-energies[1]),independent=separate[1]-separate[0],
                colocated=joint[1]-joint[0],joint=joint)


def largest(data):
    key = max(data,key=lambda x:abs(data[x]))
    return dict(key=key,signed=data[key])


def summarize(report):
    if report["flags"] or b.SOURCES!=report["sources"] or b.OLD["sources"]!=b.d.SOURCES:
        raise ValueError("archive or controls changed")
    rows = report["rows"]
    if set(rows)!=set(b.GRID["part"]):
        raise ValueError("missing trial")
    contrasts = report["contrasts"]
    checks = {k:largest({name:row[k] for name,row in rows.items()})
              for k in ("stress_error","closure","charge")}
    checks["energy_derivative"] = largest({
        f"{tag}_{body}_{j}":v for tag,group in report["branches"].items()
        for body,item in group.items() for j,v in enumerate(item["energy_check"])})
    errors = {k:largest({tag:x["difference"][k] for tag,x in contrasts.items()}) for k in READINGS}
    moving,records = {},{}
    for tag,x in contrasts.items():
        law,load,length = tag.split("_")
        pred = x["prediction"]
        branches = report["branches"][tag]
        def contrast(index):
            def clock(body,i):
                z = branches[body]["derivatives"][i]["binding"][index]
                return z/rows[body+"_"+tag+"_base"]["omega"][i]
            return dict(independent=clock("second",0)-clock("first",0),
                        colocated=clock("both",1)-clock("both",0))
        direct = {k:pred[k]-x["difference"][k] for k in READINGS}
        item = dict(prediction=pred,direct=direct,step004=contrast(0),step002=contrast(1),
                    error=x["difference"],coarse=x["coarse"],pressure_fraction=x["components"][1]/pred["weight"],
                    clock_reduction=abs(pred["independent"]/pred["colocated"]))
        if x["dynamic"] is not None:
            v = b.OLD["contrasts"][tag+"_weak"]
            difference = pred["weight"]-v["96"]["combined"]
            if abs(x["dynamic"]["difference"]-difference)>1.e-13:
                raise ValueError("mismatched dynamical comparison")
            moving[tag] = dict(prediction=pred["weight"],measured=v["96"]["combined"],
                residual=difference,grid=v["change"]["combined"],
                signed_steps=difference/v["change"]["combined"],
                X=v["96"]["X"],amount=v["96"]["amount"])
        records[tag] = item
    checks["dynamic_steps"] = largest({tag:m["signed_steps"] for tag,m in moving.items()})
    checks["dynamic_one"] = [tag for tag,m in moving.items() if abs(m["signed_steps"])>1]
    checks["dynamic_four"] = [tag for tag,m in moving.items() if abs(m["signed_steps"])>4]
    checks["sign_disagreement"] = [(tag,k) for tag,x in records.items() for k in READINGS
                                   if x["prediction"][k]*x["direct"][k]<=0]
    response = {}
    for length in (128,256,384):
        fine = weak(length,96,.002)
        mesh = weak(length,48,.002)
        step = weak(length,96,.004)
        values = {}
        for tag,x in records.items():
            law,level,L = tag.split("_")
            if law=="zero" and int(L)==length:
                z = float(level)
                values[level] = {k:dict(per_load=x["prediction"][k]/z,linear=z*fine[k],
                    above_linear=x["prediction"][k]-z*fine[k]) for k in READINGS}
        response[str(length)] = dict(linear=fine,common=weak(length,96,.002,True),values=values,
            grid={k:abs(fine[k]-mesh[k]) for k in READINGS},
            step={k:abs(fine[k]-step[k]) for k in READINGS})
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_binding_review"))
    return dict(tests=tests.testsRun,ok=tests.wasSuccessful(),checks=checks,worst_errors=errors,
                cases=len(records),motion_cases=len(moving),contrasts=records,motion=moving,weak=response,
                sources={k:sha(HERE/k) for k in ("binding_results.json","binding_review.py",
                         "test_binding_review.py","dressed_results.json")})


if __name__=="__main__":
    result = summarize(json.loads((HERE/"binding_results.json").read_bytes()))
    evidence("summary",result)
    verdict("diagnostic" if result["ok"] else "gap")
