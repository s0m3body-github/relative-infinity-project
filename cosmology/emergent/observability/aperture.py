"""Finite oscillator aperture and fair actuator comparisons at fixed launch energy."""
from math import comb, sqrt
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from . import local

METHODS = {"fine":"fft_128_2_24","space":"fft_64_2_24","fd":"fd_64_2_24"}
SHAPES = (4,8,12)
SCALES = (1,2,4,8)  # quarter units


def bump(x,d,a):
    # Half of the integral of cos^(2d) over a support of length 2.
    norm = comb(2*d,d)/4**d
    peak = a*sqrt((comb(16,8)/4**8)/norm)
    return np.where(abs(x+1.5)<=1,peak*np.cos((x+1.5)*np.pi/2)**d,0.)


def keep(row):
    invalid = max(row["peak"].values())>=1e-6 or row["early"]>1e-8
    tap = row["amplitude"]<.05 or row["max_step"]>=np.pi/2
    return dict(signals=row["signals"],peak=row["peak"],invalid=bool(invalid),
                tap=bool(tap),early=row["early"],energy=row["initial"]["actuator"],
                amplitude=row["amplitude"],max_step=row["max_step"])


def trial(part):
    j,d,a,m = part.split("_")
    def init(x,case):
        y = local.prepare(x,case)
        y[4][:] = bump(x,int(d),int(a)/4)
        return y
    return keep(local.trial(j+"_"+METHODS[m],initializer=init,aperture=True))


def run_trial(fn):
    try:
        with np.errstate(over="raise",invalid="raise",divide="raise"):
            row = fn(sys.argv[1])
    except (ValueError,ArithmeticError) as exc:
        row = dict(lost=str(exc))
    evidence("reading",row)
    verdict("gap" if row.get("invalid") or row.get("tap") or "lost" in row else "diagnostic")


def summary(name,files,extra,assess):
    packets, inputs = parents("observability-"+name+"-run")
    rows = {p["part"]:f["reading.json"] for p,f in packets}
    keys = [k for k,v in rows.items() if "lost" in v]
    if keys:
        result = dict(flags=keys)
    else:
        result = assess(rows)
    modules = ["local","challenge.Bridge"]
    if name=="selective":
        modules.append("selective")
    suite = unittest.defaultTestLoader.loadTestsFromNames([__package__+".test_"+k for k in modules])
    tests = unittest.TextTestRunner().run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    evidence("summary",dict(**result,inputs=inputs,tests=tests.testsRun,
             failures=[str(v[0]) for v in tests.failures+tests.errors],
             rows={k:{i:j for i,j in v.items() if i!="signals"} for k,v in rows.items()},
             sources={f:sha(local.AREA/f) for f in ("local.py","local_fd.py","aperture.py",
                      "test_challenge.py",*files)},**extra))
    verdict("gap" if result["flags"] else "diagnostic")


def quantify(series):
    a = series[0]
    err = 4*float(np.max(abs(a-series[1:])))+1e-10
    v = np.max(abs(a),axis=1)
    return dict(allowance=err,signed=a.tolist(),peak=float(v[16:].max()),
                running=np.maximum.accumulate(v).tolist())


def assess(rows):
    assert len(rows)==72
    flags = [k for k,r in rows.items() if k.endswith("_fine") and (r["invalid"] or r["tap"])]
    reports = {}
    for a in SCALES:
        for d in SHAPES:
            key = f"{d}_{a}"
            signals = np.array([[rows[f"p{j}_{key}_{m}"]["signals"] for j in (0,1)]
                                for m in METHODS])
            delta = signals[:,1]-signals[:,0]
            x = signals[:,:,:,2].transpose(0,2,1)
            phase = signals[:,:,:,3].transpose(0,2,1)-np.arange(49)[None,:,None]*np.cos(.85)/8
            mean = quantify(delta[:,:,6:])
            point = quantify(delta[:,:,:2])
            reports[key] = dict(A=a/4,power=d,detector=mean,point=point,centroid=quantify(x),
                phase=quantify(phase),energy=rows[f"p0_{key}_fine"]["energy"])
    best = {}
    for idx in range(16,49):
        choices,uncertain = [],[]
        for key,r in reports.items():
            obj = r["detector"]
            v,e = obj["running"][idx],obj["allowance"]
            if v-e>2e-6:
                choices.append((r["A"],r["centroid"]["running"][idx],key))
            elif v+e>2e-6:
                uncertain.append(key)
        if choices:
            a,d,key = min(choices)
            best[str(idx/8)] = dict(choice=key,centroid=d,phase=reports[key]["phase"]["running"][idx],
                                    energy=reports[key]["energy"],uncertain=uncertain)
        else:
            best[str(idx/8)] = dict(choice=None,uncertain=uncertain)
    if not any(r["A"]<=1 and r["detector"]["peak"]-r["detector"]["allowance"]>2e-6
               for r in reports.values()):
        flags.append("budget")
    ratios = {}
    for channel,bounds in (("detector",(6,10)),("centroid",(3,5))):
        x,y = [reports["8_"+str(i)][channel] for i in (1,2)]
        if x["peak"]<=x["allowance"]:
            flags.append("denominator_"+channel)
            continue
        lo,hi = [(y["peak"]+j*y["allowance"])/(x["peak"]-j*x["allowance"]) for j in (-1,1)]
        ratios[channel] = [lo,hi]
        if lo<=bounds[0] or hi>=bounds[1]:
            flags.append(channel)
    return dict(reports=reports,best=best,ratios=ratios,flags=flags)


if __name__=="__main__":
    if len(sys.argv)>1:
        run_trial(trial)
    else:
        summary("aperture",("protocols.md","public_protocols_push.json","bridge.py"),{},assess)
