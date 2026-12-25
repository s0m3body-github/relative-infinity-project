"""Score signed receiver signals before taking magnitudes or ratios."""
import json
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import weak, rotor, local


def report(z,floor):
    y = z[0,16:]
    err = float(4*abs(z[1:]-z[0]).max()+floor)
    i,j = np.unravel_index(abs(y).argmax(),y.shape)
    peak = float(y[i,j])
    return dict(peak=abs(peak),signed=peak,low=abs(peak)-err,high=abs(peak)+err,
                time=2+int(i)/8,coordinate="qs"[int(j)],error=err,trace=z[0].tolist())


def size(info):
    return info["peak"],info["error"]


def decision(v,goal,relative):
    if v is None:
        return "unresolved"
    lo,hi = goal*(1-relative),goal*(1+relative)
    if lo<=v[0] and v[1]<=hi:
        return "within"
    return "outside" if v[1]<lo or v[0]>hi else "unresolved"


def score(table,archive):
    flags,clocks,signals = [],[],{}
    for k,obj in table.items():
        if k.startswith("series"):
            continue
        if obj["invalid"] and k.endswith("_fine"):
            flags.append(k+" balance")
        if obj["tap"]:
            clocks.append(k)
        both = np.array([s["samples"] for s in obj["rows"]])
        signals[k] = (both[0]-both[1])[:,:2]
    for b in (0,1):
        for m in rotor.METHODS:
            p,n = [np.array(archive["rows"][f"{b}_on_{j}_{m}"]["samples"]) for j in (4,12)]
            signals[f"{b}_16_2_second_zero_{m}"] = (p-n)[:,:2]
    traces = {k:np.array([signals[k+"_"+m] for m in rotor.METHODS])
              for k in sorted({s.rsplit("_",1)[0] for s in signals})}
    results = {k:report(v,5e-14) for k,v in traces.items()}
    for val in results.values():
        val["resolved"] = bool(val["low"]>2e-6)
    controls,ratios,coefficient = {},{},{}
    for b in (0,1):
        def entry(a,g=2):
            return results[f"{b}_{a}_{g}_second_zero"]
        for a in (8,2):
            initial = traces[f"{b}_{a}_2_second_zero"]
            for law in ("first","both"):
                key = f"{b}_{a}_2_{law}_zero"
                error = traces[key]+initial if law=="first" else traces[key]
                controls[key] = abs(error).max(axis=(1,2)).tolist()
                if max(controls[key])>1e-12:
                    flags.append(key+" symmetry")
        amp = {str(a*3/16):weak.interval(size(entry(a)),size(entry(a//2))) for a in (16,8,4,2)}
        coupling = {str(a*3/16):weak.interval(size(entry(a)),size(entry(a,1))) for a in (4,2)}
        ratios[str(b)] = dict(amplitude=amp,coupling=coupling)
        for label,record,goal in (("amplitude",amp,32),("coupling",coupling,8)):
            verdict = decision(record["0.375"],goal,.15)
            if verdict!="within":
                flags.append(f"{b} {label} {verdict}")
        jet = report(np.array([table[f"series_{b}_{n}"]["series"] for n in (128,64)]),1e-12)
        scale = .5**3*.375**5
        discrepancy = np.array(entry(2)["trace"])/scale-np.array(jet["trace"])
        bound = float(abs(discrepancy[16:]).max()+entry(2)["error"]/scale+jet["error"])
        jet["max_difference_with_allowance"] = bound
        jet["normalized_difference"] = bound/jet["low"] if jet["low"]>0 else None
        if jet["low"]<=0 or bound>.15*jet["low"]:
            flags.append(f"{b} coefficient")
        coefficient[str(b)] = jet

    budget = {}
    for a in (4,2):
        def delta(pre):
            def values(sign):
                return traces[f"1_{a}_2_second_{pre}{sign}"]
            return (values("plus")-values("minus"))/(1e-5 if pre else 2e-5)
        derivative = report(np.concatenate([delta("half"),delta("")]),1e-8)
        ci = weak.interval(size(results[f"1_{a}_2_second_zero"]),size(derivative))
        budget[str(a*3/16)] = dict(slope=derivative,angle=None if ci is None else [x*.1 for x in ci])
    x,y = [budget[k]["angle"] for k in ("0.75","0.375")]
    angular = [x[0]/y[1],x[1]/y[0]] if x and y and y[0]>0 else None
    outcome = decision(angular,16,.20)
    if outcome!="within":
        flags.append("angular "+outcome)
    return dict(flags=flags,invalid_clocks=clocks,controls=controls,results=results,ratios=ratios,
                coefficient=coefficient,budgets=budget,angular_ratio=angular)


def reduce_trials():
    packets,ids = parents("observability-weak-run")
    sources = weak.sources()
    table,lost = {},{}
    for params,files in packets:
        data = files["reading.json"]
        key = params["part"]
        if "lost" in data:
            lost[key] = data["lost"]
            continue
        if key!=data["part"] or sources!=data["sources"]:
            raise ValueError("Unmatched input "+key)
        table[key] = data
    if set(table)|set(lost)!=set(weak.grid()):
        raise ValueError("Missing comparisons")
    archive = json.loads((local.AREA/"orthogonal_results.json").read_bytes())
    if not all(archive["sources"][k]==v for k,v in rotor.sources().items()):
        raise ValueError("Prior equation changed")
    result = score(table,archive) if not lost else dict(flags=list(lost))
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("weak","orthogonal","rotor","reference","selective","local")])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    diagnostics = {k:[{a:b for a,b in r.items() if a!="samples"} for r in v["rows"]]
                   for k,v in table.items() if "rows" in v}
    evidence("summary",dict(**result,inputs=ids,sources=sources,lost=lost,diagnostics=diagnostics,
                             tests=tests.testsRun,failures=[str(v[0]) for v in tests.errors+tests.failures]))
    verdict("gap" if result["flags"] else "diagnostic")
