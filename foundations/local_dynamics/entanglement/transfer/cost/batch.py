"""One immutable grid for the scheduler and the completeness checks."""
from itertools import product
from math import isfinite
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from .. import frames,records
from . import exposure,duration,probe,readout

GRID = json.loads(Path(__file__).with_name("grid.json").read_text())


def manifest():
    return dict(hermans=records.inputs(),bradley=duration.inputs(),visibility=sha(probe.SOURCE))


def evaluate(part,*args,smoke=False):
    if part=="retention":
        split,pulse,axis,shared,drift,steps = args
        return exposure.audit(split,pulse,axis,float(shared),float(drift),int(steps),24 if smoke else 768)
    if part=="cadence":
        power,anchors,source = args
        return duration.compare(float(power),int(anchors),source,0,64 if smoke else 4096)
    if part=="records":
        axis,alpha,p,seed = args
        return probe.run(axis,float(alpha),float(p),int(seed),4096 if smoke else 2**20)
    raise ValueError(part)


def collect(part):
    packets,checksums = parents("cost-"+part)
    rows = {}
    manifest_ = manifest()
    for params,files in packets:
        trial = files["cost.json"]
        if trial["archive"]!=manifest_ or params!=trial["params"] or part!=trial["part"]:
            raise ValueError("input drift")
        rows[tuple(params[k] for k in GRID[part])] = trial["result"]
    if set(rows)!=set(product(*GRID[part].values())):
        raise ValueError("incomplete study")
    return rows,checksums


def compact(fit):
    return {law:dict(f=r["f"],bounds=r["bounds"],survival=r["survival"],
                     survival_band=r["survival_band"],
                     errors={k:v["mean_abs"] for k,v in r["groups"].items()},
                     outside={k:v["outside"] for k,v in r["groups"].items()},
                     cutoff={k:v["readings"][fit["counts"].index(1000)]["delta"]
                             for k,v in r["groups"].items()})
            for law,r in fit["laws"].items()}


def effect(coeff,s):
    scores = frames.scores(readout.response(coeff,s))
    return dict(pooled=scores["pooled"],missed=[k for k,v in scores["six"].items() if not v["inside"]])


def exposure_error(a,b,path=""):
    """Compare both encodings of the exposure, preserving discrete decisions exactly."""
    # Archived JSON has Python floats where a live detector trace has NumPy scalars.
    if isinstance(a,np.float64):
        a = float(a)
    if isinstance(b,np.float64):
        b = float(b)
    if type(a) is type(b):
        if isinstance(a,dict) and a.keys()==b.keys():
            return max((exposure_error(v,b[k],f"{path}/{k}") for k,v in a.items()),
                       default=(0.,path))
        if isinstance(a,list) and len(a)==len(b):
            return max((exposure_error(x,y,f"{path}/{i}") for i,(x,y) in enumerate(zip(a,b))),
                       default=(0.,path))
        if isinstance(a,float):
            delta = abs(a-b)
            if isfinite(delta) and delta<=1.e-12:
                return delta,path
        elif not isinstance(a,(list,dict)) and a==b:
            return 0.,path
    raise ArithmeticError(f"records differ at {path}: {str(a)[:80]} vs {str(b)[:80]}")


def retention(rows):
    primary = ("short","wP","XY","1","0","241")
    original = rows[primary]
    detail = {}
    errors = {"/".join(key):exposure_error(fit["laws"]["attempt"],fit["laws"]["duration"])
              for key,fit in rows.items()}
    peak = max(errors,key=lambda k:errors[k][0])
    equivalence = dict(tested=len(errors),changed=sum(e[0]>0 for e in errors.values()),
                       maximum=errors[peak][0],path=errors[peak][1],case=peak,tolerance=1.e-12)
    for key,fit in sorted(rows.items()):
        if key[-1]!="241":
            continue
        models = compact(fit)
        shifts = {}
        for grid in ("61","121"):
            older = rows[(*key[:-1],grid)]
            shifts[grid] = {}
            for law in exposure.LAWS:
                last,old = fit["laws"][law],older["laws"][law]
                shifts[grid][law] = dict(
                    max_change=max(abs(v["predicted"]-w["predicted"])
                                   for group,g in last["groups"].items() for v,w in zip(
                                   g["readings"],old["groups"][group]["readings"],strict=True)),
                    changed_exclusions=[g for g,v in last["groups"].items()
                                        if v["outside"]!=old["groups"][g]["outside"]])
        detail["/".join(key[:-1])] = dict(models=models,drift=shifts)
    receiver = {}
    for name,pair in readout.links():
        coeff = readout.endpoints(pair)
        results = {}
        for law,c in original["laws"].items():
            results[law] = dict(central=effect(coeff,c["survival"]),
                                edges=[effect(coeff,s) for s in c["survival_band"]])
        receiver[name] = dict(reports=results,possible=readout.intervals(coeff,0.),
                              signed=readout.intervals(coeff,-1.))
    return dict(primary="/".join(primary[:-1]),data=original,comparison=detail,receiver=receiver,
                equivalence=equivalence)


def cadence(rows):
    primary = ("1","1","xy")
    summary = {}
    for key,case in sorted(rows.items()):
        summary["/".join(key)] = {m:dict(scale=s["predicted_scale"],amplitude=s["amplitude"],
            groups={k:{field:g[field] for field in ("mean_abs","signed","out")}
                    for k,g in s["curves"].items()}) for m,s in case["results"].items()}
    return dict(primary="/".join(primary),data=rows[primary],comparison=summary,
                printed_control=duration.published())


def signals(rows,grid):
    out,flags = {},[]
    for ax,a,p in product(grid["axis"],grid["alpha"],grid["p"]):
        trials = [rows[ax,a,p,k] for k in grid["seed"]]
        label = "/".join([ax,a,p])
        case = {}
        for mode in probe.MODES:
            res = [t["outcomes"][mode] for t in trials]
            exact = res[0]["target"]
            mean,err = {},{}
            for key,expected in exact.items():
                sample = np.array([v["sample"][key] for v in res])
                mean[key] = float(sample.mean())
                err[key] = float(sample.std(ddof=1)/np.sqrt(len(trials)))
                # Total variation is positive-biased at a null. Check signed statistics only.
                if key not in ("tv","total_tv") and abs(mean[key]-expected)>6/np.sqrt(sum(
                        t["count"] for t in trials)):
                    flags.append("/".join([label,mode,key]))
            case[mode] = dict(target=exact,mean=mean,se=err)
        out[label] = case
    return dict(comparison=out,numerical_flags=flags)


def reduce_part(part):
    rows,hashes = collect(part)
    if part=="records":
        data = signals(rows,GRID[part])
    elif part=="retention":
        data = retention(rows)
    else:
        data = cadence(rows)
    return dict(part=part,inputs=hashes,archive=manifest(),**data)


def comparison(plan=None):
    if plan is None:
        packets,hashes = parents("cost-reduce")
    else:
        # A repaired reduction may be combined with original panels only by exact ID and revision.
        from rip_queue.study_inputs import load
        by_id,hashes = load(plan)
        packets = [(plan[k]["parameters"],v) for k,v in by_id.items()]
    panels = {}
    for p,files in packets:
        panel = files["panel.json"]
        if panel["part"]!=p["part"] or panel["archive"]!=manifest():
            raise ValueError("panel mismatch")
        panels[p["part"]] = panel
    if set(panels)!=set(GRID):
        raise ValueError("missing panel")
    s,d,q = [panels[k] for k in ("retention","cadence","records")]
    anchor = s["primary"]
    pairs = s["comparison"][anchor]["models"]
    checks = {}
    for law in exposure.LAWS:
        # Simultaneous changes under otherwise identical calibrations, no best-per-row fit.
        def difference(i):
            models = i["models"]
            return models[law]["errors"]["wP/XY"]-models["attempt"]["errors"]["wP/XY"]
        same = [v for k,v in s["comparison"].items() if k.startswith("short/wP/XY/")]
        changes = [difference(v) for v in same]
        ranges = [v["models"][law]["cutoff"]["wP/XY"] for v in same]
        checks[law] = dict(**pairs[law],relative_to_attempt=[min(changes),max(changes)],
                           cutoff_delta_range=[min(ranges),max(ranges)],
                           finer_grid=s["comparison"][anchor]["drift"]["121"][law],
                           receiver=s["receiver"]["optical"]["reports"][law]["central"])
    return dict(inputs=hashes,archive=manifest(),retention=checks,
                phase_only={k:v["possible"]["pooled_X"] for k,v in s["receiver"].items()},
                duration=d["comparison"][d["primary"]],
                workload={k:q["comparison"][k] for k in ("X/0.2/0.5","X/-0.2/0.5","X/0/0.5")},
                simulation_flags=q["numerical_flags"],equivalence=s["equivalence"])


def smoke():
    # Test each actual worker entry and serialization before releasing the full grid.
    out = {}
    for k,fields in GRID.items():
        values = [vs[0] for vs in fields.values()]
        example = evaluate(k,*values,smoke=True)
        if k=="retention":
            exposure_error(example["laws"]["duration"],example["laws"]["attempt"])
        out[k] = len(json.dumps(example,allow_nan=False))
    if not all(out.values()):
        raise ArithmeticError("missing pilot")
    return dict(serialized=out,archive=manifest())


def main(what,*args):
    if what=="review":
        evidence("comparison",comparison())
    elif what=="recover":
        plan = json.loads(Path(__file__).with_name("panels.json").read_text())
        evidence("comparison",comparison(plan))
    elif what=="reduce":
        evidence("panel",reduce_part(*args))
    elif what=="smoke":
        evidence("pilot",smoke())
    else:
        params = dict(zip(GRID[what],args,strict=True))
        evidence("cost",dict(part=what,params=params,archive=manifest(),result=evaluate(what,*args)))
    verdict("diagnostic")


if __name__=="__main__":
    main(*sys.argv[1:])
