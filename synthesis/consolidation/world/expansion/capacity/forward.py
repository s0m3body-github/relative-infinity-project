"""Score forward and return transport against the frozen continuum and grid."""
import json
import math
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pair as p, grid, carry

NAME = "world-capacity-carry-run"
RECIPE = p.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**grid.SOURCES, "carry_grid":sha(RECIPE),
           **{k:sha(p.HERE/k) for k in ("carry.py","carry.md","test_carry.py",
                                       "grid_results.json","forward.py")}}
OLD = json.loads((p.HERE/"grid_results.json").read_bytes())
COLUMNS = ["n","scale","phase","mesh","order","refine","steps","mass","rim","peak","travel",
           "limiting","return_mass","return_moment","start","end","back"]


def trial(key):
    move,direction,order,name = key.split("_")
    code,k = grid.MOTION[move],int(order)
    case = OLD["cases"][key]
    table = []
    for old in case["rows"]:
        n,a,phase,mesh,mode = old[:5]
        if a==1. or mode[-1]=="1":
            continue
        for degree in (0,1):
            for refine in (1,2):
                run = carry.experiment(code,case["z"],direction,k,a,mesh,n,phase,degree,refine)
                run.update(n=n,scale=a,phase=phase,mesh=mesh,order=degree,refine=refine)
                table.append([run[x] for x in COLUMNS])
                if not run["steps"]:
                    run["refine"] = 2
                    table.append([run[x] for x in COLUMNS])
                    break
    return table


def audit(data):
    flags,examples,counts,maximum = [],{},{},{}
    for key in GRID["part"]:
        case = OLD["cases"][key]
        reference = {tuple(x[:5]):x[5] for x in case["rows"]}
        control = {tuple(x[:5]):x[7] for x in case["rows"]}
        expect = {(n,a,phase,mesh,d,r) for n,a,phase,mesh,mode in reference if a!=1.
                  for d in (0,1) for r in (1,2)}
        for raw in data[key,]["rows"]:
            run = dict(zip(COLUMNS,raw,strict=True))
            n,a,phase,mesh,degree,refine = raw[:6]
            expect.remove(tuple(raw[:6]))
            where = [key,*raw[:6]]
            if not all(math.isfinite(x) for x in raw[:14]+sum(raw[14:],[])):
                raise ArithmeticError("nonfinite transfer")
            if (run["mass"]>1.e-11 or run["travel"]>.75 or run["peak"]>1.+1.e-12 or
                (run["steps"]==0 and max(run["return_mass"],run["return_moment"])>1.e-12)):
                flags.append(where)
            group = counts.setdefault(f"n{n}_p{degree}_t{refine}",dict(
                total=0,changing=0,wrong_sign=0,stationary=0,spurious=0,worst={}))
            for j in (0,1):
                mode = grid.MOTION[key.split("_")[0]]+str(j)
                init = (n,1.,phase,mesh,mode)
                actual = reference[n,a,phase,mesh,mode]
                start,end,back = (run[x][j] for x in ("start","end","back"))
                if not degree and abs(control[init]-start)>1.e-11:
                    flags.append([*where,mode,"initial mean"])
                delta = actual-reference[init]
                group["total"] += 1
                if abs(delta)>1.e-12:
                    group["changing"] += 1
                    if delta*(end-start)<=0:
                        group["wrong_sign"] += 1
                        examples.setdefault("wrong_"+str(degree),[*where,mode,delta,end-start])
                else:
                    group["stationary"] += 1
                    group["spurious"] += int(abs(end-start)>1.e-12)
                metrics = dict(endpoint=abs(end-actual),change=abs((end-start)-delta),
                               back=abs(back-start),return_mass=run["return_mass"],
                               quiet=abs(end-start) if abs(delta)<=1.e-12 else 0.)
                for field,value in metrics.items():
                    if field not in group["worst"] or value>group["worst"][field][0]:
                        group["worst"][field] = [value,[*where,mode]]
                if (key=="apart_axis_4_near" and a==1.25 and n==128 and refine==1 and phase==0):
                    examples[f"{mode}_p{degree}_m{mesh}"] = dict(start=start,end=end,back=back,
                                                                 target=actual,initial=reference[init])
            for field in ("peak","travel","mass","limiting","rim","steps","return_moment"):
                if field not in maximum or run[field]>maximum[field][0]:
                    maximum[field] = [run[field],where]
        if expect:
            raise ValueError("incomplete forward comparison")
    return dict(counts=counts,flags=flags,examples=examples,maximum=maximum)


def summary():
    if GRID!=grid.GRID or OLD["sources"]!=grid.SOURCES:
        raise ValueError("grid changed")
    runs, inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    result = audit(runs)
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_carry")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    return dict(inputs=inputs,sources=SOURCES,columns=COLUMNS,tests=tests.testsRun,**result)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,rows=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
