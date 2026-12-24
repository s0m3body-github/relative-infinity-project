"""Cross the two coordinate systems, supplies, masks and transport algorithms."""
import json
from itertools import product
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pair as p, transport as t

NAME = "world-capacity-grid-run"
RECIPE = p.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(p.HERE/k) for k in ("../rates_results.json","test_pair.py","pair.py","protocol.md",
    "transport.py","test_transport.py","clocks_results.json","checks.json","grid.md","grid.py")}
SOURCES["grid"] = sha(RECIPE)
CLOCKS = json.loads((p.HERE/"clocks_results.json").read_bytes())
CHECKS = json.loads((p.HERE/"checks.json").read_bytes())
COLUMNS = ["n","scale","phase","mesh","mode","exact_loss","exact_g","loss","g",
           "error","bound","g_error","upwind","upwind_error","bad_cell","peak",
           "flux_error","budget_error","travel","courant","steps","rim"]
MOTION = {"rest":"00","width":"01","apart":"10","both":"11"}
DIST = {"near":.5,"far":1.5,"same":0.,"axisgap":2.01,"bodygap":3.49}


def trial(key):
    move,direction,order,name = key.split("_")
    code,k = MOTION[move], int(order)
    z = (sum(CLOCKS["cases"][direction+"_"+order]["reversal"]["interval"])/2
         if name=="root" else DIST[name])
    rows = []
    for n,a,phase,mesh in product(t.RESOLUTIONS,t.SCALES,range(len(t.PHASES)),(0,1)):
        packet = t.transport(code,z,direction,k,a,mesh,n,phase)
        for last in "01":
            mode = code+last
            exact = p.state(mode,z,direction,k,a)
            x = t.occupancy(*packet,mode,z,direction,k,a,mesh,n)
            x.update(n=n,scale=a,phase=phase,mesh=mesh,mode=mode,exact_loss=exact["loss"],exact_g=exact["g"])
            rows.append([x[c] for c in COLUMNS])
    return dict(z=z,rows=rows)


def membership(g):
    h = p.H["microwave0"]
    return (p.readouts(h,g,"010",0)["matched"]["inside"],
            p.readouts(h,g,"011",0)["cavity"]["inside"])


def audit(cases):
    limits = {"flux_error":1.e-11,"budget_error":1.e-11,"excess":3.e-13,"courant":.75}
    fine = {"error":5.e-5,"g_error":3.e-4}
    maxima, errors, changes, counts = {}, [], {}, {}
    total = 0
    for key,case in cases.items():
        seen = {}
        for raw in case["rows"]:
            x = dict(zip(COLUMNS,raw,strict=True))
            n,a,phase,mesh,mode = raw[:5]
            ident = (n,a,phase,mesh,mode)
            if ident in seen:
                raise ValueError("duplicate observation")
            seen[ident] = x
            total += 1
            loc = [key,*ident]
            info = maxima.setdefault(str(n),{})
            x["excess"] = x["error"]-x["bound"]
            x["diffusion"] = abs(x["loss"]-x["upwind"])
            if mesh:
                y = seen[n,a,phase,0,mode]
                x["grid_loss"] = abs(x["loss"]-y["loss"])
                x["grid_slope"] = abs(x["g"]-y["g"])
                x["grid_upwind"] = abs(x["upwind"]-y["upwind"])
            for name in (*limits,*fine,"bound","peak","upwind_error","rim","diffusion",
                         "grid_loss","grid_slope","grid_upwind"):
                if name in x and (name not in info or x[name]>info[name][0]):
                    info[name] = [x[name],loc]
            criteria = limits if n!=t.RESOLUTIONS[-1] else {**limits,**fine}
            for field,cut in criteria.items():
                if x[field]>cut:
                    errors.append([loc,field,x[field]])
            if a!=1.:
                continue
            flags = counts.setdefault(str(n),dict(rows=0,artificial_overlap=0,
                      optical=0,cavity=0,reverse_sign=0,root_optical=0))
            flags["rows"] += 1
            if x["exact_loss"]==0 and x["loss"]>0:
                flags["artificial_overlap"] += 1
            if abs(x["exact_g"])>1.e-12 and x["g"]*x["exact_g"]<0:
                flags["reverse_sign"] += 1
            reference,reading = membership(x["exact_g"]), membership(x["g"])
            for i,channel in enumerate(("optical","cavity")):
                if reference[i]!=reading[i]:
                    flags[channel] += 1
                    if channel=="optical" and key.endswith("_root") and mode=="101":
                        flags["root_optical"] += 1
                    changes.setdefault(str(n),{}).setdefault(channel,[loc,reference[i],reading[i]])
        expected = set(product(t.RESOLUTIONS,t.SCALES,range(len(t.PHASES)),(0,1),
                               (MOTION[key.split("_")[0]]+s for s in "01")))
        if set(seen)!=expected:
            raise ValueError("incomplete within-job comparisons")
    return dict(maxima=maxima,flags=errors,counts=counts,first_changes=changes,total=total)


def summary():
    if not CHECKS["ok"] or CLOCKS["flags"] or any(SOURCES[k]!=v for k,v in CHECKS["sources"].items()):
        raise ValueError("unverified transport")
    runs, inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    cases = {key:runs[key,]["row"] for key in GRID["part"]}
    return dict(inputs=inputs,sources=SOURCES,columns=COLUMNS,cases=cases,**audit(cases))


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
